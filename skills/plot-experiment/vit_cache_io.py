"""
vit_cache_io.py

Frame selection on a vision transformer cache: the smr_vision-ready bundle
biophys_helpers' vit_cache.py writes into a *_compiled dir,

    <experiment>_vit_cache/
        <experiment>_CELLGROUPED.hdf5             images/bf, images/fl, meta/frames
                                                   (one row per frame), analysis/*
                                                   tables (one row per cell or peak)
        <experiment>_CELLGROUPED_metadata.parquet  one row per frame, in frame order
        samples.tsv                                smr_vision's sample sheet
        fl_strips.h5                               only with stain samples

`filter_bundle` writes a new bundle of the same layout holding only the frames
of a boolean keep mask (whole cells: every frame of a kept cell is kept):

    frames     images/*, meta/frames and the parquet rows where keep is True;
               frame_index renumbered 0..N-1 (the parquet keeps the source
               bundle's as frame_index_compiled)
    cells      every other table with a cell_id field (analysis/*/cells,
               analysis/mass/peaks, analysis/external/cells) cut to the cell_ids
               of the kept frames; cell_id, peak_index etc. are left as they
               were (they only need to be unique, not dense)
    samples    samples.tsv and the root attrs merged_from_samples /
               merged_from_files lose samples with no kept frame
    fl_strips  rows of kept frames, frame_index remapped

The image datasets are streamed a block of rows at a time with the source's
chunking and compression, so a bundle of many GB never sits in memory. The
result passes the same internal check the bundle's writer runs (self_check,
copied from vit_cache.py so the plugin needn't import biophys_helpers).

Kept separate from biophys_plot_toolkit so the plotting path never imports
h5py; only tk.export_processed_vit_cache does.
"""
import json
import shutil
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

BUNDLE_SUFFIX = "_vit_cache"
SHEET_NAME    = "samples.tsv"
STRIPS_NAME   = "fl_strips.h5"
PEAKS         = "analysis/mass/peaks"
FRAMES        = "meta/frames"
FRAME_COLUMN_COMPILED = "frame_index_compiled"   # the source bundle's frame_index

_COPY_ROWS  = 2_000     # image rows read at a time
_BATCH_ROWS = 65_536    # parquet rows per streamed batch


# ---------------------------------------------------------------------------
# Finding a bundle and its files
# ---------------------------------------------------------------------------

def find_bundle(compiled_dir) -> Path | None:
    """The bundle inside a *_compiled dir: <experiment>_vit_cache (the experiment being the
    compiled dir's parent), else the only *_vit_cache dir there; None if there is none."""
    compiled_dir = Path(compiled_dir)
    named = compiled_dir / f"{compiled_dir.parent.name}{BUNDLE_SUFFIX}"
    if named.is_dir():
        return named
    found = [p for p in compiled_dir.glob(f"*{BUNDLE_SUFFIX}") if p.is_dir()]
    if len(found) > 1:
        raise ValueError(f"{compiled_dir.name} holds {len(found)} vision transformer caches "
                         f"({[p.name for p in found]}); pass the one to use")
    return found[0] if found else None


def bundle_files(bundle) -> tuple[Path, Path]:
    """(hdf5, parquet) of a bundle."""
    bundle = Path(bundle)
    h5s = sorted(bundle.glob("*_CELLGROUPED.hdf5"))
    if len(h5s) != 1:
        raise ValueError(f"expected one *_CELLGROUPED.hdf5 in {bundle}, found {len(h5s)}")
    pq_path = h5s[0].with_name(h5s[0].name[:-len(".hdf5")] + "_metadata.parquet")
    if not pq_path.is_file():
        raise ValueError(f"{bundle.name} has no {pq_path.name}")
    return h5s[0], pq_path


def frame_cells(bundle) -> pd.DataFrame:
    """One row per frame of the bundle, in frame order: sample_name, cell_id_source (the
    sample's own CELLGROUPED cell_id, = the workbook's pair_ / vol_ / mass_cell_id) and the
    bundle's cell_id."""
    _, pq_path = bundle_files(bundle)
    t = pq.read_table(str(pq_path), columns=["sample_name", "cell_id_source", "cell_id"])
    return t.to_pandas()


def bundle_bytes(bundle) -> int:
    return sum(p.stat().st_size for p in Path(bundle).iterdir() if p.is_file())


# ---------------------------------------------------------------------------
# Writing
# ---------------------------------------------------------------------------

def _copy_attrs(src, dst):
    for k, v in src.attrs.items():
        dst.attrs[k] = v


def _create_like(out, path, src, shape):
    """An empty dataset at `path` shaped `shape`, with src's dtype, chunking and filters."""
    kw = {}
    if src.chunks is not None and shape[0] > 0:
        kw["chunks"] = (min(src.chunks[0], shape[0]),) + tuple(src.chunks[1:])
    if src.compression is not None:
        kw["compression"] = src.compression
        if src.compression_opts is not None:
            kw["compression_opts"] = src.compression_opts
    if src.shuffle:
        kw["shuffle"] = True
    return out.create_dataset(path, shape, src.dtype, **kw)


def _copy_rows(src, dst, keep: np.ndarray, progress=None):
    """dst[:] = src[keep] along axis 0, reading _COPY_ROWS source rows at a time. Blocks
    with no kept row are skipped without being read."""
    n, pos = src.shape[0], 0
    for lo in range(0, n, _COPY_ROWS):
        hi = min(n, lo + _COPY_ROWS)
        sel = keep[lo:hi]
        k = int(sel.sum())
        if k:
            block = src[lo:hi]
            dst[pos:pos + k] = block if k == hi - lo else block[sel]
            pos += k
        if progress is not None:
            progress(hi / n)
    if pos != dst.shape[0]:
        raise ValueError(f"{src.name}: wrote {pos:,} rows, expected {dst.shape[0]:,}")


def _write_hdf5(h5_in: Path, h5_out: Path, keep: np.ndarray, kept_ids: np.ndarray,
                kept_samples: list, source: Path, log):
    n = len(keep)
    n_keep = int(keep.sum())
    with h5py.File(h5_in, "r") as src, h5py.File(h5_out, "w") as out:
        items = []
        src.visititems(lambda name, obj: items.append(name)
                       if isinstance(obj, h5py.Dataset) else None)
        for name in items:
            d = src[name]
            names = d.dtype.names or ()
            if name == FRAMES:
                frames = d[:][keep]
                frames["frame_index"] = np.arange(n_keep)
                dst = out.create_dataset(name, data=frames)
            elif name.startswith("images/") and d.shape and d.shape[0] == n:
                dst = _create_like(out, name, d, (n_keep,) + d.shape[1:])
                step = {"last": -1.0}

                def prog(f, name=name, step=step):
                    if f - step["last"] >= 0.1 or f >= 1:
                        step["last"] = f
                        log(f"    {name}: {f:.0%}")
                _copy_rows(d, dst, keep, progress=prog)
            elif "cell_id" in names:
                t = d[:]
                dst = out.create_dataset(name, data=t[np.isin(t["cell_id"], kept_ids)])
            else:
                log(f"  [note] {name}: not a frame or cell table; copied unchanged")
                dst = out.create_dataset(name, data=d[()])
            _copy_attrs(d, dst)
        # group attrs (root last, then updated)
        src.visititems(lambda name, obj: _copy_attrs(obj, out.require_group(name))
                       if isinstance(obj, h5py.Group) else None)
        _copy_attrs(src, out)
        merged = json.loads(src.attrs.get("merged_from_samples", "[]"))
        files = json.loads(src.attrs.get("merged_from_files", "[]"))
        if merged:
            pairs = [(s, f) for s, f in zip(merged, files or [None] * len(merged))
                     if s in kept_samples]
            out.attrs["merged_from_samples"] = json.dumps([s for s, _ in pairs])
            if files:
                out.attrs["merged_from_files"] = json.dumps([f for _, f in pairs])
        out.attrs["cropped_from_bundle"] = str(source)
        out.attrs["cropped_from_n_frames"] = n


def _write_parquet(pq_in: Path, pq_out: Path, keep: np.ndarray):
    pf = pq.ParquetFile(str(pq_in))
    src_schema = pf.schema_arrow
    fields = [f for f in src_schema if f.name != FRAME_COLUMN_COMPILED]
    fields.append(pa.field(FRAME_COLUMN_COMPILED, pa.int64()))
    schema = pa.schema(fields)
    written, offset = 0, 0
    writer = pq.ParquetWriter(str(pq_out), schema)
    try:
        for batch in pf.iter_batches(batch_size=_BATCH_ROWS):
            fi = batch.column("frame_index").to_numpy(zero_copy_only=False)
            if not np.array_equal(fi, np.arange(offset, offset + batch.num_rows)):
                raise ValueError(f"{pq_in.name}: frame_index is not 0..N-1 in row order")
            sel = keep[offset:offset + batch.num_rows]
            offset += batch.num_rows
            if not sel.any():
                continue
            batch = batch.filter(pa.array(sel))
            k = batch.num_rows
            cols = []
            for f in schema:
                if f.name == "frame_index":
                    cols.append(pa.array(np.arange(written, written + k), type=f.type))
                elif f.name == FRAME_COLUMN_COMPILED:
                    cols.append(batch.column("frame_index").cast(pa.int64()))
                else:
                    cols.append(batch.column(f.name))
            writer.write_table(pa.Table.from_arrays(cols, schema=schema))
            written += k
    finally:
        writer.close()
        pf.close()
    if offset != len(keep):
        raise ValueError(f"{pq_in.name} has {offset:,} rows for {len(keep):,} frames")


def _write_strips(s_in: Path, s_out: Path, keep: np.ndarray, new_index: np.ndarray, log):
    with h5py.File(s_in, "r") as src, h5py.File(s_out, "w") as out:
        idx = src["index"][:]
        sel = keep[idx["frame_index"]]
        idx = idx[sel]
        idx["frame_index"] = new_index[idx["frame_index"]]
        strips = _create_like(out, "strips", src["strips"], (len(idx),) + src["strips"].shape[1:])
        _copy_rows(src["strips"], strips, sel)
        _copy_attrs(src["strips"], strips)
        out.create_dataset("index", data=idx)
        _copy_attrs(src["index"], out["index"])
        for name in src:
            if name not in ("strips", "index"):
                log(f"  [note] {STRIPS_NAME}/{name}: copied unchanged")
                src.copy(name, out)
        _copy_attrs(src, out)
    return int(sel.sum())


def filter_bundle(bundle_in, keep, bundle_out, log=print) -> dict:
    """
    Write the frames of `bundle_in` where `keep` (bool, one entry per frame, in frame order)
    is True as a new bundle at `bundle_out` (a dir, replaced if it exists; written via a
    `.partial` sibling and renamed when it passes self_check). File names inside are the
    source's. Returns {'frames', 'cells', 'samples', 'strips'} for the new bundle.
    """
    bundle_in, bundle_out = Path(bundle_in), Path(bundle_out)
    h5_in, pq_in = bundle_files(bundle_in)
    keep = np.asarray(keep, dtype=bool)
    with h5py.File(h5_in, "r") as f:
        n = f[FRAMES].shape[0]
        cid = f[FRAMES]["cell_id"][:]
    if keep.size != n:
        raise ValueError(f"keep mask has {keep.size:,} entries for {n:,} frames")
    # whole cells only: a cell is kept with all of its frames or not at all
    kept_ids = np.unique(cid[keep])
    partial = np.isin(cid, kept_ids) & ~keep
    if partial.any():
        raise ValueError(f"the keep mask splits {len(np.unique(cid[partial])):,} cells "
                         f"(keeps some of their frames, not all)")

    samples = frame_cells(bundle_in)["sample_name"].to_numpy(dtype=object)
    kept_samples = list(dict.fromkeys(samples[keep].tolist()))

    tmp = bundle_out.with_name(bundle_out.name + ".partial")
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True)

    log(f"  writing {h5_in.name}")
    _write_hdf5(h5_in, tmp / h5_in.name, keep, kept_ids, kept_samples, bundle_in, log)
    _write_parquet(pq_in, tmp / pq_in.name, keep)

    sheet_in = bundle_in / SHEET_NAME
    if sheet_in.is_file():
        sheet = pd.read_csv(sheet_in, sep="\t", dtype=str, keep_default_na=False)
        col = "sample" if "sample" in sheet.columns else sheet.columns[0]
        sheet[sheet[col].isin(kept_samples)].to_csv(tmp / SHEET_NAME, sep="\t", index=False)

    n_strips = 0
    strips_in = bundle_in / STRIPS_NAME
    if strips_in.is_file():
        new_index = np.cumsum(keep) - 1
        n_strips = _write_strips(strips_in, tmp / STRIPS_NAME, keep, new_index, log)

    for p in bundle_in.iterdir():
        if p.is_file() and p.name not in {h5_in.name, pq_in.name, SHEET_NAME, STRIPS_NAME}:
            log(f"  [note] {p.name}: not a file the bundle format knows; left out")

    problems = self_check(tmp)
    if problems:
        for msg in problems:
            log(f"  [error] {msg}")
        raise ValueError(f"the cropped vision transformer cache failed its check (left in "
                         f"{tmp}): {problems[0]}")
    if bundle_out.exists():
        shutil.rmtree(bundle_out)
    tmp.rename(bundle_out)
    return {"frames": int(keep.sum()), "cells": len(kept_ids), "samples": kept_samples,
            "strips": n_strips}


# ---------------------------------------------------------------------------
# Check (from biophys_helpers' vit_cache.self_check, plus the cell tables)
# ---------------------------------------------------------------------------

def self_check(bundle) -> list:
    """The bundle's internal consistency (the parts smr_vision's check relies on)."""
    problems = []
    try:
        h5, pq_path = bundle_files(bundle)
    except ValueError as exc:
        return [str(exc)]
    with h5py.File(h5, "r") as f:
        n = f["images/bf"].shape[0]
        if f["images/fl"].shape[0] != n or f[FRAMES].shape[0] != n:
            problems.append("images/bf, images/fl and meta/frames differ in length")
        mf = f[FRAMES]
        fi, cid, fic = mf["frame_index"][:], mf["cell_id"][:], mf["frame_in_cell"][:]
        if not np.array_equal(fi, np.arange(n)):
            problems.append("meta/frames frame_index is not 0..N-1")
        if pd.DataFrame({"c": cid, "f": fic}).duplicated().any():
            problems.append("(cell_id, frame_in_cell) is not unique")
        if PEAKS in f:
            pc_ = f[PEAKS]["cell_id"][:]
            pc_ = pc_[pc_ > 0]
            if len(pc_) != len(np.unique(pc_)):
                problems.append("a cell_id is matched to more than one peak")
        frame_ids = set(np.unique(cid).tolist())
        for path in ("analysis/mass/cells", "analysis/volume/cells", "analysis/density/cells",
                     "analysis/external/cells"):
            if path in f:
                extra = set(np.unique(f[path]["cell_id"][:]).tolist()) - frame_ids
                if extra:
                    problems.append(f"{path} has {len(extra):,} cells with no frame")
    t = pq.read_table(str(pq_path), columns=["frame_index", "cell_id", "frame_in_cell"])
    if t.num_rows != n:
        problems.append(f"the parquet has {t.num_rows} rows for {n} frames")
    elif not np.array_equal(t.column("frame_index").to_numpy(), np.arange(n)):
        problems.append("parquet frame_index is not 0..N-1 in row order")
    elif not np.array_equal(t.column("cell_id").to_numpy(), cid):
        problems.append("parquet cell_id differs from meta/frames")
    strips = Path(bundle) / STRIPS_NAME
    if strips.exists():
        with h5py.File(strips, "r") as f:
            idx = f["index"][:]
            if f["strips"].shape[0] != len(idx):
                problems.append("fl_strips.h5 strips and index differ in length")
            if len(idx) and not np.array_equal(cid[idx["frame_index"]], idx["cell_id"]):
                problems.append("fl_strips.h5 cell_id differs from meta/frames")
    return problems
