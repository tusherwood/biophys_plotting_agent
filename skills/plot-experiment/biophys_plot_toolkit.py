"""
biophys_plot_toolkit — reusable plotting library for compiled FXM/SMR/Coulter experiments.

Ported from a hand-written reference analysis and generalized so a short per-experiment driver can
load the raw biophys_helpers outputs and produce the standard figure grid without re-deriving the
plotting internals.

Three layers, low -> high:
  * Loaders           -> records: {sample, props:{name: ndarray}, meta:{col: value, ..., rep}}
                         `meta` carries EVERY annotation column, so any column can drive plots.
  * infer_roles       -> classifies each metadata column into a role (boolean / categorical /
                         time / ordered / continuous / label / structural) so the driver (and
                         Claude) can decide how to group, compare, order and color the data.
  * draw_*            -> low-level primitives: draw on a passed-in axis, no semantics.
  * plot_grouped / compare_groups / timecourse_by / scatter_by / facet / cross_groups /
    grid_heatmap      -> mid-level combinators parameterized by WHICH column(s) to use.
                         (detect_grids finds the column pairs that get a heatmap.)
  * replicate_summary / fold_change / quantile_shift (+ compare_to_reference / stats_table)
                      -> replicate-aware statistics vs a user-confirmed reference (control) value,
                         compared within strata (crossed condition columns, never time).
  * attach_cell_annotations / split_by_cell_col
                      -> join a per-cell table (sickle_annotations) and split samples by it.
  * qc_report (qc_cell_counts)
                      -> the separate QC deck: cells-per-sample tables (save_pptx count_tables=)
                         and bar graphs.
  * main_deck_records / pair_groups / dry_properties / dry_report
                      -> runs paired across media (the workbook's 'pairing' sheet): h2o-only main
                         figures, and population dry mass / volume / density / water content per
                         h2o + d2o pair group in their own deck (two-fluid model, dry_properties).
  * suggest_comparisons / scope_comparison / split_comparison / comparison_plot
                      -> which samples belong on which box plot: only the relevant ones, at most
                         MAX_BOX_SAMPLES per plot, sliced by metadata columns and never by time.
  * build_plan / render_plan / autoplot / save_decks
                      -> high-level: infer a plot plan from the roles, show it, execute it, and
                         write the main + aux decks with density / volume / mass sections.

The loaders read the RAW biophys_helpers outputs directly (no reorg step):
  Coulter — annotate_coulter_samples.py's '*_coulter_sample_annotation/' dir (metadata.csv +
            a single-cell data CSV; columns are samples, rows are per-cell volumes).
            One property "volume" (fL, gated upstream).
  iFXM    — compile_experiment.py's '*_compiled/experiment_data.xlsx' (a 'metadata' sheet + one
            worksheet per sample). A sample's PAIRED ('pair_') block gives, row-aligned, per matched
            cell — straight from a *_CELLGROUPED.hdf5's analysis/density/cells table (current
            SMRFXMAnalysis output; the only paired format): mass (pair_mass_pg, pg), volume
            (pair_volume_fl, already-calibrated fL), and ABSOLUTE density
            (pair_cell_density_g_per_mL, g/mL — computed by the hdf5 pipeline itself from its own
            media_density_g_per_mL; there is no baseline_density to supply). A sample with no
            paired block (mass-only / volume-only run) falls back to the standalone MASS ('mass_')
            and/or VOLUME ('vol_') blocks for the distribution props (density needs pairing, so it
            is empty there). scatter (load_ifxm_paired) uses paired samples only.

No statistical outlier rejection is applied anywhere — the loaders drop only non-finite (NaN/inf)
values. Gating happens UPSTREAM: compile_experiment.py writes each block already filtered to the
AND of every gate in the sample's gate file (mass_pg, baseline_norm, bl_slope, node_dev_mean,
volume_fl), so every plot (ridge, box, timecourse, heatmap, scatter, props-vs-time) shows only
gated cells and the loaders don't gate again. Older xlsx files (bm_gate_* / ifxm_gate_* metadata
columns, ungated blocks) are still gated here, the old way: a paired cell must pass BOTH bm_gate
(mass) and ifxm_gate (volume). Each record carries `cell_counts` (cells before / after gating), and
reject_outliers tags what it did, so cell_count_rows / render_cell_counts / save_pptx can report
the per-sample cell counts at every stage.
"""
import itertools
import re
import shutil
import textwrap
import zlib
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.backends.backend_agg import RendererAgg
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.text import Text
from matplotlib.ticker import MaxNLocator
from matplotlib.transforms import blended_transform_factory
from pathlib import Path

# ---------------------------------------------------------------------------
# Styling defaults (override in the driver if an experiment needs different keys)
# ---------------------------------------------------------------------------
COND_COLORS = {
    "activated":     "#0072B2",
    "starved":       "#E69F00",
    "drug_treated":  "#009E73",
    "proliferating": "#CC79A7",
}
DRUG_COLORS = {  # keys match the lowercased output of _norm_drug
    "dmso":       "#0072B2",
    "1um-wnk463": "#E69F00",
    "2um-zt-1a":  "#009E73",
}
# High-contrast, colorblind-accommodating pair for booleans: [falsey, truthy] (Okabe-Ito).
BOOL_COLORS = ["#0072B2", "#D55E00"]  # blue (false) vs vermillion (true)
FALLBACK_COLOR = "#999999"
_N_COLOR = "#555555"   # muted gray for the per-row / per-box "n=" point counts

# Colorblind-safe cycle (Okabe-Ito + a few extensions) for auto-assigning colors to unknown values.
_AUTO_PALETTE = [
    "#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00", "#56B4E9",
    "#F0E442", "#000000", "#8C613C", "#666666", "#B8C9D0", "#5975A4",
]

# (prop_key, axis_label) lists — defaults matching the reference experiments.
COULTER_PROPS = [("volume", "Volume (fL)")]
IFXM_PROPS = [       # figure and section order: density, volume, mass
    ("density", "Density (g/mL)"),
    ("vol",     "Volume (fL)"),
    ("mass",    "Buoyant mass (pg)"),
]

# ---------------------------------------------------------------------------
# Value normalization
# ---------------------------------------------------------------------------
def _is_blank(x) -> bool:
    return x is None or (isinstance(x, float) and np.isnan(x)) or str(x).strip() == ""


def _norm_cond(c) -> str:
    c = "" if _is_blank(c) else str(c).strip()
    return "drug_treated" if c in ("drug_treat", "drug_treated") else c


def _norm_drug(d) -> str:
    if _is_blank(d):
        return ""
    d = str(d).strip().lower()
    return d.replace("zt1a", "zt-1a")


def _rep(sample_name: str) -> str:
    m = re.search(r"rep(\d+)", str(sample_name))
    return f"rep{m.group(1)}" if m else "rep1"


# Applied to matching metadata columns at load time (by column name). Overridable per loader.
# Keeps the reference condition/drug fixups while everything else passes through stripped.
VALUE_NORMALIZERS = {"condition": _norm_cond, "drug_name": _norm_drug}


def _clean_value(v):
    """Light normalization for a raw metadata cell: blanks -> '', strings stripped, else as-is."""
    if _is_blank(v):
        return ""
    return v.strip() if isinstance(v, str) else v


def _build_meta(row, sample, normalizers) -> dict:
    """The generic annotation bag for one record: every column, lightly normalized, plus rep."""
    meta = {}
    for col in row.index:
        val = _clean_value(row[col])
        fn = normalizers.get(col)
        meta[col] = fn(val) if fn else val
    meta["rep"] = _rep(sample)
    return meta


# ---------------------------------------------------------------------------
# Robust metadata access
# ---------------------------------------------------------------------------
def rget(r, col, default=None):
    """Value of annotation `col` for record `r` (from its meta bag), or `default`."""
    v = r.get("meta", {}).get(col, default)
    return default if (col != "rep" and _is_blank(v)) else v


def _get(row, col, default=""):
    if col and col in row.index and not _is_blank(row[col]):
        return row[col]
    return default


def _get_float(row, col, default):
    v = _get(row, col, None)
    try:
        return float(v) if v is not None else default
    except (TypeError, ValueError):
        return default


def _gate_bound(row, col, default):
    """A gate bound as float, or `default` (±inf) when the column is missing or NaN, so a
    missing/ungated experiment means 'no cutoff' rather than dropping every cell."""
    if col and col in row.index and not _is_blank(row[col]):
        try:
            return float(row[col])
        except (TypeError, ValueError):
            return default
    return default


def _require_col(meta, col, role):
    if col not in meta.columns:
        raise KeyError(
            f"could not find the {role} column '{col}'. Available columns: "
            f"{list(meta.columns)}. Pass the right name via the loader's *_col argument."
        )


def _to_floats(values):
    """Return values as a list of floats if every non-blank value is numeric, else None."""
    out = []
    for v in values:
        if _is_blank(v):
            continue
        try:
            out.append(float(v))
        except (TypeError, ValueError):
            return None
    return out


# ---------------------------------------------------------------------------
# Color maps
# ---------------------------------------------------------------------------
def build_color_map(values, base=None):
    """Color map covering every value in `values`. Known keys in `base` keep their color; unknown
    values get the next distinct palette color (deterministic, order-stable)."""
    out = dict(base or {})
    used = set(out.values())
    i = 0
    for v in values:
        if v in out:
            continue
        while i < len(_AUTO_PALETTE) and _AUTO_PALETTE[i] in used:
            i += 1
        color = _AUTO_PALETTE[i % len(_AUTO_PALETTE)]
        out[v] = color
        used.add(color)
        i += 1
    return out


def color_map_for(records, col, roles=None, base=None):
    """Color map for the values of `col` present in `records`. Booleans get the high-contrast
    BOOL_COLORS pair; `condition`/`drug`-named columns seed from COND_COLORS / DRUG_COLORS."""
    role = _role_for(records, col, roles)
    values = group_order(records, col, roles)
    if role["role"] == "boolean" and len(values) <= 2:
        # falsey -> BOOL_COLORS[0], truthy -> BOOL_COLORS[1] (values already ordered falsey->truthy)
        return {v: BOOL_COLORS[i] for i, v in enumerate(values)}
    if base is None:
        if col == "condition":
            base = COND_COLORS
        elif "drug" in col.lower():
            base = DRUG_COLORS
    return build_color_map(values, base)


# ---------------------------------------------------------------------------
# Loaders  ->  list of records {sample, props:{name: arr}, meta:{col: value, ..., rep}}
# ---------------------------------------------------------------------------

# Columns inside each iFXM sample sheet's blocks, after the block prefix is stripped. This is the
# compile_experiment.py output contract. Each sample sheet holds up to three side-by-side blocks:
#   PAIRED ('pair_')  — matched cells, row-aligned per cell, straight from a *_CELLGROUPED.hdf5's
#                       analysis/density/cells table (current SMRFXMAnalysis output; the only
#                       paired format): mass_pg (pg), volume_fl (already-calibrated fL),
#                       cell_density_g_per_mL (ABSOLUTE density, computed by the hdf5 pipeline
#                       itself from its own media_density_g_per_mL).
#   MASS   ('mass_')  — every SMR cell (unpaired): mass_pg (+ pass-through mass_* columns).
#   VOLUME ('vol_')   — every FXM cell (unpaired): volume_fl (current, CELLGROUPED hdf5's
#                       calibrated volume), or legacy volume_au / volume_fL.
# Density is pairing-only; the standalone blocks never carry it.
_PAIR_MASS = "mass_pg"                # buoyant mass (pg)
_PAIR_VOL  = "volume_fl"              # already-calibrated volume (fL) -> single `vol` prop
_PAIR_DENS = "cell_density_g_per_mL"  # ABSOLUTE density (g/mL)
# Standalone-block value columns (after the 'mass_'/'vol_' prefix is stripped) — unpaired
# mass-only / volume-only runs only; every paired sample uses the PAIRED columns above instead.
# The VOLUME block can carry a calibrated (fL) and/or uncalibrated (AU) reading; both feed the
# single `vol` prop, preferring calibrated fL when both are present.
_MASS_STANDALONE = "mass_pg"    # MASS block buoyant mass (pg)   -> 'mass_mass_pg' on the sheet
_VOL_UNCAL = "volume_au"        # legacy VOLUME block uncalibrated (AU) -> 'vol_volume_au'
# Calibrated (fL) VOLUME column, in preference order: current CELLGROUPED-hdf5 'vol_volume_fl',
# then the legacy *_ProcessedVolumes 'vol_volume_fL'.
_VOL_CALS  = ("volume_fl", "volume_fL")
_CELL_ID = "cell_id"            # PAIRED block per-cell id -> 'pair_cell_id' (kept for export)
_PAIR_MEDIA = "media_density_g_per_mL"   # PAIRED block: the run's media density (g/mL)

# Run pairing (biophys_helpers run_pairing.py): the workbook's optional 'pairing' sheet groups runs
# of one biological sample measured in different fluids. The loaders copy it into each record's
# meta as PAIR_GROUP_COL ('G01', ...; '' = not paired) and RUN_TYPE_COL ('h2o' / 'd2o' /
# 'optiprep'; '' = none). Both are structural (never a plotting group).
PAIRING_SHEET = "pairing"
RUN_TYPE_COL = "run_type"
PAIR_GROUP_COL = "pair_group"


def _read_pairing(xls) -> dict | None:
    """{sample_name: (group_id, run_type)} from the 'pairing' sheet, or None if there is none."""
    if PAIRING_SHEET not in xls.sheet_names:
        return None
    df = pd.read_excel(xls, sheet_name=PAIRING_SHEET)
    if "sample_name" not in df.columns:
        return None
    out = {}
    for _, row in df.iterrows():
        g, t = _clean_value(row.get("group_id")), _clean_value(row.get("run_type"))
        out[str(row["sample_name"]).strip()] = (str(g), str(t).lower())
    return out


def _find_coulter_data_csv(d: Path, meta_path: Path) -> Path:
    """The single-cell data CSV keeps the input file's name, so it is the one CSV in the
    directory that is not metadata.csv. Raise clearly if it is ambiguous or missing."""
    csvs = [p for p in sorted(d.glob("*.csv")) if p.resolve() != meta_path.resolve()]
    if len(csvs) == 1:
        return csvs[0]
    if not csvs:
        raise FileNotFoundError(
            f"no single-cell data CSV found in {d} (only metadata.csv). Pass data_file=.")
    raise ValueError(
        f"multiple candidate data CSVs in {d}: {[p.name for p in csvs]}; pass data_file= to pick one.")


def load_coulter(coulter_dir, *, sample_col="sample_name", data_file=None,
                 normalizers=VALUE_NORMALIZERS) -> list:
    """Load Coulter single-cell volumes from a '*_coulter_sample_annotation/' directory produced
    by annotate_coulter_samples.py (or point straight at its metadata.csv).

    metadata.csv has `sample_name` plus whatever annotation columns were hand-added. The per-cell
    data is a separate CSV whose COLUMNS are samples (headers == sample_name values) and whose ROWS
    are single-cell volumes; it is auto-located as the non-metadata CSV in the dir (`data_file`
    overrides). Volume units follow the input CSV (fL in the standard Coulter pipeline).

    Every metadata column is carried into each record's `meta` bag (role assignment happens later
    via infer_roles), so only `sample_col` is required.
    """
    p = Path(coulter_dir)
    if p.is_file():
        meta_path, d = p, p.parent
    else:
        meta_path, d = p / "metadata.csv", p
    if not meta_path.exists():
        raise FileNotFoundError(
            f"metadata.csv not found at {meta_path}. Point load_coulter at the "
            f"'*_coulter_sample_annotation/' directory from annotate_coulter_samples.py.")
    meta = pd.read_csv(meta_path)
    _require_col(meta, sample_col, "sample-name")

    data_path = Path(data_file) if data_file else _find_coulter_data_csv(d, meta_path)
    data = pd.read_csv(data_path)

    recs = []
    for _, r in meta.iterrows():
        sample = _get(r, sample_col, "")
        if sample not in data.columns:
            raise KeyError(
                f"sample {sample!r} has no column in {data_path.name}. "
                f"Data columns: {list(data.columns)[:12]}{' ...' if data.shape[1] > 12 else ''}")
        arr = data[sample].to_numpy(dtype=float)
        arr = arr[np.isfinite(arr)]  # drop NaN padding / non-finite; no statistical outlier rejection
        recs.append({
            "sample": sample,
            "props":  {"volume": arr},
            "meta":   _build_meta(r, sample, normalizers),
            # Coulter data is gated upstream with no pre-gate count recorded -> ungated None.
            "cell_counts": [_cell_count("coulter", None, arr.size, ["volume"])],
        })
    return recs


def _open_ifxm_xlsx(compiled_dir) -> Path:
    """Resolve experiment_data.xlsx from a '*_compiled/' dir (or accept the .xlsx path directly)."""
    p = Path(compiled_dir)
    xlsx = p if p.suffix.lower() == ".xlsx" else p / "experiment_data.xlsx"
    if not xlsx.exists():
        raise FileNotFoundError(
            f"experiment_data.xlsx not found at {xlsx}. Point load_ifxm at the "
            f"'*_compiled/' directory produced by compile_experiment.py.")
    return xlsx


def _read_block(xls, xlsx_path: Path, sheet_name, prefix, _sheet_cache=None) -> pd.DataFrame:
    """One prefixed block ('pair'|'mass'|'vol') of a sample sheet as a DataFrame (rows dropped where
    all block columns are NaN, prefix stripped), or None if that block is absent. A block that
    overflowed Excel's row limit is written by compile_experiment.py to a sibling
    '{sheet}_{prefix}_overflow.csv'; that full copy is preferred when present. `_sheet_cache` is an
    optional {sheet_name: DataFrame} dict so the three blocks of a sheet share one read_excel."""
    overflow = Path(xlsx_path).parent / f"{sheet_name}_{prefix}_overflow.csv"
    if overflow.exists():
        blk = pd.read_csv(overflow)
    else:
        if _sheet_cache is not None and sheet_name in _sheet_cache:
            sheet = _sheet_cache[sheet_name]
        else:
            sheet = pd.read_excel(xls, sheet_name=sheet_name)
            if _sheet_cache is not None:
                _sheet_cache[sheet_name] = sheet
        blk = sheet.filter(regex=rf"^{prefix}_").dropna(how="all")
    if blk.empty:
        return None
    pre = f"{prefix}_"
    blk = blk.rename(columns=lambda c: c[len(pre):] if str(c).startswith(pre) else c)
    return blk


_EMPTY = np.array([], dtype=float)

# metadata column marking a stain sample: its FL channel held a cell stain (e.g. calcein) or
# nothing instead of dextran, so it has no volume. Empty or "dextran" = a dextran sample.
_FL_STAIN_COL = "meta_fl_stain"


def _stain_of(row) -> str:
    """The sample's stain ('' for a dextran sample, or when the workbook has no fl_stain column)."""
    v = row.get(_FL_STAIN_COL) if hasattr(row, "get") else None
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return ""
    v = str(v).strip()
    return "" if not v or v.casefold() == "dextran" else v


def _gate_clean(a, mask):
    """Apply a keep-mask (if lengths match) then drop non-finite. Empty arrays pass through."""
    a = a[mask] if a.size == mask.size else a
    return a[np.isfinite(a)]


_MASS_TIME = "peak_time_h"   # MASS block per-cell run time (h since run start) -> 'mass_peak_time_h'


def _pair_time_h(massblk, pair_mass) -> np.ndarray:
    """Per-cell run time (h) for the PAIRED rows. pair_ rows carry no timestamp and
    pair_mass_cell_index does not index the (filtered) mass_ block, so each paired cell is matched
    to the mass_ row with the identical mass value and takes its peak time. Cells with no match, or
    whose mass value is shared by several mass_ rows (ambiguous), get NaN."""
    t = np.full(pair_mass.size, np.nan)
    if massblk is None or _MASS_STANDALONE not in massblk or _MASS_TIME not in massblk:
        return t
    mm = massblk[[_MASS_STANDALONE, _MASS_TIME]].dropna()
    mm = mm[~mm[_MASS_STANDALONE].duplicated(keep=False)]
    lookup = pd.Series(mm[_MASS_TIME].to_numpy(float), index=mm[_MASS_STANDALONE].to_numpy(float))
    return lookup.reindex(pair_mass).to_numpy(float)


def _cell_count(block, ungated, gated, props) -> dict:
    """One `cell_counts` entry: which block a record's `props` came from, its cell count before
    gating (None = not recorded) and after gating (as loaded), and the props it feeds."""
    return {"block": block, "ungated": None if ungated is None else int(ungated),
            "gated": int(gated), "props": list(props)}


def _upstream_gated(meta) -> bool:
    """True for an xlsx from the consolidated-gate compile_experiment.py (has_gate /
    gate_<attr>_lower|upper metadata columns): its blocks already hold only cells passing every
    gate, so the loaders must not gate again."""
    return "has_gate" in meta.columns or any(str(c).startswith("gate_") for c in meta.columns)


def _meta_count(row, col):
    """An n_<block>_ungated count from the metadata row as int, or None if absent/NaN."""
    v = _get_float(row, col, np.nan)
    return int(v) if np.isfinite(v) else None


def _load_ifxm_records(compiled_dir, sample_col, sheet_col, gate_cols,
                       normalizers, paired):
    """Shared iFXM reader. Current xlsx files are gated upstream by compile_experiment.py (AND of
    every gate, on every block), so cells are taken as written, dropping only non-finite values.
    Older xlsx files without that (bm_gate_* / ifxm_gate_* columns, ungated blocks) are gated here:
    a PAIRED-block sample with one joint mask (mass within bm_gate AND volume within ifxm_gate),
    standalone blocks each on their own gate. Either way a paired sample's props share one
    row-aligned mask (all three finite), so its distribution and scatter cells are identical.
    `paired`=True also attaches `time_h` and skips unpaired samples. `paired`=False falls back, for
    samples without a PAIRED block, to the standalone MASS / VOLUME blocks so mass-only and
    volume-only runs still load (density stays pairing-only). Every record carries `cell_counts`."""
    bm_lo_c, bm_hi_c, ix_lo_c, ix_hi_c = gate_cols
    xlsx = _open_ifxm_xlsx(compiled_dir)
    recs = []
    with pd.ExcelFile(xlsx) as xls:
        meta = pd.read_excel(xls, sheet_name="metadata")
        _require_col(meta, sample_col, "sample-name")
        skey = sheet_col if sheet_col in meta.columns else sample_col
        pregated = _upstream_gated(meta)
        pairing = _read_pairing(xls)
        cache = {}

        for _, r in meta.iterrows():
            pair = _read_block(xls, xlsx, r[skey], "pair", cache)
            stain = _stain_of(r)
            if stain:
                # The FL channel held a cell stain, not dextran: no volume, so no density.
                # Mass-only, whatever pair_ / vol_ blocks the sheet carries.
                if pair is not None or _read_block(xls, xlsx, r[skey], "vol", cache) is not None:
                    print(f"  note: {_get(r, sample_col, r[skey])} is a stain sample "
                          f"({_FL_STAIN_COL} = {stain}): loaded as mass-only, its pair_ / vol_ "
                          f"blocks ignored")
                pair = None
            has_pair = pair is not None
            if has_pair:
                missing = [c for c in (_PAIR_MASS, _PAIR_VOL, _PAIR_DENS) if c not in pair.columns]
                if missing:
                    raise KeyError(
                        f"sample {r[skey]!r} has a pair_ block but is missing "
                        f"{[f'pair_{c}' for c in missing]}. Every paired sample must carry "
                        f"pair_mass_pg, pair_volume_fl, and pair_cell_density_g_per_mL.")

            if paired and not has_pair:
                continue  # scatter needs a paired block; unpaired samples have no row-aligned pairs

            if pregated:
                # Already gated upstream: no cutoffs here (only the finite checks below).
                bm_lo = ix_lo = -np.inf
                bm_hi = ix_hi = np.inf
            else:
                bm_lo = _gate_bound(r, bm_lo_c, -np.inf)
                bm_hi = _gate_bound(r, bm_hi_c,  np.inf)
                ix_lo = _gate_bound(r, ix_lo_c, -np.inf)
                ix_hi = _gate_bound(r, ix_hi_c,  np.inf)
            sample = _get(r, sample_col, "")
            meta_bag = _build_meta(r, sample, normalizers)
            if pairing is not None:
                # run pairing (h2o / d2o / optiprep): '' when the sample isn't on the sheet
                meta_bag[PAIR_GROUP_COL], meta_bag[RUN_TYPE_COL] = pairing.get(str(sample),
                                                                               ("", ""))

            def _ungated(block, n_rows):
                # Upstream-gated files record the pre-gate count; legacy files are gated here,
                # so the block's own row count is the pre-gate count.
                return _meta_count(r, f"n_{block}_ungated") if pregated else n_rows

            if has_pair:
                mass = pair[_PAIR_MASS].to_numpy(dtype=float)
                vol  = pair[_PAIR_VOL].to_numpy(dtype=float)
                dens = pair[_PAIR_DENS].to_numpy(dtype=float)

                # ONE mask for every prop, in both loaders. Keeps the props row-aligned, and makes
                # the distribution and scatter records hold exactly the same cells. (Legacy files
                # only: the mass (bm) AND volume (ifxm) gates are applied here too.)
                mask = (np.isfinite(mass) & np.isfinite(dens) & np.isfinite(vol)
                        & (mass >= bm_lo) & (mass <= bm_hi)
                        & (vol >= ix_lo) & (vol <= ix_hi))
                props = {
                    "mass":    mass[mask],
                    "density": dens[mask],
                    "vol":     vol[mask],
                }
                counts = [_cell_count("paired", _ungated("paired", mass.size), mask.sum(),
                                      ["mass", "density", "vol"])]
                # Provenance for export_processed: the sheet, source columns and per-cell ids
                # (row-aligned with the props; reject_outliers trims them with the same mask).
                src = {"sheet": r[skey], "columns": {"mass": f"pair_{_PAIR_MASS}",
                                                     "vol": f"pair_{_PAIR_VOL}",
                                                     "density": f"pair_{_PAIR_DENS}"}}
                if _CELL_ID in pair.columns:
                    src["cell_id"] = pair[_CELL_ID].to_numpy()[mask]
                    src["cell_id_column"] = f"pair_{_CELL_ID}"
                if _PAIR_MEDIA in pair.columns:
                    # the run's media density (one value per run; a fallback fluid density
                    # for pair_groups when the metadata has no category_mean_density)
                    md = pd.to_numeric(pair[_PAIR_MEDIA], errors="coerce").to_numpy(float)
                    if np.isfinite(md).any():
                        src["media_density"] = float(np.nanmedian(md))
                if paired:
                    t = _pair_time_h(_read_block(xls, xlsx, r[skey], "mass", cache), mass)
                    recs.append({"sample": sample, "props": props, "meta": meta_bag,
                                 "time_h": t[mask], "cell_counts": counts,
                                 "row_aligned": True, **src})
                    continue
                # props are one row per cell: reject_outliers trims them with one joint mask
                recs.append({"sample": sample, "props": props, "meta": meta_bag,
                             "cell_counts": counts, "row_aligned": True, **src})
                continue
            else:
                # Unpaired sample (mass-only / volume-only): fall back to the standalone blocks.
                # Their cells aren't matched, so (legacy files) each block takes only its own gate.
                massblk = _read_block(xls, xlsx, r[skey], "mass", cache)
                volblk  = None if stain else _read_block(xls, xlsx, r[skey], "vol", cache)
                if massblk is None and volblk is None:
                    continue  # sample has no tabular iFXM data at all

                mass = massblk[_MASS_STANDALONE].to_numpy(dtype=float) \
                    if massblk is not None and _MASS_STANDALONE in massblk.columns else _EMPTY
                # Single `vol` prop: prefer a calibrated (fL) reading, else the uncalibrated (AU) one.
                vol = _EMPTY
                columns = {}
                if mass.size:
                    columns["mass"] = f"mass_{_MASS_STANDALONE}"
                if volblk is not None:
                    for c in (*_VOL_CALS, _VOL_UNCAL):
                        if c in volblk.columns:
                            vol = volblk[c].to_numpy(dtype=float)
                            columns["vol"] = f"vol_{c}"
                            break

                bm_mask = np.isfinite(mass) & (mass >= bm_lo) & (mass <= bm_hi)
                ix_mask = np.isfinite(vol) & (vol >= ix_lo) & (vol <= ix_hi)
                props = {
                    "mass":    _gate_clean(mass, bm_mask),
                    "density": _EMPTY,               # density requires pairing
                    "vol":     _gate_clean(vol, ix_mask),
                }
                counts = []
                if mass.size:
                    counts.append(_cell_count("mass", _ungated("mass", mass.size),
                                              props["mass"].size, ["mass"]))
                if vol.size:
                    counts.append(_cell_count("volume", _ungated("volume", vol.size),
                                              props["vol"].size, ["vol"]))
                # Per-prop cell ids, aligned with their prop; reject_outliers trims them with
                # it. vol: vol_cell_id. mass: mass_cell_id, the imaged cell matched to each SMR
                # peak (NaN where none; newer compiles only). Used by export_processed and the
                # crop / transformer cache exports.
                ids, id_cols = {}, {}
                if vol.size and _CELL_ID in volblk.columns:
                    ids["vol"] = volblk[_CELL_ID].to_numpy()[ix_mask]
                    id_cols["vol"] = f"vol_{_CELL_ID}"
                if mass.size and _CELL_ID in massblk.columns:
                    ids["mass"] = pd.to_numeric(massblk[_CELL_ID], errors="coerce") \
                        .to_numpy(float)[bm_mask]
                    id_cols["mass"] = f"mass_{_CELL_ID}"
                extra = {"prop_cell_id": ids, "prop_cell_id_column": id_cols} if ids else {}
                if stain:
                    extra["fl_stain"] = stain
            recs.append({"sample": sample, "props": props, "meta": meta_bag,
                         "cell_counts": counts, "sheet": r[skey], "columns": columns,
                         **extra})
    return recs


def load_ifxm(compiled_dir, *, sample_col="sample_name",
              sheet_col="sheet_name", bm_lower_col="bm_gate_lower", bm_upper_col="bm_gate_upper",
              ifxm_lower_col="ifxm_gate_lower", ifxm_upper_col="ifxm_gate_upper",
              normalizers=VALUE_NORMALIZERS) -> list:
    """Load iFXM distribution data from a '*_compiled/' dir's experiment_data.xlsx.

    Cells are already gated by compile_experiment.py (the AND of every gate in the sample's gate
    file); older xlsx files carrying bm_gate_* / ifxm_gate_* columns are gated here instead (the
    gate-column kwargs only apply to those). For each sample (worksheet named by `sheet_col`): if it
    has a PAIRED ('pair_') block, mass / density / vol come from that matched subset — the same
    cells load_ifxm_paired returns —
    pair_mass_pg (pg), pair_volume_fl (already-calibrated fL), and pair_cell_density_g_per_mL
    (ABSOLUTE density, computed by the hdf5 pipeline itself). A pair_ block missing any of those
    three columns raises — every paired sample must carry all three. If a sample has NO paired block
    (a mass-only or volume-only run), the standalone MASS ('mass_') and/or VOLUME ('vol_') blocks
    are used instead — `mass` from the full SMR distribution and/or `vol` from the full FXM
    distribution (calibrated fL preferred, else uncalibrated AU), with `density` empty (density
    requires pairing). Samples with no tabular iFXM data are skipped. Every metadata column is
    carried into each record's `meta`, and `cell_counts` records each block's cells before / after
    gating (see cell_count_rows).
    """
    return _load_ifxm_records(
        compiled_dir, sample_col, sheet_col,
        (bm_lower_col, bm_upper_col, ifxm_lower_col, ifxm_upper_col), normalizers, paired=False)


def load_ifxm_paired(compiled_dir, *, sample_col="sample_name",
                     sheet_col="sheet_name", bm_lower_col="bm_gate_lower",
                     bm_upper_col="bm_gate_upper", ifxm_lower_col="ifxm_gate_lower",
                     ifxm_upper_col="ifxm_gate_upper", normalizers=VALUE_NORMALIZERS) -> list:
    """Like load_ifxm, but keeps per-cell arrays row-ALIGNED across properties (one shared mask from
    the PAIRED block: pair_mass_pg, pair_volume_fl, pair_cell_density_g_per_mL), so a cell's mass /
    density / volume stay paired. Use for scatter_by / props_vs_time. Only samples with a paired
    block appear (unpaired mass-only / volume-only samples are skipped — nothing to correlate).
    Each record also carries `time_h`: per-cell run time (h since run start), row-aligned with the
    props, taken from the mass_ block's peak_time_h (NaN where it can't be matched)."""
    return _load_ifxm_records(
        compiled_dir, sample_col, sheet_col,
        (bm_lower_col, bm_upper_col, ifxm_lower_col, ifxm_upper_col), normalizers, paired=True)


# ---------------------------------------------------------------------------
# Outlier rejection — OPT-IN. The loaders NEVER call these; the data is loaded verbatim (only
# non-finite values removed, plus the gates for legacy xlsx files). Call reject_outliers yourself to
# trim the cells every downstream plot / calculation / export uses. Cutoffs are ALWAYS computed per
# sample, from that sample's own gated cells (repo rule, CLAUDE.md "Cell selection rule"):
# perturbations shift whole samples, so a cutoff shared across samples would trim conditions
# unevenly. There is deliberately no pooled option.
# ---------------------------------------------------------------------------
_OUTLIER_DEFAULTS = {
    "mad":        {"thresh": 3.5},          # modified z-score: |0.6745*(x-median)/MAD| <= thresh
    "iqr":        {"k": 1.5},               # Tukey fences: [Q1 - k*IQR, Q3 + k*IQR]
    "percentile": {"lower": 1.0, "upper": 99.0},   # drop below `lower` / above `upper` percentile
}


def _outlier_bounds(ref: np.ndarray, method: str, params: dict):
    """Keep-bounds (lo, hi) in the working space, from finite reference values `ref`."""
    p = dict(_OUTLIER_DEFAULTS[method], **(params or {}))
    if ref.size == 0:
        return -np.inf, np.inf
    if method == "mad":
        med = np.median(ref)
        mad = np.median(np.abs(ref - med))
        if mad == 0:
            return -np.inf, np.inf
        half = p["thresh"] * mad / 0.6745
        return med - half, med + half
    if method == "iqr":
        q1, q3 = np.percentile(ref, [25, 75])
        iqr = q3 - q1
        return q1 - p["k"] * iqr, q3 + p["k"] * iqr
    if method == "percentile":
        lo = np.percentile(ref, p["lower"]) if p["lower"] > 0 else -np.inf
        hi = np.percentile(ref, p["upper"]) if p["upper"] < 100 else np.inf
        return lo, hi
    raise ValueError(f"unknown outlier method {method!r} (use 'mad', 'iqr', or 'percentile')")


def _to_outlier_space(a, log):
    """Values in the working space + a validity mask. log-space keeps strictly-positive finites."""
    a = np.asarray(a, float)
    finite = np.isfinite(a)
    if not log:
        return a, finite
    valid = finite & (a > 0)
    out = np.full(a.shape, np.nan)
    out[valid] = np.log(a[valid])
    return out, valid


def outlier_mask(a, method="iqr", *, log=False, ref=None, **params) -> np.ndarray:
    """Boolean KEEP-mask for 1-D `a` (True = keep). Bounds are computed from `ref` (default: `a`
    itself → per-sample). method: 'mad' | 'iqr' | 'percentile'. params (override the defaults):
    mad `thresh=3.5`; iqr `k=1.5`; percentile `lower=1, upper=99`. `log=True` computes bounds in
    log-space (non-positive values are dropped). Non-finite values are always rejected."""
    vals, valid = _to_outlier_space(a, log)
    rvals, rvalid = _to_outlier_space(a if ref is None else ref, log)
    lo, hi = _outlier_bounds(rvals[rvalid], method, params)
    return valid & (vals >= lo) & (vals <= hi)


def keep_mad(a, thresh=3.5, *, log=False, ref=None):
    return outlier_mask(a, "mad", log=log, ref=ref, thresh=thresh)


def keep_iqr(a, k=1.5, *, log=False, ref=None):
    return outlier_mask(a, "iqr", log=log, ref=ref, k=k)


def keep_percentile(a, lower=1.0, upper=99.0, *, log=False, ref=None):
    return outlier_mask(a, "percentile", log=log, ref=ref, lower=lower, upper=upper)


_ROW_EXTRAS = ("time_h", "cell_id")   # per-cell record arrays kept row-aligned with the props
_ROW_DICTS = ("cell_meta",)            # per-cell {name: array} dicts, row-aligned with the props


def _mask_row_dicts(r, keep, length) -> dict:
    """The record's row-aligned {name: array} dicts (attached per-cell
    annotations) with `keep` applied — so they stay aligned with the props after a trim/split."""
    out = {}
    for k in _ROW_DICTS:
        if k in r and r[k] is not None:
            out[k] = {n: (np.asarray(v)[keep] if np.asarray(v).size == length else v)
                      for n, v in r[k].items()}
    return out


def _mask_record(r, keep) -> dict:
    """A copy of row-aligned record `r` keeping only the cells where `keep` is True: props,
    time_h / cell_id and the cell_meta dict."""
    length = keep.size
    props = {p: (np.asarray(a, float)[keep] if np.asarray(a).size == length else np.asarray(a))
             for p, a in r["props"].items()}
    extras = {k: np.asarray(r[k])[keep] for k in _ROW_EXTRAS
              if k in r and np.asarray(r[k]).size == length}
    return {**r, "props": props, **extras, **_mask_row_dicts(r, keep, length)}


def reject_outliers(records, method="iqr", *, props=None, joint=True, paired=False,
                    log=False, params=None, verbose=False, scope=None) -> list:
    """Return NEW records with outliers removed from the selected props. OPT-IN — nothing is
    trimmed unless you call this; the returned list feeds straight into build_plan / autoplot /
    any combinator, so one call cleans every downstream plot.

    method : a method name for all selected props, or a dict {prop: method} (e.g.
             {"density": "mad", "mass": "iqr"}). See outlier_mask for methods/params.
    props  : which props to clean (default: every prop present). e.g. ["density"], ["mass","vol"].
    joint  : True (default) — for a row-aligned record (an iFXM paired sample, from either loader)
             every selected prop's cutoffs are computed ONCE from the untrimmed cells, the keep-masks
             are AND-combined (a cell outside ANY prop's cutoffs is dropped), and that one mask is
             applied to EVERY prop (and `time_h` / `cell_id` / the `cell_meta` dict). So a cell rejected on mass is gone from the
             volume and density plots too, and load_ifxm / load_ifxm_paired records trimmed with the
             same spec hold identical cells. Single pass: cutoffs are not recomputed after the
             joint trim. Records that aren't row-aligned (unpaired mass-only / volume-only samples,
             Coulter) have nothing to cross-reference, so each prop is trimmed on its own cutoffs.
             False — trim each prop independently (load_ifxm_paired records stay joint regardless,
             so scatter rows stay aligned).
    paired : force the joint mask on every record (legacy flag; no longer needed).
    log    : compute bounds in log-space (for log-normal mass/volume).
    params : method params applied globally (merged over the method defaults). For different params
             per prop, call reject_outliers once per props subset.
    verbose: print how many cells/rows each sample dropped (rejection is never silent).
    scope  : removed. Cutoffs are always computed per sample, from that sample's own (gated,
             untrimmed) cells, so load_ifxm and load_ifxm_paired records trimmed with the same spec
             hold identical cells. scope="per_sample" is accepted (with a note) so older drivers
             still run; any other value raises.

    Records are copied (never mutated); `meta` and `cell_counts` are preserved, and each output
    record's `outlier_rejection` list gains a one-line description of this call (shown under the
    cell-count tables).
    """
    if scope is not None:
        if scope != "per_sample":
            raise ValueError(
                f"reject_outliers: scope={scope!r} is not supported — outlier cutoffs are always "
                f"computed per sample, from each sample's own cells (see CLAUDE.md 'Cell selection "
                f"rule'). Remove the scope argument.")
        print("  note: reject_outliers(scope='per_sample') — scope is no longer an argument "
              "(always per sample); remove it from the driver.")
    if not records:
        return records
    present = {k for r in records for k in r["props"]}
    sel = [p for p in (props if props is not None else present) if p in present]
    kw = dict(params or {})

    def meth(p):
        return method[p] if isinstance(method, dict) else method

    desc = (", ".join(f"{p}: {meth(p)}" for p in sel) + "; per_sample"
            + (("; joint across props (paired cells)" if joint or paired else
                "; each prop independently") if len(sel) > 1 else "")
            + ("; log-space" if log else "")
            + (f"; {', '.join(f'{k}={v}' for k, v in kw.items())}" if kw else ""))

    out = []
    for r in records:
        newprops = dict(r["props"])
        r = {**r, "outlier_rejection": [*r.get("outlier_rejection", []), desc]}
        # load_ifxm_paired records (they carry time_h) are always joint so scatter rows stay aligned
        if paired or (r.get("row_aligned") and (joint or "time_h" in r)):
            length = next((np.asarray(r["props"][p], float).size for p in sel
                           if np.asarray(r["props"].get(p, []), float).size), None)
            if length is None:
                out.append({**r, "props": newprops})
                continue
            keep = np.ones(length, bool)
            for p in sel:
                a = np.asarray(r["props"].get(p, []), float)
                if a.size != length:
                    continue  # e.g. empty vol (unpaired mass-only sample) — don't break the joint mask
                keep &= outlier_mask(a, meth(p), log=log, **kw)
            for p, a in r["props"].items():
                a = np.asarray(a, float)
                newprops[p] = a[keep] if a.size == length else a
            if verbose:
                print(f"  reject[{r['sample']}] paired: {length - int(keep.sum())}/{length} rows")
            # per-cell extras row-aligned with the props get the same mask
            extras = {k: np.asarray(r[k])[keep] for k in _ROW_EXTRAS
                      if k in r and np.asarray(r[k]).size == length}
            extras.update(_mask_row_dicts(r, keep, length))   # cell_meta
            out.append({**r, "props": newprops, **extras})
            continue
        else:
            # per-prop cell ids (unpaired volume-only samples) are trimmed with their prop
            ids = dict(r.get("prop_cell_id") or {})
            for p in sel:
                a = np.asarray(r["props"].get(p, []), float)
                if a.size == 0:
                    continue
                keep = outlier_mask(a, meth(p), log=log, **kw)
                newprops[p] = a[keep]
                if p in ids and np.asarray(ids[p]).size == a.size:
                    ids[p] = np.asarray(ids[p])[keep]
                if verbose:
                    print(f"  reject[{r['sample']}] {p} ({meth(p)}): "
                          f"{a.size - int(keep.sum())}/{a.size}")
            if ids:
                r = {**r, "prop_cell_id": ids}
        out.append({**r, "props": newprops})
    return out


def check_same_cells(records, paired_records, where="") -> None:
    """Raise if `paired_records` (load_ifxm_paired, for scatter / props-vs-time) and
    `records` (load_ifxm, for every other plot and the exports) hold different cells for any sample
    in both: a different outlier_rejection history, or different mass / vol / density values. That
    happens when a driver trims one set and not the other, and would make the scatters show cells
    the other plots dropped (CLAUDE.md "Cell selection rule"). Samples in only one set (e.g. unpaired
    runs, a sample filtered out of both differently on purpose) are not compared."""
    if not records or not paired_records:
        return
    by_sample = {r["sample"]: r for r in records}
    bad = []
    for pr in paired_records:
        r = by_sample.get(pr["sample"])
        if r is None or not r.get("row_aligned"):
            continue
        ra, pa = r.get("outlier_rejection", []), pr.get("outlier_rejection", [])
        same = ra == pa and all(
            np.array_equal(np.asarray(r["props"].get(k, _EMPTY), float),
                           np.asarray(pr["props"].get(k, _EMPTY), float), equal_nan=True)
            for k in ("mass", "vol", "density"))
        if not same:
            n = lambda x: np.asarray(x["props"].get("mass", _EMPTY)).size
            bad.append(f"{pr['sample']!r}: {n(r)} cells (rejection: {'; '.join(ra) or 'none'}) vs "
                       f"{n(pr)} paired cells (rejection: {'; '.join(pa) or 'none'})")
    if bad:
        nl = "\n    "
        more = f"{nl}... and {len(bad) - 5} more" if len(bad) > 5 else ""
        raise ValueError(
            f"{where or 'check_same_cells'}: the load_ifxm and load_ifxm_paired records hold "
            f"different cells for {len(bad)} sample(s):{nl}" + nl.join(bad[:5]) + more +
            "\nApply the same reject_outliers(...) call to both record sets (CLAUDE.md 'Cell "
            "selection rule').")


# ---------------------------------------------------------------------------
# Per-cell annotations — join a per-cell table (e.g. the sickle_annotations sheet) onto the cells,
# then split each sample by one of its columns so every combinator can group by it.
# ---------------------------------------------------------------------------
def _id_floats(values) -> np.ndarray:
    return pd.to_numeric(pd.Series(values), errors="coerce").to_numpy(float)


def attach_cell_annotations(records, compiled_dir=None, *, table=None, sheet="sickle_annotations",
                            columns=None, sample_col="sample_name") -> list:
    """Return NEW records whose row-aligned `cell_meta` = {col: per-cell values} holds the columns
    of a per-cell table joined onto each sample's cells (NaN/None where a cell has no row).

    The table is `table` (a DataFrame) or, by default, the `sheet` worksheet of the compiled
    experiment_data.xlsx (`compiled_dir`). It needs `sample_col` plus `cell_id_source` (current
    compiles, where `cell_id` is the namespaced "<sample>_<n>") or an integer `cell_id` (older
    compiles); it is matched per sample against the record's pair_cell_id (see "Per-cell ids" in
    data_schema.md). `columns`: which table columns to carry (default: every non-key column).
    Only row-aligned paired records (they carry `cell_id`) can be annotated; others pass through
    unchanged with a note. Call AFTER reject_outliers (it trims `cell_id`; cell_meta is trimmed
    with the props if rejection runs later anyway). Use split_by_cell_col next."""
    if table is None:
        table = pd.read_excel(_open_ifxm_xlsx(compiled_dir), sheet_name=sheet)
    _require_col(table, sample_col, "sample-name")
    key = "cell_id_source" if "cell_id_source" in table.columns else "cell_id"
    _require_col(table, key, "cell-id")
    columns = list(columns) if columns else [
        c for c in table.columns if c not in (sample_col, "cell_id", "cell_id_source")]
    for c in columns:
        _require_col(table, c, "annotation")
    t = table.assign(_key=_id_floats(table[key]))
    t = t[np.isfinite(t["_key"])]
    by_sample = {s: g.drop_duplicates("_key").set_index("_key")
                 for s, g in t.groupby(t[sample_col].astype(str))}
    out = []
    for r in records:
        if "cell_id" not in r:
            print(f"  attach_cell_annotations: {r['sample']} has no per-cell ids "
                  f"(unpaired sample) — not annotated")
            out.append(r)
            continue
        ids = _id_floats(r["cell_id"])
        sub = by_sample.get(str(r["sample"]))
        if sub is None:
            print(f"  attach_cell_annotations: {r['sample']} has no rows in the table")
            cm = {c: np.full(ids.size, None, object) for c in columns}
        else:
            cm = {c: sub[c].reindex(ids).to_numpy(object) for c in columns}
            hit = np.isin(ids, sub.index.to_numpy(float)).sum()
            print(f"  attach_cell_annotations: {r['sample']}: {hit:,}/{ids.size:,} cells annotated")
        out.append({**r, "cell_meta": {**(r.get("cell_meta") or {}), **cm}})
    return out


def split_by_cell_col(records, col, *, values=None) -> list:
    """Split every annotated record (see attach_cell_annotations) into one record per value of the
    per-cell column `col` — e.g. one per sickle class — so `col` becomes an ordinary sample-level
    annotation that build_plan / compare_groups / cross_groups / replicate_summary / fold_change
    can group, compare and test by. Each split record keeps the source sample's meta plus
    meta[col] = its value, is named "<sample> [<value>]", and carries `split_from` = the source
    sample. Cells with a blank value are dropped. `values`: which values to keep, in order
    (default: every value, in first-seen order). Records without `cell_meta[col]` are skipped.
    For plotting only — don't pass split records to export_processed."""
    out = []
    for r in records:
        cm = (r.get("cell_meta") or {}).get(col)
        if cm is None:
            print(f"  split_by_cell_col: {r['sample']} has no '{col}' per-cell values — skipped")
            continue
        labels = [None if _is_blank(v) else (v.strip() if isinstance(v, str) else v) for v in cm]
        present = list(dict.fromkeys(v for v in labels if v is not None))
        for v in (values if values is not None else present):
            keep = np.array([lab == v for lab in labels], bool)
            if not keep.any():
                continue
            nr = _mask_record(r, keep)
            nr["sample"] = f"{r['sample']} [{v}]"
            nr["meta"] = {**r["meta"], col: v}
            nr["split_from"] = r["sample"]
            nr["cell_counts"] = [_cell_count(f"paired, {col}={v}", None, int(keep.sum()),
                                             list(r["props"]))]
            out.append(nr)
    return out


# ---------------------------------------------------------------------------
# Role inference — classify each metadata column so plots can be chosen intelligently
# ---------------------------------------------------------------------------
DEFAULT_STRUCTURAL = {"sheet_name", "hdf5_key", "coulter_column", "calibration_factor",
                      # run pairing (from the 'pairing' sheet) and the density category the
                      # imaging was analysed in — bookkeeping, not experimental conditions
                      "run_type", "pair_group", "density_category", "category_mean_density"}
STRUCTURAL_PATTERNS = [re.compile(p) for p in (
    r"^has_",
    r"^gate_",                                 # gate_<attr>_lower / _upper (compile_experiment)
    r"^n_\w+_(un)?gated$",                     # per-block cell counts before / after gating
                                               # (mass/paired/volume, vqvae, any future block)
    r"^n_\w+_after_outlier_rejection$",        # export_processed's metadata counts
    r"_gate_lower$", r"_gate_upper$", r"^bm_gate", r"^ifxm_gate")]   # legacy gate columns
IDENTITY_COLS = {"sample_name"}

_TIME_NAME = re.compile(r"(?i)(^|_)(t|time|elapsed)(_|$)")
# suffix -> unit, longest first so '_hours' wins over '_h'
_TIME_SUFFIX = [("_hours", "h"), ("_hour", "h"), ("_hrs", "h"), ("_hr", "h"), ("_h", "h"),
                ("_minutes", "min"), ("_mins", "min"), ("_min", "min"),
                ("_seconds", "s"), ("_sec", "s")]
_UNIT_PER_HOUR = {"h": 1.0, "min": 60.0, "s": 3600.0}
_GRADIENT_HINTS = re.compile(
    r"(?i)(dose|conc|concentration|passage|day|cycle|generation|gen|temp|ph|dilution)")

_BOOL_SETS = [{"yes", "no"}, {"true", "false"}, {"0", "1"}, {"y", "n"}, {"t", "f"}]
_TRUTHY = {"yes", "true", "1", "y", "t"}
_ORDERED_MAX_CARD = 15   # numeric non-time non-hint below this is proposed as an ordered gradient


def _is_structural(col: str) -> bool:
    return col in DEFAULT_STRUCTURAL or any(p.search(col) for p in STRUCTURAL_PATTERNS)


def _time_unit(col: str):
    """(unit, confirm) for a time column name, or (None, None) if the name is not time-like.
    confirm=True when the unit had to be assumed (generic 'time'/'t' with no unit suffix)."""
    c = col.lower()
    for suf, u in _TIME_SUFFIX:
        if c.endswith(suf):
            return u, False
    if _TIME_NAME.search(col):
        return "h", True   # generic time name, assume hours but flag for confirmation
    return None, None


def _role(col, role, values, order, **kw):
    info = {"col": col, "role": role, "values": list(values), "order": list(order),
            "unit": None, "to_hours": None, "cardinality": len(set(values)),
            "use_for": set(), "reason": "", "confirm": False}
    info.update(kw)
    return info


def classify_column(col, values) -> dict:
    """Classify a single column from its NAME and its non-blank VALUES into a RoleInfo dict.
    Pure and dtype-agnostic (numeric-ness is inferred by float-coercion), so it works from either a
    metadata DataFrame column or the values in loaded records."""
    vals = [v for v in values if not _is_blank(v)]
    uniq = list(dict.fromkeys(vals))                 # unique, order-preserving
    low = {str(v).strip().lower() for v in uniq}
    nums = _to_floats(uniq)

    if _is_structural(col):
        return _role(col, "structural", uniq, uniq, reason="pipeline/structural column — ignored")
    if col in IDENTITY_COLS:
        return _role(col, "label", uniq, uniq, use_for={"label"}, reason="sample identity")

    # boolean (checkbox columns are literally 'yes'/'no')
    if low and any(low <= s for s in _BOOL_SETS) and len(low) <= 2:
        order = sorted(uniq, key=lambda v: str(v).strip().lower() in _TRUTHY)  # falsey -> truthy
        return _role(col, "boolean", uniq, order,
                     use_for={"group", "compare", "facet", "color", "series"},
                     reason=f"boolean ({'/'.join(map(str, order))})")

    # time
    unit, confirm = _time_unit(col)
    if nums is not None and unit is not None:
        per_h = _UNIT_PER_HOUR[unit]
        order = sorted(uniq, key=lambda v: float(v))
        return _role(col, "time", uniq, order, unit=unit, to_hours=(lambda v, k=per_h: float(v) / k),
                     use_for={"order", "series", "color"}, confirm=confirm,
                     reason=f"time in {unit}" + (" (unit assumed — confirm)" if confirm else ""))

    # ordered / gradient (numeric, non-time)
    if nums is not None:
        hinted = bool(_GRADIENT_HINTS.search(col))
        if hinted or len(uniq) <= _ORDERED_MAX_CARD:
            order = sorted(uniq, key=lambda v: float(v))
            why = "named like a gradient" if hinted else f"{len(uniq)} distinct numeric values"
            return _role(col, "ordered", uniq, order,
                         use_for={"order", "group", "compare", "color", "series"}, confirm=True,
                         reason=f"numeric gradient? ({why}) — confirm ordered vs categorical")
        return _role(col, "continuous", uniq, sorted(uniq, key=lambda v: float(v)),
                     use_for={"color"}, reason="continuous numeric — color/scatter axis only")

    # categorical (any cardinality; no cap)
    order = sorted(uniq, key=lambda v: (-vals.count(v), str(v)))   # frequency desc, then alpha
    note = "" if len(uniq) < len(vals) else " (one value per sample)"
    return _role(col, "categorical", uniq, order,
                 use_for={"group", "compare", "facet", "color", "series"},
                 reason=f"categorical, {len(uniq)} values{note}")


def infer_roles(records, *, overrides=None, skip=("rep", "meta_rep")) -> dict:
    """Classify every metadata column present across `records` into a RoleInfo. `overrides` is a
    {col: role_name} map that pins a column's role (e.g. force a numeric column to 'ordered' or
    'categorical' after the user confirms the plan). `skip` omits replicate columns from the
    report: the synthesized `rep` (always available for ordering/labels regardless) and
    `meta_rep`, which compile_experiment.py's auto-detect-from-names writes from the same rep<n>
    token — a replicate index is never a plotting group or an ordered gradient to confirm."""
    cols = []
    for r in records:
        for c in r.get("meta", {}):
            if c not in cols:
                cols.append(c)
    roles = {}
    for col in cols:
        if col in skip:
            continue
        info = classify_column(col, [rget(r, col) for r in records])
        ov = (overrides or {}).get(col)
        if ov and ov != info["role"]:
            info = classify_column(col, [rget(r, col) for r in records])  # recompute base
            info["role"] = ov
            info["confirm"] = False
            info["reason"] = f"role overridden to {ov}"
            info["use_for"] = {
                "boolean": {"group", "compare", "facet", "color", "series"},
                "categorical": {"group", "compare", "facet", "color", "series"},
                "ordered": {"order", "group", "compare", "color", "series"},
                "time": {"order", "series", "color"},
                "continuous": {"color"},
                "label": {"label"}, "structural": set(),
            }.get(ov, info["use_for"])
        roles[col] = info
    return roles


def _role_for(records, col, roles):
    """RoleInfo for `col`: from `roles` if given, else inferred on the fly from record values."""
    if roles and col in roles:
        return roles[col]
    return classify_column(col, [rget(r, col) for r in records])


# ---------------------------------------------------------------------------
# Ordering + labels
# ---------------------------------------------------------------------------
def group_order(records, col, roles=None) -> list:
    """Values of `col` present in `records`, in canonical plotting order (role-defined)."""
    role = _role_for(records, col, roles)
    present = list(dict.fromkeys(rget(r, col) for r in records if rget(r, col) is not None))
    ordered = [v for v in role["order"] if v in present]
    ordered += [v for v in present if v not in ordered]
    return ordered


def _sort_key(r, col, role):
    v = rget(r, col)
    if role["role"] in ("time", "ordered", "continuous"):
        try:
            return (0, float(v))
        except (TypeError, ValueError):
            return (1, 0.0)
    order = role["order"]
    return (order.index(v), 0.0) if v in order else (len(order), 0.0)


def sort_records(records, by, roles=None) -> list:
    """Sort records by a list of (col, ...) — each col ordered per its role (time/ordered numeric,
    else canonical categorical order). `by` may be a list of column names or (col, _) pairs."""
    cols = [b[0] if isinstance(b, (tuple, list)) else b for b in by]
    role_map = {c: _role_for(records, c, roles) for c in cols}

    def key(r):
        return tuple(_sort_key(r, c, role_map[c]) for c in cols)
    return sorted(records, key=key)


def _time_label(t) -> str:
    try:
        t = float(t)
    except (TypeError, ValueError):
        return str(t)
    return f"{int(t)}h" if t == int(t) else f"{t}h"


def value_label(col, value, roles=None, records=None) -> str:
    """Short label for a single value of `col`, role-aware (time -> '6h', boolean -> 'is_x=yes')."""
    role = roles.get(col) if roles and col in roles else (
        _role_for(records, col, None) if records is not None else {"role": "categorical", "unit": None})
    if role["role"] == "time":
        conv = role.get("to_hours")
        return _time_label(conv(value) if conv else value)
    if role["role"] == "boolean":
        m = re.match(r"^(?:meta_)?contains_(.+)$", str(col))     # checkbox columns: a tag
        if m:
            return m.group(1) if str(value).strip().lower() in _TRUTHY else f"no {m.group(1)}"
        return f"{col_label(col)}={value}"
    return str(value)


def _detail_label(r, roles, time_col) -> str:
    """Per-sample row/box label inside a single group: time (if any) + sample name."""
    parts = []
    if time_col is not None and rget(r, time_col) is not None:
        parts.append(value_label(time_col, rget(r, time_col), roles))
    parts.append(r["sample"])
    return " ".join(p for p in parts if p)


def _compare_label(r, group_col, roles, time_col) -> str:
    """Per-sample label in a cross-group comparison: group value + time + sample name."""
    parts = [str(rget(r, group_col))]
    if time_col is not None and rget(r, time_col) is not None:
        parts.append(value_label(time_col, rget(r, time_col), roles))
    parts.append(r["sample"])
    return " ".join(p for p in parts if p)


def _leftover_label(r, roles, exclude) -> str:
    """Box-tick label holding only the annotation info NOT already conveyed elsewhere on the
    figure (the fixed title value, and/or the bold group separators) -- i.e. every remaining
    boolean/categorical/ordered/time column, in metadata-sheet order, joined as 'a | b'. Falls
    back to the sample name if every column got excluded. General principle: never repeat on an
    axis tick what the title or a bold separator already says."""
    parts = []
    for col, info in roles.items():
        if col in exclude or info["role"] in ("structural", "label"):
            continue
        v = rget(r, col)
        if v is None:
            continue
        parts.append(value_label(col, v, roles))
    return " | ".join(parts) if parts else r["sample"]


# ---------------------------------------------------------------------------
# Legend placement — a legend never sits on top of plotted data
# ---------------------------------------------------------------------------
# Inside-the-axes anchor points, tried in this order (conventional spots first). If every one of
# them lands on something, the legend goes just outside the axes on the right.
_LEGEND_INSIDE_LOCS = ("upper right", "upper left", "lower right", "lower left", "center right",
                       "center left", "upper center", "lower center", "center")
_LEGEND_OUTSIDE = ("center left", (1.0, 0.5))    # (loc, anchor in axes fractions)
_INK_TOL = 8            # per-channel distance from the background that counts as "something drawn"
_LEGEND_PAD_PT = 4      # clearance kept around the legend box, in points (so it holds at any dpi)


def _ink_mask(ax, leg, renderer) -> np.ndarray:
    """Boolean image (row 0 = top) of every pixel that differs from the empty background — lines,
    boxes, fills, scatter points, separators — rendered with `leg` hidden. Uses the axes facecolor
    inside the axes and the figure facecolor elsewhere."""
    fig = ax.figure
    was_visible = leg.get_visible()
    leg.set_visible(False)
    try:
        fig.draw(renderer)
    finally:
        leg.set_visible(was_visible)
    img = np.asarray(renderer.buffer_rgba(), dtype=np.int16)[..., :3]

    def differs(color):
        return (np.abs(img - np.array(to_rgb(color)) * 255).max(axis=-1) > _INK_TOL)

    ink = differs(fig.get_facecolor())
    if ax.patch.get_visible():
        h = img.shape[0]
        bb = ax.bbox
        y0, y1 = int(np.floor(h - bb.y1)), int(np.ceil(h - bb.y0))
        x0, x1 = int(np.floor(bb.x0)), int(np.ceil(bb.x1))
        ink[max(y0, 0):y1, max(x0, 0):x1] = differs(ax.get_facecolor())[max(y0, 0):y1,
                                                                        max(x0, 0):x1]
    return ink


def _legend_ink(leg, ink, renderer) -> int:
    """How many drawn-feature pixels fall inside the legend's box (plus a small margin)."""
    bb = leg.get_window_extent(renderer)
    h, w = ink.shape
    # the check renders at fig.dpi but _save writes at 150 dpi, so a pixel margin would shrink
    # in the saved PNG; keep the clearance in points instead
    pad = int(np.ceil(_LEGEND_PAD_PT * renderer.dpi / 72))
    x0, x1 = max(int(np.floor(bb.x0)) - pad, 0), min(int(np.ceil(bb.x1)) + pad, w)
    y0, y1 = max(int(np.floor(h - bb.y1)) - pad, 0), min(int(np.ceil(h - bb.y0)) + pad, h)
    return int(ink[y0:y1, x0:x1].sum()) if x1 > x0 and y1 > y0 else 0


def _move_legend(ax, leg, loc, anchor=None) -> None:
    leg.set_loc(loc)
    if anchor:
        leg.set_bbox_to_anchor(anchor, transform=ax.transAxes)
    else:
        leg.set_bbox_to_anchor(None)


def place_legend(ax, handles=None, labels=None, **kwargs):
    """Create (or, if `ax` already has one and no handles/labels are given, re-place) `ax`'s legend
    so that it does not overlap any plotted feature (lines, boxes, fills, points, separators).

    The current/requested position is kept if it is already clear; otherwise the 9 in-axes anchor
    points are tried in turn, then just outside the axes on the right (which savefig's
    bbox_inches='tight' includes). Overlap is measured on a rendered copy of the figure, so it sees
    everything actually drawn so far — call it AFTER the data is drawn (the toolkit's own `_save`
    also re-checks every legend just before writing a PNG). Returns the Legend (None if `ax` has no
    labeled artists). `loc=` may be passed to choose the preferred first position; other kwargs go
    to `ax.legend` (defaults: frameon=False, fontsize=8). Needs matplotlib >= 3.8."""
    leg = ax.get_legend()
    if handles is not None or labels is not None or leg is None:
        if handles is None and labels is None and not ax.get_legend_handles_labels()[0]:
            return None
        kwargs.setdefault("frameon", False)
        kwargs.setdefault("fontsize", 8)
        kwargs["loc"] = "upper right" if kwargs.get("loc", "best") == "best" else kwargs["loc"]
        leg = ax.legend(handles=handles, labels=labels, **kwargs)
    if leg is None or not leg.get_visible():
        return leg

    fig = ax.figure
    renderer = RendererAgg(int(np.ceil(fig.bbox.width)), int(np.ceil(fig.bbox.height)), fig.dpi)
    ink = _ink_mask(ax, leg, renderer)
    if _legend_ink(leg, ink, renderer) == 0:
        return leg

    out_loc, (ox, oy) = _LEGEND_OUTSIDE        # clear anything drawn in the right margin (ridge n=)
    pad_frac = _LEGEND_PAD_PT * fig.dpi / 72 / ax.bbox.width   # and the clearance, off the spine
    outside = (out_loc, (ox + getattr(ax, "_right_margin", 0.0) + pad_frac, oy))
    candidates = [(loc, None) for loc in _LEGEND_INSIDE_LOCS] + [outside]
    best, best_score = None, None
    for loc, anchor in candidates:
        _move_legend(ax, leg, loc, anchor)
        score = _legend_ink(leg, ink, renderer)
        if score == 0:
            return leg
        if best_score is None or score < best_score:
            best, best_score = (loc, anchor), score
    _move_legend(ax, leg, *best)
    print(f"  WARNING: legend overlaps plotted features at every position tried "
          f"({best_score} px at best) — shrink it or enlarge the figure")
    return leg


def _clear_legends(fig) -> None:
    """Safety net run by `_save`: re-place any legend that ended up on top of the data (e.g. the
    data was drawn after the legend, or a driver added its own `ax.legend`)."""
    for ax in fig.axes:
        if ax.get_legend() is not None:
            place_legend(ax)


# ---------------------------------------------------------------------------
# Low-level primitives (operate on a passed-in ax; no semantics)
# ---------------------------------------------------------------------------
def _run_separators(ax, keys, label_fn=None) -> None:
    """Bold labels under the axis with dark vertical separators between runs of equal `keys`."""
    trans = blended_transform_factory(ax.transData, ax.transAxes)
    n = len(keys)
    # long rotated tick labels reach below the default label row; push the bold labels below them
    max_tick = max((len(t.get_text()) for t in ax.get_xticklabels()), default=0)
    y_lab = -0.30 - (0.12 if max_tick > 20 else 0.0)
    # width of one box position in inches -> how many bold 9 pt characters fit under a run
    fig_w = ax.figure.get_figwidth() * ax.get_position().width
    per_pos_in = fig_w / max(n, 1)
    prev, start = object(), 0
    for i, k in enumerate(list(keys) + [object()]):
        if i == n or k != prev:
            if i > 0 and start < n:
                mid = (start + i - 1) / 2
                lab = label_fn(prev) if label_fn else str(prev)
                # wrap to the run's width so neighbouring labels never collide: first at " | ",
                # then at spaces
                max_chars = max(6, int((i - start) * per_pos_in * 72 / (9 * 0.62)))
                if max(len(s) for s in lab.split("\n")) > max_chars:
                    lab = lab.replace(" | ", "\n")
                lab = "\n".join(w for line in lab.split("\n")
                                for w in (textwrap.wrap(line, max_chars) or [""]))
                ax.text(mid, y_lab, lab, ha="center", va="top", transform=trans,
                        fontsize=9, fontweight="bold")
                if i < n:
                    ax.axvline(i - 0.5, color="black", lw=1.2, alpha=0.8, zorder=1)
            start, prev = i, k


# Slide-legible sizing (see SLIDE_MIN_PT): per-sample tick labels and the small "n=" counts are
# FS_TICK / FS_N points, and figures grow per sample only as much as those labels need, so a figure
# with ~24 samples still fits a 16:9 slide at ~0.9x instead of shrinking to ~0.6x.
FS_TICK = 9
FS_N = 8
BOX_W_IN = 0.55        # figure width per box
RIDGE_ROW_IN = 0.30    # figure height per ridge row


def box_figsize(n, min_w=5.0, h=5.5):
    return (max(min_w, n * BOX_W_IN + 1.8), h)


def ridge_figsize(n, w=9.0, min_h=3.0):
    return (w, max(min_h, n * RIDGE_ROW_IN + 1.6))


def draw_ridge(ax, arrays, labels, colors, xlabel, overlap: float = 1.7) -> None:
    """Ridge plot of per-row histograms (shared bins, max-normalized), stacked top-down."""
    lo = min(v.min() for v in arrays)
    hi = max(v.max() for v in arrays)
    if hi <= lo:                      # every value identical: give the bins a width
        lo, hi = lo - 0.5, hi + 0.5
    bins = np.linspace(lo, hi, 41)
    n = len(arrays)
    for i, (vals, c) in enumerate(zip(arrays, colors)):
        counts, _ = np.histogram(vals, bins=bins, density=True)
        h = counts / counts.max() * overlap if counts.max() > 0 else counts
        stair = np.concatenate([h, h[-1:]])
        base = n - 1 - i
        ax.fill_between(bins, base, base + stair, step="post", color=c, alpha=0.6, zorder=n - i)
        ax.step(bins, base + stair, where="post", color="black", lw=0.8, zorder=n - i)
    ax.set_yticks([n - 1 - i for i in range(n)])
    # rows are RIDGE_ROW_IN apart: one line per label (multi-line values would overlap neighbours)
    ax.set_yticklabels([" ".join(str(s).split()) for s in labels], fontsize=FS_TICK)
    ax.set_xlabel(xlabel)
    # n per row, just outside the right edge of the axes (level with the row's baseline) so it
    # can never cover a ridge; an outside-right legend is pushed past these labels.
    trans = blended_transform_factory(ax.transAxes, ax.transData)
    for i, vals in enumerate(arrays):
        ax.text(1.01, n - 1 - i, f"n={len(vals)}", transform=trans, ha="left", va="bottom",
                fontsize=FS_N, color=_N_COLOR, clip_on=False)
    ax._right_margin = 0.07


BOX_WHIS = (5, 95)  # whiskers at the 5th / 95th percentile of the plotted (post-rejection) data


def draw_boxes(ax, arrays, labels, colors, ylabel, sep_keys=None, sep_label_fn=None,
               whis=BOX_WHIS) -> None:
    """Boxplot + jittered datapoints, one box per array. Optional run separators under the axis.

    Box = Q1–Q3, line = median, whiskers = `whis` percentiles (default 5th/95th) of each array as
    plotted, i.e. after any reject_outliers trimming. Every point is still drawn as jitter, so
    points beyond the caps are kept data (the outer 5% tails), not flagged outliers."""
    n = len(arrays)
    for i, (vals, c) in enumerate(zip(arrays, colors)):
        jitter = np.random.uniform(-0.18, 0.18, len(vals))
        ax.scatter(np.full(len(vals), i, float) + jitter, vals,
                   color=c, alpha=0.1, s=4, zorder=2, linewidths=0)
        ax.boxplot(vals, positions=[i], widths=0.5, whis=whis, patch_artist=True, showfliers=False,
                   boxprops=dict(facecolor=c, alpha=0.5),
                   medianprops=dict(color="black", linewidth=1.5),
                   whiskerprops=dict(color=c), capprops=dict(color=c))
    # n per box, just above its highest plotted point (headroom added so it stays in the axes)
    tops = [np.max(v) for v in arrays if len(v)]
    if tops:
        lo, hi = min(np.min(v) for v in arrays if len(v)), max(tops)
        pad = (hi - lo) * 0.02 or abs(hi) * 0.02 or 0.02
        for i, vals in enumerate(arrays):
            if len(vals):
                ax.text(i, np.max(vals) + pad, f"n={len(vals)}", ha="center", va="bottom",
                        fontsize=FS_N, color=_N_COLOR)
        y0, y1 = ax.get_ylim()
        ax.set_ylim(y0, max(y1, hi + pad * 6))
    ax.set_xticks(range(n))
    ax.set_xticklabels(labels, fontsize=FS_TICK, rotation=45, ha="right")
    if sep_keys is not None:
        _run_separators(ax, sep_keys, sep_label_fn)
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylabel(ylabel)


def draw_ecdf(ax, arrays, labels, colors, xlabel) -> None:
    """Overlaid empirical CDFs, one line per array."""
    for vals, c, lab in zip(arrays, colors, labels):
        x = np.sort(np.asarray(vals, float))
        if x.size == 0:
            continue
        y = np.arange(1, x.size + 1) / x.size
        ax.plot(x, y, color=c, lw=1.6, label=str(lab))
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Cumulative fraction")
    place_legend(ax)


def draw_timecourse(ax, series: dict, colors: dict, xlabel, ylabel) -> None:
    """Per-replicate means as points + per-x average as a line, one series per key.
    `series`: {key: [(x, y), ...]}."""
    for sval, pts in sorted(series.items(), key=lambda kv: str(kv[0])):
        c = colors.get(sval, FALLBACK_COLOR)
        t = np.array([p[0] for p in pts], float)
        y = np.array([p[1] for p in pts], float)
        ax.scatter(t, y, color=c, s=30, alpha=0.7, zorder=3)
        uniq = sorted(set(t))
        avg = [y[t == u].mean() for u in uniq]
        ax.plot(uniq, avg, color=c, lw=1.5, marker="o", ms=6, zorder=2, label=str(sval))
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    place_legend(ax)


def _span_limits(arrays, pad=0.03):
    """(lo, hi) covering every finite value in `arrays`, padded by `pad` of the range — so a
    figure's panels can share limits without clipping any point. None if there are no values."""
    vals = np.concatenate([np.asarray(a, float).ravel() for a in arrays]) if arrays else _EMPTY
    vals = vals[np.isfinite(vals)]
    if not vals.size:
        return None
    lo, hi = float(vals.min()), float(vals.max())
    d = (hi - lo) * pad or (abs(lo) * pad or 1.0)
    return lo - d, hi + d


def draw_scatter_marginal(fig, subplot_spec, x, y, color, xlabel, ylabel, title, *,
                          xlim=None, ylim=None) -> None:
    """A per-cell scatter with marginal histograms (x on top, y on right), inside subplot_spec.
    `xlim` / `ylim` fix the axes (and span the histogram bins over them, so panels sharing limits
    also share bins); None autoscales to this panel's points."""
    inner = gridspec.GridSpecFromSubplotSpec(
        2, 2, subplot_spec=subplot_spec, width_ratios=[3, 1], height_ratios=[1, 3],
        hspace=0.03, wspace=0.03)
    ax_sc = fig.add_subplot(inner[1, 0])
    ax_xh = fig.add_subplot(inner[0, 0], sharex=ax_sc)
    ax_yh = fig.add_subplot(inner[1, 1], sharey=ax_sc)
    fig.add_subplot(inner[0, 1]).axis("off")

    ax_sc.scatter(x, y, color=color, s=2, alpha=0.3, linewidths=0)
    ax_xh.hist(x, bins=np.linspace(*xlim, 31) if xlim else 30, color=color, alpha=0.7)
    ax_yh.hist(y, bins=np.linspace(*ylim, 31) if ylim else 30, orientation="horizontal",
               color=color, alpha=0.7)
    if xlim:
        ax_sc.set_xlim(xlim)
    if ylim:
        ax_sc.set_ylim(ylim)

    plt.setp(ax_xh.get_xticklabels(), visible=False)
    plt.setp(ax_yh.get_yticklabels(), visible=False)
    ax_xh.tick_params(bottom=False, labelsize=FS_N)
    ax_yh.tick_params(left=False, labelsize=FS_N)
    ax_xh.set_title(title, fontsize=10)
    ax_sc.set_xlabel(xlabel, fontsize=FS_TICK)
    ax_sc.set_ylabel(ylabel, fontsize=FS_TICK)
    ax_sc.tick_params(labelsize=FS_N)


# Backward-compatible private aliases (older code referenced the underscore names).
_ridge, _boxes = draw_ridge, draw_boxes


# ---------------------------------------------------------------------------
# Small utilities
# ---------------------------------------------------------------------------
def _slug(value) -> str:
    return re.sub(r"[^0-9a-zA-Z]+", "-", str(value).strip().lower()).strip("-") or "na"


def _grid_pages(items, ncols, max_rows=None):
    """Split a grid's panels into pages of at most `max_rows` (default GRID_MAX_ROWS) rows of
    `ncols`, so each page is a landscape figure that fits a slide. Returns (ncols_used, pages)."""
    items = list(items)
    nc = max(1, min(len(items), ncols))
    per = nc * (max_rows or GRID_MAX_ROWS)
    return nc, [items[i:i + per] for i in range(0, len(items), per)] or [[]]


def _page_tag(k, n_pages) -> tuple:
    """(filename suffix, title suffix) for page k (1-based) of n_pages; empty for a single page."""
    return ("", "") if n_pages == 1 else (f"_p{k}of{n_pages}", f" (page {k}/{n_pages})")


# save_pptx places every figure aspect-fit on a 13.33 x 7.5 in (16:9) slide. A figure's text is
# legible there only if (font size in the PNG) x (slide scale) stays above SLIDE_MIN_PT, so _save
# checks every figure against it and warns — e.g. a tall grid of many panels shrinks ~3x on a slide.
SLIDE_W_IN, SLIDE_H_IN = 13.33, 7.5
SLIDE_MIN_PT = 7.0
# Multi-panel grids (scatter_by, facet, quantile_shift) are split into pages of at most
# GRID_MAX_ROWS rows, so a page stays landscape and fits a slide near full size.
GRID_MAX_ROWS = 2


def slide_text_scale(fig):
    """(scale, smallest_pt): how much `fig` (as saved with bbox_inches='tight') shrinks or grows
    when save_pptx aspect-fits it onto a slide, and the smallest font size among its visible,
    non-empty text (tick labels included) in the figure's own points."""
    renderer = fig.canvas.get_renderer()
    bb = fig.get_tightbbox(renderer)                 # inches
    scale = min(SLIDE_W_IN / max(bb.width, 1e-6), SLIDE_H_IN / max(bb.height, 1e-6))
    fig_px = bb.transformed(fig.dpi_scale_trans)
    sizes = []
    for t in fig.findobj(Text):
        if not t.get_visible() or not t.get_text().strip():
            continue
        if t.axes is not None and not t.axes.get_visible():
            continue
        # tick labels outside the view limits are kept but never drawn
        if not t.get_window_extent(renderer).overlaps(fig_px):
            continue
        sizes.append(t.get_fontsize())
    return scale, (min(sizes) if sizes else None)


def _check_legible(fig, name) -> None:
    scale, small = slide_text_scale(fig)
    if small is not None and small * scale < SLIDE_MIN_PT:
        print(f"  WARNING: {name}: smallest text is {small:.0f} pt, ~{small * scale:.1f} pt on a "
              f"slide (figure fitted at {scale:.2f}x) — below {SLIDE_MIN_PT:.0f} pt; split the "
              f"figure (fewer panels / rows per figure), make it closer to 16:9, or raise its "
              f"font sizes")


def _save(fig, name: str, out_dir) -> None:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    _clear_legends(fig)
    _check_legible(fig, name)
    fig.savefig(out_dir / name, dpi=150, bbox_inches="tight")
    plt.close(fig)
    if _SAVED is not None:
        _SAVED.append(out_dir / name)
    print(f"  saved {out_dir.name}/{name}")


def _with_prop(records: list, prop: str) -> list:
    return [r for r in records if len(r["props"].get(prop, [])) > 0]


def _find_time_col(records, roles):
    """The first column whose role is 'time', if any (used to order samples within groups)."""
    roles = roles or infer_roles(records)
    for col, info in roles.items():
        if info["role"] == "time":
            return col
    return None


# ---------------------------------------------------------------------------
# Mid-level combinators (parameterized by WHICH column to group / compare / order by)
# ---------------------------------------------------------------------------
def plot_grouped(records, prop, ylabel, datatype, fig_dir, *, group_col, roles=None,
                 kinds=("ridge", "box"), time_col=None, colors=None) -> None:
    """DETAIL within each group: one figure per value of `group_col`; each ridge row / box is a
    sample in that group, ordered by time (if a time column exists) then rep.
    Files: {datatype}_{prop}_{kind}_{group_col}={slug(value)}.png"""
    recs = _with_prop(records, prop)
    if not recs:
        return
    roles = roles or infer_roles(records)
    time_col = time_col if time_col is not None else _find_time_col(records, roles)
    colors = colors or color_map_for(records, group_col, roles)
    for v in group_order(recs, group_col, roles):
        sub = [r for r in recs if rget(r, group_col) == v]
        order_by = [c for c in (time_col, "rep") if c]
        sub = sort_records(sub, order_by, roles) if order_by else sub
        if not sub:
            continue
        arrays = [r["props"][prop] for r in sub]
        col = colors.get(v, FALLBACK_COLOR)
        labels = [_detail_label(r, roles, time_col) for r in sub]
        title = f"{datatype} {prop} — {value_label(group_col, v, roles)}"
        tag = f"{group_col}={_slug(v)}"
        if "ridge" in kinds:
            fig, ax = plt.subplots(figsize=ridge_figsize(len(sub), w=8))
            draw_ridge(ax, arrays, labels, [col] * len(sub), ylabel)
            ax.set_title(title)
            _save(fig, f"{datatype}_{prop}_ridge_{tag}.png", fig_dir)
        if "box" in kinds:
            times = [rget(r, time_col) for r in sub] if time_col else None
            # time is already conveyed by the bold time separators below the axis, so the
            # per-box tick only needs whatever annotation columns are still unaccounted for.
            box_exclude = {group_col, time_col} if time_col else {group_col}
            box_labels = [_leftover_label(r, roles, box_exclude) for r in sub]
            fig, ax = plt.subplots(figsize=box_figsize(len(sub)))
            draw_boxes(ax, arrays, box_labels, [col] * len(sub), ylabel,
                       sep_keys=times, sep_label_fn=_time_label if times else None)
            ax.set_title(title)
            _save(fig, f"{datatype}_{prop}_box_{tag}.png", fig_dir)


def compare_groups(records, prop, ylabel, datatype, fig_dir, *, group_col, roles=None,
                   kinds=("box", "ridge"), agg="per_sample", colors=None, time_col=None,
                   label_exclude=None, stats_ref=None, n_boot=500) -> None:
    """COMPARISON across the values of `group_col`. agg='per_sample' (default) draws one box/ridge
    row per sample, colored by its group value and separated by group; agg='pool' pools all cells
    per group value into a single box/ridge row. Both a box and a ridge are produced by default.
    `label_exclude`: extra annotation columns to leave out of the per-box tick label beyond
    `group_col` itself (used by cross_groups, whose synthetic group_col already encodes them).
    `stats_ref`: the reference (control) value of `group_col` — annotates the box plot above each
    group with its comparison to it (see compare_to_reference: % change in median [95% CI],
    Cliff's delta, BH-adjusted p). Only when the comparison has a single stratum (no other
    annotation column crossed with `group_col`); otherwise the stratified stats live on the
    replicate_summary / fold_change figures and a note is printed.
    Files: {datatype}_{prop}_{kind}_by_{group_col}.png"""
    recs = [r for r in _with_prop(records, prop) if rget(r, group_col) is not None]
    if not recs:
        return
    roles = roles or infer_roles(records)
    time_col = time_col if time_col is not None else _find_time_col(records, roles)
    colors = colors or color_map_for(records, group_col, roles)
    values = group_order(recs, group_col, roles)
    if len(values) < 1:
        return

    if agg == "pool":
        arrays, labels, cols, pos_vals = [], [], [], []
        for v in values:
            pooled = np.concatenate([r["props"][prop] for r in recs if rget(r, group_col) == v])
            if len(pooled) == 0:
                continue
            pos_vals.append(v)
            arrays.append(pooled)
            labels.append(value_label(group_col, v, roles))
            cols.append(colors.get(v, FALLBACK_COLOR))
        sep_keys = None
        handles = None
        box_labels = labels
    else:  # per_sample
        sub = sort_records(recs, [c for c in (group_col, time_col, "rep") if c], roles)
        arrays = [r["props"][prop] for r in sub]
        labels = [_compare_label(r, group_col, roles, time_col) for r in sub]
        # group_col's value is already the bold separator below the axis, so the per-box
        # tick only needs whatever annotation columns are still unaccounted for.
        box_exclude = {group_col, *(label_exclude or ())}
        box_labels = [_leftover_label(r, roles, box_exclude) for r in sub]
        cols = [colors.get(rget(r, group_col), FALLBACK_COLOR) for r in sub]
        sep_keys = [rget(r, group_col) for r in sub]
        pos_vals = sep_keys
        handles = [Patch(facecolor=colors.get(v, FALLBACK_COLOR),
                         label=value_label(group_col, v, roles)) for v in values]
    if not arrays:
        return

    stat_rows = None
    if stats_ref is not None and "box" in kinds:
        res = compare_to_reference(recs, prop, group_col, stats_ref, roles=roles, n_boot=n_boot)
        if res["strata_cols"]:
            print(f"  compare_groups({prop}, {group_col}): stats are stratified by "
                  f"{res['strata_cols']} — shown on the repsummary / foldchange figures, "
                  f"not on this box plot")
        else:
            stat_rows = {row["group"]: row for row in res["rows"]}

    title = f"{datatype} {prop} — by {group_col}"
    if "box" in kinds:
        fig, ax = plt.subplots(figsize=box_figsize(len(arrays)))
        draw_boxes(ax, arrays, box_labels, cols, ylabel,
                   sep_keys=sep_keys, sep_label_fn=(lambda v: str(v)) if sep_keys else None)
        if stat_rows:
            centers = {}
            for i, v in enumerate(pos_vals):
                centers.setdefault(v, []).append(i)
            _annotate_stats(ax, {float(np.mean(ix)): stat_rows.get(v)
                                 for v, ix in centers.items()})
        if handles:
            place_legend(ax, handles=handles)
        ax.set_title(title + (f"\n{_STATS_CAPTION.format(ref=value_label(group_col, stats_ref, roles))}"
                              if stat_rows else ""),
                     fontsize=10 if stat_rows else None)
        _save(fig, f"{datatype}_{prop}_box_by_{group_col}.png", fig_dir)
    if "ridge" in kinds:
        fig, ax = plt.subplots(figsize=ridge_figsize(len(arrays)))
        draw_ridge(ax, arrays, labels, cols, ylabel)
        if handles:
            place_legend(ax, handles=handles)
        ax.set_title(title)
        _save(fig, f"{datatype}_{prop}_ridge_by_{group_col}.png", fig_dir)


_SPREAD_LABELS = {"cv": "CV (%)", "rcv": "IQR / median (%)", "sd": "SD", "iqr": "IQR"}


def _spread(a, how) -> float:
    """Within-sample spread of one sample's cells: 'cv' = SD/mean×100, 'rcv' (robust) =
    IQR/median×100, 'sd', 'iqr'."""
    a = np.asarray(a, float)
    if a.size < 2:
        return np.nan
    if how == "cv":
        return np.std(a, ddof=1) / np.mean(a) * 100 if np.mean(a) else np.nan
    q1, med, q3 = np.percentile(a, [25, 50, 75])
    if how == "rcv":
        return (q3 - q1) / med * 100 if med else np.nan
    if how == "sd":
        return float(np.std(a, ddof=1))
    if how == "iqr":
        return float(q3 - q1)
    raise ValueError(f"unknown spread {how!r} (use 'cv', 'rcv', 'sd', 'iqr' or None)")


def timecourse_by(records, prop, ylabel, datatype, fig_dir, *, time_col=None, roles=None,
                  series_col=None, colors=None, spread="cv") -> None:
    """Timecourse of per-sample means vs a unit-aware time axis, colored by `series_col`.
    `spread` adds a lower panel with each sample's within-sample spread on the same time axis
    (heterogeneity often changes before the mean does): 'cv' (SD/mean, %, default), 'rcv'
    (IQR/median, %), 'sd', 'iqr', or None for the mean panel alone.
    Files: {datatype}_{prop}_timecourse[_{series_col}].png"""
    recs = _with_prop(records, prop)
    if not recs:
        return
    roles = roles or infer_roles(records)
    time_col = time_col if time_col is not None else _find_time_col(records, roles)
    if time_col is None:
        return
    trole = _role_for(records, time_col, roles)
    conv = trole.get("to_hours") or (lambda v: float(v))
    colors = colors or (color_map_for(records, series_col, roles) if series_col else {})

    series, spreads = {}, {}
    for r in recs:
        try:
            x = conv(rget(r, time_col))
        except (TypeError, ValueError):
            continue
        key = rget(r, series_col) if series_col else "all"
        series.setdefault(key, []).append((x, r["props"][prop].mean()))
        if spread:
            spreads.setdefault(key, []).append((x, _spread(r["props"][prop], spread)))

    if spread:
        fig, (ax, ax2) = plt.subplots(2, 1, figsize=(8, 7), sharex=True,
                                      gridspec_kw=dict(height_ratios=[2, 1], hspace=0.08))
        draw_timecourse(ax, series, colors, "", ylabel)
        draw_timecourse(ax2, spreads, colors, "Time (h)", f"{_SPREAD_LABELS[spread]}")
        if ax2.get_legend() is not None:
            ax2.get_legend().remove()      # same series as the top panel's legend
        ax2.set_title("within-sample spread", fontsize=8, loc="left")
    else:
        fig, ax = plt.subplots(figsize=(8, 5))
        draw_timecourse(ax, series, colors, "Time (h)", ylabel)
    suffix = f"_{series_col}" if series_col else ""
    ax.set_title(f"{datatype} {prop} — timecourse" + (f" by {series_col}" if series_col else ""))
    _save(fig, f"{datatype}_{prop}_timecourse{suffix}.png", fig_dir)


def scatter_by(records, prop_x, prop_y, xlabel, ylabel, datatype, fig_dir, *, group_col=None,
               color_col=None, roles=None, ncols=4) -> None:
    """Per-cell scatter of prop_y vs prop_x with marginal histograms — a grid of per-sample panels.
    One figure per value of `group_col` (or a single figure if group_col is None). Panels colored
    by `color_col` (defaults to group_col). Pass records from load_ifxm_paired so x and y are
    row-aligned. All panels in a figure share one x and one y range, set to cover every panel's
    points (nothing is clipped). More than GRID_MAX_ROWS rows of `ncols` panels are split into
    pages (_p1of3, ...) that keep those shared limits, so every page fits a slide legibly.
    Files: {datatype}_{prop_y}_vs_{prop_x}[_{group_col}={slug(value)}][_p<k>of<n>].png"""
    roles = roles or infer_roles(records)
    color_col = color_col or group_col
    colors = color_map_for(records, color_col, roles) if color_col else {}

    def _xy(r):
        x = np.asarray(r["props"].get(prop_x, []), float)
        y = np.asarray(r["props"].get(prop_y, []), float)
        if x.size == 0 or y.size == 0:
            return None
        if x.size != y.size:
            print(f"  WARNING: {r['sample']} {prop_x}/{prop_y} lengths differ "
                  f"({x.size} vs {y.size}) — skipping (use load_ifxm_paired?)")
            return None
        keep = np.isfinite(x) & np.isfinite(y)
        return (x[keep], y[keep]) if keep.sum() else None

    usable = [(r, xy) for r in records if (xy := _xy(r)) is not None]
    if not usable:
        return
    time_col = _find_time_col(records, roles)

    if group_col is None:
        groups = [(None, usable)]
    else:
        groups = [(v, [ru for ru in usable if rget(ru[0], group_col) == v])
                  for v in group_order([r for r, _ in usable], group_col, roles)]

    xy_by_sample = {r["sample"]: xy for r, xy in usable}
    for gval, sub in groups:
        if not sub:
            continue
        order_by = [c for c in (time_col, "rep") if c]
        ordered_recs = sort_records([r for r, _ in sub], order_by, roles) if order_by \
            else [r for r, _ in sub]
        sub = [(r, xy_by_sample[r["sample"]]) for r in ordered_recs]

        # One x and one y range per group, spanning every panel's points (across all of its
        # pages): panels are directly comparable and no point is clipped.
        xlim = _span_limits([x for _, (x, _y) in sub])
        ylim = _span_limits([y for _, (_x, y) in sub])
        gsuffix = f"_{group_col}={_slug(gval)}" if group_col is not None else ""
        gtitle = f" — {value_label(group_col, gval, roles)}" if group_col is not None else ""
        nc, pages = _grid_pages(sub, ncols)
        for k, page in enumerate(pages, 1):
            nrows = int(np.ceil(len(page) / nc))
            fig = plt.figure(figsize=(nc * 3.5, nrows * 3.5 + 0.5))
            outer = gridspec.GridSpec(nrows, nc, figure=fig, hspace=0.6, wspace=0.5)
            for idx, (r, (x, y)) in enumerate(page):
                ri, ci = divmod(idx, nc)
                c = colors.get(rget(r, color_col), FALLBACK_COLOR) if color_col else FALLBACK_COLOR
                draw_scatter_marginal(fig, outer[ri, ci], x, y, c, xlabel, ylabel,
                                      _detail_label(r, roles, time_col), xlim=xlim, ylim=ylim)
            for idx in range(len(page), nrows * nc):
                ri, ci = divmod(idx, nc)
                fig.add_subplot(outer[ri, ci]).axis("off")
            fsuf, tsuf = _page_tag(k, len(pages))
            fig.suptitle(f"{datatype} {prop_y} vs {prop_x}{gtitle}{tsuf}", fontsize=12)
            _save(fig, f"{datatype}_{prop_y}_vs_{prop_x}{gsuffix}{fsuf}.png", fig_dir)


def _time_trend(t, y, trend, bins, window):
    """(x, y) of the trend line through a per-cell time series: 'binned_median' = median of each
    of `bins` equal-width time bins (plotted at bin centers); 'rolling_mean' / 'rolling_median' =
    a centered moving window of `window` consecutive cells in time order (default ~n/30, min 5)."""
    if trend == "binned_median":
        edges = np.linspace(t.min(), t.max(), bins + 1)
        centers = (edges[:-1] + edges[1:]) / 2
        idx = np.clip(np.digitize(t, edges[1:-1]), 0, bins - 1)
        med = [np.median(y[idx == b]) if (idx == b).any() else np.nan for b in range(bins)]
        return centers, np.asarray(med)
    if trend in ("rolling_mean", "rolling_median"):
        order = np.argsort(t)
        w = window or max(5, t.size // 30)
        roll = pd.Series(y[order]).rolling(w, center=True, min_periods=max(1, w // 2))
        return t[order], (roll.mean() if trend == "rolling_mean" else roll.median()).to_numpy()
    raise ValueError(f"unknown trend {trend!r} (use 'binned_median', 'rolling_mean', "
                     f"'rolling_median', or None)")


MIN_FIT_CELLS = 30                       # fewer timed cells than this -> no linear fit
# time_slopes_summary's figures (save_pptx lead=); by name the forest plot sorts before the boxplots
TIME_SLOPES_PATTERN = "*_time_slopes*.png"
_FIT_COLOR = "#D55E00"
_SLOPE_MARKERS = ("o", "^", "s", "D", "v", "P", "X", "*")


def _timed_cells(r, props):
    """(t in h, {prop: values}) of one load_ifxm_paired record: the cells with a finite run time
    and finite values of every prop. None if there are fewer than 2. props_vs_time and
    time_slopes_summary both use it, so a sample's slopes come from the cells on its slide."""
    t = np.asarray(r.get("time_h", []), float)
    ys = {p: np.asarray(r["props"].get(p, []), float) for p in props}
    ys = {p: y for p, y in ys.items() if y.size and y.size == t.size}
    if not t.size or not ys:
        return None
    keep = np.isfinite(t) & np.logical_and.reduce([np.isfinite(y) for y in ys.values()])
    if keep.sum() < 2:
        return None
    return t[keep], {p: y[keep] for p, y in ys.items()}


def _linear_fit(t, y):
    """Ordinary least squares y = intercept + slope * t on single cells. Returns (slope, intercept,
    95% CI half-width of the slope = 1.96 standard errors), or None with fewer than MIN_FIT_CELLS
    cells or no spread in time."""
    if t.size < MIN_FIT_CELLS or np.ptp(t) == 0:
        return None
    dt = t - t.mean()
    sxx = (dt ** 2).sum()
    slope = (dt * (y - y.mean())).sum() / sxx
    intercept = y.mean() - slope * t.mean()
    resid = y - (intercept + slope * t)
    return slope, intercept, 1.96 * np.sqrt((resid ** 2).sum() / (t.size - 2) / sxx)


def _label_unit(label) -> tuple:
    """('Buoyant mass', 'pg') from 'Buoyant mass (pg)'; the unit is '' if there is none."""
    m = re.match(r"^(.*?)\s*\(([^()]*)\)\s*$", label)
    return (m.group(1), m.group(2)) if m else (label, "")


def props_vs_time(records, datatype, fig_dir, *, samples=None, props=("mass", "vol", "density"),
                  prop_labels=None, trend="binned_median", bins=30, window=None,
                  time_unit="min", color="#0072B2", fit=True) -> None:
    """Per-cell properties vs run time within ONE sample — one figure per sample, one stacked panel
    per prop (shared time axis): every cell as a dot plus a black trend line (see _time_trend) to
    show drift over the run. Not in build_plan: the driver runs it by DEFAULT into its own fig dir
    and deck (<exp>_vs_time_fig/ -> <exp>_props_vs_time.pptx). Pass load_ifxm_paired records
    (they carry the row-aligned per-cell `time_h`; reject_outliers(paired=True) keeps it aligned).
    `samples`: sample names to plot (default: every record with times). `time_unit`: 'min'
    (default), 'h', or 'auto' (minutes when the run is under 1 h). `fit`: also draw the linear
    fit (dashed) and print its slope ± 95% CI, always per minute, above each panel — the numbers
    time_slopes_summary plots.
    Files: {datatype}_{prop1-prop2-...}_vs_time_{slug(sample)}.png"""
    labels = {**dict(IFXM_PROPS), **(prop_labels or {})}
    trend_txt = {"binned_median": f"binned median ({bins} bins)",
                 "rolling_mean": "moving average", "rolling_median": "moving median"}
    wanted = None if samples is None else set(samples)
    for r in records:
        if wanted is not None and r["sample"] not in wanted:
            continue
        cells = _timed_cells(r, props)
        if cells is None:
            print(f"  props_vs_time: {r['sample']} has no per-cell times — skipped "
                  f"(use load_ifxm_paired records)")
            continue
        t, ys = cells
        unit = time_unit if time_unit != "auto" else ("min" if t.max() < 1 else "h")
        tt = t * (60 if unit == "min" else 1)

        fig, axes = plt.subplots(len(ys), 1, figsize=(11, 3 * len(ys)), sharex=True, squeeze=False)
        fitted = False
        for ax, (p, y) in zip(axes[:, 0], ys.items()):
            ax.scatter(tt, y, s=3, alpha=0.4, color=color, linewidths=0, rasterized=True)
            if trend:
                tx, ty = _time_trend(tt, y, trend, bins, window)
                ax.plot(tx, ty, color="black", lw=1.8)
            res = _linear_fit(t * 60, y) if fit else None
            if res:
                fitted = True
                slope, intercept, ci = res
                ends = np.array([t.min(), t.max()])
                ax.plot(ends * (60 if unit == "min" else 1), intercept + slope * ends * 60,
                        color=_FIT_COLOR, lw=2, ls="--")
                yunit = _label_unit(labels.get(p, p))[1]
                ax.set_title(f"slope = {slope:+.3g} ± {ci:.3g} {yunit}/min (95% CI)",
                             loc="right", fontsize=9, color=_FIT_COLOR)
            ax.set_ylabel(labels.get(p, p))
        axes[-1, 0].set_xlabel(f"Time since run start ({unit})")
        line = f"; black = {trend_txt.get(trend, trend)}" if trend else ""
        line += "; dashed = linear fit" if fitted else ""
        fig.suptitle(f"{datatype} {r['sample']} — per-cell properties over time "
                     f"(n={t.size}{line})", fontsize=10, fontweight="bold")
        fig.tight_layout()
        _save(fig, f"{datatype}_{'-'.join(ys)}_vs_time_{_slug(r['sample'])}.png", fig_dir)


def _label_points(ax, xs, ys, texts, fontsize) -> int:
    """Write each text beside its point where it covers no marker and no other label, trying
    positions around the point, most isolated points first. Points with no free spot stay
    unlabelled; returns how many. Call after the layout and axis limits are final."""
    fig = ax.figure
    renderer = fig.canvas.get_renderer()
    px = fig.dpi / 72
    pts = ax.transData.transform(np.column_stack([xs, ys]))
    dist = np.hypot(*(pts[:, None] - pts[None]).transpose(2, 0, 1))
    crowding = (dist < 40 * px).sum(axis=1)
    half = 3.5 * px                                       # marker half-size
    boxes = [(x - half, y - half, x + half, y + half) for x, y in pts]
    frame = ax.get_window_extent(renderer)
    spots = [(dx * d, dy * d) for d in (5, 10, 15)
             for dx, dy in ((1, 1), (1, -1), (-1, 1), (-1, -1), (1.2, 0), (-1.2, 0), (0, 1.2), (0, -1.2))]
    missed = 0
    for i in np.argsort(crowding, kind="stable"):
        for dx, dy in spots:
            t = ax.annotate(texts[i], (xs[i], ys[i]), xytext=(dx, dy), textcoords="offset points",
                            fontsize=fontsize, zorder=4,
                            ha="left" if dx > 0 else "right" if dx < 0 else "center",
                            va="bottom" if dy > 0 else "top" if dy < 0 else "center",
                            arrowprops=dict(arrowstyle="-", lw=0.5, color="0.4", shrinkA=0,
                                            shrinkB=3) if max(abs(dx), abs(dy)) > 7 else None)
            t.update_positions(renderer)                  # resolve the offset before measuring
            b = Text.get_window_extent(t, renderer)
            if (b.x0 > frame.x0 and b.x1 < frame.x1 and b.y0 > frame.y0 and b.y1 < frame.y1
                    and not any(b.x0 < x1 and b.x1 > x0 and b.y0 < y1 and b.y1 > y0
                                for x0, y0, x1, y1 in boxes)):
                boxes.append((b.x0, b.y0, b.x1, b.y1))
                break
            t.remove()
        else:
            missed += 1
    return missed


def _swarm_x(ax, ys, w_pt=30, h_pt=13) -> np.ndarray:
    """x offsets (data units) that spread points around x = 0 so each keeps a w_pt x h_pt area
    free, enough for its marker and number; squeezed to fit the axes if there are too many. Call
    after the layout and axis limits are final."""
    px = ax.figure.dpi / 72
    w, h = w_pt * px, h_pt * px
    yp = ax.transData.transform(np.column_stack([np.zeros(len(ys)), ys]))[:, 1]
    xp = np.zeros(len(ys))
    placed = []
    for i in np.argsort(yp):
        near = [xp[j] for j in placed if abs(yp[j] - yp[i]) < h]
        options = [0.0] + [x + d for x in near for d in (-w, w)]
        xp[i] = min((o for o in options if all(abs(o - x) >= w * 0.999 for x in near)), key=abs)
        placed.append(i)
    half = ax.get_window_extent().width / 2 - w
    xp *= min(1, half / max(np.abs(xp).max(), 1e-9))
    x0, x1 = ax.get_xlim()
    return xp * (x1 - x0) / ax.get_window_extent().width


def time_slopes_summary(records, datatype, fig_dir, *, samples=None,
                        props=("mass", "vol", "density"), prop_labels=None, roles=None,
                        color_col=None, marker_col=None, rows_in_run_order=None) -> None:
    """First two slides of the props-vs-time deck: each sample's linear-fit slope over run time (per
    minute, raw units), with a dotted line at 0.
    1. Forest plot: slope ± 95% CI, one stacked panel per prop on a shared sample axis. Samples run
    from the most positive to the most negative slope of buoyant mass (the first prop if mass isn't
    plotted), ungrouped; every panel uses that same order. Color and marker shape show the
    condition. Filled marker = the CI excludes 0, hollow = it includes 0.
    The CIs treat cells as independent and are not corrected for the number of samples: about 1 in
    20 samples without any drift still gets a filled marker.
    2. Boxplots: a panel per prop, one box over all samples (box = Q1-Q3, line = median, whiskers =
    5th/95th percentile of the sample slopes) with every sample's slope as a point colored / shaped
    by condition (points too crowded to number are left bare).
    Same records, cells and fits as props_vs_time. Call it AFTER props_vs_time with the same
    fig_dir, then save_pptx(..., lead=TIME_SLOPES_PATTERN): the number at each sample is
    its slide in the deck, read from the figures in fig_dir. Samples with fewer than MIN_FIT_CELLS timed
    cells are skipped with a note.
    rows_in_run_order: retired (samples are ordered by slope), ignored.
    color_col / marker_col: annotation columns for color and marker shape (default: the first two
    grouping columns with 2 to 8 levels).
    Density is derived from the same cells' mass and volume, so its slope is not independent of
    theirs.
    Files: {datatype}_time_slopes.png (forest), {datatype}_time_slopes_box.png,
    {datatype}_time_slopes.csv (the numbers, with 95% CIs)"""
    fig_dir = Path(fig_dir)
    roles = roles or infer_roles(records)
    labels = {**dict(IFXM_PROPS), **(prop_labels or {})}
    wanted = None if samples is None else set(samples)
    for old in fig_dir.glob(f"{datatype}_time_slopes*"):   # never let an old one lead the deck
        old.unlink()
    slides = {n: i for i, n in enumerate(sorted(p.name for p in fig_dir.glob("*.png")),
                                         start=3)}   # after the two summary slides
    rows, recs = [], []
    for r in records:
        if wanted is not None and r["sample"] not in wanted:
            continue
        cells = _timed_cells(r, props)
        fits = {p: _linear_fit(cells[0] * 60, y) for p, y in cells[1].items()} if cells else {}
        if len(fits) < len(props) or not all(fits.values()):
            print(f"  time_slopes_summary: {r['sample']} skipped — needs {MIN_FIT_CELLS}+ cells "
                  f"with a run time and every property")
            continue
        name = f"{datatype}_{'-'.join(cells[1])}_vs_time_{_slug(r['sample'])}.png"
        row = {"sample": r["sample"], "slide": slides.get(name), "n_cells": cells[0].size}
        for p, (slope, _, ci) in fits.items():
            row[f"{p}_slope_per_min"], row[f"{p}_slope_ci95"] = slope, ci
        rows.append(row)
        recs.append(r)
    if not rows:
        print("  time_slopes_summary: nothing to plot (no sample could be fitted)")
        return

    auto = [c for c, i in roles.items() if i["role"] in ("boolean", "categorical", "ordered")
            and 2 <= len(group_order(recs, c, roles)) <= len(_SLOPE_MARKERS)]
    color_col = color_col or next((c for c in auto if c != marker_col), None)
    marker_col = marker_col or next((c for c in auto if c != color_col), None)
    colors = color_map_for(recs, color_col, roles) if color_col else {}
    markers = dict(zip(group_order(recs, marker_col, roles), itertools.cycle(_SLOPE_MARKERS))) \
        if marker_col else {}

    # 1. forest plot, every panel in the order of the mass slopes
    by = "mass" if "mass" in props else props[0]
    order = sorted(range(len(recs)), key=lambda i: -rows[i][f"{by}_slope_per_min"])
    recs, rows = [recs[i] for i in order], [rows[i] for i in order]
    n = len(rows)
    xs = np.arange(n)

    fig, axes = plt.subplots(len(props), 1, figsize=(SLIDE_W_IN, max(4.5, 2.5 * len(props))),
                             sharex=True, squeeze=False)
    axes = axes[:, 0]
    for ax, p in zip(axes, props):
        ax.axhline(0, color="0.25", lw=1.3, ls=":", zorder=1)
        for x, r, row in zip(xs, recs, rows):
            c = colors.get(rget(r, color_col), "0.5") if color_col else "#0072B2"
            m = markers.get(rget(r, marker_col), "o") if marker_col else "o"
            y, ci = row[f"{p}_slope_per_min"], row[f"{p}_slope_ci95"]
            ax.errorbar(x, y, yerr=ci, fmt="none", ecolor=c, elinewidth=1.4, capsize=2, zorder=2)
            ax.scatter(x, y, s=38, marker=m, facecolors=c if abs(y) > ci else "white",
                       edgecolors=c, linewidths=1.4, zorder=3)
        name, unit = _label_unit(labels.get(p, p))
        ax.set_ylabel(f"{name} slope\n({unit}/min)", fontsize=11)
        ax.yaxis.set_major_locator(MaxNLocator(6))
        ax.ticklabel_format(style="sci", scilimits=(-2, 4), axis="y")
        ax.margins(y=0.06)
        ax.set_xlim(-0.6, n - 0.4)
        ax.tick_params(axis="x", length=2)
    numbered = all(row["slide"] for row in rows)
    axes[-1].set_xticks(xs)
    # two digits need ~13 pt per sample; more samples than that get upright numbers
    axes[-1].set_xticklabels([str(row["slide"]) if numbered else row["sample"] for row in rows],
                             fontsize=9, rotation=0 if numbered and n <= 65 else 90)
    fig.align_ylabels(axes)
    c_handles = [Line2D([], [], ls="", marker="o", color=c, markersize=7,
                        label=value_label(color_col, v, roles)) for v, c in colors.items()]
    handles = [Line2D([], [], ls="", marker=m, color="0.35", markersize=7,
                      label=value_label(marker_col, v, roles)) for v, m in markers.items()]
    under = "number = slide in this deck" if numbered else "one column per sample"
    fig.suptitle(f"{datatype} — change over the run: linear-fit slope per sample ± 95% CI\n"
                 f"(n={n} samples; filled = CI excludes 0, hollow = CI includes 0; {under})\n"
                 f"all panels ordered by {_label_unit(labels.get(by, by))[0].lower()} slope, "
                 f"most positive to most negative", fontsize=13, fontweight="bold")
    if handles or c_handles:
        fig.legend(handles=c_handles + handles, loc="lower center",
                   ncol=min(len(c_handles + handles), 8), frameon=False, fontsize=10)
    fig.tight_layout(rect=(0, 0.045 * int(np.ceil(len(c_handles + handles) / 8)), 1, 1), h_pad=0.6)
    _save(fig, f"{datatype}_time_slopes.png", fig_dir)

    # 2. boxplots of the same slopes
    styles = [(colors.get(rget(r, color_col), "0.5") if color_col else "#0072B2",
               markers.get(rget(r, marker_col), "o") if marker_col else "o") for r in recs]
    handles = c_handles + handles
    numbers = [i for i, row in enumerate(rows) if row["slide"]]
    slope = {p: np.array([row[f"{p}_slope_per_min"] for row in rows]) for p in props}
    fig, axes = plt.subplots(1, len(props), figsize=(max(7, 5.4 * len(props)), 7.6), squeeze=False)
    for ax, p in zip(axes[0], props):
        ax.boxplot(slope[p], positions=[0], widths=1.3, whis=BOX_WHIS, patch_artist=True,
                   showfliers=False, zorder=2,
                   boxprops=dict(facecolor="0.92", edgecolor="0.45"),
                   medianprops=dict(color="black", linewidth=1.8),
                   whiskerprops=dict(color="0.45"), capprops=dict(color="0.45"))
        ax.axhline(0, color="0.25", lw=1.3, ls=":", zorder=2.5)   # over the box
        ax.set_xlim(-1, 1)
        ax.set_xticks([])
        lo, hi = min(slope[p].min(), 0), max(slope[p].max(), 0)
        pad = 0.08 * (hi - lo) or 1
        ax.set_ylim(lo - pad, hi + pad)
        ax.yaxis.set_major_locator(MaxNLocator(6))
        ax.ticklabel_format(style="sci", scilimits=(-2, 4), axis="y")
        name, unit = _label_unit(labels.get(p, p))
        ax.set_ylabel(f"{name} slope ({unit}/min)", fontsize=12)
    numbered = "; number = slide in this deck" if numbers else ""
    fig.suptitle(f"{datatype} — change over the run: linear-fit slopes per sample\n"
                 f"(n={len(rows)} samples; box = Q1–Q3, whiskers = 5th/95th percentile{numbered})",
                 fontsize=13, fontweight="bold")
    fig.tight_layout(rect=(0, 0.07 if handles else 0, 1, 1))
    if handles:
        fig.legend(handles=handles, loc="lower center", ncol=min(len(handles), 8), frameon=False,
                   fontsize=11)
    for ax, p in zip(axes[0], props):
        xs = _swarm_x(ax, slope[p])
        for x, y, (c, m) in zip(xs, slope[p], styles):
            ax.scatter(x, y, s=42, color=c, marker=m, edgecolors="white", linewidths=0.6, zorder=3)
        missed = _label_points(ax, xs[numbers], slope[p][numbers],
                               [str(rows[i]["slide"]) for i in numbers], fontsize=9) \
            if numbers else 0
        if missed:
            print(f"  time_slopes_summary: {p}: {missed} crowded points not numbered "
                  f"(see {datatype}_time_slopes.csv)")
    _save(fig, f"{datatype}_time_slopes_box.png", fig_dir)
    pd.DataFrame(rows).to_csv(fig_dir / f"{datatype}_time_slopes.csv", index=False)


def facet(records, prop, ylabel, datatype, fig_dir, *, facet_col, roles=None, inner="box",
          ncols=4, colors=None) -> None:
    """Compact grid: one panel per value of `facet_col` in a SINGLE figure (each panel pools that
    value's cells into one inner box/ridge). More than GRID_MAX_ROWS rows of `ncols` panels
    continue on further pages. File: {datatype}_{prop}_facet_{facet_col}[_p<k>of<n>].png"""
    recs = _with_prop(records, prop)
    if not recs:
        return
    roles = roles or infer_roles(records)
    colors = colors or color_map_for(records, facet_col, roles)
    values = group_order(recs, facet_col, roles)
    if not values:
        return
    nc, pages = _grid_pages(values, ncols)
    for k, page in enumerate(pages, 1):
        nrows = int(np.ceil(len(page) / nc))
        fig, axes = plt.subplots(nrows, nc, figsize=(nc * 3.2, nrows * 3.2 + 0.4), squeeze=False)
        for idx, v in enumerate(page):
            ax = axes[idx // nc][idx % nc]
            arr = np.concatenate([r["props"][prop] for r in recs if rget(r, facet_col) == v])
            c = colors.get(v, FALLBACK_COLOR)
            if inner == "ridge":
                draw_ridge(ax, [arr], [""], [c], ylabel)
            else:
                draw_boxes(ax, [arr], [""], [c], ylabel)
            ax.set_title(value_label(facet_col, v, roles), fontsize=10)
        for idx in range(len(page), nrows * nc):
            axes[idx // nc][idx % nc].axis("off")
        fsuf, tsuf = _page_tag(k, len(pages))
        fig.suptitle(f"{datatype} {prop} — by {facet_col}{tsuf}", fontsize=12)
        _save(fig, f"{datatype}_{prop}_facet_{facet_col}{fsuf}.png", fig_dir)


def cross_groups(records, prop, ylabel, datatype, fig_dir, *, cols, roles=None,
                 kinds=("box", "ridge"), colors=None) -> None:
    """CROSSING on request: compare the cross-product of two (or more) columns. Adds a synthetic
    joined key (e.g. 'activated | DMEM') and runs compare_groups on it, per_sample.
    File: {datatype}_{prop}_{kind}_by_{colA}-x-{colB}.png"""
    cross_col = "-x-".join(cols)
    tagged = []
    for r in records:
        if any(rget(r, c) is None for c in cols):      # not part of this cross
            continue
        key = " | ".join(str(rget(r, c)) for c in cols)
        rr = dict(r)
        rr["meta"] = dict(r["meta"])
        rr["meta"][cross_col] = key
        tagged.append(rr)
    compare_groups(tagged, prop, ylabel, datatype, fig_dir, group_col=cross_col, roles=roles,
                   kinds=kinds, agg="per_sample", colors=colors, label_exclude=set(cols))


# ---------------------------------------------------------------------------
# Comparisons: which samples belong on which plot
# ---------------------------------------------------------------------------
# Plots are only ever sliced by metadata columns that describe conditions. Time (a 'time' role
# column, run order, gaps between runs) never splits, holds or stratifies anything by default; to
# split by designed time points the user pins the column to 'ordered' in ROLE_OVERRIDES.
MAX_BOX_SAMPLES = 20      # more samples than this on one box plot -> split it, else one box per condition
_GROUP_ROLES = ("boolean", "categorical", "ordered")


def col_label(col) -> str:
    """A column name for titles: 'meta_osmolyte' -> 'osmolyte', 'meta_contains_dmso' -> 'dmso'."""
    return re.sub(r"^(meta_)?(contains_)?", "", str(col)) or str(col)


def suggest_blanks(records, roles=None) -> dict:
    """What a blank cell probably means in each grouping column that has some, for the user to
    confirm into the driver's BLANKS (never applied automatically). 'none' (a control level) when
    the blank samples are exactly the samples at one value of another column (e.g. no osmolyte
    <-> 300 mOsm); 0 for a numeric concentration / dose column; else None (not applicable). {col: {n, total, suggest, why}}"""
    roles = roles or infer_roles(records)
    cols = [c for c, i in roles.items() if i["role"] in _GROUP_ROLES]
    out = {}
    for c in cols:
        blank = {i for i, r in enumerate(records) if rget(r, c) is None}
        if not blank or len(blank) == len(records):
            continue
        info = {"n": len(blank), "total": len(records), "suggest": None,
                "why": "no other column explains the blanks"}
        for o in cols:
            for v in group_order(records, o, roles) if o != c else ():
                if {i for i, r in enumerate(records) if rget(r, o) == v} == blank:
                    info.update(suggest="none", why=f"blank exactly where {o} = {v}")
        if info["suggest"] is None and re.search(r"(?i)conc|dose", c) \
                and _to_floats([rget(r, c) for r in records if rget(r, c) is not None]):
            info.update(suggest=0, why="a blank concentration usually means none was added")
        out[c] = info
    return out


def fill_blanks(records, blanks) -> list:
    """Copies of `records` with blank cells of each column in `blanks` ({col: value}) set to that
    value, making 'blank' a real level (usually the control, "none"). A column mapped to None (or
    not listed) keeps its blanks: those samples are left out of comparisons that use the column."""
    out = []
    for r in records:
        rr = dict(r, meta=dict(r["meta"]))
        for c, v in (blanks or {}).items():
            if v is not None and c in rr["meta"] and _is_blank(rr["meta"][c]):
                rr["meta"][c] = v
        out.append(rr)
    return out


def _levels(records, col) -> set:
    return {rget(r, col) for r in records}


def design_columns(records, roles=None, *, references=None, prefer=()) -> dict:
    """The grouping columns that describe conditions, without the redundant ones. Returns
    {use, dropped: {col: why}, determines: {(fine, coarse)}, refs}. Dropped: constant columns; one
    of two columns carrying the same information (drug / dose when each drug has one dose; the one
    in `prefer` or `references` is kept); vehicle flags (named like a control and true exactly
    where every drug column is at its control); columns with a different value for every sample
    when other columns exist. `determines`: each value of `fine` occurs at one value of `coarse`
    (osmolyte -> osmolarity). `refs`: confirmed references, else suggest_references' guesses."""
    roles = roles or infer_roles(records)
    cols = [c for c, i in roles.items() if i["role"] in _GROUP_ROLES]
    refs = {c: v for c, v in suggest_references(records, roles, cols).items() if v is not None}
    refs.update({c: _match_value(records, c, v) for c, v in (references or {}).items()
                 if c in cols and v is not None})
    prefer = set(prefer) | set(references or {})
    dropped = {c: "same value in every sample" for c in cols if len(_levels(records, c)) < 2}
    use = [c for c in cols if c not in dropped]
    unique = [c for c in use if len(_levels(records, c)) == len(records) and c not in prefer]
    if len(records) > 2 and len(unique) < len(use):
        for c in unique:
            dropped[c] = "a different value for every sample"
            use.remove(c)

    def n_pairs(a, b):
        return len({(rget(r, a), rget(r, b)) for r in records})
    for a, b in itertools.combinations(list(use), 2):
        if a in dropped or b in dropped:
            continue
        if n_pairs(a, b) == len(_levels(records, a)) == len(_levels(records, b)):
            lose, keep = (a, b) if b in prefer and a not in prefer else (b, a)
            dropped[lose] = f"same information as {keep}"
            use.remove(lose)
    for c in [c for c in use if roles[c]["role"] == "boolean" and c not in prefer
              and _CONTROL_HINT.search(col_label(c))]:
        on = [str(rget(r, c)).strip().lower() in _TRUTHY for r in records]
        others = [o for o in use if o != c and o in refs]
        for k in (1, 2, 3):
            hit = next((d for d in itertools.combinations(others, k) if on == [
                all(rget(r, o) == refs[o] for o in d) for r in records]), None)
            if hit:
                dropped[c] = f"vehicle flag: yes exactly where {' and '.join(hit)} = control"
                use.remove(c)
                break
    det = {(a, b) for a in use for b in use if a != b
           and n_pairs(a, b) == len(_levels(records, a)) > len(_levels(records, b))}
    for fine, coarse in sorted(det):       # no osmolyte <-> 300 mOsm: 300 is osmolarity's control
        if coarse not in refs and fine in refs:
            v = next((rget(r, coarse) for r in records if rget(r, fine) == refs[fine]), None)
            if v is not None:
                refs[coarse] = v
    return {"use": use, "dropped": dropped, "determines": det, "refs": refs}


def _trim_cross(recs, a, b, refs=None) -> list:
    """Only the levels of a and b that were really crossed (each seen with >= 2 levels of the
    other). With `refs`, samples at the control of both columns are kept as well (dmso at dose 0)."""
    ctrl = [r for r in recs if refs and a in refs and b in refs
            and rget(r, a) == refs[a] and rget(r, b) == refs[b]]
    while True:
        by_a, by_b = {}, {}
        for r in recs:
            by_a.setdefault(rget(r, a), set()).add(rget(r, b))
            by_b.setdefault(rget(r, b), set()).add(rget(r, a))
        kept = [r for r in recs if len(by_a[rget(r, a)]) > 1 and len(by_b[rget(r, b)]) > 1]
        if len(kept) == len(recs):
            break
        recs = kept
    if not recs:
        return []
    ids = {id(r) for r in recs} | {id(r) for r in ctrl}
    return ids


def scope_comparison(records, cols, roles=None, *, design=None, keep_control=True,
                     trim=True) -> dict:
    """The samples relevant to a comparison across `cols` (one column, or two crossed):
    1. samples with a value in every compared column;
    2. every other varying condition column held at its control (else at its most common value that
       leaves something to compare). When the control samples have their own value there (dmso is
       always dose 0) they are kept and only the other samples are held;
    3. for a cross, only levels that have a counterpart (+ the double control, keep_control=True).
       trim=False (user's request) keeps every level, for partial designs.
    A column that is constant within every group but would cost whole groups if held (450 mOsm only
    in the sucrose arm) is not held: it is listed in `differs` and in the title.
    A finer version of a compared column (osmolyte, when comparing osmolarity) can't be held: it is
    listed in `pools`. Time columns are never held. Returns {cols, records, n, total, held, pools,
    refs}; records keep their metadata order."""
    roles = roles or infer_roles(records)
    design = design or design_columns(records, roles, prefer=cols)
    refs, det, cols = design["refs"], design["determines"], tuple(cols)

    def finish(recs):
        if len(cols) == 2 and trim:
            ids = _trim_cross(recs, *cols, refs if keep_control else None)
            recs = [r for r in recs if id(r) in ids] if ids else []
        return recs if recs and all(len(_levels(recs, c)) > 1 for c in cols) else []

    recs = [r for r in records if all(rget(r, c) is not None for c in cols)]
    held, pools, differs = {}, [], []
    for c in design["use"]:
        if c in cols or any((k, c) in det for k in cols) or len(_levels(recs, c)) < 2:
            continue
        if any((c, k) in det for k in cols):
            pools.append(c)
            continue
        ctrl = [r for r in recs if all(k in refs and rget(r, k) == refs[k] for k in cols)]
        rest = [r for r in recs if not any(r is x for x in ctrl)]
        own = bool(ctrl and rest) and not (_levels(ctrl, c) & _levels(rest, c))
        pool = rest if own else recs
        by_group = {}
        for r in recs:
            by_group.setdefault(tuple(rget(r, k) for k in cols), set()).add(rget(r, c))
        if not own and all(len(v) == 1 for v in by_group.values()):
            differs.append(c)
            continue
        vals = [rget(r, c) for r in pool]
        order = [refs[c]] if c in refs and refs[c] in vals else []
        order += sorted((v for v in dict.fromkeys(vals) if v not in order),
                        key=lambda v: -vals.count(v))
        for v in order:
            ids = {id(r) for r in pool if rget(r, c) == v} | ({id(r) for r in ctrl} if own else set())
            sub = [r for r in recs if id(r) in ids]
            if finish(sub):
                if len(sub) < len(recs):
                    held[c] = v
                recs = sub
                break
        else:
            pools.append(c)
    recs = finish(recs)
    groups = {}
    for r in recs:
        groups.setdefault(tuple(rget(r, c) for c in cols), []).append(r)
    pools = [c for c in pools if any(len(_levels(g, c)) > 1 for g in groups.values())]
    return {"cols": cols, "records": recs, "n": len(recs), "total": len(records),
            "pool_refs": {c: refs[c] for c in pools if c in refs},
            "groups": {k: len(g) for k, g in groups.items()}, "held": held, "pools": pools,
            "differs": [c for c in differs if len(_levels(recs, c)) > 1],
            "refs": {c: refs[c] for c in cols if c in refs and refs[c] in _levels(recs, c)}}


def scope_note(scope, roles=None) -> str:
    """Title text for what a scope holds fixed / pools: 'only: 300, no 10uM-eipa'."""
    parts = []
    if scope["held"]:
        parts.append("only: " + ", ".join(
            f"{col_label(c)} {value_label(c, v, roles)}" if (roles or {}).get(c, {}).get("role")
            != "boolean" else value_label(c, v, roles) for c, v in scope["held"].items()))
    if scope["pools"]:
        parts.append("pools different " + ", ".join(col_label(c) for c in scope["pools"]))
    if scope["differs"]:
        parts.append("groups also differ in " + ", ".join(col_label(c) for c in scope["differs"]))
    return "; ".join(parts)


def _level_order(records, col, roles, refs) -> list:
    """Values of `col` with its control first, then in role order."""
    vals = group_order(records, col, roles)
    ref = refs.get(col)
    return [ref] + [v for v in vals if v != ref] if ref in vals else vals


def split_comparison(scope, roles=None, *, max_samples=MAX_BOX_SAMPLES) -> list:
    """The box plots of one comparison: [{records, collapse}]. Up to `max_samples` samples -> one
    plot, a box per sample. More -> split by one of the compared columns, its control repeated on
    every plot, if that gets EVERY plot to max_samples (the column giving fewest plots). Otherwise
    a single plot with one box per condition (collapse=True). Never split by time or run order."""
    recs = scope["records"]
    if len(recs) <= max_samples:
        return [{"records": recs, "collapse": False}]
    best = None
    for c in scope["cols"]:
        levels = _level_order(recs, c, roles, scope["refs"])
        count = {v: sum(rget(r, c) == v for r in recs) for v in levels}
        base = levels[:1] if c in scope["refs"] else []
        chunks = [[]]
        for v in levels[len(base):]:
            if chunks[-1] and sum(count[x] for x in base + chunks[-1] + [v]) > max_samples:
                chunks.append([])
            chunks[-1].append(v)
        if any(sum(count[x] for x in base + ch) > max_samples or len(base + ch) < 2
               for ch in chunks) and not (len(scope["cols"]) == 2 and all(
                   sum(count[x] for x in base + ch) <= max_samples for ch in chunks)):
            continue
        if best is None or len(chunks) < len(best):
            best = [{"records": [r for r in recs if rget(r, c) in base + ch], "collapse": False}
                    for ch in chunks]
    return best or [{"records": recs, "collapse": True}]


def suggest_comparisons(records, roles=None, *, references=None,
                        max_samples=MAX_BOX_SAMPLES) -> dict:
    """Candidate box-plot comparisons for the user to pick from: {single: [...], cross: [...]},
    each a scope_comparison + `plots` (number of box plots) and `collapse`. Best first:
    comparisons that don't pool a finer column, then the most samples."""
    roles = roles or infer_roles(records)
    design = design_columns(records, roles, references=references)
    out = {"single": [], "cross": []}
    for k, name in ((1, "single"), (2, "cross")):
        for cols in itertools.combinations(design["use"], k):
            if k == 2 and (cols in design["determines"] or cols[::-1] in design["determines"]):
                continue
            s = scope_comparison(records, cols, roles, design=design)
            if s["n"] == 0:
                continue
            plots = split_comparison(s, roles, max_samples=max_samples)
            out[name].append(dict(s, plots=len(plots), collapse=plots[0]["collapse"]))
        out[name].sort(key=lambda s: (len(s["pools"]), -s["n"]))
    return out


def _axes_of(scope) -> tuple:
    """(outer, effect) columns of a comparison: a cross is drawn and tested as `effect` (the column
    with fewer levels, e.g. drug) within each level of `outer`. A single column has no outer."""
    if len(scope["cols"]) == 1:
        return None, scope["cols"][0]
    a, b = scope["cols"]
    na, nb = len(_levels(scope["records"], a)), len(_levels(scope["records"], b))
    return (a, b) if na >= nb else (b, a)


def _file_tag(cols) -> str:
    return re.sub(r'[\\/:*?"<>|\s]+', "-", "-x-".join(map(str, cols)))


def comparison_plot(records, prop, ylabel, datatype, fig_dir, *, scope, roles=None, kind="box",
                    max_samples=MAX_BOX_SAMPLES) -> None:
    """Box (or ridge) plots of one scoped comparison (scope_comparison), split by
    split_comparison. Single column: colored by group, control first. Cross: grouped by the outer
    column (bold labels), colored by the effect column. One box per sample ('#k' = k-th sample of
    its group in metadata order; in a pooled group, the value of the pooled column), or, when the plot can't get to `max_samples` samples, one box per
    condition over its pooled cells with each sample's median as a dot. `records` is unused (the
    scope holds them). File: {datatype}_{prop}_{kind}_by_{cols}[_p<k>of<n>].png"""
    roles = roles or infer_roles(scope["records"])
    outer, effect = _axes_of(scope)
    colors = color_map_for(scope["records"], effect, roles)

    def _pool_text(r):                       # what tells the samples of a pooled group apart
        return ", ".join(value_label(c, rget(r, c), roles) for c in scope["pools"]
                         if rget(r, c) not in (None, scope["pool_refs"].get(c)))
    plots = split_comparison(scope, roles, max_samples=max_samples)
    for k, plot in enumerate(plots, 1):
        recs = _with_prop(plot["records"], prop)
        conds = []                                             # (outer value, effect value, records)
        for o in (_level_order(recs, outer, roles, scope["refs"]) if outer else [None]):
            for e in _level_order(recs, effect, roles, scope["refs"]):
                rs = [r for r in recs if rget(r, effect) == e and (not outer or rget(r, outer) == o)]
                if rs:
                    conds.append((o, e, rs))
        if not conds:
            continue
        arrays, labels, cols, keys, dots = [], [], [], [], []
        for o, e, rs in conds:
            name = value_label(effect, e, roles)
            rows = [(np.concatenate([r["props"][prop] for r in rs]),
                     f"{name}\n({len(rs)} sample{'s' * (len(rs) > 1)})")] if plot["collapse"] else [
                (r["props"][prop], name + (f" · {which}" if (which := _pool_text(r)) else
                                           f" #{i}" if len(rs) > 1 else ""))
                for i, r in enumerate(rs, 1)]
            for a, lab in rows:
                arrays.append(a)
                labels.append(lab if kind == "box" or not outer
                              else f"{value_label(outer, o, roles)} | {lab}")
                cols.append(colors.get(e, FALLBACK_COLOR))
                keys.append(o)
            dots.append([np.median(r["props"][prop]) for r in rs])
        if kind == "box":
            fig, ax = plt.subplots(figsize=box_figsize(len(arrays), min_w=7.0))
            draw_boxes(ax, arrays, labels, cols, ylabel, sep_keys=keys if outer else None,
                       sep_label_fn=(lambda v: value_label(outer, v, roles)) if outer else None)
            if plot["collapse"]:
                for i, meds in enumerate(dots):
                    ax.scatter(i + np.linspace(-0.2, 0.2, len(meds)) if len(meds) > 1 else [i],
                               meds, s=30, color="white", edgecolor="black", linewidths=1, zorder=6)
        else:
            fig, ax = plt.subplots(figsize=ridge_figsize(len(arrays)))
            draw_ridge(ax, arrays, labels, cols, ylabel)
        fsuf, tsuf = _page_tag(k, len(plots))
        title = f"{datatype} {prop} — by {' × '.join(col_label(c) for c in scope['cols'])}{tsuf}"
        sub = [scope_note(scope, roles)] if scope_note(scope, roles) else []
        if plot["collapse"]:
            sub.append("one box per condition (all its cells)"
                       + ("; dots = sample medians" if kind == "box" else ""))
        ax.set_title("\n".join([title, *sub]), fontsize=10)
        _save(fig, f"{datatype}_{prop}_{kind}_by_{_file_tag(scope['cols'])}{fsuf}.png", fig_dir)


# ---------------------------------------------------------------------------
# Grid search: two columns varied jointly -> heatmap of per-sample means
# ---------------------------------------------------------------------------
def detect_grids(records, roles=None, *, references=None, min_coverage=0.75, exclude=()) -> tuple:
    """(grids, skipped): the column pairs that get a heatmap, and [(cols, why not)] for crossed
    pairs that don't. After design_columns drops redundant columns and scope_comparison holds the
    others at control, a pair qualifies when, on its really crossed levels:
    1. it is at least 3 x 2 (a 2 x 2 is clearer as a box plot);
    2. >= `min_coverage` of the blocks have a sample;
    3. blocks are clean: samples sharing a block have the same value in every other condition
       column (time and replicate aside).
    Time columns are never an axis. Grids: scope_comparison dicts with cols = (x, y), x the longer
    axis, + shape, filled, coverage, repeats {(xv, yv): n}; best first."""
    roles = roles or infer_roles(records)
    design = design_columns(records, roles, references=references)
    grids, skipped = [], []
    for a, b in itertools.combinations([c for c in design["use"] if c not in exclude], 2):
        if (a, b) in design["determines"] or (b, a) in design["determines"]:
            continue
        s = scope_comparison(records, (a, b), roles, design=design, keep_control=False)
        if not s["n"]:
            continue
        na, nb = len(_levels(s["records"], a)), len(_levels(s["records"], b))
        cov = len(s["groups"]) / (na * nb)
        if max(na, nb) < 3:
            skipped.append(((a, b), "only 2 × 2"))
        elif s["pools"]:
            skipped.append(((a, b), "blocks mix different " + ", ".join(s["pools"])))
        elif cov < min_coverage:
            skipped.append(((a, b), f"only {cov:.0%} of blocks have a sample"))
        else:
            if nb > na:
                s = dict(s, cols=(b, a), groups={k[::-1]: n for k, n in s["groups"].items()})
                na, nb = nb, na
            grids.append(dict(s, shape=(na, nb), filled=len(s["groups"]), coverage=cov,
                              repeats={k: n for k, n in s["groups"].items() if n > 1}))
    return sorted(grids, key=lambda s: (-s["coverage"], -s["filled"])), skipped


def suggest_grids(records, roles=None, **kw) -> list:
    """The grids detect_grids finds (see there for the rule)."""
    return detect_grids(records, roles, **kw)[0]


def _grid_tick(col, value, roles) -> str:
    """Heatmap axis tick: numeric ordered values compactly ('0.0625', '0' not '0.0')."""
    if roles.get(col, {}).get("role") == "ordered":
        try:
            return f"{float(value):g}"
        except (TypeError, ValueError):
            pass
    return value_label(col, value, roles)


def _wrap_label(label, width=14) -> str:
    """Break a long sample/annotation label onto lines at '_', ' ', '-' or '|' so it fits a cell."""
    parts = re.split(r"(?<=[_\s|-])", str(label))
    lines, cur = [], ""
    for p in parts:
        if cur and len(cur) + len(p) > width:
            lines.append(cur)
            cur = ""
        cur += p
    return "\n".join(lines + [cur]).strip()


def _grid_fmt(values) -> str:
    """Enough decimals to resolve the spread of the plotted values (density ~4, mass/vol ~0-1)."""
    v = np.asarray([x for x in values if np.isfinite(x)], float)
    spread = np.ptp(v) if v.size > 1 else (abs(v[0]) if v.size else 1.0)
    dec = int(np.clip(np.ceil(-np.log10(spread)) + 2, 0, 6)) if spread > 0 else 2
    return f"{{:.{dec}f}}"


def _ink_on(rgba) -> str:
    r, g, b, _ = rgba
    return "white" if 0.299 * r + 0.587 * g + 0.114 * b < 0.5 else "black"


def _stars(p) -> str:
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""


def heatmap_stats(cell, stats, cols) -> dict:
    """Each heatmap block against its control block. `cell`: {(xv, yv): [one value per sample]}
    (the values the heatmap averages). `stats`: {"axis": col, "ref": value} = compare with the
    block at that value of `col` in the same row / column, or {"cell": (xv, yv)} = one control block
    for the whole grid. Welch's t-test on the (log) per-sample values, >= 2 samples on both sides,
    BH-adjusted across every block tested in this heatmap. Returns {(xv, yv): {is_ref, ref, p,
    p_adj, why}}; p_adj is NaN and `why` says why when a block could not be tested."""
    out = {}
    for key in cell:
        if "cell" in stats:
            ref = tuple(stats["cell"])
        else:
            i = cols.index(stats["axis"])
            ref = tuple(stats["ref"] if j == i else v for j, v in enumerate(key))
        row = {"is_ref": key == ref, "ref": ref, "p": np.nan, "p_adj": np.nan, "why": ""}
        if key != ref:
            n, nr = len(cell[key]), len(cell.get(ref, []))
            if nr == 0:
                row["why"] = "no control"
            elif n < 2 or nr < 2:
                row["why"] = "n=1" if n < 2 else "control n=1"
            else:
                row["p"], test = _welch_p(cell[key], cell[ref])
                row["why"] = "" if np.isfinite(row["p"]) else test
        out[key] = row
    for key, q in zip(out, _bh([row["p"] for row in out.values()])):
        out[key]["p_adj"] = q
    return out


def grid_heatmap(records, prop, label, datatype, fig_dir, *, cols, roles=None, agg="mean",
                 individual=True, stats=None, note=None, cmap="viridis", fmt=None,
                 show_repeats=None) -> None:
    """Heatmap over two crossed columns, cols[0] on x and cols[1] on y, as two figures on one color
    scale. 1. Averaged: each sample is reduced to one number (agg='mean' of its cells, or
    'median') and a block shows the mean of its samples, each counting equally, with their number
    n. Missing combinations are grey. 2. Individual (default, skipped when every block has one
    sample): the same grid with each block divided into one tile per sample, in metadata order.
    stats: compare blocks with a control (heatmap_stats). Significant blocks get a bold outline and
    * / ** / *** (BH-adjusted p < 0.05 / 0.01 / 0.001), controls 'ref', tested but not significant
    'ns', and blocks that can't be tested say 'not tested' and why. Table:
    <fig_dir>/stats/{datatype}_{prop}_heatmap_{colX}-x-{colY}.csv.
    Pass the records of a detect_grids grid (already scoped); `note` goes in the title.
    show_repeats: retired (the individual figure replaced its side panel), ignored.
    Files: {datatype}_{prop}_heatmap_{colX}-x-{colY}.png, ..._samples.png"""
    x_col, y_col = cols
    recs = [r for r in _with_prop(records, prop)
            if rget(r, x_col) is not None and rget(r, y_col) is not None]
    if not recs:
        return
    roles = roles or infer_roles(records)
    stat = {"mean": np.mean, "median": np.median}[agg]
    xs, ys = group_order(recs, x_col, roles), group_order(recs, y_col, roles)
    if stats:
        if "cell" in stats:
            stats = {"cell": (_match_value(recs, x_col, stats["cell"][0]),
                              _match_value(recs, y_col, stats["cell"][1]))}
        else:
            stats = dict(stats, ref=_match_value(recs, stats["axis"], stats["ref"]))
        # controls first on their axis
        first = dict(zip(cols, stats["cell"])) if "cell" in stats else {stats["axis"]: stats["ref"]}
        xs = [v for v in xs if v == first.get(x_col)] + [v for v in xs if v != first.get(x_col)]
        ys = [v for v in ys if v == first.get(y_col)] + [v for v in ys if v != first.get(y_col)]
    cell = {}                                       # (xv, yv) -> [one value per sample]
    for r in recs:
        cell.setdefault((rget(r, x_col), rget(r, y_col)), []).append(float(stat(r["props"][prop])))
    values = np.concatenate([np.asarray(v) for v in cell.values()])
    vmin, vmax = values.min(), values.max()
    if vmin == vmax:
        vmin, vmax = vmin - 0.5, vmax + 0.5
    fmt = fmt or _grid_fmt(values)
    cm, norm = plt.get_cmap(cmap), plt.Normalize(vmin, vmax)
    tests = heatmap_stats(cell, stats, cols) if stats else {}
    tag = f"{datatype}_{prop}_heatmap_{_file_tag(cols)}"
    if tests:
        d = Path(fig_dir) / "stats"
        d.mkdir(parents=True, exist_ok=True)
        pd.DataFrame([{x_col: k[0], y_col: k[1], "n_samples": len(cell[k]),
                       f"{agg}_of_samples": np.mean(cell[k]), "control": " | ".join(map(str, t["ref"])),
                       "is_control": t["is_ref"], "p": t["p"], "p_adj_BH": t["p_adj"],
                       "not_tested": t["why"]} for k, t in tests.items()]
                     ).to_csv(d / f"{tag}.csv", index=False)

    most = max(map(len, cell.values()))
    for kind in ("mean", "samples") if individual and most > 1 else ("mean",):
        # tiles per block: a common layout, wide enough for a printed value in each
        tc = min(most, 4) if kind == "samples" else 1
        tr = int(np.ceil(most / tc)) if kind == "samples" else 1
        fig, ax = plt.subplots(figsize=(max(6.5, len(xs) * max(1.7, 0.62 * tc) + 2.6),
                                        max(4.0, len(ys) * max(1.15, 0.42 * tr) + 2.0)))
        for i, yv in enumerate(ys):
            for j, xv in enumerate(xs):
                vals = cell.get((xv, yv))
                x0, y0 = j - 0.5, i - 0.5
                if vals is None:
                    ax.add_patch(Rectangle((x0, y0), 1, 1, facecolor="#e6e6e6", edgecolor="white"))
                    continue
                if kind == "samples":
                    nc = min(len(vals), tc)
                    nr = int(np.ceil(len(vals) / nc))
                    for k, v in enumerate(vals):
                        ri, ci = divmod(k, nc)
                        in_row = nc if ri < nr - 1 else len(vals) - nc * (nr - 1)
                        w, h = 1 / in_row, 1 / nr
                        c = cm(norm(v))
                        ax.add_patch(Rectangle((x0 + ci * w, y0 + ri * h), w, h, facecolor=c,
                                               edgecolor="white", lw=0.6))
                        ax.text(x0 + (ci + 0.5) * w, y0 + (ri + 0.5) * h, fmt.format(v), ha="center",
                                va="center", fontsize=8, color=_ink_on(c))
                    ax.add_patch(Rectangle((x0, y0), 1, 1, fill=False, edgecolor="white", lw=4))
                    continue
                v = np.mean(vals)
                c = cm(norm(v))
                ax.add_patch(Rectangle((x0, y0), 1, 1, facecolor=c, edgecolor="white", lw=2))
                t = tests.get((xv, yv))
                mark = ""
                if t:
                    mark = ("ref" if t["is_ref"] else f"not tested\n({t['why']})" if t["why"]
                            else _stars(t["p_adj"]) or "ns")
                    if _stars(t["p_adj"]) and not t["is_ref"]:
                        for lw, col in ((6, "black"), (2, "white")):
                            ax.add_patch(Rectangle((x0 + 0.04, y0 + 0.04), 0.92, 0.92, fill=False,
                                                   edgecolor=col, lw=lw, zorder=4))
                star = mark.startswith("*")
                ink = _ink_on(c)
                ax.text(j, i - (0.22 if mark else 0.1), fmt.format(v), ha="center", va="center",
                        fontsize=11, color=ink)
                ax.text(j, i + (0.0 if mark else 0.18), f"n={len(vals)}", ha="center", va="center",
                        fontsize=8, color=ink)
                if mark:
                    ax.text(j, i + 0.26, mark, ha="center", va="center", color=ink,
                            fontsize=16 if star else 8, fontweight="bold" if star else None)
        ax.set_xlim(-0.5, len(xs) - 0.5)
        ax.set_ylim(len(ys) - 0.5, -0.5)
        for s in ax.spines.values():
            s.set_visible(False)
        ax.tick_params(length=0)
        ax.set_xticks(range(len(xs)), [_wrap_label(_grid_tick(x_col, v, roles), 16) for v in xs])
        ax.set_yticks(range(len(ys)), [_wrap_label(_grid_tick(y_col, v, roles), 16) for v in ys])
        ax.set_xlabel(col_label(x_col))
        ax.set_ylabel(col_label(y_col))
        fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cm), ax=ax, label=label, fraction=0.05,
                     pad=0.03)
        what = (f"{agg} of each sample, one tile per sample (metadata order)" if kind == "samples"
                else f"mean of sample {agg}s; n = samples")
        lines = [f"{datatype} {prop} — {col_label(x_col)} × {col_label(y_col)}: {what}"]
        if note:
            lines.append(note)
        if tests and kind == "mean":
            vs = (" | ".join(_grid_tick(c, v, roles) for c, v in zip(cols, stats["cell"]))
                  if "cell" in stats else f"{_grid_tick(stats['axis'], stats['ref'], roles)} "
                  f"in the same {'row' if stats['axis'] == x_col else 'column'}")
            lines.append(f"outlined: differs from {vs} (Welch t on sample {agg}s, BH-adj. "
                         f"* p<0.05, ** p<0.01, *** p<0.001)")
        ax.set_title("\n".join(lines), fontsize=9)
        _save(fig, f"{tag}{'_samples' if kind == 'samples' else ''}.png", fig_dir)


# ---------------------------------------------------------------------------
# Statistics vs a reference (control) group — replicate-aware
# ---------------------------------------------------------------------------
# The unit of replication is the SAMPLE, not the cell: with thousands of cells any cell-level test
# is "significant". So each sample is reduced to its quantiles (median etc.), a group's value is
# the mean of its samples' values, and uncertainty comes from a hierarchical bootstrap (resample
# samples, and cells within each sample). Comparisons are made WITHIN strata: any other annotation
# column genuinely crossed with the grouping column (e.g. media when every drug was tested in every
# medium) splits the comparison, so a group is only compared to the reference at the same stratum.
# Time is never a stratum: plots and comparisons are only sliced by condition columns.
_STAT_ROLES = ("boolean", "categorical", "ordered")
STAT_QUANTILES = np.round(np.linspace(0.1, 0.9, 9), 2)   # deciles 10..90 (index 4 = median)
_MEDIAN_I = 4
_BOOT_CACHE = {}
_CONTROL_HINT = re.compile(r"(?i)(dmso|ctrl|control|vehicle|untreated|untx|mock|no[-_ ]?drug|"
                           r"^none$|^wt$|wild[-_ ]?type|^naive$|^baseline$|^pbs$)")
_STATS_CAPTION = ("vs {ref}: % change in median [95% CI] · Cliff's δ · BH-adj. Welch p "
                  "(per-sample medians)")
_scipy_warned = False


def suggest_references(records, roles=None, cols=None) -> dict:
    """A GUESS at the reference (control) value of each grouping column, for the user to confirm
    into the driver's REFERENCES — never applied automatically. boolean → the falsey value;
    ordered → the lowest value (e.g. dose 0); an osmolarity column → its
    one iso-osmotic value (280-320); categorical → a value named like a control (dmso,
    control, ctrl, vehicle, untreated, mock, wt, …), else None (ask the user)."""
    roles = roles or infer_roles(records)
    cols = cols if cols is not None else [c for c, i in roles.items()
                                         if i["role"] in ("boolean", "categorical", "ordered")]
    out = {}
    for c in cols:
        info = roles.get(c) or _role_for(records, c, roles)
        vals = group_order(records, c, roles)
        if len(vals) < 2:
            continue
        iso = [v for v in vals if (f := _to_floats([v])) and 280 <= f[0] <= 320] \
            if re.search(r"(?i)osmol|mosm", c) else []
        if len(iso) == 1:                        # osmolarity: the iso-osmotic level, not the lowest
            out[c] = iso[0]
        elif info["role"] in ("boolean", "ordered"):
            out[c] = vals[0]
        else:
            out[c] = next((v for v in vals if _CONTROL_HINT.search(str(v))), None)
    return out


def _match_value(records, col, value):
    """The value of `col` present in `records` that `value` names (exact, numeric or
    case-insensitive match), so REFERENCES={"dose_uM": 0} finds 0.0 and "No" finds "no"."""
    present = group_order(records, col)
    for v in present:
        if v == value:
            return v
    for v in present:
        try:
            if float(v) == float(value):
                return v
        except (TypeError, ValueError):
            pass
        if str(v).strip().lower() == str(value).strip().lower():
            return v
    raise ValueError(f"reference {value!r} is not a value of '{col}' (values: {present})")


def strata_cols(records, group_col, roles=None) -> list:
    """Other annotation columns (boolean / categorical / ordered, never time) genuinely CROSSED with
    `group_col` — more distinct (group, value) combos than either has levels — so a fair
    comparison holds them fixed. A column nested in / confounded with `group_col` (e.g. a dose
    that only the drug samples have) or constant is not a stratum."""
    roles = roles or infer_roles(records)
    out = []
    for c, info in roles.items():
        if c == group_col or info["role"] not in _STAT_ROLES:
            continue
        pairs = {(rget(r, group_col), rget(r, c)) for r in records
                 if rget(r, group_col) is not None and rget(r, c) is not None}
        ng, nc = len({a for a, _ in pairs}), len({b for _, b in pairs})
        if nc >= 2 and len(pairs) > max(ng, nc):
            out.append(c)
    return out


def _stratum_label(key, scols, roles) -> str:
    return " | ".join(value_label(c, v, roles) for c, v in zip(scols, key)) if scols else "all"


def _positions(recs, group_col, scols, roles, ref=None) -> list:
    """[(stratum_key, group_value, [records])] in plotting order: strata in role order, and
    within each stratum the reference first, then the groups in role order."""
    pos = {}
    for r in sort_records(recs, list(scols) + [group_col], roles):
        pos.setdefault(tuple(rget(r, c) for c in scols), {}).setdefault(
            rget(r, group_col), []).append(r)
    out = []
    for key, groups in pos.items():
        order = list(groups)
        if ref is not None and ref in groups:
            order = [ref] + [g for g in order if g != ref]
        out += [(key, g, groups[g]) for g in order]
    return out


def _sample_boot(sample, prop, a, n_boot, seed):
    """(point quantiles, (n_boot, nq) bootstrap quantiles) of one sample's cells, cached so the
    several stats figures of a run share one bootstrap per (sample, prop)."""
    key = (sample, prop, a.size, float(np.sum(a)), n_boot, seed)
    if key not in _BOOT_CACHE:
        rng = np.random.default_rng([seed, a.size, zlib.crc32(f"{sample}|{prop}".encode())])
        boots = np.empty((n_boot, STAT_QUANTILES.size))
        chunk = max(1, min(n_boot, 2_000_000 // max(a.size, 1)))
        for s0 in range(0, n_boot, chunk):
            k = min(chunk, n_boot - s0)
            idx = rng.integers(0, a.size, (k, a.size))
            boots[s0:s0 + k] = np.quantile(a[idx], STAT_QUANTILES, axis=1).T
        _BOOT_CACHE[key] = (np.quantile(a, STAT_QUANTILES), boots)
    return _BOOT_CACHE[key]


def cliffs_delta(x, y) -> float:
    """Cliff's delta P(X > Y) − P(X < Y) between two cell populations, in O(n log n). −1..1;
    |δ| ≈ 0.15 small, 0.33 medium, 0.47 large."""
    x, y = np.asarray(x, float), np.sort(np.asarray(y, float))
    if not x.size or not y.size:
        return np.nan
    less = np.searchsorted(y, x, "left").sum()              # pairs with y < x
    greater = (y.size - np.searchsorted(y, x, "right")).sum()   # pairs with y > x
    return float((less - greater) / (x.size * y.size))


def _bh(p) -> np.ndarray:
    """Benjamini–Hochberg adjusted p-values (NaNs pass through)."""
    p = np.asarray(p, float)
    out = np.full(p.size, np.nan)
    ok = np.flatnonzero(np.isfinite(p))
    if ok.size:
        order = ok[np.argsort(p[ok])]
        ranked = p[order] * ok.size / np.arange(1, ok.size + 1)
        out[order] = np.minimum(1, np.minimum.accumulate(ranked[::-1])[::-1])
    return out


def _welch_p(a, b):
    """(p, test name) of Welch's t-test between two sets of per-sample medians — on their logs
    when all are positive (fold changes are ratios). NaN when either side has < 2 samples."""
    global _scipy_warned
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.size < 2 or b.size < 2:
        return np.nan, "n/a (<2 samples per side)"
    try:
        from scipy.stats import ttest_ind
    except ImportError:
        if not _scipy_warned:
            print("  WARNING: scipy not installed — p-values skipped (conda install scipy)")
            _scipy_warned = True
        return np.nan, "n/a (no scipy)"
    log = bool((a > 0).all() and (b > 0).all())
    if log:
        a, b = np.log(a), np.log(b)
    if np.ptp(a) == 0 and np.ptp(b) == 0:
        return np.nan, "n/a (no variance)"
    p = float(ttest_ind(a, b, equal_var=False).pvalue)
    return p, "Welch t on log per-sample medians" if log else "Welch t on per-sample medians"


def compare_to_reference(records, prop, group_col, reference, *, roles=None, strata="auto",
                         n_boot=500, seed=0) -> dict:
    """Replicate-aware comparison of every value of `group_col` with the `reference` value, within
    each stratum (strata="auto" → strata_cols; () → pool everything; or a list of columns).

    Per (stratum, group): each sample → its deciles; the group's median = mean of its samples'
    medians; 95% CIs from a hierarchical bootstrap (`n_boot` draws: resample samples, then cells
    within each sample — with one sample the CI reflects cell sampling only). Against the
    reference in the same stratum: % change in median [CI], decile shifts [CI] (quantile_shift),
    Cliff's delta on the pooled cells (effect size), and Welch's t-test on the per-sample (log)
    medians (needs >= 2 samples on each side), BH-adjusted across every comparison in the call.
    Strata without a reference sample are skipped (listed in 'skipped').
    Returns {rows, strata_cols, reference, skipped, quantiles}; stats_table(result) → DataFrame."""
    recs = [r for r in _with_prop(records, prop) if rget(r, group_col) is not None]
    if not recs:
        return {"rows": [], "strata_cols": [], "reference": reference, "skipped": [],
                "quantiles": STAT_QUANTILES}
    roles = roles or infer_roles(records)
    ref = _match_value(recs, group_col, reference)
    scols = strata_cols(recs, group_col, roles) if strata == "auto" else list(strata or ())
    rng = np.random.default_rng(seed)

    by_key = {}
    for key, g, rs in _positions(recs, group_col, scols, roles, ref):
        by_key.setdefault(key, []).append((g, rs))
    rows, skipped = [], []
    for key, groups in by_key.items():
        label = _stratum_label(key, scols, roles)
        if groups[0][0] != ref:
            skipped.append(label)
            continue
        summ = {}
        for g, rs in groups:
            arrs = [np.asarray(r["props"][prop], float) for r in rs]
            pts, boots = zip(*(_sample_boot(r["sample"], prop, a, n_boot, seed)
                               for r, a in zip(rs, arrs)))
            stack = np.stack(boots)                                    # (m, B, nq)
            m = len(rs)
            pick = rng.integers(0, m, (n_boot, m))
            gboot = stack[pick, np.arange(n_boot)[:, None], :].mean(axis=1)   # (B, nq)
            meds = np.array([q[_MEDIAN_I] for q in pts])
            summ[g] = dict(samples=[r["sample"] for r in rs], medians=meds,
                           q=np.mean(pts, axis=0), boot=gboot, cells=np.concatenate(arrs),
                           cv=np.nanmean([_spread(a, "cv") for a in arrs]))
        R = summ[ref]
        for g, _ in groups:
            S = summ[g]
            row = {"prop": prop, "group_col": group_col, "stratum": label, "group": g,
                   "reference": ref, "is_ref": g == ref, "n_samples": len(S["samples"]),
                   "n_cells": int(S["cells"].size), "median": float(S["q"][_MEDIAN_I]),
                   "sd_between_samples": float(np.std(S["medians"], ddof=1))
                   if S["medians"].size > 1 else np.nan,
                   "cv_cells_pct": float(S["cv"]),
                   "samples": "; ".join(map(str, S["samples"])),
                   "_key": key, "_medians": S["medians"]}
            if g != ref:
                ratio = S["boot"][:, _MEDIAN_I] / R["boot"][:, _MEDIAN_I]
                shift = S["boot"] - R["boot"]
                p, test = _welch_p(S["medians"], R["medians"])
                row.update({
                    "pct_change": (S["q"][_MEDIAN_I] / R["q"][_MEDIAN_I] - 1) * 100,
                    "pct_lo": (np.percentile(ratio, 2.5) - 1) * 100,
                    "pct_hi": (np.percentile(ratio, 97.5) - 1) * 100,
                    "cliffs_delta": cliffs_delta(S["cells"], R["cells"]),
                    "p": p, "test": test,
                    "_shift": S["q"] - R["q"],
                    "_shift_lo": np.percentile(shift, 2.5, axis=0),
                    "_shift_hi": np.percentile(shift, 97.5, axis=0)})
            rows.append(row)
    cmp_rows = [r for r in rows if not r["is_ref"]]
    for r, q in zip(cmp_rows, _bh([r["p"] for r in cmp_rows])):
        r["p_adj"] = q
    if skipped:
        print(f"  compare_to_reference({prop}, {group_col}): no '{ref}' sample in stratum "
              f"{', '.join(skipped)} — not compared there")
    return {"rows": rows, "strata_cols": scols, "reference": ref, "skipped": skipped,
            "quantiles": STAT_QUANTILES}


def stats_table(result) -> pd.DataFrame:
    """compare_to_reference output as a flat DataFrame (internal arrays dropped)."""
    cols = ["prop", "group_col", "stratum", "group", "reference", "is_ref", "n_samples", "n_cells",
            "median", "sd_between_samples", "cv_cells_pct", "pct_change", "pct_lo", "pct_hi",
            "cliffs_delta", "p", "p_adj", "test", "samples"]
    return pd.DataFrame([{c: r.get(c) for c in cols} for r in result["rows"]], columns=cols)


def _pct(v) -> str:
    if v is None or not np.isfinite(v):
        return "n/a"
    return f"{v:+.1f}" if abs(v) >= 1 else f"{v:+.2f}"


def _fmt_p(p) -> str:
    if p is None or not np.isfinite(p):
        return "p n/a"
    return "p<0.001" if p < 0.001 else f"p={p:.2g}"


def _stat_text(row) -> str:
    if row is None:
        return ""
    if row["is_ref"]:
        return "ref"
    return (f"{_pct(row['pct_change'])}%\n[{_pct(row['pct_lo'])}, {_pct(row['pct_hi'])}]\n"
            f"δ={row['cliffs_delta']:+.2f}\n{_fmt_p(row.get('p_adj'))}")


def _annotate_stats(ax, at: dict) -> None:
    """Write each comparison's stats text at the top of the axes, centered on x (a {x: row} map),
    after adding headroom so it sits above the data."""
    y0, y1 = ax.get_ylim()
    ax.set_ylim(y0, y1 + (y1 - y0) * 0.32)
    trans = blended_transform_factory(ax.transData, ax.transAxes)
    for x, row in at.items():
        txt = _stat_text(row)
        if txt:
            ax.text(x, 0.985, txt, transform=trans, ha="center", va="top", fontsize=FS_N,
                    color="black" if txt != "ref" else _N_COLOR, linespacing=1.1)


def _stats_path(fig_dir, datatype, prop, group_col) -> Path:
    d = Path(fig_dir) / "stats"
    d.mkdir(parents=True, exist_ok=True)
    return d / f"{datatype}_{prop}_stats_by_{group_col}.csv"


def replicate_summary(records, prop, ylabel, datatype, fig_dir, *, group_col, roles=None,
                      reference=None, strata="auto", colors=None, max_cells=400, n_boot=500,
                      seed=0,
                      name=None, note=None) -> None:
    """Replicate-aware comparison across `group_col`: one position per (stratum, group) — see
    strata_cols — with every sample's median as a dot, the mean ± SD of those medians as a black
    bar, and a faint cloud of up to `max_cells` cells per sample behind. With `reference` (the
    control value of group_col), each group is annotated with its comparison to the reference in
    the same stratum (compare_to_reference) and the stats table is written to
    <fig_dir>/stats/{datatype}_{prop}_stats_by_{group_col}.csv. Strata are the bold labels under
    the axis; ticks show only the group value and its sample count.
    File: {datatype}_{prop}_repsummary_by_{group_col}.png `name`: replaces group_col in the
    file names; `note`: extra title text (what a scoped comparison holds fixed)."""
    note_txt = f" — {note}" if note else ""
    recs = [r for r in _with_prop(records, prop) if rget(r, group_col) is not None]
    if not recs:
        return
    roles = roles or infer_roles(records)
    colors = colors or color_map_for(records, group_col, roles)
    res, ref = None, None
    if reference is not None:
        res = compare_to_reference(recs, prop, group_col, reference, roles=roles, strata=strata,
                                   n_boot=n_boot, seed=seed)
        scols, ref = res["strata_cols"], res["reference"]
        stats_table(res).to_csv(_stats_path(fig_dir, datatype, prop, name or group_col), index=False)
    else:
        scols = strata_cols(recs, group_col, roles) if strata == "auto" else list(strata or ())
    positions = _positions(recs, group_col, scols, roles, ref)
    row_at = {(row["_key"], row["group"]): row for row in res["rows"]} if res else {}
    rng = np.random.default_rng(seed)

    fig, ax = plt.subplots(figsize=(max(5, 0.95 * len(positions) + 1.5), 5.5))
    for i, (key, g, rs) in enumerate(positions):
        c = colors.get(g, FALLBACK_COLOR)
        meds = []
        for r in rs:
            a = np.asarray(r["props"][prop], float)
            shown = a if a.size <= max_cells else rng.choice(a, max_cells, replace=False)
            ax.scatter(i + rng.uniform(-0.28, 0.28, shown.size), shown, color=c, alpha=0.08,
                       s=4, linewidths=0, zorder=1, rasterized=True)
            meds.append(np.median(a))
        meds = np.asarray(meds)
        xs = i + (np.linspace(-0.12, 0.12, meds.size) if meds.size > 1 else np.zeros(1))
        ax.scatter(xs, meds, s=38, color=c, edgecolor="black", linewidths=0.8, zorder=4)
        ax.hlines(meds.mean(), i - 0.3, i + 0.3, color="black", lw=2, zorder=5)
        if meds.size > 1:
            ax.errorbar(i, meds.mean(), yerr=np.std(meds, ddof=1), color="black", capsize=5,
                        lw=1.2, zorder=5)
    ax.set_xticks(range(len(positions)))
    ax.set_xticklabels([f"{value_label(group_col, g, roles)} (n={len(rs)})"
                        for _, g, rs in positions], fontsize=FS_TICK, rotation=45, ha="right")
    ax.set_xlim(-0.5, len(positions) - 0.5)
    ax.set_ylabel(ylabel)
    if scols:
        keys = [k for k, _, _ in positions]
        _run_separators(ax, keys, lambda k: _stratum_label(k, scols, roles))
    if res:
        _annotate_stats(ax, {i: row_at.get((k, g)) for i, (k, g, _) in enumerate(positions)})
    sub = ("dots = per-sample medians, bar = mean ± SD across samples, faint = cells "
           f"(≤{max_cells}/sample); n = samples")
    if res:
        sub += "\n" + _STATS_CAPTION.format(ref=value_label(group_col, ref, roles))
    ax.set_title(f"{datatype} {prop} — replicates by {col_label(group_col)}{note_txt}\n{sub}", fontsize=9)
    _save(fig, f"{datatype}_{prop}_repsummary_by_{name or group_col}.png", fig_dir)


def fold_change(records, prop, ylabel, datatype, fig_dir, *, group_col, reference, roles=None,
                strata="auto", colors=None, n_boot=500, seed=0,
                name=None, note=None) -> None:
    """Forest plot of the % change in median vs the `reference` value of `group_col` (within each
    stratum), with 95% hierarchical-bootstrap CIs; Cliff's δ and the BH-adjusted p at the right.
    Also writes the stats table to <fig_dir>/stats/{datatype}_{prop}_stats_by_{group_col}.csv.
    File: {datatype}_{prop}_foldchange_by_{group_col}.png `name`: replaces group_col in the
    file names; `note`: extra title text (what a scoped comparison holds fixed)."""
    note_txt = f" — {note}" if note else ""
    res = compare_to_reference(records, prop, group_col, reference, roles=roles, strata=strata,
                               n_boot=n_boot, seed=seed)
    rows = [r for r in res["rows"] if not r["is_ref"]]
    if not rows:
        return
    stats_table(res).to_csv(_stats_path(fig_dir, datatype, prop, name or group_col), index=False)
    roles = roles or infer_roles(records)
    colors = colors or color_map_for(records, group_col, roles)
    scols, ref = res["strata_cols"], res["reference"]
    n = len(rows)
    fig, ax = plt.subplots(figsize=(8.5, max(2.6, 0.42 * n + 1.6)))
    for i, row in enumerate(rows):
        y = n - 1 - i
        c = colors.get(row["group"], FALLBACK_COLOR)
        lo, hi = row["pct_change"] - row["pct_lo"], row["pct_hi"] - row["pct_change"]
        ax.errorbar(row["pct_change"], y, xerr=[[max(lo, 0)], [max(hi, 0)]], fmt="o", color=c,
                    ms=7, mec="black", mew=0.6, capsize=3, lw=1.5)
    ax.axvline(0, color=_N_COLOR, ls="--", lw=1, zorder=0)
    ax.set_yticks([n - 1 - i for i in range(n)])
    ax.set_yticklabels([(f"{row['stratum']}  ·  " if scols else "")
                        + f"{value_label(group_col, row['group'], roles)} (n={row['n_samples']})"
                        for row in rows], fontsize=8)
    ax.set_ylim(-0.7, n - 0.3)
    trans = blended_transform_factory(ax.transAxes, ax.transData)
    for i, row in enumerate(rows):
        ax.text(1.02, n - 1 - i, f"δ={row['cliffs_delta']:+.2f}  {_fmt_p(row.get('p_adj'))}",
                transform=trans, ha="left", va="center", fontsize=FS_N, clip_on=False)
    ax.set_xlabel(f"% change in median vs {value_label(group_col, ref, roles)} — {ylabel}")
    note = (f"\nno {ref} sample in: {', '.join(res['skipped'])}" if res["skipped"] else "")
    ax.set_title(f"{datatype} {prop} — vs {value_label(group_col, ref, roles)}, by {col_label(group_col)}{note_txt}"
                 f"\nmean of per-sample medians, 95% hierarchical bootstrap CI; n = samples; "
                 f"BH-adj. Welch p on per-sample medians{note}", fontsize=9)
    _save(fig, f"{datatype}_{prop}_foldchange_by_{name or group_col}.png", fig_dir)


def quantile_shift(records, prop, ylabel, datatype, fig_dir, *, group_col, reference, roles=None,
                   strata="auto", colors=None, n_boot=500, seed=0, ncols=4,
                   name=None, note=None) -> None:
    """Shift-function plot: for each group, the difference from the `reference` at every decile
    (10th..90th percentile; each = mean over samples of that sample's decile) with a 95%
    hierarchical-bootstrap band — one panel per stratum. A flat line = the whole distribution
    moved; a sloped line = only the low or high tail changed (e.g. only the large cells grew).
    More than GRID_MAX_ROWS rows of `ncols` panels continue on further pages (shared y range).
    File: {datatype}_{prop}_qshift_by_{group_col}[_p<k>of<n>].png `name`: replaces group_col in the
    file names; `note`: extra title text (what a scoped comparison holds fixed)."""
    note_txt = f" — {note}" if note else ""
    res = compare_to_reference(records, prop, group_col, reference, roles=roles, strata=strata,
                               n_boot=n_boot, seed=seed)
    rows = [r for r in res["rows"] if not r["is_ref"]]
    if not rows:
        return
    roles = roles or infer_roles(records)
    colors = colors or color_map_for(records, group_col, roles)
    scols, ref = res["strata_cols"], res["reference"]
    panels = list(dict.fromkeys(r["stratum"] for r in rows))
    x = res["quantiles"] * 100
    # one y range across every page (sharey only spans one figure)
    ylim = _span_limits([np.concatenate([r["_shift_lo"], r["_shift_hi"], r["_shift"]])
                         for r in rows], pad=0.06)
    nc, pages = _grid_pages(panels, ncols)
    for pk, page in enumerate(pages, 1):
        nr = int(np.ceil(len(page) / nc))
        fig, axes = plt.subplots(nr, nc, figsize=(nc * 3.8 + 1.5, nr * 3.3 + 0.4), squeeze=False,
                                 sharey=True)
        groups = []
        for k, label in enumerate(page):
            ax = axes[k // nc][k % nc]
            for row in (r for r in rows if r["stratum"] == label):
                c = colors.get(row["group"], FALLBACK_COLOR)
                ax.fill_between(x, row["_shift_lo"], row["_shift_hi"], color=c, alpha=0.18, lw=0)
                ax.plot(x, row["_shift"], color=c, marker="o", ms=3.5, lw=1.6)
                if row["group"] not in groups:
                    groups.append(row["group"])
            ax.axhline(0, color=_N_COLOR, ls="--", lw=1, zorder=0)
            ax.set_xticks([10, 30, 50, 70, 90])
            if ylim:
                ax.set_ylim(ylim)
            if scols:
                ax.set_title(label, fontsize=10)
            if k % nc == 0:
                ax.set_ylabel(f"Δ vs {value_label(group_col, ref, roles)}\n{ylabel}", fontsize=9)
            if k // nc == nr - 1 or k + nc >= len(page):
                ax.set_xlabel("Percentile")
        for k in range(len(page), nr * nc):
            axes[k // nc][k % nc].axis("off")
        handles = [Line2D([], [], color=colors.get(g, FALLBACK_COLOR), marker="o",
                          label=value_label(group_col, g, roles)) for g in groups]
        place_legend(axes[0][nc - 1], handles=handles)
        fsuf, tsuf = _page_tag(pk, len(pages))
        fig.suptitle(f"{datatype} {prop} — decile shift vs {value_label(group_col, ref, roles)}, "
                     f"by {col_label(group_col)}{note_txt} (band = 95% hierarchical bootstrap CI){tsuf}", fontsize=11)
        fig.tight_layout()
        _save(fig, f"{datatype}_{prop}_qshift_by_{name or group_col}{fsuf}.png", fig_dir)


# ---------------------------------------------------------------------------
# D2O-paired population-level dry properties. A pair group (the 'pairing' sheet, see
# _read_pairing) holds runs of one biological sample in H2O and D2O media. Intracellular water
# exchanges with the medium, so the two mean buoyant masses give the dry (non-water) mass, volume
# and density of the population; with the H2O run's mean volume, its water content. Inputs are
# the records AFTER reject_outliers (CLAUDE.md "Cell selection rule"): each run's plotted cells.
# ---------------------------------------------------------------------------
DRY_PROPS = {"dry_mass": "Dry mass (pg)",
             "dry_volume": "Dry volume (fL)",
             "dry_density": "Dry density (g/mL)",
             "water_fraction": "Water content (volume fraction)"}
_DRY_TABLE_PROPS = (*DRY_PROPS, "total_volume")
_DRY_DIFF_PROPS = {"water_fraction"}   # compared as a difference (percentage points), not a % change


def has_run_pairing(records) -> bool:
    """True when the records carry a run type from the workbook's 'pairing' sheet."""
    return any(rget(r, RUN_TYPE_COL) for r in records)


def main_deck_records(records, keep=("h2o",)) -> list:
    """The records for the main / breakout / props-vs-time figures: runs whose run type is in `keep`
    (default h2o) plus runs with no run type (unpaired, or no 'pairing' sheet at all). D2O and
    optiprep buoyant masses are measured in a denser fluid, so they never share axes with H2O ones;
    those runs feed pair_groups / dry_report instead. Apply the same call to both iFXM record sets."""
    return [r for r in records if (rget(r, RUN_TYPE_COL) or "h2o") in keep]


def dry_properties(mb_h2o, mb_d2o, rho_h2o, rho_d2o, vol_total) -> dict:
    """The two-fluid water-exchange model (equations confirmed); every dry-property number
    comes from this one function.

    Inputs (scalars or equal-shape arrays, e.g. bootstrap draws): population mean buoyant mass in
    H2O and in D2O media (pg), the two media densities (g/mL), the H2O run's mean cell volume (fL).
    With intracellular water replaced by the medium, a cell's buoyant mass in fluid f is
    m_b,f = V_dry * (rho_dry - rho_f), so
        V_dry   = (m_b,h2o - m_b,d2o) / (rho_d2o - rho_h2o)                      fL (pg / g/mL)
        rho_dry = (m_b,h2o * rho_d2o - m_b,d2o * rho_h2o) / (m_b,h2o - m_b,d2o)  g/mL
        m_dry   = V_dry * rho_dry                                               pg
        water_fraction = 1 - V_dry / V_total     (water volume / total cell volume)
    Returns {dry_mass, dry_volume, dry_density, water_fraction, total_volume} (NaN where the
    buoyant masses don't decrease from H2O to D2O)."""
    mh, md = np.asarray(mb_h2o, float), np.asarray(mb_d2o, float)
    vt = np.asarray(vol_total, float)
    dmb = mh - md
    with np.errstate(divide="ignore", invalid="ignore"):
        ok = dmb > 0
        v_dry = np.where(ok, dmb / (rho_d2o - rho_h2o), np.nan)
        rho_dry = np.where(ok, (mh * rho_d2o - md * rho_h2o) / dmb, np.nan)
        water = 1 - v_dry / vt
    return {"dry_mass": v_dry * rho_dry, "dry_volume": v_dry, "dry_density": rho_dry,
            "water_fraction": water, "total_volume": vt + np.zeros_like(v_dry)}


def _boot_means(arrays, n_boot, rng) -> list:
    """Bootstrap means of one run's cells; the arrays (same length, row-aligned) share one
    resampling index per draw, so a cell's mass and volume are drawn together."""
    n = arrays[0].size
    out = [np.empty(n_boot) for _ in arrays]
    chunk = max(1, min(n_boot, 2_000_000 // max(n, 1)))
    for s0 in range(0, n_boot, chunk):
        k = min(chunk, n_boot - s0)
        idx = rng.integers(0, n, (k, n))
        for o, a in zip(out, arrays):
            o[s0:s0 + k] = a[idx].mean(axis=1)
    return out


def _fluid_density(r, overrides):
    """(density g/mL, source) of one run's medium: FLUID_DENSITY by sample name, then by run type,
    then the metadata's category_mean_density, then the pair_ block's media density."""
    ov = overrides or {}
    t = rget(r, RUN_TYPE_COL)
    if r["sample"] in ov:
        return float(ov[r["sample"]]), "FLUID_DENSITY[sample]"
    if t in ov:
        return float(ov[t]), f"FLUID_DENSITY[{t}]"
    for v, src in ((rget(r, "category_mean_density"), "category_mean_density"),
                   (r.get("media_density"), "pair_media_density_g_per_mL")):
        try:
            if v is not None and np.isfinite(float(v)):
                return float(v), src
        except (TypeError, ValueError):
            pass
    return None, None


def pair_groups(records, *, fluid_density=None, n_boot=2000, seed=0) -> list:
    """One record per H2O + D2O pair group, with its population-level dry properties.

    `records`: load_ifxm records AFTER reject_outliers, every run (not main_deck_records). Each
    group needs exactly one h2o and one d2o run; others (optiprep-only, a missing fluid) are
    skipped with a note — an optiprep run in a group is ignored. Per group: mean buoyant mass of
    each run's `mass` cells and mean volume of the h2o run's `vol` cells, the two fluid densities
    (_fluid_density; `fluid_density` = the driver's FLUID_DENSITY, {run_type or sample: g/mL}),
    then dry_properties. 95% CIs: `n_boot` bootstrap draws resampling cells within each run (an
    imaged h2o run's mass and volume together).

    Each group record: sample = group id, meta = the h2o run's meta (so every grouping /
    strata / role helper works on groups), props = {} (no cells), dry = {prop: value},
    dry_boot = {prop: draws}, inputs / inputs_boot (means, densities and their sources, cell
    counts), runs = {'h2o': sample, 'd2o': sample}, run_records = [h2o, d2o] records (for the
    cell-count table). Raises if a run has no fluid density or D2O is not denser than H2O."""
    by = {}
    for r in records:
        g, t = rget(r, PAIR_GROUP_COL), rget(r, RUN_TYPE_COL)
        if g and t:
            by.setdefault(str(g), {}).setdefault(t, []).append(r)
    out, skipped = [], []
    for g in sorted(by):
        runs = by[g]
        if len(runs.get("h2o", [])) != 1 or len(runs.get("d2o", [])) != 1:
            have = ", ".join(f"{t} x{len(v)}" for t, v in runs.items())
            skipped.append(f"{g}: needs one h2o and one d2o run (has {have})")
            continue
        h, d = runs["h2o"][0], runs["d2o"][0]
        mh = np.asarray(h["props"].get("mass", _EMPTY), float)
        md = np.asarray(d["props"].get("mass", _EMPTY), float)
        vh = np.asarray(h["props"].get("vol", _EMPTY), float)
        if mh.size < 2 or md.size < 2:
            skipped.append(f"{g}: fewer than 2 mass cells in {h['sample'] if mh.size < 2 else d['sample']}")
            continue
        rho = {}
        for t, r in (("h2o", h), ("d2o", d)):
            v, src = _fluid_density(r, fluid_density)
            if v is None:
                raise ValueError(
                    f"pair_groups: no fluid density for the {t} run {r['sample']!r} (group {g}): "
                    f"its category_mean_density is blank and it has no pair_media_density_g_per_mL. "
                    f"Set FLUID_DENSITY in the driver, e.g. {{'{t}': <g/mL>}} or "
                    f"{{'{r['sample']}': <g/mL>}}.")
            rho[t] = (v, src)
        if rho["d2o"][0] <= rho["h2o"][0]:
            raise ValueError(f"pair_groups: group {g}: the d2o medium ({rho['d2o'][0]:.4f} g/mL, "
                             f"{rho['d2o'][1]}) is not denser than the h2o medium "
                             f"({rho['h2o'][0]:.4f} g/mL, {rho['h2o'][1]})")
        rng = np.random.default_rng([seed, zlib.crc32(g.encode())])
        if vh.size == mh.size and h.get("row_aligned"):
            bmh, bvh = _boot_means([mh, vh], n_boot, rng)
        else:
            (bmh,) = _boot_means([mh], n_boot, rng)
            bvh = (_boot_means([vh], n_boot, rng)[0] if vh.size >= 2
                   else np.full(n_boot, np.nan))
        (bmd,) = _boot_means([md], n_boot, rng)
        mean_v = float(vh.mean()) if vh.size else np.nan
        (rh, sh), (rd, sd) = rho["h2o"], rho["d2o"]
        point = dry_properties(mh.mean(), md.mean(), rh, rd, mean_v)
        if not mh.mean() > md.mean():
            print(f"  WARNING pair_groups {g}: mean buoyant mass in d2o ({md.mean():.2f} pg) is not "
                  f"below h2o ({mh.mean():.2f} pg) — dry properties are NaN")
        out.append({
            "sample": g, "meta": {**h["meta"], PAIR_GROUP_COL: g}, "props": {},
            "runs": {"h2o": h["sample"], "d2o": d["sample"]}, "run_records": [h, d],
            "inputs": {"mean_bm_h2o_pg": float(mh.mean()), "mean_bm_d2o_pg": float(md.mean()),
                       "mean_vol_h2o_fl": mean_v, "n_h2o_mass": mh.size, "n_h2o_vol": vh.size,
                       "n_d2o_mass": md.size, "rho_h2o": rh, "rho_h2o_source": sh,
                       "rho_d2o": rd, "rho_d2o_source": sd},
            "inputs_boot": {"mean_bm_h2o_pg": bmh, "mean_bm_d2o_pg": bmd, "mean_vol_h2o_fl": bvh},
            "dry": {k: float(v) for k, v in point.items()},
            "dry_boot": dry_properties(bmh, bmd, rh, rd, bvh)})
    print(f"  pair_groups: {len(out)} h2o+d2o group(s) with dry properties"
          + (f"; skipped {len(skipped)}:" if skipped else ""))
    for s in skipped:
        print(f"    {s}")
    return out


def dry_table(groups) -> pd.DataFrame:
    """One row per pair group: runs, annotations (meta_* columns), cell counts, the inputs
    (mean buoyant masses, fluid densities and their sources, mean volume) and every dry property
    with its 95% bootstrap CI (<prop>_lo / <prop>_hi)."""
    rows = []
    for g in groups:
        row = {"pair_group": g["sample"], "h2o_sample": g["runs"]["h2o"],
               "d2o_sample": g["runs"]["d2o"]}
        row.update({c: v for c, v in g["meta"].items() if str(c).startswith("meta_")})
        row.update(g["inputs"])
        for p in _DRY_TABLE_PROPS:
            row[p] = g["dry"][p]
            b = np.asarray(g["dry_boot"][p], float)
            ok = b[np.isfinite(b)]
            row[f"{p}_lo"], row[f"{p}_hi"] = (np.percentile(ok, [2.5, 97.5]) if ok.size
                                             else (np.nan, np.nan))
        rows.append(row)
    return pd.DataFrame(rows)


def _dry_ci(g, prop):
    b = np.asarray(g["dry_boot"][prop], float)
    b = b[np.isfinite(b)]
    return tuple(np.percentile(b, [2.5, 97.5])) if b.size else (np.nan, np.nan)


def _dry_usable(groups, prop, col=None) -> list:
    return [g for g in groups if np.isfinite(g["dry"].get(prop, np.nan))
            and (col is None or rget(g, col) is not None)]


def compare_dry(groups, prop, group_col, reference, *, roles=None, strata="auto", seed=0) -> dict:
    """Compare a dry property between the values of `group_col` and the `reference` value, within
    each stratum (as compare_to_reference). The unit of replication is the pair group. Per
    position: mean of the groups' values; 95% CI from a hierarchical bootstrap (resample groups,
    then take one of each group's cell-level bootstrap draws). Against the reference: % change in
    the mean [CI] and the difference [CI], and Welch's t-test on the group values (logs when all
    positive), BH-adjusted across the call. Returns {rows, strata_cols, reference, skipped}."""
    recs = _dry_usable(groups, prop, group_col)
    if not recs:
        return {"rows": [], "strata_cols": [], "reference": reference, "skipped": []}
    roles = roles or infer_roles(groups)
    ref = _match_value(recs, group_col, reference)
    scols = strata_cols(recs, group_col, roles) if strata == "auto" else list(strata or ())
    rng = np.random.default_rng(seed)
    by_key = {}
    for key, gv, rs in _positions(recs, group_col, scols, roles, ref):
        by_key.setdefault(key, []).append((gv, rs))
    rows, skipped = [], []
    for key, items in by_key.items():
        label = _stratum_label(key, scols, roles)
        if items[0][0] != ref:
            skipped.append(label)
            continue
        summ = {}
        for gv, rs in items:
            stack = np.stack([np.asarray(r["dry_boot"][prop], float) for r in rs])   # (m, B)
            m, B = stack.shape
            pick = rng.integers(0, m, (B, m))
            summ[gv] = dict(vals=np.array([r["dry"][prop] for r in rs]),
                            boot=np.nanmean(stack[pick, np.arange(B)[:, None]], axis=1),
                            names=[r["sample"] for r in rs])
        R = summ[ref]
        for gv, _ in items:
            S = summ[gv]
            lo, hi = np.nanpercentile(S["boot"], [2.5, 97.5])
            row = {"prop": prop, "group_col": group_col, "stratum": label, "group": gv,
                   "reference": ref, "is_ref": gv == ref, "n_groups": S["vals"].size,
                   "mean": float(S["vals"].mean()), "ci_lo": lo, "ci_hi": hi,
                   "sd_between_groups": float(np.std(S["vals"], ddof=1))
                   if S["vals"].size > 1 else np.nan,
                   "pair_groups": "; ".join(S["names"]), "_key": key}
            if gv != ref:
                ratio, diff = S["boot"] / R["boot"], S["boot"] - R["boot"]
                p, test = _welch_p(S["vals"], R["vals"])
                row.update({
                    "pct_change": (S["vals"].mean() / R["vals"].mean() - 1) * 100,
                    "pct_lo": (np.nanpercentile(ratio, 2.5) - 1) * 100,
                    "pct_hi": (np.nanpercentile(ratio, 97.5) - 1) * 100,
                    "diff": float(S["vals"].mean() - R["vals"].mean()),
                    "diff_lo": np.nanpercentile(diff, 2.5),
                    "diff_hi": np.nanpercentile(diff, 97.5),
                    "p": p, "test": test.replace("per-sample medians", "pair-group values")
                                        .replace("samples per side", "pair groups per side")})
            rows.append(row)
    cmp_rows = [r for r in rows if not r["is_ref"]]
    for r, q in zip(cmp_rows, _bh([r["p"] for r in cmp_rows])):
        r["p_adj"] = q
    if skipped:
        print(f"  compare_dry({prop}, {group_col}): no '{ref}' pair group in stratum "
              f"{', '.join(skipped)} — not compared there")
    return {"rows": rows, "strata_cols": scols, "reference": ref, "skipped": skipped}


def dry_stats_table(result) -> pd.DataFrame:
    """compare_dry output as a flat DataFrame."""
    cols = ["prop", "group_col", "stratum", "group", "reference", "is_ref", "n_groups", "mean",
            "ci_lo", "ci_hi", "sd_between_groups", "pct_change", "pct_lo", "pct_hi", "diff",
            "diff_lo", "diff_hi", "p", "p_adj", "test", "pair_groups"]
    return pd.DataFrame([{c: r.get(c) for c in cols} for r in result["rows"]], columns=cols)


def _dry_effect(row, prop):
    """(value, lo, hi, unit text) of a comparison: % change, or percentage points for
    _DRY_DIFF_PROPS (fractions)."""
    if prop in _DRY_DIFF_PROPS:
        return row["diff"] * 100, row["diff_lo"] * 100, row["diff_hi"] * 100, " pp"
    return row["pct_change"], row["pct_lo"], row["pct_hi"], "%"


def _dry_stat_text(row, prop) -> str:
    if row is None:
        return ""
    if row["is_ref"]:
        return "ref"
    v, lo, hi, u = _dry_effect(row, prop)
    return f"{_pct(v)}{u}\n[{_pct(lo)}, {_pct(hi)}]\n{_fmt_p(row.get('p_adj'))}"


def _dry_caption(prop, ref_label) -> str:
    what = ("difference in mean (percentage points)" if prop in _DRY_DIFF_PROPS
            else "% change in mean")
    return (f"vs {ref_label}: {what} [95% hierarchical bootstrap CI] · BH-adj. Welch p on "
            f"pair-group values")


def dry_summary(groups, prop, ylabel, fig_dir, *, group_col, roles=None, reference=None,
                strata="auto", colors=None, seed=0) -> None:
    """A dry property across `group_col`, one position per (stratum, group value) as in
    replicate_summary: each pair group a dot with its 95% bootstrap CI (cells resampled within
    each run), the mean ± SD across pair groups as a black bar. With `reference`, each position is
    annotated vs the reference in its stratum (compare_dry) and the table is written to
    <fig_dir>/stats/ifxm_{prop}_stats_by_{group_col}.csv.
    File: ifxm_{prop}_by_{group_col}.png"""
    recs = _dry_usable(groups, prop, group_col)
    if not recs:
        return
    roles = roles or infer_roles(groups)
    colors = colors or color_map_for(groups, group_col, roles)
    res, ref = None, None
    if reference is not None:
        res = compare_dry(recs, prop, group_col, reference, roles=roles, strata=strata,
                          seed=seed)
        scols, ref = res["strata_cols"], res["reference"]
        dry_stats_table(res).to_csv(_stats_path(fig_dir, "ifxm", prop, group_col), index=False)
    else:
        scols = strata_cols(recs, group_col, roles) if strata == "auto" else list(strata or ())
    positions = _positions(recs, group_col, scols, roles, ref)
    row_at = {(row["_key"], row["group"]): row for row in res["rows"]} if res else {}

    fig, ax = plt.subplots(figsize=(max(5, 0.95 * len(positions) + 1.5), 5.5))
    for i, (key, gv, rs) in enumerate(positions):
        c = colors.get(gv, FALLBACK_COLOR)
        vals = np.array([r["dry"][prop] for r in rs])
        ci = np.array([_dry_ci(r, prop) for r in rs])
        xs = i + (np.linspace(-0.15, 0.15, vals.size) if vals.size > 1 else np.zeros(1))
        yerr = np.nan_to_num(np.vstack([vals - ci[:, 0], ci[:, 1] - vals]).clip(min=0))
        ax.errorbar(xs, vals, yerr=yerr, fmt="o", color=c, ecolor=c, mec="black", mew=0.8,
                    ms=7, elinewidth=1.4, capsize=3, zorder=4)
        ax.hlines(vals.mean(), i - 0.3, i + 0.3, color="black", lw=2, zorder=5)
        if vals.size > 1:
            ax.errorbar(i, vals.mean(), yerr=np.std(vals, ddof=1), color="black", capsize=5,
                        lw=1.2, zorder=5)
    ax.set_xticks(range(len(positions)))
    ax.set_xticklabels([f"{value_label(group_col, gv, roles)} (n={len(rs)})"
                        for _, gv, rs in positions], fontsize=FS_TICK, rotation=45, ha="right")
    ax.set_xlim(-0.5, len(positions) - 0.5)
    ax.set_ylabel(ylabel)
    if scols:
        _run_separators(ax, [k for k, _, _ in positions],
                        lambda k: _stratum_label(k, scols, roles))
    if res:
        y0, y1 = ax.get_ylim()
        ax.set_ylim(y0, y1 + (y1 - y0) * 0.32)
        trans = blended_transform_factory(ax.transData, ax.transAxes)
        for i, (k, gv, _) in enumerate(positions):
            txt = _dry_stat_text(row_at.get((k, gv)), prop)
            if txt:
                ax.text(i, 0.985, txt, transform=trans, ha="center", va="top", fontsize=FS_N,
                        color="black" if txt != "ref" else _N_COLOR, linespacing=1.1)
    sub = ("dots = H2O/D2O pair groups (95% bootstrap CI over cells), bar = mean ± SD across "
           "groups; n = pair groups")
    if res:
        sub += "\n" + _dry_caption(prop, value_label(group_col, ref, roles))
    ax.set_title(f"population {prop.replace('_', ' ')} — by {group_col}\n{sub}", fontsize=9)
    _save(fig, f"ifxm_{prop}_by_{group_col}.png", fig_dir)


def dry_fold_change(groups, prop, ylabel, fig_dir, *, group_col, reference, roles=None,
                    strata="auto", colors=None, seed=0) -> None:
    """Forest plot of a dry property vs the `reference` value of `group_col` within each stratum:
    % change in the mean (percentage-point difference for water_fraction) with its 95%
    hierarchical-bootstrap CI and the BH-adjusted p at the right.
    File: ifxm_{prop}_foldchange_by_{group_col}.png"""
    res = compare_dry(groups, prop, group_col, reference, roles=roles, strata=strata, seed=seed)
    rows = [r for r in res["rows"] if not r["is_ref"]]
    if not rows:
        return
    dry_stats_table(res).to_csv(_stats_path(fig_dir, "ifxm", prop, group_col), index=False)
    roles = roles or infer_roles(groups)
    colors = colors or color_map_for(groups, group_col, roles)
    scols, ref = res["strata_cols"], res["reference"]
    n = len(rows)
    fig, ax = plt.subplots(figsize=(8.5, max(2.6, 0.42 * n + 1.6)))
    for i, row in enumerate(rows):
        v, lo, hi, unit = _dry_effect(row, prop)
        ax.errorbar(v, n - 1 - i, xerr=[[max(v - lo, 0)], [max(hi - v, 0)]], fmt="o",
                    color=colors.get(row["group"], FALLBACK_COLOR), ms=7, mec="black", mew=0.6,
                    capsize=3, lw=1.5)
    ax.axvline(0, color=_N_COLOR, ls="--", lw=1, zorder=0)
    ax.set_yticks([n - 1 - i for i in range(n)])
    ax.set_yticklabels([(f"{row['stratum']}  ·  " if scols else "")
                        + f"{value_label(group_col, row['group'], roles)} (n={row['n_groups']})"
                        for row in rows], fontsize=8)
    ax.set_ylim(-0.7, n - 0.3)
    trans = blended_transform_factory(ax.transAxes, ax.transData)
    for i, row in enumerate(rows):
        ax.text(1.02, n - 1 - i, _fmt_p(row.get("p_adj")), transform=trans, ha="left",
                va="center", fontsize=FS_N, clip_on=False)
    what = ("difference in mean (percentage points)" if prop in _DRY_DIFF_PROPS
            else "% change in mean")
    ax.set_xlabel(f"{what} vs {value_label(group_col, ref, roles)} — {ylabel}")
    note = f"\nno {ref} pair group in: {', '.join(res['skipped'])}" if res["skipped"] else ""
    ax.set_title(f"population {prop.replace('_', ' ')} — vs {value_label(group_col, ref, roles)}, "
                 f"by {group_col}\nmean over pair groups, 95% hierarchical bootstrap CI; "
                 f"n = pair groups; BH-adj. Welch p on pair-group values{note}", fontsize=9)
    _save(fig, f"ifxm_{prop}_foldchange_by_{group_col}.png", fig_dir)


def dry_timecourse(groups, prop, ylabel, fig_dir, *, time_col=None, series_col=None, roles=None,
                   colors=None) -> None:
    """A dry property vs time (the h2o run's time annotation): each pair group a dot with its 95%
    bootstrap CI, a line through the mean at each time, one color per `series_col` value.
    File: ifxm_{prop}_timecourse[_{series_col}].png"""
    recs = _dry_usable(groups, prop)
    if not recs:
        return
    roles = roles or infer_roles(groups)
    time_col = time_col if time_col is not None else _find_time_col(groups, roles)
    if time_col is None:
        return
    conv = _role_for(groups, time_col, roles).get("to_hours") or (lambda v: float(v))
    colors = colors or (color_map_for(groups, series_col, roles) if series_col else {})
    keys = group_order(recs, series_col, roles) if series_col else ["all"]
    xs_all = []
    pts = {}
    for g in recs:
        try:
            x = conv(rget(g, time_col))
        except (TypeError, ValueError):
            continue
        k = rget(g, series_col) if series_col else "all"
        pts.setdefault(k, []).append((x, g["dry"][prop], *_dry_ci(g, prop)))
        xs_all.append(x)
    if not pts:
        return
    span = (max(xs_all) - min(xs_all)) or 1.0
    fig, ax = plt.subplots(figsize=(8, 5))
    handles = []
    for j, k in enumerate(k for k in keys if k in pts):
        c = colors.get(k, FALLBACK_COLOR) if series_col else "black"
        arr = np.array(sorted(pts[k]))
        off = (j - (len(pts) - 1) / 2) * span * 0.025
        # spread the pair groups that share a time within the series, so their CIs don't overlap
        jit = np.zeros(len(arr))
        for t in np.unique(arr[:, 0]):
            idx = np.flatnonzero(arr[:, 0] == t)
            jit[idx] = (np.arange(idx.size) - (idx.size - 1) / 2) * span * 0.008
        yerr = np.nan_to_num(np.vstack([arr[:, 1] - arr[:, 2], arr[:, 3] - arr[:, 1]]).clip(min=0))
        ax.errorbar(arr[:, 0] + off + jit, arr[:, 1], yerr=yerr, fmt="o", color=c, ecolor=c,
                    mec="black", mew=0.6, ms=6, capsize=3, lw=0, elinewidth=1.2, zorder=4)
        tx = np.unique(arr[:, 0])
        ax.plot(tx + off, [arr[arr[:, 0] == t, 1].mean() for t in tx], color=c, lw=1.6,
                zorder=3)
        handles.append(Line2D([], [], color=c, marker="o", label=value_label(series_col, k, roles)
                              if series_col else "all"))
    ax.set_xlabel("Time (h)")
    ax.set_ylabel(ylabel)
    if series_col:
        place_legend(ax, handles=handles)
    ax.set_title(f"population {prop.replace('_', ' ')} — timecourse"
                 + (f" by {series_col}" if series_col else "")
                 + "\ndots = pair groups (95% bootstrap CI over cells), line = mean per time",
                 fontsize=10)
    _save(fig, f"ifxm_{prop}_timecourse{f'_{series_col}' if series_col else ''}.png", fig_dir)


def dry_inputs(groups, fig_dir, *, roles=None, label_cols=None) -> None:
    """The inputs of every pair group's calculation, to check them at a glance: mean buoyant mass
    in H2O and in D2O (top) and the H2O run's mean volume (bottom), each with its 95% bootstrap
    CI; the fluid densities used are in the tick labels. Groups ordered by `label_cols` (default:
    every grouping / time column). File: ifxm_dry_inputs.png"""
    if not groups:
        return
    roles = roles or infer_roles(groups)
    if label_cols is None:
        label_cols = [c for c, i in roles.items() if i["role"] in _STAT_ROLES
                      and len(group_order(groups, c, roles)) >= 2]
    gs = sort_records(groups, label_cols, roles) if label_cols else list(groups)
    x = np.arange(len(gs))

    def ci(b):
        b = np.asarray(b, float)
        b = b[np.isfinite(b)]
        return np.percentile(b, [2.5, 97.5]) if b.size else (np.nan, np.nan)

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(max(6, 0.75 * len(gs) + 2.5), 7), sharex=True,
                                   gridspec_kw=dict(height_ratios=[1.3, 1], hspace=0.08))
    for key, mk, fc, lab in (("mean_bm_h2o_pg", "o", "#3b75af", "in H2O medium"),
                             ("mean_bm_d2o_pg", "s", "white", "in D2O medium")):
        v = np.array([g["inputs"][key] for g in gs])
        c = np.array([ci(g["inputs_boot"][key]) for g in gs])
        ax1.errorbar(x, v, yerr=np.nan_to_num(np.vstack([v - c[:, 0], c[:, 1] - v]).clip(min=0)),
                     fmt=mk, color="#3b75af", mfc=fc, mec="#3b75af", ms=7, capsize=3, lw=0,
                     elinewidth=1.2, label=lab)
    ax1.set_ylabel("Mean buoyant mass (pg)")
    place_legend(ax1, loc="upper right")
    v = np.array([g["inputs"]["mean_vol_h2o_fl"] for g in gs])
    c = np.array([ci(g["inputs_boot"]["mean_vol_h2o_fl"]) for g in gs])
    ax2.errorbar(x, v, yerr=np.nan_to_num(np.vstack([v - c[:, 0], c[:, 1] - v]).clip(min=0)),
                 fmt="o", color="#555555", ms=7, capsize=3, lw=0, elinewidth=1.2)
    ax2.set_ylabel("Mean volume, H2O run (fL)")
    ax2.set_xticks(x)
    ax2.set_xticklabels(
        [f"{g['sample']}: " + ", ".join(value_label(c_, rget(g, c_), roles) for c_ in label_cols)
         + f"\nρ {g['inputs']['rho_h2o']:.4f} / {g['inputs']['rho_d2o']:.4f}" for g in gs],
        fontsize=FS_N, rotation=45, ha="right")
    ax1.set_title("D2O-paired inputs per pair group — means of the plotted cells "
                  "(95% bootstrap CI)\ntick: group: annotations, then ρ H2O / D2O medium (g/mL)",
                  fontsize=10)
    _save(fig, "ifxm_dry_inputs.png", fig_dir)


def dry_report(groups, fig_dir, *, roles=None, overrides=None, references=None, props=None,
               prop_labels=None, out_pptx=None) -> None:
    """The D2O-paired dry-property deck from pair_groups output: dry_properties.csv (dry_table),
    the inputs figure, then per dry prop a dry_summary per grouping column (+ dry_fold_change
    when that column has a confirmed reference in `references`) and, with a time column, a
    dry_timecourse per grouping column. `overrides` = the driver's ROLE_OVERRIDES (roles are
    inferred on the groups, i.e. the h2o runs' annotations). With `out_pptx`, saves the deck with
    a cell-count table of the runs used (after outlier rejection) first."""
    fig_dir = Path(fig_dir)
    if not groups:
        print("  dry_report: no h2o+d2o pair groups — no dry-property figures")
        return
    fig_dir.mkdir(parents=True, exist_ok=True)
    roles = roles or infer_roles(groups, overrides=overrides)
    dry_table(groups).to_csv(fig_dir / "dry_properties.csv", index=False)
    labels = {**DRY_PROPS, **(prop_labels or {})}
    refs = references or {}
    cols = [c for c, i in roles.items() if i["role"] in ("boolean", "categorical", "ordered")
            and len(group_order(groups, c, roles)) >= 2]
    time_col = _find_time_col(groups, roles)
    dry_inputs(groups, fig_dir, roles=roles)
    for p in (props or list(DRY_PROPS)):
        for c in cols:
            dry_summary(groups, p, labels[p], fig_dir, group_col=c, roles=roles,
                        reference=refs.get(c))
            if refs.get(c) is not None:
                dry_fold_change(groups, p, labels[p], fig_dir, group_col=c, roles=roles,
                                reference=refs[c])
        if time_col is not None:
            for c in (cols or [None]):
                dry_timecourse(groups, p, labels[p], fig_dir, time_col=time_col, series_col=c,
                               roles=roles)
    if out_pptx is not None:
        runs = [r for g in groups for r in g["run_records"]]
        save_pptx(fig_dir, out_pptx, count_tables={"D2O-paired runs": runs})


# ---------------------------------------------------------------------------
# Cell counts per sample — before gating / after gating / after outlier rejection
# ---------------------------------------------------------------------------
def cell_count_rows(records) -> list:
    """One row per (sample, source block): {sample, block, ungated, gated, after: {prop: n},
    rejection: [descriptions]}. `ungated` / `gated` come from the loader's `cell_counts`
    (ungated None = not recorded, e.g. Coulter); `after` is each prop's current cell count, i.e.
    what is plotted once reject_outliers has run (equal to `gated` if it hasn't). Pass the same
    records that feed the ridge / box plots."""
    rows = []
    for r in records:
        counts = r.get("cell_counts") or [
            _cell_count("—", None, max((np.asarray(a).size for a in r["props"].values()),
                                       default=0), list(r["props"]))]
        for c in counts:
            rows.append({"sample": r["sample"], "block": c["block"], "ungated": c["ungated"],
                         "gated": c["gated"],
                         "after": {p: int(np.asarray(r["props"].get(p, [])).size)
                                   for p in c["props"]},
                         "rejection": list(r.get("outlier_rejection", []))})
    return rows


def _count_table(rows):
    """(header, body, caption) for cell_count_rows output — shared by the markdown and pptx
    renderers. One 'after outlier rejection' column per prop present."""
    props = list(dict.fromkeys(p for row in rows for p in row["after"]))
    fmt = lambda n: "—" if n is None else f"{n:,}"
    header = (["Sample", "Cells from", "Before gating", "After gating"]
              + [f"After outlier rejection: {p}" for p in props])
    body = [[str(row["sample"]), row["block"], fmt(row["ungated"]), fmt(row["gated"])]
            + [fmt(row["after"].get(p)) for p in props] for row in rows]
    specs = list(dict.fromkeys(s for row in rows for s in row["rejection"]))
    caption = ("Outlier rejection: " + " | ".join(specs)) if specs else \
        "No outlier rejection applied — those columns equal the gated counts."
    if any(row["ungated"] is None for row in rows):
        caption += "  '—' = pre-gate count not recorded."
    return header, body, caption


def render_cell_counts(records, title="Cells per sample") -> str:
    """Markdown table of per-sample cell counts before gating, after gating, and after outlier
    rejection (per prop), with a caption naming the rejection applied. For the plan shown to the
    user (pass reject_outliers(...) output to preview a proposed rejection) and the analysis notes."""
    rows = cell_count_rows(records)
    if not rows:
        return ""
    header, body, caption = _count_table(rows)
    lines = [f"{title}:", "| " + " | ".join(header) + " |",
             "|" + "|".join("---" for _ in header) + "|"]
    lines += ["| " + " | ".join(cells) + " |" for cells in body]
    lines.append(caption)
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# QC deck — cells-per-sample tables and bar graphs. Not in build_plan:
# the driver runs qc_report by default into its own fig dir and deck (<exp>_qc_fig/ ->
# <exp>_qc.pptx), beside the main and props-vs-time decks.
# ---------------------------------------------------------------------------
# The figures the QC deck takes from its fig dir (save_pptx pattern=): a dir from an older version
# can still hold drift / pairing-confidence PNGs, which must not come back into the deck.
QC_PNG_PATTERN = "*_qc_cell_counts*.png"


def qc_cell_counts(records, datatype, fig_dir, *, low_frac=0.5, max_rows=16) -> None:
    """Waterfall of cells per sample: before gating (grey), after gating (blue), after outlier
    rejection (orange; the smallest per-prop count) — the cell_count_rows numbers as bars, with the
    fraction kept at the right. Samples keeping < `low_frac` of their cells are flagged in red.
    More than `max_rows` rows continue in further figures.
    Files: {datatype}_qc_cell_counts[_<k>].png"""
    rows = cell_count_rows(records)
    if not rows:
        return
    _, _, caption = _count_table(rows)
    multi = {s for s in (r["sample"] for r in rows)
             if sum(1 for q in rows if q["sample"] == s) > 1}
    # split evenly (24 rows at max_rows=16 -> 12 + 12, not 16 + 8) so every page stays legible
    per = int(np.ceil(len(rows) / int(np.ceil(len(rows) / max_rows))))
    chunks = [rows[i:i + per] for i in range(0, len(rows), per)]
    xmax = max(max(r["ungated"] or 0, r["gated"]) for r in rows) or 1
    for k, chunk in enumerate(chunks, 1):
        n = len(chunk)
        fig, ax = plt.subplots(figsize=(10, 0.36 * n + 1.8))
        y = np.arange(n)[::-1].astype(float)
        h = 0.27
        ung = np.array([r["ungated"] if r["ungated"] is not None else np.nan for r in chunk], float)
        gat = np.array([r["gated"] for r in chunk], float)
        aft = np.array([min(r["after"].values()) if r["after"] else r["gated"] for r in chunk],
                       float)
        if np.isfinite(ung).any():
            ax.barh(y + h, np.nan_to_num(ung), h, color="#BBBBBB", label="before gating")
        ax.barh(y, gat, h, color="#0072B2", label="after gating")
        ax.barh(y - h, aft, h, color="#E69F00", label="after outlier rejection")
        flagged = []
        for yi, u, g, a in zip(y, ung, gat, aft):
            base = u if np.isfinite(u) and u > 0 else g
            frac = a / base if base else np.nan
            bad = np.isfinite(frac) and frac < low_frac
            flagged.append(bad)
            ax.text(xmax * 1.01, yi, f"{frac:.0%} kept" if np.isfinite(frac) else "",
                    va="center", fontsize=FS_TICK, color="#D55E00" if bad else "black",
                    fontweight="bold" if bad else "normal")
        ax.set_yticks(y)
        ax.set_yticklabels([f"{r['sample']}" + (f" [{r['block']}]" if r["sample"] in multi else "")
                            for r in chunk], fontsize=FS_TICK)
        for lab, bad in zip(ax.get_yticklabels(), flagged):
            if bad:
                lab.set_color("#D55E00")
        ax.set_xlim(0, xmax * 1.13)
        ax.set_ylim(-0.6, n - 0.4)
        ax.set_xlabel("Cells")
        part = f" ({k}/{len(chunks)})" if len(chunks) > 1 else ""
        ax.set_title(f"{datatype} cells per sample{part} — red: < {low_frac:.0%} kept\n{caption}",
                     fontsize=9)
        place_legend(ax, loc="lower right")
        _save(fig, f"{datatype}_qc_cell_counts{f'_{k}' if len(chunks) > 1 else ''}.png", fig_dir)


_QC_RETIRED = ("paired_records", "props", "prop_labels", "roles", "order_col")


def qc_report(records, datatype, fig_dir, *, low_frac=0.5, count_records=None, **retired) -> None:
    """The QC deck's figures for one dataset: the qc_cell_counts bars. Pass the records after
    reject_outliers, with run pairing every run (d2o / optiprep included). Then
    save_pptx(fig_dir, <exp>_qc.pptx, count_tables={label: the same records},
    pattern=QC_PNG_PATTERN), which puts the cells-per-sample tables first.

    For older drivers: `count_records` replaces `records` when given, and the options of the removed
    drift / pairing-confidence plots (_QC_RETIRED) are ignored with a note."""
    unknown = sorted(set(retired) - set(_QC_RETIRED))
    if unknown:
        raise TypeError(f"qc_report: unexpected argument(s) {', '.join(unknown)}")
    if retired:
        print(f"  qc_report: ignoring {', '.join(retired)} (the drift and pairing-confidence "
              f"plots were removed)")
    qc_cell_counts(count_records or records, datatype, fig_dir, low_frac=low_frac)


# ---------------------------------------------------------------------------
# Processed-data export — the plotted cells, in experiment_data.xlsx's layout
# ---------------------------------------------------------------------------
_EXCEL_MAX_ROWS = 1_048_576 - 1   # data rows below the header
_BLOCK_PROPS = {"paired": ("mass", "vol", "density"), "mass": ("mass",), "volume": ("vol",)}
_BLOCK_PREFIX = {"paired": "pair", "mass": "mass", "volume": "vol"}


def _export_blocks(r) -> list:
    """[(block, prefix, DataFrame)] for one load_ifxm record: its kept cells, with the source
    column names (pair_cell_id + pair_mass_pg / pair_volume_fl / pair_cell_density_g_per_mL for a
    paired sample; mass_mass_pg and/or vol_volume_* for an unpaired one)."""
    cols = r.get("columns") or {}
    out = []
    for c in r.get("cell_counts") or []:
        block = c["block"]
        props = [p for p in _BLOCK_PROPS.get(block, ()) if p in cols]
        if not props:
            continue
        data = {}
        if block == "paired" and "cell_id" in r:
            data[r.get("cell_id_column", f"pair_{_CELL_ID}")] = np.asarray(r["cell_id"])
        for p in props:   # unpaired volume block: vol_cell_id, aligned with the vol prop
            ids = (r.get("prop_cell_id") or {}).get(p)
            if block != "paired" and ids is not None and \
                    np.asarray(ids).size == np.asarray(r["props"][p]).size:
                data[r["prop_cell_id_column"][p]] = np.asarray(ids)
        for p in props:
            data[cols[p]] = np.asarray(r["props"][p], float)
        out.append((block, _BLOCK_PREFIX[block], pd.DataFrame(data)))
    return out


def export_processed(records, compiled_dir, out_path) -> Path:
    """Write the plotted iFXM cells to `out_path` (an .xlsx; parent dirs created) in the same layout
    as experiment_data.xlsx, so the file reloads with load_ifxm / load_ifxm_paired given the xlsx
    FILE path (e.g. load_ifxm(out_path)), not its folder: a folder argument makes the loader look
    for experiment_data.xlsx inside it.

      * one worksheet per sample (same `sheet_name`) holding only the mass / volume / density
        columns under their original names — a paired sample's `pair_` block (pair_cell_id,
        pair_mass_pg, pair_volume_fl, pair_cell_density_g_per_mL; one row per kept cell), an
        unpaired sample's `mass_mass_pg` and/or `vol_cell_id` + `vol_volume_*` (side by side, one blank spacer
        column between blocks). A block over Excel's row limit is written in full to
        '{sheet}_{prefix}_overflow.csv' beside the xlsx and truncated in the sheet.
      * 'metadata' — the source metadata rows of the exported samples, plus
        n_<block>_after_outlier_rejection (cells written per block).
      * 'README' — source, date, and the outlier rejection applied.

    Pass the load_ifxm records AFTER reject_outliers (the ones the ridge / box plots use), so the
    file holds exactly the plotted cells: gated upstream, finite, and — with the default joint
    rejection — a paired cell dropped on any prop is absent from the whole row. Without
    reject_outliers it holds the gated cells. load_ifxm_paired records would omit unpaired samples."""
    from datetime import datetime

    xlsx = _open_ifxm_xlsx(compiled_dir)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    meta = pd.read_excel(xlsx, sheet_name="metadata")
    skey = "sheet_name" if "sheet_name" in meta.columns else "sample_name"

    written, counts = [], {}
    with pd.ExcelWriter(out_path, engine="openpyxl") as xw:
        sheets = []
        for r in records:
            sheet = r.get("sheet")
            blocks = _export_blocks(r)
            if sheet is None or not blocks:
                continue
            sheets.append((str(sheet), blocks))
            for block, _, df in blocks:
                counts[(str(sheet), block)] = len(df)
        # metadata first, matching experiment_data.xlsx
        keep = [str(s) for s, _ in sheets]
        m = meta[meta[skey].astype(str).isin(keep)].copy()
        for block in dict.fromkeys(b for (_, b) in counts):
            m[f"n_{block}_after_outlier_rejection"] = [
                counts.get((str(s), block), np.nan) for s in m[skey]]
        m.to_excel(xw, sheet_name="metadata", index=False)

        for sheet, blocks in sheets:
            col = 0
            for _, prefix, df in blocks:
                if len(df) > _EXCEL_MAX_ROWS:
                    df.to_csv(out_path.parent / f"{sheet}_{prefix}_overflow.csv", index=False)
                    df = df.iloc[:_EXCEL_MAX_ROWS]
                df.to_excel(xw, sheet_name=sheet, index=False, startcol=col)
                col += df.shape[1] + 1   # one blank spacer column between blocks
            written.append(sheet)

        specs = list(dict.fromkeys(s for r in records for s in r.get("outlier_rejection", [])))
        readme = [
            ("source", str(xlsx)),
            ("generated", datetime.now().strftime("%Y-%m-%d %H:%M")),
            ("contents", "Per-cell mass / volume / density of the cells shown in the figures: "
                         "gated upstream by compile_experiment.py, non-finite values dropped, "
                         "then outlier rejection as below."),
            ("outlier rejection", " | ".join(specs) if specs else "none applied"),
            ("joint rejection", "Paired samples (pair_ block): one row per cell, a cell outside "
                                "any selected property's cutoffs is removed from the whole row. "
                                "Unpaired mass-only / volume-only samples: trimmed on their one "
                                "property."),
            ("columns", "pair_cell_id, pair_mass_pg (pg), pair_volume_fl (fL), "
                        "pair_cell_density_g_per_mL (absolute, g/mL); unpaired: mass_mass_pg, "
                        "vol_cell_id + vol_volume_fl (or legacy vol_volume_fL / vol_volume_au; "
                        "vol_cell_id only when the source block had it)."),
            ("metadata", "Source metadata rows of the exported samples; "
                         "n_<block>_after_outlier_rejection = cells written per block."),
            ("samples", f"{len(written)}"),
            ("reload", f'tk.load_ifxm(r"{out_path.resolve()}")  (pass this file path, not its '
                       f'folder: a folder makes the loader look for experiment_data.xlsx)'),
        ]
        pd.DataFrame(readme, columns=["field", "value"]).to_excel(
            xw, sheet_name="README", index=False)
    print(f"  processed data: {len(written)} samples -> {out_path}")
    return out_path


_CACHE_PT      = "concat_vqvae_cache.pt"                # compile_experiment.py's crop-cache pair
_CACHE_PARQUET = "concat_vqvae_cache_metadata.parquet"


def _record_cell_ids(r):
    """The per-sample integer ids of a load_ifxm record's kept cells, or None if it has none
    (paired: `cell_id`, row-aligned with the props; unpaired volume-only: prop_cell_id['vol'];
    stain sample: prop_cell_id['mass'], the imaged cells matched to its kept SMR peaks; other
    mass-only samples have no imaged cells)."""
    pid = r.get("prop_cell_id") or {}
    if "cell_id" in r:
        ids = r["cell_id"]
    elif "vol" in pid:
        ids = pid["vol"]
    elif r.get("fl_stain"):
        ids = pid.get("mass")
    else:
        ids = None
    if ids is None:
        return None
    ids = np.asarray(ids, float)
    return ids[np.isfinite(ids)].astype(np.int64)


def export_processed_cache(records, compiled_dir, out_pt) -> Path | None:
    """Write the VQ-VAE crop cache cropped to the plotted cells: only the crops of cells kept in
    `records`, so the images match the biophysical data exactly (gated upstream, finite, joint
    outlier rejection). Pass the SAME load_ifxm records given to export_processed, after
    reject_outliers.

    Reads compile_experiment.py's concat_vqvae_cache.pt + concat_vqvae_cache_metadata.parquet from
    `compiled_dir` and writes `out_pt` plus `<out_pt stem>_metadata.parquet` beside it (the names
    VAEImagingAnalysis' run_pipeline.py looks for, so `--data <out_pt's dir>` trains on it). Every
    tensor is kept; in the parquet `cache_row` is renumbered (still indexes the new tensors) and the
    compiled cache's row is kept as `cache_row_compiled`. Samples absent from `records` lose all
    their crops. Matches cells on (sample_name, cell_id_source), or (sample_name, cell_id) for
    caches compiled before cell_id was namespaced.

    Torch-free and streamed (vqvae_cache_io.py, which must sit next to this file — copy it into the
    analysis dir with the toolkit). Needs pyarrow. Returns `out_pt`, or None (with a note) when the
    compiled dir has no crop cache."""
    try:
        import pyarrow.parquet as pq
        import vqvae_cache_io as vci
    except ImportError as exc:
        raise ImportError(
            f"export_processed_cache needs pyarrow and vqvae_cache_io.py next to the toolkit "
            f"(copy it from the plugin's skills/plot-experiment/ dir): {exc}") from exc

    xlsx = _open_ifxm_xlsx(compiled_dir)
    pt_in, pq_in = xlsx.parent / _CACHE_PT, xlsx.parent / _CACHE_PARQUET
    if not (pt_in.exists() and pq_in.exists()):
        print(f"  note: no crop cache in {xlsx.parent.name} (compiled with --no-vqvae?); "
              f"nothing to crop")
        return None
    out_pt = Path(out_pt)
    pq_out = out_pt.with_name(out_pt.stem + "_metadata.parquet")

    # kept cell ids per compiled sample_name
    wanted = _wanted_cell_ids(records, xlsx)

    names = pq.ParquetFile(str(pq_in)).schema_arrow.names
    key = "cell_id_source" if "cell_id_source" in names else "cell_id"
    t = pq.read_table(str(pq_in), columns=["sample_name", key])
    samples = np.asarray(t.column("sample_name").to_pylist(), dtype=object)
    cids = t.column(key).to_numpy(zero_copy_only=False)
    keep = np.zeros(len(samples), bool)
    print(f"  crop cache: {pt_in.name} ({len(samples):,} crops) -> {out_pt.name}")
    for sample in dict.fromkeys(samples):
        rows = samples == sample
        want = wanted.get(sample)
        if not want:
            print(f"    {sample}: not in the plotted records, all {int(rows.sum()):,} crops "
                  f"dropped")
            continue
        ids = np.asarray(cids[rows], float)
        hit = np.isfinite(ids) & np.isin(np.where(np.isfinite(ids), ids, -1).astype(np.int64),
                                         np.fromiter(want, np.int64))
        keep[np.flatnonzero(rows)[hit]] = True
        n_cells = len(np.unique(ids[hit]))
        no_crops = len(want) - n_cells
        print(f"    {sample}: {n_cells:,} cells, {int(hit.sum()):,}/{int(rows.sum()):,} crops kept"
              + (f" ({no_crops:,} plotted cells have no crops)" if no_crops else ""))
    missing = sorted(set(wanted) - set(samples.tolist()))
    if missing:
        print(f"  [warn] plotted samples with no crops in the cache: {missing}")

    shapes = vci.filter_cache(pt_in, pq_in, keep, out_pt, pq_out)
    shape_txt = ", ".join(f"{k} {v}" for k, v in shapes.items())
    print(f"  cropped cache: {int(keep.sum()):,} crops ({shape_txt}) -> {out_pt}")
    return out_pt


def _wanted_cell_ids(records, xlsx) -> dict:
    """{compiled sample_name: set of kept per-sample cell ids} over load_ifxm records (union,
    should records repeat a sample). Warns for imaged samples whose block has no ids."""
    meta = pd.read_excel(xlsx, sheet_name="metadata")
    skey = "sheet_name" if "sheet_name" in meta.columns else "sample_name"
    sample_of = dict(zip(meta[skey].astype(str), meta["sample_name"].astype(str)))
    wanted: dict[str, set] = {}
    for r in records:
        ids = _record_cell_ids(r)
        sample = sample_of.get(str(r.get("sheet")), str(r.get("sample")))
        if ids is None:
            if r.get("props", {}).get("vol", _EMPTY).size:
                print(f"  [warn] {sample}: no per-cell ids in its block (older workbook?); its "
                      f"cells are left out")
            elif r.get("fl_stain"):
                print(f"  [warn] {sample}: stain sample without mass_cell_id (compiled before "
                      f"it was written; recompile); its cells are left out")
            continue
        wanted.setdefault(sample, set()).update(ids.tolist())
    return wanted


VIT_CROPPED_SUFFIX = "_out-rej"   # <source bundle>_out-rej/, beside the source


def export_processed_vit_cache(records, compiled_dir, out_dir=None, *,
                               vit_cache=None) -> Path | None:
    """Write the vision transformer cache (smr_vision bundle) cropped to the plotted cells:
    only the frames of cells kept in `records`, so smr_vision sees exactly the cells of the
    figures, statistics and processed xlsx (gated upstream, finite, joint outlier rejection).
    Pass the SAME load_ifxm records given to export_processed, after reject_outliers.

    The source bundle is `vit_cache` (the `<experiment>_vit_cache/` dir itself, or the
    `*_compiled` dir holding it): normally the raw-data compile on the local D drive, cropped in
    place there, since the analysis data dir (Dropbox) holds no copy of it; default: the one in
    `compiled_dir`, if it has one. Its compile must be the
    one the records came from: when the bundle's folder holds an experiment_data.xlsx, it must be
    byte-identical to `compiled_dir`'s, else this raises. `out_dir` defaults to
    `<source bundle>_out-rej/` beside the source bundle.

    Writes a bundle of the same layout to `out_dir` (a dir, replaced if it exists): the
    `<experiment>_CELLGROUPED.hdf5` + `_metadata.parquet` (same names as the source, so
    `smr_vision init <run> --hdf5 <out_dir>/<experiment>_CELLGROUPED.hdf5` works as on the
    compiled one), samples.tsv, and fl_strips.h5 if the source has it. A frame is kept iff its
    (`sample_name`, `cell_id_source`) is a kept cell of `records`: a paired sample's pair_cell_id,
    a volume-only sample's vol_cell_id, a stain sample's mass_cell_id (the imaged cells matched to
    its kept SMR peaks; it is trimmed on mass alone). frame_index is renumbered (the source's is
    kept as frame_index_compiled in the parquet); cell / peak ids are unchanged. Samples absent
    from `records` lose all their frames and leave samples.tsv.

    Streamed (vit_cache_io.py, which must sit next to this file — copy it into the analysis dir
    with the toolkit). Needs h5py and pyarrow. Returns `out_dir`, or None (with a note) when the
    compiled dir has no transformer cache."""
    try:
        import vit_cache_io as vti
    except ImportError as exc:
        raise ImportError(
            f"export_processed_vit_cache needs h5py, pyarrow and vit_cache_io.py next to the "
            f"toolkit (copy it from the plugin's skills/plot-experiment/ dir): {exc}") from exc

    import filecmp

    xlsx = _open_ifxm_xlsx(compiled_dir)
    if vit_cache is None:
        bundle = vti.find_bundle(xlsx.parent)
    else:
        src = Path(vit_cache)
        if not src.is_dir():
            raise FileNotFoundError(f"vit_cache {src} is not a directory")
        bundle = src if src.name.endswith(vti.BUNDLE_SUFFIX) else vti.find_bundle(src)
    if bundle is None:
        where = xlsx.parent if vit_cache is None else Path(vit_cache)
        print(f"  note: no vision transformer cache in {where} (compiled with --no-vit, or "
              f"not copied there; pass vit_cache=<its D:\\raw_data\\... path>); nothing to crop")
        return None
    sibling = bundle.parent / "experiment_data.xlsx"
    if sibling.is_file() and sibling.resolve() != xlsx.resolve() and \
            not filecmp.cmp(sibling, xlsx, shallow=False):
        raise ValueError(
            f"{bundle} belongs to a different compile: its {sibling} differs from the plotted "
            f"{xlsx}. Point vit_cache at the bundle of the compile the records came from.")
    out_dir = Path(out_dir) if out_dir is not None else \
        bundle.with_name(bundle.name + VIT_CROPPED_SUFFIX)
    if out_dir.resolve() == bundle.resolve():
        raise ValueError(f"out_dir is the source bundle itself ({bundle})")
    wanted = _wanted_cell_ids(records, xlsx)

    fc = vti.frame_cells(bundle)
    samples = fc["sample_name"].astype(str).to_numpy(dtype=object)
    cids = fc["cell_id_source"].to_numpy()
    keep = np.zeros(len(fc), bool)
    print(f"  transformer cache: {bundle.name} ({len(fc):,} frames, "
          f"{vti.bundle_bytes(bundle) / 1e9:.1f} GB) -> {out_dir}")
    for sample in dict.fromkeys(samples):
        rows = samples == sample
        n_cells_src = len(np.unique(cids[rows]))
        want = wanted.get(sample)
        if not want:
            print(f"    {sample}: not in the plotted records, all {n_cells_src:,} cells "
                  f"({int(rows.sum()):,} frames) dropped")
            continue
        hit = np.isin(cids[rows].astype(np.int64), np.fromiter(want, np.int64))
        keep[np.flatnonzero(rows)[hit]] = True
        n_cells = len(np.unique(cids[rows][hit]))
        absent = len(want) - n_cells
        print(f"    {sample}: {n_cells:,}/{n_cells_src:,} cells, "
              f"{int(hit.sum()):,}/{int(rows.sum()):,} frames kept"
              + (f" ({absent:,} plotted cells are not in the cache)" if absent else ""))
    missing = sorted(set(wanted) - set(samples.tolist()))
    if missing:
        print(f"  [note] plotted samples not in the transformer cache: {missing}")
    if not keep.any():
        print("  [warn] no plotted cell is in the transformer cache; nothing written")
        return None

    need = vti.bundle_bytes(bundle) * keep.mean() * 1.05
    out_dir.parent.mkdir(parents=True, exist_ok=True)
    free = shutil.disk_usage(out_dir.parent).free
    if need > free:
        raise OSError(f"the cropped transformer cache needs ~{need / 1e9:.1f} GB, "
                      f"{out_dir.parent} has {free / 1e9:.1f} GB free")
    res = vti.filter_bundle(bundle, keep, out_dir, log=print)
    print(f"  cropped transformer cache: {len(res['samples'])} samples, {res['cells']:,} cells, "
          f"{res['frames']:,} frames" + (f", {res['strips']:,} FL strips" if res["strips"] else "")
          + f" ({vti.bundle_bytes(out_dir) / 1e9:.1f} GB) -> {out_dir}")
    return out_dir


# ---------------------------------------------------------------------------
# High-level: infer a plot plan, show it, execute it
# ---------------------------------------------------------------------------
def _has_replicates(records, group_col, roles) -> bool:
    """True when some (stratum, group) position of replicate_summary holds >= 2 samples."""
    scols = strata_cols(records, group_col, roles)
    return any(len(rs) > 1 for _, _, rs in _positions(records, group_col, scols, roles))


# Which deck each figure type goes to. build_plan(main_extra=[...]) moves aux types to the main deck.
AUX_KINDS = ("ridge", "replicate_summary", "quantile_shift", "timecourse_by", "scatter_by")


def build_plan(records, datatype, *, roles=None, props=None, comparisons=None, references=None,
               scatter_pairs=None, grid_pairs=None, grid_skip=(), heatmap_stats_for=None,
               main_extra=(), max_samples=MAX_BOX_SAMPLES, breakouts=False) -> dict:
    """The plot plan. Main deck (<exp>_figures), per property:
      - every heatmap detect_grids finds (minus `grid_skip` pairs, plus `grid_pairs` the user asked
        for), averaged + individual; tested against a control only for pairs in `heatmap_stats_for`
        ({(x, y): {"axis": col, "ref": value} or {"cell": (xv, yv)}});
      - per chosen comparison, a fold_change forest when its effect column has a confirmed
        reference in `references`;
      - per chosen comparison, the box plot(s), at most `max_samples` samples each.
    Aux deck (<exp>_aux), per property and chosen comparison: replicate summaries, decile shifts,
    ridges, timecourses (with a time column); then the property-vs-property scatters.
    `comparisons`: the user's picks, a list of column names and (col, col) crosses, or {"cols": (col, col), "trim": False} to keep levels without a
    counterpart. None are drawn
    by default: the candidates are in 'suggested' for render_plan to list.
    `main_extra`: aux types (AUX_KINDS) the user asked to have in the main deck.
    breakouts=True adds plot_grouped's per-group figures (their own deck, on request).
    Each spec: {fn, prop, kwargs, rationale, records, deck}."""
    roles = roles or infer_roles(records)
    present = {k for r in records for k, v in r["props"].items() if len(v) > 0}
    props = [p for p in (props if props is not None else [p for p, _ in IFXM_PROPS + COULTER_PROPS])
             if p in present]
    time_col = _find_time_col(records, roles)
    group_cols = [c for c, i in roles.items() if i["role"] in _GROUP_ROLES]
    refs = {}
    for gc, v in (references or {}).items():
        if gc not in group_cols:
            print(f"  build_plan: REFERENCES names '{gc}', which is not a grouping column "
                  f"(role {roles.get(gc, {}).get('role', 'absent')}) — ignored")
            continue
        refs[gc] = _match_value(records, gc, v)     # raises if the value isn't present
    untrimmed = {tuple(c["cols"]) for c in (comparisons or [])
                 if isinstance(c, dict) and not c.get("trim", True)}
    picks = [(c,) if isinstance(c, str) else tuple(c["cols"] if isinstance(c, dict) else c)
             for c in (comparisons or [])]
    for p in [p for p in picks if any(c not in group_cols for c in p)]:
        print(f"  WARNING: build_plan: comparison {' × '.join(p)} skipped — not all grouping columns "
              f"of the {datatype} data ({group_cols})")
        picks.remove(p)
    design = design_columns(records, roles, references=refs, prefer={c for p in picks for c in p})
    scopes = []
    for p in picks:
        s = scope_comparison(records, p, roles, design=design, trim=p not in untrimmed)
        if s["n"]:
            scopes.append(s)
        else:
            print(f"  build_plan: nothing to compare for {' × '.join(p)} — skipped")

    grids, skipped = detect_grids(records, roles, references=refs)
    drop = {frozenset(p) for p in grid_skip}
    grids = [g for g in grids if frozenset(g["cols"]) not in drop]
    extra_kw = {}
    for gp in (grid_pairs or []):
        kw = dict(gp) if isinstance(gp, dict) else {"cols": tuple(gp)}
        cols = tuple(kw.pop("cols"))
        extra_kw[frozenset(cols)] = kw
        if frozenset(cols) not in {frozenset(g["cols"]) for g in grids}:
            s = scope_comparison(records, cols, roles, design=design, trim=False)
            grids.append(dict(s, shape=tuple(len(_levels(s["records"], c)) for c in cols),
                              filled=len(s["groups"]), repeats={}))
    h_stats = {frozenset(k): v for k, v in (heatmap_stats_for or {}).items()}
    unknown = set(h_stats) - {frozenset(g["cols"]) for g in grids}
    if unknown:
        print(f"  build_plan: heatmap statistics asked for {[' × '.join(u) for u in unknown]}, "
              f"which has no heatmap — ignored")

    plots = []

    def add(fn, prop, kwargs, why, recs, kind=None):
        aux = (kind or fn) in AUX_KINDS and (kind or fn) not in main_extra
        plots.append({"fn": fn, "prop": prop, "kwargs": kwargs, "rationale": why, "records": recs,
                      "deck": "breakouts" if fn == "plot_grouped" else "aux" if aux else "main"})
    for prop in props:
        for g in grids:
            st = h_stats.get(frozenset(g["cols"]))
            if st and "cell" in st and g["cols"] not in heatmap_stats_for:   # given as (y, x)
                st = {"cell": tuple(st["cell"])[::-1]}
            add("grid_heatmap", prop, {"cols": g["cols"], "stats": st, "note": scope_note(g, roles),
                                       **extra_kw.get(frozenset(g["cols"]), {})},
                f"{' × '.join(g['cols'])}, averaged + individual samples"
                + (" (stats)" if st else ""), g["records"])
        tests = []
        for s in scopes:
            outer, effect = _axes_of(s)
            if effect in refs and refs[effect] in _levels(s["records"], effect):
                kw = {"group_col": effect, "reference": refs[effect], "note": scope_note(s, roles),
                      "strata": (outer,) if outer else (), "name": _file_tag(s["cols"])}
                recs, why = s["records"], (f"{effect}: % change vs {refs[effect]}"
                                           + (f" within each {outer}" if outer else ""))
                at_ref = [r for r in recs if rget(r, effect) == refs[effect]]
                if outer and len(_levels(at_ref, outer)) == 1:
                    # the control exists at one level of the other column only (dmso at dose 0, or
                    # at 300 mOsm): every condition is compared with that one
                    joined = " × ".join(col_label(c) for c in s["cols"])
                    recs = [dict(r, meta={**r["meta"], joined: " | ".join(
                        value_label(c, rget(r, c), roles) for c in s["cols"])}) for r in recs]
                    ref = rget(recs[next(i for i, r in enumerate(s["records"]) if r is at_ref[0])],
                               joined)
                    kw.update(group_col=joined, reference=ref, strata=())
                    why = f"{joined}: % change vs {ref}"
                tests.append((recs, kw))
                add("fold_change", prop, kw, why, recs)
        for kind in ("box", "ridge"):
            for s in scopes:
                add("comparison_plot", prop, {"scope": s, "kind": kind, "max_samples": max_samples},
                    f"{kind}: {' × '.join(s['cols'])} ({s['n']} of {s['total']} samples)",
                    s["records"], kind)
        for recs, kw in tests:
            add("replicate_summary", prop, kw, "per-sample medians + stats", recs)
            add("quantile_shift", prop, kw, "decile shift", recs)
        if time_col:
            for s in scopes or [None]:
                recs, col = (s["records"], "-x-".join(s["cols"])) if s else (records, None)
                if s and len(s["cols"]) > 1:
                    recs = [dict(r, meta={**r["meta"], col: " | ".join(
                        str(rget(r, c)) for c in s["cols"])}) for r in recs]
                add("timecourse_by", prop, {"time_col": time_col, "series_col": col},
                    f"timecourse over {time_col}" + (f" by {col}" if col else ""), recs)
        if breakouts:
            for gc in design["use"]:
                add("plot_grouped", prop, {"group_col": gc}, f"per-{gc} detail", records)
    for (px, py, xl, yl) in (scatter_pairs or []):
        if px not in present or py not in present:
            continue  # e.g. a mass-only experiment has no density/volume to scatter against
        gc = scopes[0]["cols"][0] if scopes else next(iter(design["use"]), None)
        add("scatter_by", f"{py}_vs_{px}", {"prop_x": px, "prop_y": py, "xlabel": xl, "ylabel": yl,
                                            "color_col": gc},
            "per-cell scatter, a panel per sample" + (f", colored by {gc}" if gc else ""), None)
    times = []
    if time_col:
        counts = [sum(rget(r, time_col) == v for r in records) for v in _levels(records, time_col)]
        if 1 < len(counts) <= 8 and min(counts) > 1:
            times = [time_col, sorted(_levels(records, time_col), key=str)]
    return {"roles": roles, "props": props, "plots": plots, "design": design, "scopes": scopes,
            "grids": grids, "grids_skipped": skipped, "references": refs,
            "suggested": suggest_comparisons(records, roles, references=refs,
                                             max_samples=max_samples),
            "blanks": suggest_blanks(records, roles), "pooled_times": times,
            "max_samples": max_samples, "cell_counts": render_cell_counts(records)}


def _scope_line(s, roles) -> str:
    note = scope_note(s, roles)
    return (f"{' × '.join(s['cols'])}: {s['n']} of {s['total']} samples, {len(s['groups'])} "
            f"conditions" + (f" ({note})" if note else ""))


def render_plan(plan) -> str:
    """Human-readable plan: inferred roles, blanks, which columns count as conditions, the
    candidate comparisons (for the user to pick from), references, heatmaps and the figures per
    deck — the text to show the user before generating anything."""
    roles, design = plan["roles"], plan["design"]
    lines = ["Inferred metadata roles:"]
    n_struct = sum(i["role"] == "structural" for i in roles.values())
    if n_struct:
        lines.append(f"  ({n_struct} pipeline columns ignored)")
    for col, i in roles.items():
        if i["role"] == "structural":
            continue
        flag = "  [CONFIRM]" if i["confirm"] else ""
        unit = f" [{i['unit']}]" if i.get("unit") else ""
        lines.append(f"  - {col}: {i['role']}{unit} — {i['reason']}{flag}")
    if plan["blanks"]:
        lines += ["", "Blank cells — ask: a control level, or not applicable? (BLANKS)"]
        for c, b in plan["blanks"].items():
            guess = (f"looks like a control level → {{{c!r}: {b['suggest']!r}}}" if b["suggest"]
                     else "looks not applicable")
            lines.append(f"  - {c}: {b['n']} of {b['total']} samples blank; {guess} ({b['why']})")
    if design["dropped"]:
        lines += ["", "Columns not used for comparisons:"]
        lines += [f"  - {c}: {why}" for c, why in design["dropped"].items()]
    if plan["pooled_times"]:
        c, vals = plan["pooled_times"]
        lines += ["", f"NOTE: {c} has repeated time points ({', '.join(map(str, vals))}). Plots and "
                      f"statistics POOL them; to split by time set ROLE_OVERRIDES[{c!r}] = 'ordered'."]
    lines += ["", f"Candidate box-plot comparisons — the user picks (COMPARISONS); at most "
                  f"{plan['max_samples']} samples per plot:"]
    for name, title in (("single", "one column"), ("cross", "cross products")):
        for s in plan["suggested"][name]:
            how = ("one box per condition" if s["collapse"]
                   else f"{s['plots']} plot{'s' * (s['plots'] > 1)}")
            picked = "  [PICKED]" if any(set(s["cols"]) == set(p["cols"]) for p in plan["scopes"]) else ""
            lines.append(f"  - [{title}] {_scope_line(s, roles)}; {how}{picked}")
    lines += ["", "Heatmaps (always included unless in GRID_SKIP; ask about statistics + control):"]
    for g in plan["grids"]:
        (nx, ny) = g["shape"]
        n1 = sum(n < 2 for n in g["groups"].values())
        lines.append(f"  - {_scope_line(g, roles)}; {nx}×{ny}, {g['filled']}/{nx * ny} blocks filled, "
                     f"{n1} with a single sample (can't be tested)")
    if not plan["grids"]:
        lines.append("  - none detected")
    lines += [f"  - not {' × '.join(c)}: {why}" for c, why in plan["grids_skipped"]]
    lines += ["", "Statistics reference (control) per column — stats only for confirmed ones (REFERENCES):"]
    for c in dict.fromkeys([*plan["references"], *design["use"]]):
        if c in plan["references"]:
            lines.append(f"  - {c}: reference = {plan['references'][c]!r} (stats ON)")
        elif c in design["refs"]:
            lines.append(f"  - {c}: suggested reference = {design['refs'][c]!r} — used to hold this "
                         f"column fixed, NOT for stats until confirmed")
        else:
            lines.append(f"  - {c}: no obvious control — ask the user")
    for deck in ("main", "aux", "breakouts"):
        specs = [p for p in plan["plots"] if p["deck"] == deck]
        if specs:
            lines += ["", f"Figures for the {deck} deck ({len(specs)} specs):"]
            lines += [f"  - {p['fn']}({p['prop']}) — {p['rationale']}" for p in specs]
    lines += ["", plan["cell_counts"]]
    return "\n".join(lines)


_COMBINATORS = None
# Names written by _save while a collect_figures block is open
_SAVED = None
SECTIONS = ("Density", "Volume", "Mass", "Property vs property", "Other")
_PROP_SECTION = {"density": "Density", "vol": "Volume", "volume": "Volume", "mass": "Mass"}


class collect_figures:
    """`with tk.collect_figures(figures, prop="density", deck="main"): ...` adds every figure saved
    in the block to `figures`, the list the decks are built from (save_decks). Use it for
    hand-rolled figures; autoplot does it for the plan's. deck: 'main', 'aux' or 'breakouts'."""

    def __init__(self, figures, prop=None, deck="main"):
        self.figures, self.deck = figures, deck
        self.section = "Property vs property" if "_vs_" in str(prop) else \
            _PROP_SECTION.get(prop, "Other")

    def __enter__(self):
        global _SAVED
        self.outer, _SAVED = _SAVED, []
        return self.figures

    def __exit__(self, *exc):
        global _SAVED
        self.figures += [{"path": p, "section": self.section, "deck": self.deck} for p in _SAVED]
        _SAVED = self.outer
        return False


def autoplot(records, plan, datatype, fig_dir, prop_labels=None, paired_records=None) -> list:
    """Execute a plan's PlotSpecs. Distribution plots run on each spec's own (scoped) records;
    scatter_by specs run on `paired_records` (row-aligned, from load_ifxm_paired) — pass it whenever
    the plan has scatter pairs, or those specs are skipped. `prop_labels`: {prop: axis_label}.
    Returns the figures made, [{path, section, deck}], for save_decks. Raises before plotting if
    the two record sets hold different cells (check_same_cells)."""
    global _COMBINATORS
    if _COMBINATORS is None:
        _COMBINATORS = {"plot_grouped": plot_grouped, "comparison_plot": comparison_plot,
                        "timecourse_by": timecourse_by, "scatter_by": scatter_by,
                        "grid_heatmap": grid_heatmap, "replicate_summary": replicate_summary,
                        "fold_change": fold_change, "quantile_shift": quantile_shift}
    check_same_cells(records, paired_records, "autoplot")
    labels = prop_labels or {}
    roles = plan["roles"]
    warned = False
    figures = []
    for spec in plan["plots"]:
        fn, prop = _COMBINATORS[spec["fn"]], spec["prop"]
        kw = dict(spec["kwargs"], roles=roles)
        with collect_figures(figures, prop, spec["deck"]):
            if spec["fn"] == "scatter_by":
                if paired_records is None:
                    if not warned:
                        print("  (skipping scatter specs — pass paired_records=load_ifxm_paired(...))")
                        warned = True
                    continue
                fn(paired_records, datatype=datatype, fig_dir=fig_dir, **kw)
            else:
                fn(spec["records"], prop, labels.get(prop, prop), datatype, fig_dir, **kw)
    return figures


# ---------------------------------------------------------------------------
# PowerPoint export
# ---------------------------------------------------------------------------
_COUNT_ROWS_PER_SLIDE = 15


def _add_count_slides(prs, layout, label, records) -> int:
    """Cell-count table slide(s) for one dataset: a row per sample, columns before gating / after
    gating / after outlier rejection per prop. Long sample lists continue on extra slides."""
    from pptx.enum.text import PP_ALIGN
    from pptx.util import Inches, Pt

    rows = cell_count_rows(records)
    if not rows:
        return 0
    header, body, caption = _count_table(rows)
    chunks = [body[i:i + _COUNT_ROWS_PER_SLIDE] for i in range(0, len(body), _COUNT_ROWS_PER_SLIDE)]
    margin, width = Inches(0.4), prs.slide_width - Inches(0.8)
    for k, chunk in enumerate(chunks, 1):
        slide = prs.slides.add_slide(layout)
        title = f"Cells per sample — {label}" + (f" ({k}/{len(chunks)})" if len(chunks) > 1 else "")
        tb = slide.shapes.add_textbox(margin, Inches(0.25), width, Inches(0.6)).text_frame
        tb.text = title
        tb.paragraphs[0].runs[0].font.size = Pt(24)
        tb.paragraphs[0].runs[0].font.bold = True

        n_rows = len(chunk) + 1
        table = slide.shapes.add_table(n_rows, len(header), margin, Inches(1.0), width,
                                       Inches(0.32) * n_rows).table
        sample_w = Inches(3.4)
        other_w = int((width - sample_w) / (len(header) - 1))
        table.columns[0].width = sample_w
        for j in range(1, len(header)):
            table.columns[j].width = other_w
        for i, cells in enumerate([header] + chunk):
            for j, text in enumerate(cells):
                cell = table.cell(i, j)
                cell.text = text
                para = cell.text_frame.paragraphs[0]
                for run in para.runs:
                    run.font.size = Pt(11 if i else 10)
                    run.font.bold = i == 0
                if j >= 2 and i:
                    para.alignment = PP_ALIGN.RIGHT

        cap = slide.shapes.add_textbox(margin, prs.slide_height - Inches(0.75), width,
                                       Inches(0.5)).text_frame
        cap.word_wrap = True
        cap.text = caption
        cap.paragraphs[0].runs[0].font.size = Pt(11)
    return len(chunks)


_META_ROWS_PER_SLIDE = 20


def _metadata_table(records) -> tuple:
    """(header, rows) of the samples' meta_* columns: a row per sample in metadata order, 'meta_'
    stripped from the labels, blank cells left blank. ([], []) without any such column."""
    cols = [c for c in dict.fromkeys(c for r in records for c in r["meta"]) if c.startswith("meta_")]
    if not cols:
        return [], []

    def text(v):
        return "" if v is None else f"{v:g}" if isinstance(v, (float, np.floating)) else str(v)
    return (["Sample"] + [c[len("meta_"):] for c in cols],
            [[str(r["sample"])] + [text(rget(r, c)) for c in cols] for r in records])


def _add_metadata_slides(prs, layout, label, records) -> int:
    """Table slide(s) of every sample's meta_* annotations (_metadata_table), columns as wide as
    their text needs. More than _META_ROWS_PER_SLIDE samples continue on extra slides."""
    from pptx.enum.text import MSO_ANCHOR
    from pptx.util import Inches, Pt

    header, body = _metadata_table(records)
    if not body:
        print(f"  no meta_* columns in the {label} metadata — no sample table")
        return 0
    n = _META_ROWS_PER_SLIDE
    chunks = [body[i:i + n] for i in range(0, len(body), n)]
    margin, width = Inches(0.4), prs.slide_width - Inches(0.8)
    # longest text per column; a header may wrap at '_' / '-', so only its longest piece counts
    need = [max([len(row[j]) for row in body]
                + [len(x) for x in re.split(r"[_\s-]", header[j])] + [4]) + 2
            for j in range(len(header))]
    size = min(11, max(7, int(width / 12700 / (0.56 * sum(need)))))       # pt that fits the widths
    for k, chunk in enumerate(chunks, 1):
        slide = prs.slides.add_slide(layout)
        title = f"Samples — {label}" + (f" ({k}/{len(chunks)})" if len(chunks) > 1 else "")
        tb = slide.shapes.add_textbox(margin, Inches(0.2), width, Inches(0.55)).text_frame
        tb.text = title
        tb.paragraphs[0].runs[0].font.size = Pt(24)
        tb.paragraphs[0].runs[0].font.bold = True
        table = slide.shapes.add_table(len(chunk) + 1, len(header), margin, Inches(0.85), width,
                                       Inches(0.29) * (len(chunk) + 1)).table
        for j, w in enumerate(need):
            table.columns[j].width = int(width * w / sum(need))
        for i, cells in enumerate([header] + chunk):
            for j, value in enumerate(cells):
                cell = table.cell(i, j)
                cell.margin_top = cell.margin_bottom = Inches(0.03)
                cell.margin_left = cell.margin_right = Inches(0.06)
                cell.vertical_anchor = MSO_ANCHOR.MIDDLE
                cell.text = value
                for run in cell.text_frame.paragraphs[0].runs:
                    run.font.size = Pt(size)
                    run.font.bold = i == 0
    return len(chunks)


# plot_grouped's per-group detail figures ({datatype}_{prop}_{ridge|box}_{col}={value}.png): one
# figure per value of the grouping column. Made only on request (build_plan(breakouts=True));
# save_pptx(breakout_out=...) then puts them in their own deck, and save_pptx(skip_breakouts=True)
# leaves any already on disk out. Per-group scatters are not breakouts; they stay in the main deck.
_BREAKOUT_RE = re.compile(r"_(ridge|box)_(?!by_).*=")


def is_breakout(png_name) -> bool:
    """True for plot_grouped's per-group detail figures (see _BREAKOUT_RE)."""
    return bool(_BREAKOUT_RE.search(Path(png_name).name))


def _write_deck(pngs, out_path, count_tables=None, sections=None, sample_tables=None) -> int:
    from PIL import Image as PILImage
    from pptx import Presentation
    from pptx.util import Inches, Emu

    prs = Presentation()
    slide_w, slide_h = Inches(SLIDE_W_IN), Inches(SLIDE_H_IN)
    prs.slide_width, prs.slide_height = slide_w, slide_h
    blank_layout = prs.slide_layouts[6]

    n_tables = sum(_add_count_slides(prs, blank_layout, label, recs)
                   for label, recs in (count_tables or {}).items() if recs)
    n_meta = sum(_add_metadata_slides(prs, blank_layout, label, recs)
                 for label, recs in (sample_tables or {}).items() if recs)
    for png in pngs:
        img_w, img_h = PILImage.open(png).size
        if img_w / img_h > slide_w / slide_h:
            w, h = slide_w, Emu(int(slide_w * img_h / img_w))
        else:
            h, w = slide_h, Emu(int(slide_h * img_w / img_h))
        left = Emu(int((slide_w - w) // 2))
        top  = Emu(int((slide_h - h) // 2))
        slide = prs.slides.add_slide(blank_layout)
        slide.shapes.add_picture(str(png), left=left, top=top, width=w, height=h)

    if sections:
        _add_sections(prs, ([("Cell counts", n_tables)] if n_tables else [])
                      + ([("Samples", n_meta)] if n_meta else []) + sections)
    prs.save(str(out_path))
    print(f"  saved {Path(out_path).name} ({n_tables + n_meta + len(pngs)} slides"
          + (f", {n_tables} cell-count table" if n_tables else "")
          + (f", {n_meta} sample table" if n_meta else "") + ")")
    return n_tables + n_meta + len(pngs)


def save_pptx(fig_dir, out_path, count_tables=None, breakout_out=None, pattern="*.png",
              lead=None, skip_breakouts=False) -> None:
    """Compile every PNG in fig_dir (matching `pattern`) into a 16:9 deck, one image per slide (centered, aspect-fit).
    Grid heatmaps (*_heatmap_*.png) come first, before every other figure; the rest follow in
    filename order. The deck name should start with the analysis dir's date (e.g. '2026-09-22_<exp>_figures.pptx')
    — a warning is printed if it doesn't. No PNGs (or no fig_dir) -> no deck is written.

    lead: optional filename pattern of figures to put before all others (heatmaps included), e.g.
    TIME_SLOPES_PATTERN for the props-vs-time deck.

    breakout_out: optional path of a second deck (e.g. '<exp>_breakouts.pptx') that takes
    plot_grouped's per-group detail figures (is_breakout: {datatype}_{prop}_{ridge|box}_{col}=
    {value}.png), so out_path keeps only the all-sample figures. None = everything in out_path.

    skip_breakouts: leave the per-group detail figures out of every deck (breakouts not requested;
    the PNGs may be left over from an earlier run). Ignored when breakout_out is given.

    count_tables: optional {label: records} (e.g. {"iFXM": ifxm, "Coulter": coulter}, the records
    that fed the ridge / box plots, after any reject_outliers). Each becomes a table slide at the
    START of the deck (the template does this for the QC deck) — a row per sample: cells before gating, after gating, and after outlier
    rejection per prop (more than 15 samples continue on extra slides)."""
    fig_dir, out_path = Path(fig_dir), Path(out_path)
    if not any(fig_dir.glob(pattern)):
        print(f"  no figures in {fig_dir.name} — {out_path.name} not written")
        return
    for p in (out_path, breakout_out):
        if p is not None and not re.match(r"\d{4}-?\d{2}-?\d{2}", Path(p).name):
            print(f"  WARNING: {Path(p).name} has no date prefix — set EXP_NAME to the full "
                  f"analysis dir name (e.g. '2026-09-22_<exp>')")
    # Grid heatmaps lead the figure slides (after any count tables); the rest stay alphabetical.
    pngs = sorted(fig_dir.glob(pattern), key=lambda p: (
        not (lead and p.match(lead)), "_heatmap_" not in p.name, p.name))
    if breakout_out is not None:
        breakouts = [p for p in pngs if is_breakout(p.name)]
        pngs = [p for p in pngs if not is_breakout(p.name)]
    elif skip_breakouts:
        n_all = len(pngs)
        pngs = [p for p in pngs if not is_breakout(p.name)]
        if n_all > len(pngs):
            print(f"  left {n_all - len(pngs)} per-group detail figures out of {out_path.name} "
                  f"(breakouts not requested)")
    _write_deck(pngs, out_path, count_tables)
    if breakout_out is not None:
        if breakouts:
            _write_deck(breakouts, breakout_out)
        else:
            print(f"  no per-group detail figures — {Path(breakout_out).name} not written")


def _add_sections(prs, sections) -> None:
    """Named slide sections (the collapsible groups in PowerPoint's slide sidebar). `sections`:
    [(name, n_slides)] covering every slide in order. python-pptx has no API for them, so this
    writes the p14:sectionLst extension of presentation.xml."""
    import uuid
    from lxml import etree
    p = "http://schemas.openxmlformats.org/presentationml/2006/main"
    p14 = "http://schemas.microsoft.com/office/powerpoint/2010/main"
    root = prs.part._element
    ext_lst = root.find(f"{{{p}}}extLst")
    if ext_lst is None:
        ext_lst = etree.SubElement(root, f"{{{p}}}extLst")
    ext = etree.SubElement(ext_lst, f"{{{p}}}ext", uri="{521415D9-36F7-43E2-AB2F-B90AF26B5E84}")
    lst = etree.SubElement(ext, f"{{{p14}}}sectionLst", nsmap={"p14": p14})
    ids = iter([s.slide_id for s in prs.slides])
    for name, n in sections:
        sec = etree.SubElement(lst, f"{{{p14}}}section", name=name,
                               id="{" + str(uuid.uuid4()).upper() + "}")
        slides = etree.SubElement(sec, f"{{{p14}}}sldIdLst")
        for _ in range(n):
            etree.SubElement(slides, f"{{{p14}}}sldId", id=str(next(ids)))


def save_decks(figures, main_out, aux_out, breakout_out=None, sample_tables=None) -> None:
    """The main, aux (and, when requested, breakouts) decks from the figures THIS run made
    (autoplot's return value + collect_figures), one image per slide. PNGs left in the fig dir by
    earlier runs never get in. Slides are grouped into PowerPoint sections in the order of
    SECTIONS (density, volume, mass, property vs property, other), in plotting order within each.
    sample_tables: {label: records}, e.g. {"iFXM": ifxm_runs, "Coulter": coulter}. Each opens the aux
    deck as a table of its samples (rows) by meta_* annotations (columns), in a Samples section."""
    for deck, out in (("main", main_out), ("aux", aux_out), ("breakouts", breakout_out)):
        figs = [f for f in figures if f["deck"] == deck]
        if out is None:
            continue
        if not figs:
            print(f"  no {deck} figures — {Path(out).name} not written")
            continue
        if not re.match(r"\d{4}-?\d{2}-?\d{2}", Path(out).name):
            print(f"  WARNING: {Path(out).name} has no date prefix — set EXP_NAME to the full "
                  f"analysis dir name (e.g. '2026-09-22_<exp>')")
        by_sec = [(s, list(dict.fromkeys(f["path"] for f in figs if f["section"] == s)))
                  for s in SECTIONS]
        by_sec = [(s, ps) for s, ps in by_sec if ps]
        _write_deck([p for _, ps in by_sec for p in ps], out,
                    sections=[(s, len(ps)) for s, ps in by_sec],
                    sample_tables=sample_tables if deck == "aux" else None)
        print("    sections: " + ", ".join(f"{s} ({len(ps)})" for s, ps in by_sec))
