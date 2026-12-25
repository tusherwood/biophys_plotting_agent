"""
Reference plotting driver for a compiled/annotated biophysics experiment.

This is the TEMPLATE the plot-experiment skill adapts per experiment. When generating a driver:
  - copy biophys_plot_toolkit.py next to this driver in the analysis directory (so the import
    below resolves locally and the analysis stays self-contained / reproducible),
  - set COMPILED_DIR / COULTER_DIR and FIG_DIR for this experiment,
  - review the printed plan and set ROLE_OVERRIDES for any [CONFIRM] columns.

The toolkit reads whatever hand-added annotation columns exist and classifies each into a role
(boolean / categorical / time / ordered / continuous / label / structural). `build_plan` proposes
plots from those roles plus the choices below (BLANKS, COMPARISONS, REFERENCES, HEATMAP_STATS);
`autoplot` runs them and `save_decks` writes the main and aux decks. Plots are sliced by condition
columns only, never by time. Run with --plan to print the plan and stop before any figure.

Run it with the same Python env that has: numpy, pandas, matplotlib, openpyxl, python-pptx, Pillow,
scipy (p-values; skipped with a warning without it) (+ pyarrow, and vqvae_cache_io.py beside the toolkit, when CROP_CACHE is on;
# + h5py, pyarrow and vit_cache_io.py when CROP_VIT_CACHE is on).
"""
import sys
from pathlib import Path

import biophys_plot_toolkit as tk

# ---------------------------------------------------------------------------
# Per-experiment configuration  (EDIT THESE)
# ---------------------------------------------------------------------------
# The loaders read the raw biophys_helpers outputs directly (no reorg step). Point each at the
# timestamped output dir it needs (set one to None if that half of the experiment doesn't exist):
#   iFXM   -> compile_experiment.py's '<...>_compiled/' dir      (holds experiment_data.xlsx)
#   Coulter-> annotate_coulter_samples.py's '<...>_coulter_sample_annotation/' dir
# EXP_NAME names the deck and MUST keep the analysis dir's date prefix
# (e.g. '2026-09-22_fl5_wnki_conc-curves'). The driver lives in that dir, so derive it; if the dir
# has no YYYY-MM-DD / YYYYMMDD prefix, hardcode the dated name instead.
EXP_NAME     = Path(__file__).resolve().parent.name
COMPILED_DIR = Path(r"C:\path\to\<...>_compiled")                    # iFXM (or None)
COULTER_DIR  = Path(r"C:\path\to\<...>_coulter_sample_annotation")   # Coulter (or None)
# COMPILED_DIR = Path("/Users/you/.../<...>_compiled")              # macOS
# COULTER_DIR  = Path("/Users/you/.../<...>_coulter_sample_annotation")

OUT_ROOT = COMPILED_DIR.parent if COMPILED_DIR else COULTER_DIR.parent
FIG_DIR  = OUT_ROOT / f"{EXP_NAME}_fig"
PPTX_OUT = OUT_ROOT / f"{EXP_NAME}_figures.pptx"
# Aux deck: ridges, replicate summaries, decile shifts, timecourses, property-vs-property scatters.
AUX_PPTX_OUT = OUT_ROOT / f"{EXP_NAME}_aux.pptx"
# Breakouts: plot_grouped's per-group detail figures ({prop}_{ridge|box}_{col}={value}.png) and
# their own deck. Off unless the user asked for them.
BREAKOUTS = False
BREAKOUT_PPTX_OUT = OUT_ROOT / f"{EXP_NAME}_breakouts.pptx"
# Default second deck: per-sample per-cell props vs run time (drift within each run), kept in its
# own fig dir so it doesn't mix into the main deck. iFXM paired samples only.
TIME_FIG_DIR  = OUT_ROOT / f"{EXP_NAME}_vs_time_fig"
TIME_PPTX_OUT = OUT_ROOT / f"{EXP_NAME}_props_vs_time.pptx"
# Default third deck: QC — cells-per-sample tables and bar graphs. Own fig dir, never the main deck.
QC_FIG_DIR  = OUT_ROOT / f"{EXP_NAME}_qc_fig"
QC_PPTX_OUT = OUT_ROOT / f"{EXP_NAME}_qc.pptx"
# D2O-paired dry properties (only when experiment_data.xlsx has a 'pairing' sheet with h2o + d2o
# groups): population dry mass / dry volume / dry density / water content per pair group, plotted
# across the annotation columns. Own fig dir and deck; the figures' table is <DRY_FIG_DIR>/
# dry_properties.csv. FLUID_DENSITY overrides the medium density (g/mL) by sample name or run type,
# e.g. {"d2o": 1.095} or {"<sample>": 1.095}; otherwise each run's category_mean_density (metadata),
# then its pair_media_density_g_per_mL, is used — a run with neither stops with an error naming it.
DRY_FIG_DIR   = OUT_ROOT / f"{EXP_NAME}_dry_fig"
DRY_PPTX_OUT  = OUT_ROOT / f"{EXP_NAME}_dry.pptx"
FLUID_DENSITY = {}
# Default export (iFXM): the plotted cells (gated + post-outlier-rejection) as an xlsx in
# experiment_data.xlsx's layout — one sheet per sample, mass / volume / density columns only.
PROCESSED_XLSX = OUT_ROOT / "processed_data" / f"{EXP_NAME}_processed.xlsx"
# Optional (Claude asks each run): the compiled VQ-VAE crop cache cropped to the same cells, beside
# PROCESSED_XLSX (+ <stem>_metadata.parquet). Needs vqvae_cache_io.py copied next to the toolkit.
CROP_CACHE      = False
PROCESSED_CACHE = OUT_ROOT / "processed_data" / f"{EXP_NAME}_vqvae_cache.pt"
# Optional (Claude asks each run): the compiled vision transformer cache (smr_vision bundle) cropped
# to the same cells. VIT_CACHE_SRC is the source bundle in the raw-data compile on the D drive
# (D:\raw_data\<name>\...\*_compiled, or its <experiment>_vit_cache/ dir); the cache is never copied
# into the Dropbox data dir. The crop is written in place, beside it, as <bundle>_out-rej/.
# Needs vit_cache_io.py copied next to the toolkit.
CROP_VIT_CACHE = False
VIT_CACHE_SRC  = None
# Claude writes OUT_ROOT / f"{EXP_NAME}_analysis_notes.md" next to the deck (data structure +
# plotting choices) so a future dataset can be analyzed the same way.

# Paired runs use the matched pair_ block (pair_mass_pg, pair_volume_fl, pair_cell_density_g_per_mL
# — density is already absolute, computed by the hdf5 pipeline itself); mass-only / volume-only
# runs fall back to the standalone mass_/vol_ blocks automatically, so they plot too (density and
# scatter need pairing and are skipped for those samples).

# Axis labels for each property (also selects which props to plot). Trim to what exists.
IFXM_LABELS    = dict(tk.IFXM_PROPS)        # mass / density / vol
COULTER_LABELS = dict(tk.COULTER_PROPS)     # volume

# 2-D per-cell scatters with marginal histograms (iFXM only). (prop_x, prop_y, xlabel, ylabel)
SCATTER_PAIRS = [
    ("mass", "density", "Buoyant mass (pg)", "Total density (g/cm^3)"),
    ("vol",  "mass",    "Volume (fL)",       "Buoyant mass (pg)"),
    ("vol",  "density", "Volume (fL)",       "Total density (g/cm^3)"),
]

# Pin any column's role after reviewing the printed plan (resolves every [CONFIRM] flag).
# e.g. {"dose_uM": "ordered", "plate": "categorical"}. Leave empty to accept the inferred roles.
ROLE_OVERRIDES = {}

# Blank metadata cells, per column, as the user answered: {"meta_osmolyte": "none"} makes blank a
# real (control) level; a column that isn't listed keeps its blanks, and those samples are left out
# of comparisons that use it ("not applicable"). render_plan lists the columns with blanks.
BLANKS = {}

# The box-plot comparisons the user picked: column names and (col, col) crosses, e.g.
# ["meta_osmolyte", ("meta_osmolyte", "meta_drug")]. EMPTY by default: render_plan lists the
# candidates with their sample counts. {"cols": (col, col), "trim": False} keeps levels without a
# counterpart (partial designs). Each is drawn on only the relevant samples, at most
# MAX_SAMPLES per plot.
COMPARISONS = []
MAX_SAMPLES = tk.MAX_BOX_SAMPLES

# Statistics: the CONFIRMED reference (control) value per grouping column, e.g.
# {"drug_name": "dmso", "dose_uM": 0}. Each comparison whose effect column (for a cross, the column
# with fewer levels) is listed gets a % change forest (main deck), a replicate summary and a decile
# shift (aux deck); tables go to FIG_DIR/stats/*.csv.
REFERENCES = {}

# Heatmaps are included for every pair render_plan lists. GRID_SKIP leaves pairs out, GRID_PAIRS
# adds pairs the detector rejected (both only at the user's request).
GRID_SKIP  = []
GRID_PAIRS = []
# Heatmap statistics, as the user answered, per pair: {"axis": col, "ref": value} compares each block
# with the control level in its own row / column; {"cell": (x_value, y_value)} compares all with
# one control block. e.g. {("meta_osmolyte", "meta_drug"): {"axis": "meta_drug", "ref": "dmso"}}
HEATMAP_STATS = {}

# Aux figure types the user asked to have in the main deck, from tk.AUX_KINDS, e.g. ["scatter_by"].
MAIN_EXTRA = []

# Split cells by a per-cell annotation (only if the user asked; e.g. the sickle_annotations sheet
# written by annotate_sickle_cells.py): {"sheet": "sickle_annotations", "col": "sickle_class",
# "reference": "normal"} ("reference" optional — adds stats vs that class). None = off.
CELL_SPLIT = None


def main() -> None:
    print(f"=== plotting {EXP_NAME} ===")
    coulter = tk.load_coulter(COULTER_DIR) if COULTER_DIR else []
    ifxm = ifxm_paired = []
    if COMPILED_DIR:
        # Cells arrive already gated by compile_experiment.py (AND of every gate; older xlsx files
        # are gated by the loaders instead), so a paired sample has the same cells in both.
        ifxm = tk.load_ifxm(COMPILED_DIR)
        # row-aligned variant for scatter / props-vs-time (same cells, plus per-cell time_h)
        ifxm_paired = tk.load_ifxm_paired(COMPILED_DIR)
    print(f"  coulter samples: {len(coulter)} | ifxm samples: {len(ifxm)}")

    # --- Outlier rejection (Claude asks each run; data is loaded verbatim otherwise) -------
    # Recommended default: Tukey fences (k=1.5) on mass/density/vol (+ coulter volume),
    # JOINT across props (default joint=True): a paired cell outside ANY prop's fence is dropped
    # from every plot, so all of a sample's plots show the same cells. Single pass — fences come
    # from the untrimmed cells. Unpaired mass-only / volume-only samples are trimmed on their one
    # prop. Apply the same spec to both iFXM record sets (they hold identical paired cells, so
    # they get identical masks). Fences are ALWAYS per sample, from each sample's own cells
    # (no pooled option — CLAUDE.md "Cell selection rule"). method 'mad'|'iqr'|'percentile'
    # (per-prop dict allowed); log=True for log-normal mass/volume. Delete if declined.
    #   OUTLIER_SPEC = dict(method="iqr", props=["mass", "density", "vol"])
    #   ifxm        = tk.reject_outliers(ifxm, **OUTLIER_SPEC)
    #   ifxm_paired = tk.reject_outliers(ifxm_paired, **OUTLIER_SPEC)
    #   coulter     = tk.reject_outliers(coulter, method="iqr", props=["volume"])

    # --- Run pairing (h2o / d2o / optiprep, from the 'pairing' sheet) ---------------------------
    # ifxm_runs keeps every run (after rejection): the exports, the QC deck and the dry
    # properties use it. The main / breakout / props-vs-time figures show only h2o and
    # untyped runs, so D2O / optiprep buoyant masses never share axes with H2O ones.
    # Without a pairing sheet main_deck_records returns every record unchanged.
    ifxm_runs   = ifxm
    ifxm        = tk.main_deck_records(ifxm)
    ifxm_paired = tk.main_deck_records(ifxm_paired)

    plan_kw = dict(comparisons=COMPARISONS, references=REFERENCES, grid_pairs=GRID_PAIRS,
                   grid_skip=GRID_SKIP, heatmap_stats_for=HEATMAP_STATS, main_extra=MAIN_EXTRA,
                   max_samples=MAX_SAMPLES, breakouts=BREAKOUTS)
    plan_only = "--plan" in sys.argv      # print the plan and stop before any figure
    figures = []                          # what this run draws -> the decks (save_decks)

    # --- iFXM: inspect the annotation schema, show the plan, run it -----------------------
    if ifxm:
        ifxm, ifxm_paired = tk.fill_blanks(ifxm, BLANKS), tk.fill_blanks(ifxm_paired, BLANKS)
        roles = tk.infer_roles(ifxm, overrides=ROLE_OVERRIDES)
        plan = tk.build_plan(ifxm, "ifxm", roles=roles, props=list(IFXM_LABELS),
                             scatter_pairs=SCATTER_PAIRS, **plan_kw)
        print(tk.render_plan(plan))       # review; set ROLE_OVERRIDES for any [CONFIRM] columns
        if not plan_only:
            figures += tk.autoplot(ifxm, plan, "ifxm", FIG_DIR, prop_labels=IFXM_LABELS,
                                   paired_records=ifxm_paired)

    # --- Coulter --------------------------------------------------------------------------
    if coulter:
        coulter = tk.fill_blanks(coulter, BLANKS)
        croles = tk.infer_roles(coulter, overrides=ROLE_OVERRIDES)
        cplan = tk.build_plan(coulter, "coulter", roles=croles, props=list(COULTER_LABELS), **plan_kw)
        print(tk.render_plan(cplan))      # includes the per-sample cell-count table
        if not plan_only:
            figures += tk.autoplot(coulter, cplan, "coulter", FIG_DIR, prop_labels=COULTER_LABELS)
    if plan_only:
        return

    # --- Processed-data export (default, iFXM): exactly the cells the plots show --------------
    # One sheet per sample (same sheet names), pair_cell_id + pair_mass_pg / pair_volume_fl /
    # pair_cell_density_g_per_mL (unpaired: mass_mass_pg / vol_cell_id + vol_volume_fl), plus
    # metadata + README sheets. Pass the load_ifxm records after reject_outliers. Reloads with
    # tk.load_ifxm(PROCESSED_XLSX), the file path, not its folder.
    if ifxm_runs:
        tk.export_processed(ifxm_runs, COMPILED_DIR, PROCESSED_XLSX)
    # --- Cropped crop cache (if the user said yes): the images of exactly those cells ---------
    # Same records as export_processed. Writes PROCESSED_CACHE + its _metadata.parquet, the pair
    # VAEImagingAnalysis' run_pipeline.py trains on (--data <processed_data dir>).
    if ifxm_runs and CROP_CACHE:
        tk.export_processed_cache(ifxm_runs, COMPILED_DIR, PROCESSED_CACHE)
    # --- Cropped transformer cache (if the user said yes): those cells' frames, for smr_vision --
    # Same records again. Writes <source bundle>_out-rej/ beside the source bundle
    # (hdf5 + parquet + samples.tsv [+ fl_strips.h5]).
    if ifxm_runs and CROP_VIT_CACHE:
        tk.export_processed_vit_cache(ifxm_runs, COMPILED_DIR, vit_cache=VIT_CACHE_SRC)

    # --- Per-cell split (CELL_SPLIT): each sample split by a per-cell class, e.g. sickle ------
    # Joined on pair_cell_id <-> cell_id_source per sample (data_schema.md "Per-cell ids"); paired
    # samples only. The split column is compared within strata of the sample-level columns (e.g.
    # sickle vs normal for each drug).
    if ifxm and CELL_SPLIT:
        col = CELL_SPLIT["col"]
        ann = tk.attach_cell_annotations(ifxm, COMPILED_DIR, sheet=CELL_SPLIT["sheet"],
                                         columns=[col])
        split = tk.split_by_cell_col(ann, col)
        sroles = tk.infer_roles(split, overrides=ROLE_OVERRIDES)
        sref = CELL_SPLIT.get("reference")
        for prop, label in IFXM_LABELS.items():
            with tk.collect_figures(figures, prop):
                if sref is not None:
                    tk.fold_change(split, prop, label, f"ifxm-{col}", FIG_DIR, group_col=col,
                                   roles=sroles, reference=sref)
                tk.compare_groups(split, prop, label, f"ifxm-{col}", FIG_DIR, group_col=col,
                                  roles=sroles, stats_ref=sref, kinds=("box",))
            with tk.collect_figures(figures, prop, "aux"):
                tk.replicate_summary(split, prop, label, f"ifxm-{col}", FIG_DIR, group_col=col,
                                     roles=sroles, reference=sref)

    # --- Extra figures (on request) -------------------------------------------------------------
    # Every combinator takes any column name; roles= is optional. Draw inside collect_figures so the
    # figure reaches a deck, in its property's section:
    #   with tk.collect_figures(figures, prop="density", deck="main"):
    #       tk.facet(ifxm, "density", "Density (g/mL)", "ifxm", FIG_DIR, facet_col="media")
    #   tk.stats_table(tk.compare_to_reference(ifxm, "mass", "drug_name", "dmso"))  # the numbers
    #
    # Hand-rolled figures: legends must not cover the data. Draw the data first, then
    #   tk.place_legend(ax, handles=[...], loc="upper right")   # moves itself if that spot is busy
    #   tk._save(fig, "my_fig.png", FIG_DIR)                    # also re-checks every legend

    # The aux deck opens with a table of every sample's meta_* annotations, as in the metadata sheet.
    tk.save_decks(figures, PPTX_OUT, AUX_PPTX_OUT, BREAKOUT_PPTX_OUT if BREAKOUTS else None,
                  sample_tables={"iFXM": ifxm_runs if ifxm else [], "Coulter": coulter})

    # --- Default second deck: per-cell mass/vol/density vs run time, one slide per sample ---
    # Every paired sample; trend 'binned_median' (bins=) | 'rolling_mean' | 'rolling_median'
    # (window=) | None. Narrow with samples=[...] / props=(...) if the user asks.
    if ifxm_paired:
        tk.props_vs_time(ifxm_paired, "ifxm", TIME_FIG_DIR,
                         props=[p for p in ("mass", "vol", "density") if p in IFXM_LABELS],
                         prop_labels=IFXM_LABELS, trend="binned_median")
        # First two slides: each sample's linear-fit slope (per min) as a forest plot (± 95% CI, all
        # panels ordered by mass slope), then as boxplots. After props_vs_time (its sample numbers are
        # slide numbers). color_col= and marker_col= optional.
        tk.time_slopes_summary(ifxm_paired, "ifxm", TIME_FIG_DIR,
                               props=[p for p in ("mass", "vol", "density") if p in IFXM_LABELS],
                               prop_labels=IFXM_LABELS, roles=roles)
        tk.save_pptx(TIME_FIG_DIR, TIME_PPTX_OUT, lead=tk.TIME_SLOPES_PATTERN)

    # --- Default third deck: QC — cells per sample before gating / after gating / after outlier
    # rejection, as tables (first slides) then bar graphs. Every run after rejection, D2O / optiprep
    # included. Copy the printed tables into the notes.
    count_tables = {label: recs for label, recs in (("iFXM", ifxm_runs), ("Coulter", coulter))
                    if recs}
    for label, recs in count_tables.items():
        print(tk.render_cell_counts(recs, title=f"Cells per sample — {label}"))
        tk.qc_report(recs, label.lower(), QC_FIG_DIR)
    tk.save_pptx(QC_FIG_DIR, QC_PPTX_OUT, count_tables=count_tables, pattern=tk.QC_PNG_PATTERN)

    # --- D2O-paired dry properties (only with h2o + d2o pair groups) -----------------------------
    # One record per pair group from each run's plotted cells (after rejection): mean buoyant mass
    # in H2O and D2O, the H2O run's mean volume, the two medium densities -> tk.dry_properties
    # (two-fluid model). Plotted by every grouping column (stats vs REFERENCES) and
    # over time; the deck opens with the cell counts of the runs used.
    if ifxm_runs and tk.has_run_pairing(ifxm_runs):
        groups = tk.pair_groups(tk.fill_blanks(ifxm_runs, BLANKS), fluid_density=FLUID_DENSITY)
        tk.dry_report(groups, DRY_FIG_DIR, overrides=ROLE_OVERRIDES, references=REFERENCES,
                      out_pptx=DRY_PPTX_OUT)


if __name__ == "__main__":
    main()
