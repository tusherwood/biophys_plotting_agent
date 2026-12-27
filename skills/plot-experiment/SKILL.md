---
name: plot-experiment
description: >-
  Use when the user wants to plot compiled biophysics experiment data (FXM / SMR / Coulter —
  buoyant mass, density, cell volume) into the standard ridge / box / timecourse / scatter figure
  grid. Triggers on "plot my experiment", "make the ifxm/coulter figures", "generate the plots for
  <exp>", or a directory containing a `*_compiled/experiment_data.xlsx` (iFXM) or a
  `*_coulter_sample_annotation/metadata.csv` (Coulter). Inspects the experiment's annotation schema (conditions,
  drugs, time points), generates a short plotting driver from the bundled toolkit, runs it, and
  shows the figures for fine-tuning. Also triggers on "plot this like <past experiment>" — reads
  the past analysis's `*_analysis_notes.md` to recapitulate that analysis on a new dataset.
---

# Plot a compiled biophysics experiment

Turn one experiment's **compiled + annotated** data into a figure grid. The toolkit inspects
whatever hand-added annotation columns exist, classifies each into a **role**, and uses those roles
to group / compare / order / color the data — so plots adapt to each experiment's schema instead of
a fixed condition/drug/time set. You generate a short driver on top of the bundled
`biophys_plot_toolkit.py`; the user fine-tunes it afterward. This skill plots — it does **not**
re-run the heavy analysis pipeline.

Bundled files (reference via `${CLAUDE_PLUGIN_ROOT}/skills/plot-experiment/`):
- `biophys_plot_toolkit.py` — the library: loaders → `infer_roles` → low-level `draw_*` →
  combinators (`plot_grouped`/`compare_groups`/`timecourse_by`/`scatter_by`/`facet`/`cross_groups`/
  `grid_heatmap`/`props_vs_time`), replicate-aware statistics (`replicate_summary`/`fold_change`/
  `quantile_shift`), per-cell splits (`attach_cell_annotations`/`split_by_cell_col`)
  → `build_plan`/`render_plan`/`autoplot`/`save_decks` → main + aux pptx (plus default second `props_vs_time` and third
  `qc_report` decks), and D2O-paired population dry properties (`main_deck_records`/
  `pair_groups`/`dry_properties`/`dry_report` → a fourth `<exp>_dry.pptx` deck).
- `reference_driver.py` — the driver template you adapt.
- `vqvae_cache_io.py` — torch-free crop-cache row selection behind `tk.export_processed_cache`
  (copied into the analysis dir only when the user wants the cropped image cache).
- `vit_cache_io.py` — streamed frame selection on the vision transformer cache behind
  `tk.export_processed_vit_cache` (copied into the analysis dir only when the user wants it cropped).
- `references/data_schema.md` — the exact xlsx/csv/metadata schema + role table. **Read it first.**
- `references/analysis_notes_template.md` — outline for the per-analysis notes file (step 6).

## Procedure

### 0. Reusing a past analysis (only when the user points to one)
If the user asks to analyze a new dataset "like" a past one and points at a past analysis dir (or
its dataset dir), find its `*_analysis_notes.md` (next to the `*_figures.pptx`) and read it, plus
the driver it names. Use it as the starting point for steps 1–3: same properties, grouping axes,
`ROLE_OVERRIDES`, `BLANKS`, `COMPARISONS`, `REFERENCES`, `HEATMAP_STATS`, scatter pairs, outlier rejection and customizations — mapped onto
the new dataset's columns. Still run steps 1–2 on the new data: inspect its metadata, and in the
plan you present call out every difference from the past analysis (renamed/missing/new columns,
different levels, a grid that's no longer crossed) and what you propose for each. Anything the
notes flag as experiment-specific gets re-decided with the user, not copied. If there's no notes
file, fall back to the past driver alone and say so. If the past driver joins other per-cell data
(the `sickle_annotations` sheet, the crop-cache parquet) onto `pair_cell_id`, re-check its join key
against "Per-cell ids" in `data_schema.md`: current compiles namespace `cell_id`, so the join
goes through `cell_id_source`.

### 1. Locate & inspect the input
The loaders read the **raw** biophys_helpers outputs directly (no reorg step). Find whichever the
experiment has (it may have only one):
- **iFXM** — a `*_compiled/` dir (from `compile_experiment.py`) holding `experiment_data.xlsx`.
- **Coulter** — a `*_coulter_sample_annotation/` dir (from `annotate_coulter_samples.py`) holding
  `metadata.csv` plus a single-cell data CSV (its filename is the original input CSV's name).

Read the `metadata` sheet / `metadata.csv` to discover the **actual** annotations — do not assume
the FL5 reference set. Use a quick Python/pandas read:
```python
import pandas as pd
pd.read_csv(r"<...>_coulter_sample_annotation/metadata.csv")          # Coulter
pd.read_excel(r"<...>_compiled/experiment_data.xlsx", sheet_name="metadata")  # iFXM
```

### 2. Infer roles and present the plan (ALWAYS get approval before generating)
The framework does not assume a fixed schema. It reads **whatever hand-added annotation columns
exist** and classifies each into a **role** via `tk.infer_roles(records)`:

| role | meaning | drives |
|------|---------|--------|
| `boolean` | yes/no, true/false, 0/1 (e.g. `is_activated`) | comparisons, crosses, heatmap axes |
| `categorical` | low-ish-cardinality strings (e.g. `media`) | comparisons, crosses, heatmap axes |
| `time` | name like `time_h`/`time_min`/`t_hours`; unit parsed → hours | **sequential ordering** + timecourse x-axis |
| `ordered` | numeric gradient (e.g. `dose_uM`, `passage`) — **flagged `[CONFIRM]`** | ordered grouping/comparison (after you confirm) |
| `continuous` | high-cardinality numeric | color/scatter axis only |
| `label` | `sample_name` / free-text identity | labels only |
| `structural` | `sheet_name`, `hdf5_key`, `has_*`, `gate_*`, `n_<block>_(un)gated`, legacy `*_gate_*`, … | ignored |

Do this: load the records, run `infer_roles`, build a plan with `tk.build_plan(...)`, and **show
the user `tk.render_plan(plan)`** — the role of every column, any `[CONFIRM]` gradient guesses, and
the list of proposed plots. **Always present this and get approval/overrides before generating the
driver** (this is a hard requirement). The user resolves `[CONFIRM]` columns and can re-map
anything via `overrides={col: "ordered"|"categorical"|...}`.

**Cell counts — always in the plan.** `render_plan` ends with a per-sample table: cells **before
gating**, **after gating**, and **after outlier rejection** (one column per property). In the plan,
show it for the recommended rejection so the user sees what each step removes before answering
the outlier question: `print(tk.render_cell_counts(tk.reject_outliers(ifxm, method="iqr",
props=[...])))` (and the same for `coulter`). With the default joint trim, a
paired sample's per-property columns are all equal. Point out any sample where
gating or rejection removes an unusually large fraction. The same table goes in the notes (step 6)
and on the first slide(s) of the QC deck (`save_pptx(..., count_tables=...)`, already in the
template), not in the main deck.

**Which plots — ask every run (hard requirement).** The plan needs no driver yet: load the records,
apply the recommended `reject_outliers`, then `tk.fill_blanks` (once blanks are settled), and print
`tk.render_plan(tk.build_plan(records, "ifxm"))`. (Once a driver exists, `--plan` prints the same
and stops before any figure.) Then ask with `AskUserQuestion`, using the plan's lines. The
tool takes at most 4 questions of 4 options each, so use two calls when needed (these questions,
then outlier rejection and the caches); when a list has more than 4 candidates, offer the top 4 and
print the full list for the user to add from ("Other").

1. **Blank cells** (`BLANKS`), only for columns under "Blank cells". Is a blank a control level
   (e.g. "no osmolyte") or not applicable? Offer the plan's guess first. A control: `{col: "none"}`.
   Not applicable: leave the column out; those samples are dropped from comparisons that use it.
   This decides whether controls appear at all, so settle it first and print the plan again after.
2. **Box-plot comparisons** (`COMPARISONS`), two `multiSelect` questions: single columns, then cross
   products. Give each option its sample count and what is held fixed, from the "Candidate" lines.
   Only what the user picks is drawn. Say when a candidate "pools" a finer column.
3. **Statistics reference** (`REFERENCES`): which control value to test against for each picked
   comparison's effect column. Offer the plan's guess, the other values and **no stats**.
4. **Heatmap statistics** (`HEATMAP_STATS`), for each listed heatmap: none, a control level along one
   axis (each block vs the control in its own row / column), or one control block for the whole
   grid. Blocks need >= 2 samples on both sides; say how many can't be tested and recommend none
   when no block can.

A past analysis's answers (step 0) are the suggested options.

**How samples are chosen (automatic; explain it when presenting the plan).** Plots are sliced by
metadata condition columns only, **never by time, run order or gaps between runs**, and never
propose sample sets of your own: if the user wants to split by batch or sample set, that is a
metadata column they add. Designed time points are pooled and the plan prints a NOTE: tell the user,
and pin the column to `ordered` in `ROLE_OVERRIDES` if they want time as a condition.
- Redundant columns are dropped (`tk.design_columns`): constant, same information as another
  column, vehicle flags that only mean "no drug".
- `tk.scope_comparison` keeps samples with a value in every compared column, holds the other
  varying columns at their control (stated in the title), and for a cross keeps only levels that
  have a counterpart. For a partial design where the unmatched levels matter (a rescue series),
  offer `{"cols": (a, b), "trim": False}`, which keeps them. A column that would cost whole groups
  if held is left alone and named in the title ("groups also differ in ...").
- `tk.split_comparison` keeps a box plot to `MAX_SAMPLES` (20): over that, it splits by a compared
  column with its control repeated, if that gets every plot under the limit; otherwise it draws one
  box per condition with each sample's median as a dot. Samples are never dropped to fit.

**Heatmaps — always included.** `tk.detect_grids` adds one for each pair of condition columns that is
at least 3 × 2 on its really crossed levels, >= 75% filled, and clean (samples sharing a block match
in every other condition column). The plan lists the rejected pairs and why. Each heatmap is two
figures on one color scale: the **average** per block (mean of its sample means, with n) and
**every sample separately** (one tile per sample; skipped when no block has two). `GRID_SKIP` drops
a pair and `GRID_PAIRS` forces one, both only when the user asks. With `HEATMAP_STATS`, significant
blocks get a bold outline and */**/*** (Welch's t on the per-sample values, BH-adjusted across the
heatmap); blocks that can't be tested say "not tested" and why, so they never read as
non-significant.

**What a confirmed reference adds** (per prop and picked comparison; for a cross, the column with
fewer levels is tested within each level of the other; when the control only exists at its own level
of the other column, e.g. dmso at dose 0, every condition is compared with that control instead):
- a `fold_change` forest (% change in median vs the reference, 95% CI) in the main deck,
- a `replicate_summary` with stats and a `quantile_shift` (decile shift) in the aux deck,
- the table `<exp>_fig/stats/{datatype}_{prop}_stats_by_{cols}.csv`.

How the stats work (state this in the notes and when describing the figures): the sample is the
unit of replication, not the cell. Each sample is reduced to its deciles. A group's median is the
mean of its samples' medians, and its 95% CI comes from a hierarchical bootstrap (resample
samples, then cells within each sample; with one sample the CI only reflects cell sampling). The
p-value is Welch's t-test on the per-sample medians (on their logs when all are positive). It
needs ≥ 2 samples on each side, is BH-adjusted across the comparisons of one (prop, column), and
needs `scipy`, without which p-values are skipped with a warning. The effect size is Cliff's δ on
the pooled cells. Comparisons are made **within strata**: other annotation columns genuinely
crossed with the grouping column (`tk.strata_cols`, never time) are held fixed. A stratum without a reference sample is skipped and named in the output.

**Per-cell split — ask only when there is a per-cell annotation table.** If
`experiment_data.xlsx` has a `sickle_annotations` sheet (or the user points to another per-cell
table), ask in the same `AskUserQuestion` call whether to also split cells by its class column
(e.g. `sickle_class`) and which class is the reference. On a yes, set `CELL_SPLIT = {"sheet": ...,
"col": ..., "reference": ...}` in the driver. It joins the table onto each paired sample's cells
(`tk.attach_cell_annotations`, via `cell_id_source`), splits each sample into one record per class
(`tk.split_by_cell_col`, named `<sample> [<class>]`), and plots `compare_groups` +
`replicate_summary` (+ `fold_change` with a reference) by that column, within strata of the
sample-level columns. Files are prefixed `ifxm-<col>_`. Don't pass split records to
`export_processed`.

**Outlier rejection — ask every run (hard requirement).** Alongside the plan approval, always ask
with `AskUserQuestion` whether to apply outlier rejection. Propose, as the first
"(Recommended)" option, **Tukey fences (`iqr`, k=1.5) on mass, volume and density** (every one of iFXM `mass`/`density`/`vol` and Coulter `volume` that the experiment
has). Other options: **none** (plot verbatim), and **customize** (then walk through the full menu
in "Outlier rejection" below). When reusing a past analysis (step 0), also offer the past
analysis's spec as an option if it differs. Wire the answer into the driver (see that section)
before running it; never skip the question even if the user already approved the plot plan.

**Crop the image cache — ask every run that has one (hard requirement).** If the `*_compiled/` dir
holds `concat_vqvae_cache.pt` + `concat_vqvae_cache_metadata.parquet`, ask in the same
`AskUserQuestion` call as outlier rejection whether to also crop the VQ-VAE crop cache to the cells
the plots keep (gated, finite, and after the chosen outlier rejection), i.e. keep only the images
whose biophysical data was retained. Ask even when rejection is declined (the crop then matches
the gated cells). Options: **yes** / **no**; say the output is a second copy of the kept crops
(size ≈ the compiled cache × fraction kept). A yes sets `CROP_CACHE = True` in the driver (see
"Cropped crop cache" below); a past analysis's answer (step 0) is the suggested option. Skip the
question when there is no cache, and say so in the plan.

**Crop the vision transformer cache — ask every run that has one (hard requirement).** Same rule,
same `AskUserQuestion` call, for the smr_vision bundle `<experiment>_vit_cache/`. The bundle lives
on the local drive, in the raw-data compile, and is cropped there in place: never copy it into the
analysis data dir (it is many GB and the data dir is in Dropbox). Look for it in the `*_compiled`
dirs under `D:\raw_data\<name>\` (the raw-data location the project's CLAUDE.md names; the newest
`*_compiled` unless the past analysis notes name another) and set `VIT_CACHE_SRC` to that
`*_compiled` dir (or the `<experiment>_vit_cache/` dir in it); name its path in the plan. The
`experiment_data.xlsx` beside the bundle must be identical to `COMPILED_DIR`'s (the export checks
this and refuses otherwise); if the newest compile differs, try the older `*_compiled` dirs for the
one `COMPILED_DIR` was copied from. If a bundle exists, ask whether to also write it cropped to the
plotted cells. Options: **yes** / **no**; say the output is a second copy of the kept frames, written
beside the source bundle on the D drive (size ≈ the compiled bundle × fraction of frames kept, often
many GB; give the source size). Stain samples (`meta_fl_stain` set
and not `dextran`) are mass-only, so they are trimmed on mass alone and their kept cells are the
imaged ones matched to kept SMR peaks (`mass_cell_id`); a workbook compiled before that column
existed has none, and their cells are then left out with a warning (recompile to fix). A yes sets
`CROP_VIT_CACHE = True` (see "Cropped transformer cache" below); a past analysis's answer is the
suggested option. Skip the question when there is no bundle under the raw-data dir, and say so in
the plan.

**D2O-paired runs — when `experiment_data.xlsx` has a `pairing` sheet.** The analysis wizard's
run pairing groups runs of one biological sample measured in different media (`group_id`,
`run_type` h2o / d2o / optiprep). The loaders put these in every record's meta as `pair_group` and
`run_type` (structural, never a grouping column). In the plan:
- Say the main, breakout and props-vs-time figures use only h2o and untyped runs
  (`tk.main_deck_records`). D2O and optiprep buoyant masses are in a denser medium, so they never
  share axes with H2O ones. The exports and the QC deck keep every run.
- Preview `tk.pair_groups(tk.reject_outliers(ifxm, ...))` and list the pair groups it finds, with
  each run's medium density and its source, plus anything skipped (an optiprep run, a group missing
  a fluid, a run with a run type but no group).
- A run with no medium density (blank `category_mean_density`, e.g. the Skip category, and no
  `pair_` block) stops `pair_groups` with an error naming it. Ask the user for that run's density
  (g/mL) and put it in the driver's `FLUID_DENSITY` (`{"<sample>": ...}` or `{"d2o": ...}`). Never
  guess a density.
No extra question otherwise: the dry deck is made whenever there are h2o + d2o groups. Its stats
use the same confirmed `REFERENCES`.

Behavior to convey: only the comparisons the user picks are drawn, each on just the relevant
samples. A time column drives timecourses (aux deck) and never splits other plots. **Gating is done upstream**:
`compile_experiment.py` writes every block already filtered to the AND of all gates in the
sample's gate file (`mass_pg`, `baseline_norm`, `bl_slope`, `node_dev_mean`, `volume_fl`), so only
gated cells reach any plot (ridge, box, timecourse, heatmap, scatter, props-vs-time) and the
plugin does not gate again. A sample with `has_gate = False` was compiled ungated — mention it in
the plan. Older xlsx files (with `bm_gate_*` / `ifxm_gate_*` columns) are still gated by the
loaders, the old way. Unpaired samples without a volume reading get an empty `vol`.

**Unpaired runs are supported.** A paired sample uses its matched `pair_` block (unchanged); a
**mass-only** run (`mass` only) or **volume-only** run (`vol` only) falls back to the standalone
`mass_`/`vol_` blocks, so those samples still plot. `density` and `scatter_by` need pairing, so they
simply don't appear for unpaired samples — `build_plan` omits plots for absent properties
automatically.

**There is exactly one paired format** — straight from a `*_CELLGROUPED.hdf5`'s
`analysis/density/cells` table (current SMRFXMAnalysis output). Every paired sample carries all
three: `pair_mass_pg` (pg), `pair_volume_fl` (already-calibrated fL), and
`pair_cell_density_g_per_mL` (ABSOLUTE density, computed by the hdf5 pipeline itself from its own
`media_density_g_per_mL` — no baseline to supply). A pair_ block missing any of the three raises
loudly rather than silently falling back.

### 3. Generate the driver
1. Create the analysis output dir. Into it, **copy**
   `${CLAUDE_PLUGIN_ROOT}/skills/plot-experiment/biophys_plot_toolkit.py` (keeps each analysis
   self-contained, git-committable, reproducible independent of the plugin install). When the user
   asked for the cropped image cache, also copy `vqvae_cache_io.py` from the same dir (the toolkit
   imports it only for that); for the cropped transformer cache, `vit_cache_io.py`.
2. Adapt `reference_driver.py` into that dir: set `EXP_NAME`, `COMPILED_DIR` (iFXM) and/or
   `COULTER_DIR` (Coulter, `None` if absent), `FIG_DIR`, `PPTX_OUT`, and set
   `ROLE_OVERRIDES`, `BLANKS`, `COMPARISONS`, `REFERENCES` and `HEATMAP_STATS` to the choices the
   user made in step 2 (resolving every `[CONFIRM]`). Run it with `--plan` once and check that the
   sample counts and figures match what the user approved.
   **`EXP_NAME` must be the full analysis dir name including its date prefix** (e.g.
   `2026-09-22_fl5_wnki_conc-curves` → `2026-09-22_fl5_wnki_conc-curves_figures.pptx`) — never a
   shortened, dateless form. The template derives it from the driver's own dir
   (`Path(__file__).resolve().parent.name`); keep that when the driver lives in the dated analysis
   dir, otherwise hardcode the dated name (prefix the experiment date if the dir has none).
   `save_pptx` warns if the deck name has no date prefix — treat that warning as a bug. The
   template's default path is `infer_roles → build_plan → render_plan(print) → autoplot →
   save_decks`; keep it. For extra figures the user asks for, call a combinator inside
   `tk.collect_figures`:
   - `plot_grouped(group_col=…)` — per-group detail (ridge + box), **on request only** (see
     "Breakouts deck" in step 4).
   - `compare_groups(group_col=…)` — every sample by one column, unscoped; the standard box plots
     use `comparison_plot` instead (used by `CELL_SPLIT`).
   - `timecourse_by(time_col=…, series_col=…, spread="cv")` — unit-aware, sequentially ordered;
     the lower panel shows each sample's within-sample spread (`"cv"` SD/mean % by default,
     `"rcv"` IQR/median %, `"sd"`, `"iqr"`, or `None` to drop the panel).
   - `replicate_summary(group_col=…, reference=…)`, `fold_change(group_col=…, reference=…)`,
     `quantile_shift(group_col=…, reference=…)`, `compare_groups(…, stats_ref=…)` — the
     statistics figures (see "Statistics reference" in step 2). `tk.stats_table(
     tk.compare_to_reference(records, prop, col, ref))` gives the numbers as a DataFrame.
   - `scatter_by(prop_x, prop_y, group_col=…)` — per-cell scatter + marginals; **pass
     `load_ifxm_paired` records** (row-aligned). All panels in one figure share x/y limits that
     span every panel's points. Keep that rule in any hand-rolled scatter grid (`tk._span_limits`
     + `draw_scatter_marginal(..., xlim=, ylim=)`): no per-panel autoscaling, no clipping.
   - `cross_groups(cols=(a, b))` — cross-product comparison, on request.
   - `grid_heatmap(cols=(x, y), stats=None)` — averaged + individual-sample heatmaps (step 2).
   - `comparison_plot(scope=tk.scope_comparison(records, cols))` — the box / ridge plots of one
     comparison, scoped and split (step 2).
   - `facet(facet_col=…)` — compact one-figure grid.
   - `props_vs_time(paired_records, "ifxm", TIME_FIG_DIR, samples=[…], props=(…), trend=…)` —
     **always made, as a separate default deck** (not in `build_plan`; the template runs it
     after the main deck): one figure per paired sample of per-cell mass / vol / density vs. run
     time (stacked panels) with a black trend line, to show drift within a run. Figures go to
     `<exp>_vs_time_fig/` and the deck to `<exp>_props_vs_time.pptx` beside `<exp>_figures.pptx`
     — never into the main `FIG_DIR`/deck. **Do not ask whether to make it**; keep the
     template's block for every iFXM experiment with paired samples (skip it only if the user
     says to). Defaults: every paired sample, mass/vol/density, `trend="binned_median"`. **Pass
     `load_ifxm_paired` records** — they carry the per-cell `time_h` (matched from the mass_
     block's `peak_time_h`), which `reject_outliers` keeps aligned, so the outlier
     choice from step 2 applies here too. `trend`: `"binned_median"` (`bins=30`),
     `"rolling_mean"` (moving average) or `"rolling_median"` (`window=` cells, default ~n/30), or
     `None`. The x-axis is in minutes (`time_unit=`). Each panel also has the dashed linear fit
     (least squares on the plotted cells) with its slope ± 95% CI per minute (`fit=`). Narrow
     `samples=`/`props=` or change `trend` only when the user asks.
   - `time_slopes_summary(paired_records, "ifxm", TIME_FIG_DIR, props=(…), roles=roles)` —
     **always made: the first two slides of the props-vs-time deck**, showing those fitted slopes
     (raw units per minute). Slide 1 is a forest plot with 95% CIs: stacked mass, volume and density panels on one
     sample axis, dotted line at 0, filled marker = the CI excludes 0, hollow = it includes 0. All
     panels run from the most positive to the most negative **buoyant mass** slope, ungrouped;
     color and marker shape show the condition. The number under a sample is its slide. Slide 2 is boxplots: one box per property over all samples, every
     sample's point colored / shaped by condition and numbered (crowded points stay unnumbered),
     dotted line at 0. Call it after
     `props_vs_time` with the same records, `samples=` and `props=`, then
     `save_pptx(TIME_FIG_DIR, TIME_PPTX_OUT, lead=tk.TIME_SLOPES_PATTERN)`. `color_col=` and
     `marker_col=` default to the first two grouping columns with 2–8 levels.
     Samples with fewer than 30 timed cells are skipped with a note: report them. Density is
     derived from the same cells' mass and volume, so don't read its slopes as independent
     evidence. The CIs are per sample and uncorrected: about 1 in 20 samples without drift gets a
     filled marker, so look for drifts that repeat across replicates. The numbers are in
     `ifxm_time_slopes.csv` in the fig dir.
   - `qc_report(records, datatype, QC_FIG_DIR)` — **always made, as a separate
     default QC deck** (not in `build_plan`; **do not ask whether to make it**). It goes to
     `<exp>_qc_fig/` → `<exp>_qc.pptx`, never the main deck. Contents:
     - the cells-per-sample tables (`save_pptx(QC_FIG_DIR, QC_PPTX_OUT, count_tables=...,
       pattern=tk.QC_PNG_PATTERN)`), first in the deck;
     - `qc_cell_counts`: the same numbers as per-sample bars (before gating, after gating, after
       outlier rejection), with % kept; samples keeping < 50% are flagged red.
     Pass both the same records: every run after rejection (`ifxm_runs`), and `coulter`. The
     `pattern` keeps PNGs left in the dir by older versions out of the deck.
   Keep `import biophys_plot_toolkit as tk` — do **not** inline helpers. Add the
   `reject_outliers` lines the user chose in step 2 (none if they declined); beyond that, tame a
   heavy tail with axis limits in the driver.

**Box plot definition (default, automatic):** box = Q1–Q3, line = median, whiskers = 5th and
95th percentile of each sample's plotted cells (i.e. after outlier rejection, so with the default
Tukey trim they are percentiles of the Tukey-trimmed data). All kept cells are also drawn as
jittered points, so points past the caps are the outer 5% tails, not outliers. State this when
describing box plots in the analysis notes.

**Axis-label convention (default, automatic — general principle, not just this dataset):**
never repeat on a per-sample tick something the figure already states via its title or its bold
group separators. Every box plot's per-sample x-tick shows only the annotation columns *not*
otherwise conveyed elsewhere on that same figure, not the raw `sample_name`. Concretely, in
`plot_grouped`/`compare_groups`/`cross_groups`:
   - `plot_grouped(group_col=…)`: the title already fixes `group_col`, and (when a time column
     exists) the bold separators below the axis already show time — so each tick shows only the
     *other* remaining annotation column(s).
   - `compare_groups(group_col=…)`: the bold separators already show `group_col`'s value — so
     each tick shows time plus every other remaining column, but not `group_col` again.
   - `cross_groups(cols=(a, b))`: the bold separators already show the joined `a | b` key — so
     each tick shows only whatever's left over (typically just time), not `a` or `b` again.
   This is implemented once, generically, in `biophys_plot_toolkit.py` (`_leftover_label`, wired
   into the box-plot path of all three combinators via each function's `roles` dict — it has no
   per-experiment hardcoding). Ridge plots and pooled (`agg="pool"`) comparisons are intentionally
   left showing their existing fuller/group-only labels. Apply this same "don't restate what's
   already on the plot" principle to any new combinator or hand-rolled plotting code you add here
   — it isn't specific to time/osm/drug columns, it's a general labeling rule for every axis.

### 4. Run it
Ensure the deps are available (numpy, pandas, matplotlib, openpyxl, python-pptx, Pillow, scipy).
A conda env spec is bundled at `${CLAUDE_PLUGIN_ROOT}/environment.yaml`
(`conda env create -f ...` then activate `biophys_plotting`), or reuse an existing analysis env.
Run the driver. It writes PNGs to `<exp>_fig/` (see the naming grid in `data_schema.md`:
`{datatype}_{metric}_{plottype}_{col}={value}.png`, `..._by_{col}.png`,
`{datatype}_{propY}_vs_{propX}[_{col}={value}].png`, `{datatype}_{prop}_heatmap_{colX}-x-{colY}.png`,
plus `<exp>_figures.pptx` (with `<exp>` the dated analysis dir name) holding the main
figures, `<exp>_aux.pptx` the less critical ones, `<exp>_breakouts.pptx` holding `plot_grouped`'s per-group detail figures (only when
requested; see "Main and aux decks" and "Breakouts deck" below), and — for iFXM with paired
samples — the per-sample `{datatype}_{props}_vs_time_{sample}.png` figures in `<exp>_vs_time_fig/`
compiled into `<exp>_props_vs_time.pptx` after the
`{datatype}_time_slopes.png` and `{datatype}_time_slopes_box.png` summaries, the QC figures in `<exp>_qc_fig/` compiled into
`<exp>_qc.pptx`, the stats tables in `<exp>_fig/stats/` (when `REFERENCES` is set), and (iFXM)
the plotted cells to
`processed_data/<exp>_processed.xlsx` (see "Processed-data export" below). You then write
`<exp>_analysis_notes.md` beside the pptx (step 6).

**Point counts (automatic):** every ridge row shows its `n=` (number of points plotted) in small
gray text just outside the right edge of the axes, and every box shows its `n=` just above its
highest plotted point (with headroom added to the y-axis) — both via `draw_ridge`/`draw_boxes`, so
all combinators get them. Keep this in hand-rolled ridge/box plots (use those primitives).

**Legend placement (automatic — a legend must never sit on top of plot features):** every legend
the toolkit draws goes through `tk.place_legend(ax, ...)`. It renders the figure without the
legend, and if the legend's box would cover any drawn feature (lines, boxes/whiskers, ridge fills,
jittered points, group separators) it tries the other in-axes anchor points (upper right → upper
left → lower right → … → center), and if none is clear it moves the legend just outside the axes on
the right (`bbox_inches="tight"` keeps it in the PNG). `tk._save` re-checks every legend right
before writing, so a legend added by a driver (`ax.legend(...)`) or drawn before the data is also
fixed. **In any hand-rolled plotting code you write, create legends with
`tk.place_legend(ax, handles=..., loc=<preferred>)` after drawing the data, and write the figure
with `tk._save(fig, name, FIG_DIR)`** — never a bare `ax.legend(loc="best")` +
`fig.savefig(...)`, since `"best"` does not reliably avoid boxes, fills or scatter clouds. If you
must use `fig.savefig` directly, call `tk.place_legend(ax)` immediately before it.

**Main and aux decks (automatic).** `tk.save_decks` builds both from the figures this run made, not
from every PNG in the fig dir, so leftovers from earlier runs never get in. Slides are grouped into
collapsible PowerPoint sections: **Density, Volume, Mass** (Coulter volume is under Volume), then
Property vs property and Other.
- `<exp>_figures.pptx` (main): per section, heatmaps, % change forests, then the picked box plots.
- `<exp>_aux.pptx`: first a table of the samples (rows) by their `meta_*` annotations (columns,
  without the `meta_` prefix; more than 20 samples continue on the next slide), then ridges, replicate summaries, decile shifts, timecourses, and the
  property-vs-property scatters. **These never go in the main deck unless the user asks**; then add
  the type to `MAIN_EXTRA` (names in `tk.AUX_KINDS`).
- Hand-rolled figures must be drawn inside `with tk.collect_figures(figures, prop=..., deck=...):`,
  or they won't be in any deck.

**Breakouts deck (on request only):** `plot_grouped` makes one ridge and one box figure per value
of each condition column (`{datatype}_{prop}_{ridge|box}_{col}={value}.png`). **Don't make, offer or
ask about them**. When the user asks for "breakouts" or a figure for each group on its own, set
`BREAKOUTS = True`: they go to `<exp>_breakouts.pptx`. "Plot this like <past experiment>" is not by
itself a request, even if a past notes file lists the deck.

**Slide legibility (automatic — every figure must be readable on its slide):** `save_pptx` fits
each PNG onto a 13.33 × 7.5 in (16:9) slide, so a tall or very wide figure shrinks and its text
with it. `tk._save` measures each figure before writing it (`tk.slide_text_scale`: the fit scale
and the smallest visible font) and prints `WARNING: <name>: smallest text is X pt, ~Y pt on a
slide` when the text lands below `tk.SLIDE_MIN_PT` (7 pt). Built in so this doesn't happen:
  - per-sample tick labels are `tk.FS_TICK` (9 pt) and `n=` counts `tk.FS_N` (8 pt);
  - box / ridge figures grow per sample only by `tk.BOX_W_IN` / `tk.RIDGE_ROW_IN`
    (`tk.box_figsize(n)` / `tk.ridge_figsize(n)`), so ~24 samples still fit at ~0.9×; ridge row
    labels are flattened to one line, and bold group labels under boxes wrap to their group's width;
  - multi-panel grids (`scatter_by`, `facet`,
    `quantile_shift`) are split into pages of at most `tk.GRID_MAX_ROWS` (2) rows of `ncols`
    panels (`..._p1of3.png`, ...), each a landscape figure; pages of one figure share axis limits;
  - the QC cell-count chart splits evenly into pages of ≤ 16 samples.
Treat the legibility warning as a bug, like the legend warning: split the figure (fewer panels /
samples per figure), make it closer to 16:9, or raise its font sizes, and re-run. In hand-rolled
figures use `tk.FS_TICK` / `tk.FS_N`, `tk.box_figsize` / `tk.ridge_figsize` and `tk._grid_pages`,
and save with `tk._save` so the check runs.

### 5. Show & hand off
**Look at the figures before handing off** (open the PNGs) and confirm no legend overlaps a plot
feature — if one does (e.g. a hand-rolled legend, or the printed `WARNING: legend overlaps plotted
features at every position tried`), fix it (shrink/trim the legend, enlarge the figure, or route it
through `tk.place_legend`) and re-run rather than shipping it. Likewise check the run printed no
`WARNING: ... on a slide` legibility warnings (see "Slide legibility"), and look at the densest
figures (many-sample comparisons, grids) at slide size: no text colliding with its neighbours.

Surface the generated figures and the driver path. Tell the user they can fine-tune the driver
directly in Claude Code (`ROLE_OVERRIDES`, which columns to group/compare/cross, palettes via
`COND_COLORS`/`DRUG_COLORS`/`BOOL_COLORS`, ridge bins/overlap, scatter pairs, figure sizes, and
box-tick labeling via `compare_groups`/`cross_groups`'s `label_exclude=` if the automatic
"don't restate the title/bold-separator" rule above needs a different set excluded for some
column) and re-run — the copied toolkit makes it fully editable.

For several rounds of slide-by-slide changes, offer the `review-deck` skill: a local viewer where the
user scrolls the slides, writes a note per slide and sends them back to you.

### 6. Write the analysis notes (always, alongside the pptx)
Every time the skill produces a pptx, write `<EXP_NAME>_analysis_notes.md` **in the same dir as
`<EXP_NAME>_figures.pptx`**, following `references/analysis_notes_template.md`. Its purpose: a
future run pointed at this analysis (step 0) can read it and recapitulate the analysis on a new
dataset. Keep it short and factual — only the data-structure details that drive the plotting:
inputs and sample counts (paired / unpaired), the per-sample cell-count table the driver prints
(`render_cell_counts`: before gating / after gating / after outlier rejection), each annotation column with its role, levels and
any override, how the columns relate (crossed grid, independent, repeated controls, missing
combos), which plots/axes/pairs were made, and every non-default choice (outlier rejection, axis
limits, excluded samples, palettes, hand-rolled figures). No prose about results. When the user
fine-tunes and you re-run, update the notes to match the final driver — they must never describe
an older state.

## Outlier rejection (asked every run — the loaders never trim data)

The loaders apply **no statistical outlier rejection** — data is loaded verbatim, and trimming
happens only through the explicit `reject_outliers` transform in the driver, which returns cleaned
records feeding straight into `build_plan`/`autoplot`/any combinator, so one call cleans every
downstream plot. Step 2 always asks the user whether to use it (recommended default: Tukey fences,
per sample, on mass/volume/density, **joint across properties**):
```python
OUTLIER_SPEC = dict(method="iqr", props=["mass", "density", "vol"])
ifxm        = tk.reject_outliers(ifxm, **OUTLIER_SPEC)          # ridge / box / heatmap / timecourse
ifxm_paired = tk.reject_outliers(ifxm_paired, **OUTLIER_SPEC)   # scatter / props-vs-time
coulter     = tk.reject_outliers(coulter, method="iqr", props=["volume"])
```
(Trim `props` to the properties that exist.)

**Always per sample — not an option.** Every fence is computed from that sample's own gated cells,
never from cells pooled across samples (repo rule; see `CLAUDE.md` "Cell selection rule").
Perturbations often shift a sample's whole distribution, so a shared cutoff would trim some
conditions far more than others. `reject_outliers` has no `scope` argument: `scope="per_sample"`
from an older driver is accepted with a note, and any other value raises. Never offer pooled
rejection. When reusing a past analysis (step 0) whose driver or notes used `scope="pooled"`, tell
the user it is now per sample and drop the argument.

**Joint trimming (default, `joint=True`).** For each paired sample, the Tukey fence of every
selected property is computed once from the untrimmed (gated) cells. A cell outside **any** fence
is dropped from **every** property, so a cell rejected on mass is also absent from the volume and
density plots. Every plot of that sample (ridge, box, heatmap, timecourse, scatter, props-vs-time)
and its cell count show the same cells. This is a single pass: fences are not recomputed after
the joint trim. Density gets its own fence even though it's derived from mass and volume. Because
of the joint trim, a property's plotted distribution can lose cells from its interior, not just
from beyond its own fence. Unpaired mass-only / volume-only samples (and Coulter) have one property
per cell, so they are trimmed on that property alone. Because fences are per sample, both iFXM record sets
get the same spec, the same fences and so the same cells. Always apply the same `reject_outliers`
call to both: `autoplot` runs `tk.check_same_cells(ifxm, ifxm_paired)` and stops with
an error naming the samples if the two sets hold different cells. Use `joint=False` only if the user explicitly
asks for each property to be trimmed independently. Scatter records stay joint either way, so the
scatter rows stay aligned.

**If the user picks "customize", or brings up outlier rejection later** (e.g. "trim the density
tails", "reject outliers on volume"), do **not** guess — present a menu with `AskUserQuestion`
enumerating the full spec, then wire the answer into the driver. Ask for:

1. **Which properties** to clean — any of coulter `volume`; iFXM `mass` / `density` / `vol`
   (multi-select; can differ per property).
2. **Method** (per property allowed): `mad` (modified z-score, robust — best for density),
   `iqr` (Tukey fences, robust — the default), `percentile` (fixed-fraction tail clip).
   (Box whiskers are independent of this: they always mark the 5th/95th percentile of the data
   left after rejection — `tk.BOX_WHIS`, overridable via `draw_boxes(whis=…)`.)
3. **Joint or independent**: `joint=True` (default — a paired cell outside any property's cutoff
   is dropped from all properties' plots) or `joint=False` (each property's ridges/boxes trimmed
   on its own cutoff only).
4. **Log-space?** (`log=True`) — for log-normal mass/volume so the high tail isn't over-trimmed.
5. **Method params** if they care — `mad thresh` (3.5), `iqr k` (1.5), `percentile lower/upper`
   (1/99).

Do not ask about scope: fences are always per sample.

Then add lines to the driver (and re-run):
```python
spec = dict(method={"density": "mad", "mass": "iqr"})
ifxm        = tk.reject_outliers(ifxm, **spec)
ifxm_paired = tk.reject_outliers(ifxm_paired, **spec)
coulter     = tk.reject_outliers(coulter, method="iqr", props=["volume"])
```
**Processed-data export (default, iFXM — do not ask).** The template's
`tk.export_processed(ifxm_runs, COMPILED_DIR, PROCESSED_XLSX)` runs right after the
`reject_outliers` lines (`ifxm_runs` = every run, D2O / optiprep included, after rejection) and writes `processed_data/<EXP_NAME>_processed.xlsx` (in `OUT_ROOT`, beside the decks): the
cells the plots show, in `experiment_data.xlsx`'s layout. Each sample gets one sheet, under the
same sheet name. A paired sample's sheet holds `pair_cell_id`, `pair_mass_pg`, `pair_volume_fl` and
`pair_cell_density_g_per_mL`, one row per kept cell, so a cell removed by the joint trim is gone
from the whole row. An unpaired sample's sheet holds `mass_mass_pg` and/or `vol_cell_id` +
`vol_volume_fl`. The
workbook also has a `metadata` sheet (the source rows plus `n_<block>_after_outlier_rejection`)
and a `README` sheet (source, date, outlier spec). It must get the `load_ifxm` records **after**
rejection. If rejection was declined, it holds the gated cells. It reloads with
`tk.load_ifxm(<path to the .xlsx>)`. Pass the file, not the `processed_data/` folder, because a
folder makes the loader look for `experiment_data.xlsx`.
Coulter data is not exported. Keep the block unless the user says to skip it.

**Cropped crop cache (asked in step 2; `CROP_CACHE = True` on a yes).** Right after
`export_processed`, `tk.export_processed_cache(ifxm, COMPILED_DIR, PROCESSED_CACHE)` writes
`processed_data/<EXP_NAME>_vqvae_cache.pt` + `<EXP_NAME>_vqvae_cache_metadata.parquet`: the compiled
crop cache keeping only the crops of cells in the records it is given — pass the same `load_ifxm`
records as `export_processed`, after rejection. A crop is kept iff its (`sample_name`,
`cell_id_source`) — or (`sample_name`, `cell_id`) on caches compiled before cell_id was
namespaced — is a plotted cell: paired samples by `pair_cell_id`, volume-only samples by
`vol_cell_id` (carried per prop and trimmed by `reject_outliers`); samples not in the records lose
all their crops. It prints, per sample, cells and crops kept. Every tensor is kept; `cache_row` is
renumbered (the compiled row stays as `cache_row_compiled`). The names are what
VAEImagingAnalysis' `run_pipeline.py --data <processed_data dir>` looks for, and the processed
workbook beside it supplies the explorer's `meta_*` coloring. Torch-free and streamed (memory stays
flat), via `vqvae_cache_io.py`, which must be copied into the analysis dir with the toolkit; needs
`pyarrow`. A compiled dir with no cache prints a note and writes nothing.

**Cropped transformer cache (asked in step 2; `CROP_VIT_CACHE = True` on a yes).** After
`export_processed`, `tk.export_processed_vit_cache(ifxm, COMPILED_DIR, vit_cache=VIT_CACHE_SRC)`
writes `<experiment>_vit_cache_out-rej/` **beside the source bundle** (in its raw-data
`*_compiled` dir on the D drive, not in `processed_data/` or Dropbox; `out_dir=` overrides): the smr_vision bundle keeping only the frames of cells in the records it is given — again the same `load_ifxm` records as
`export_processed`, after rejection. A frame is kept iff its (`sample_name`, `cell_id_source`) is a
plotted cell: `pair_cell_id` (paired), `vol_cell_id` (volume-only) or `mass_cell_id` (stain
samples), so every frame of a kept cell is kept. In the hdf5, `images/*` and `meta/frames` are cut
to those frames, every table with a `cell_id` (`analysis/*/cells`, peaks, `analysis/external/cells`)
to those cells; `frame_index` is renumbered (the parquet keeps the source's as
`frame_index_compiled`), cell and peak ids are unchanged; `samples.tsv` and the root
`merged_from_*` attrs lose samples with nothing kept; `fl_strips.h5` keeps the kept frames' strips.
File names are the source's, so `smr_vision init <run> --hdf5
<...>_compiled/<experiment>_vit_cache_out-rej/<experiment>_CELLGROUPED.hdf5` works as on
the compiled one. The name says out-rej even when rejection was declined (then it is the
plotted, gated cells); the analysis notes record which.
It prints cells and frames kept per sample, refuses if the disk lacks room, writes via a `.partial`
dir, and runs the bundle's own consistency check before renaming it into place. Streamed (memory
stays flat), via `vit_cache_io.py`, copied into the analysis dir with the toolkit; needs `h5py` and
`pyarrow`. A compiled dir with no bundle prints a note and writes nothing.

Notes: always clean both iFXM record sets with the same spec. `load_ifxm_paired` records are
always trimmed jointly, even with `joint=False`, so scatter rows stay aligned. `verbose=True`
prints how many cells each sample dropped. Low-level keep-masks (`tk.outlier_mask`, `keep_mad`/`keep_iqr`/`keep_percentile`)
are exposed for bespoke logic. (k-sigma/3-std is intentionally not built in — ask if the user wants it.)

## D2O-paired dry properties (automatic when the workbook has h2o + d2o pair groups)

`tk.pair_groups(ifxm_runs, fluid_density=FLUID_DENSITY)` makes one record per pair group from the
records **after** outlier rejection (CLAUDE.md "Cell selection rule"). Per group:
- mean buoyant mass of each run's plotted `mass` cells: an imaged run's matched `pair_` cells, or a
  mass-only run's `mass_` cells;
- mean volume of the h2o run's plotted `vol` cells;
- each run's medium density: `FLUID_DENSITY` by sample name, then by run type, then the run's
  `category_mean_density`, then its `pair_media_density_g_per_mL`.

`tk.dry_properties` turns these into dry mass, dry volume, dry density and water content (volume
fraction). The calculation is the two-fluid exchange model (`V_dry = (m_h2o − m_d2o) /
(ρ_d2o − ρ_h2o)`, `ρ_dry = (m_h2o·ρ_d2o − m_d2o·ρ_h2o) / (m_h2o − m_d2o)`, `m_dry = V_dry·ρ_dry`,
water = `1 − V_dry/V_total`). These equations are confirmed correct by the user; do not describe
the numbers as provisional.

Each group's 95% CI comes from bootstrapping cells within each run (2,000 draws; an imaged h2o
run's mass and volume are drawn together). Group records carry the h2o run's meta, so they group,
stratify and order like samples. The meta also holds the h2o run's time; the d2o run is measured
later.

`tk.dry_report(groups, DRY_FIG_DIR, overrides=ROLE_OVERRIDES, references=REFERENCES,
out_pptx=DRY_PPTX_OUT)` writes `<exp>_dry_fig/` → `<exp>_dry.pptx`:
- a cell-count table of the runs used;
- `ifxm_dry_inputs.png`: per group, the mean buoyant masses in both media and the mean volume
  with CIs, and the densities used. Check it first: an unexpected value here explains odd dry
  numbers;
- per dry prop and grouping column, `dry_summary` (dots = pair groups with CIs, bar = mean ± SD
  across groups, positions within strata as in `replicate_summary`);
- with a confirmed reference, also stats on that figure and a `dry_fold_change` forest. That is
  the % change in mean, or the difference in percentage points for water content, with a
  hierarchical-bootstrap CI (resample groups, then each group's cell bootstrap), and BH-adjusted
  Welch p on the group values. **The pair group is the unit of replication.**
- with a time column, `dry_timecourse` per grouping column;
- the table `dry_properties.csv` (inputs, sources, every dry prop with `_lo` / `_hi`) and
  `stats/ifxm_<prop>_stats_by_<col>.csv`.

Groups whose d2o mean buoyant mass is not below the h2o one get NaN, with a warning. Report it;
don't drop or fix runs yourself.

## Gotchas
- **iFXM gating is upstream**: `compile_experiment.py` gates every block (AND of all five gates)
  before writing the xlsx; the loaders only drop non-finite values, with ONE row-aligned mask per
  paired sample, so every plot of it, whether ridge, box, heatmap or scatter, shows the same cells.
  Legacy xlsx files (`bm_gate_*` / `ifxm_gate_*` columns) are gated by the loaders instead:
  `bm_gate` on `pair_mass_pg` AND `ifxm_gate` on `pair_volume_fl`, standalone blocks each on their
  own gate. No statistical outlier rejection is applied by the
  loaders (trimming is the driver's `reject_outliers` call, asked every run). Still use
  `load_ifxm_paired` for `scatter_by` / `props_vs_time` (and pass `paired_records=` to
  `autoplot`): it skips unpaired samples and carries the per-cell `time_h`.
- **A pair_ block must carry all three columns** — `pair_mass_pg`, `pair_volume_fl`,
  `pair_cell_density_g_per_mL`. `load_ifxm`/`load_ifxm_paired` raise a clear error naming the
  sample if any are missing, rather than silently dropping data. This is the only paired format.
- **Roles are inferred, not fixed** — `condition`/`time_h`/`drug_name` are just the *reference*
  column names; any hand-added column works. If a numeric column is misread (gradient vs category),
  fix it with `ROLE_OVERRIDES`/`overrides=`, not by renaming data.
- **Booleans** need values in {yes/no, true/false, 0/1}; checkbox columns from the GUI already are.
- **`openpyxl` is required** to read `experiment_data.xlsx` (Coulter needs only pandas' CSV reader).
- **No fixed-role drivers** — always use the column-parameterized combinators (`plot_grouped`,
  `compare_groups`, `timecourse_by`, `scatter_by`, `facet`, `cross_groups`) or `autoplot`; there is
  no `ridge_box_by_condition`/`drug_split`/`scatter_2d`.
- **iFXM sheets are keyed by `sheet_name`, not `sample_name`** (Excel's 31-char sanitized name);
  the loaders resolve sheets via the metadata `sheet_name` column automatically.
- `images.h5` (raw `h5py` BF image stacks, alongside `experiment_data.xlsx`) is **not** used by
  these plots.
- **Legends are auto-placed, not `loc="best"`** — see "Legend placement" in step 3. Needs
  matplotlib ≥ 3.8 (`Legend.set_loc`); the bundled `environment.yaml` resolves to that or newer.
- **Box-plot tick labels are auto-trimmed to leftover info only** (see the axis-label convention
  in step 3) — if a customized/hand-rolled box plot looks like it's duplicating its own title or
  bold separators on every tick, that's a bug to fix the same way, not a one-off label edit.
