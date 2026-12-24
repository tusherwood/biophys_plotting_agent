# <EXP_NAME> — plotting notes

<!-- Written by the plot-experiment skill next to <EXP_NAME>_figures.pptx. Keep it short: only what a
future run needs to recapitulate this analysis on a new dataset. Delete sections that don't apply. -->

## Inputs
- Data type(s): iFXM / Coulter (which halves existed)
- iFXM: `<...>_compiled/experiment_data.xlsx` — N samples (P paired, M mass-only, V volume-only)
- Coulter: `<...>_coulter_sample_annotation/` — N samples
- Driver: `<driver>.py` (+ copied `biophys_plot_toolkit.py`), plugin version X.Y.Z

## Cells per sample
<!-- Paste the driver's printed render_cell_counts table(s) (same as the QC deck's first slides). Note
any sample with has_gate = False (compiled ungated) or an unusually large drop. -->
| Sample | Cells from | Before gating | After gating | After outlier rejection: mass | … |
|---|---|---|---|---|---|

## Annotation columns → roles
| column | role | levels / range | notes |
|--------|------|----------------|-------|
| `time_h` | time | 0, 4, 24 h | orders samples; timecourse x-axis |
| `media` | categorical | RPMI, 250 mOsm, 400 mOsm | control = RPMI |
| `dose_uM` | ordered | 0, 0.1, 1, 10 | override: was `[CONFIRM]` |

- `ROLE_OVERRIDES`: `{...}` (and why)
- Ignored / label-only columns worth knowing about:
- Design: which columns are crossed (grid) vs. independent; repeated controls; missing combos

## Plots made
- Properties: mass / density / vol / coulter volume
- `BLANKS`: `{...}` — what a blank means per column (control level / not applicable), as the user said
- `COMPARISONS`: `[...]` — per comparison: samples used, columns held at control, columns pooled, and
  whether it was split or drawn as one box per condition; candidates the user turned down
- Heatmaps: pairs included, rejected (why), `GRID_SKIP` / `GRID_PAIRS`; `HEATMAP_STATS`: `{...}` or none
- Decks: `_figures` and `_aux`; `MAIN_EXTRA`: aux types moved to the main deck, or none
- Scatter pairs, facets, hand-rolled figures: …
- Breakouts deck (`<EXP_NAME>_breakouts.pptx`): plot_grouped per-group ridge/box figures — by which columns, or not made (default; made only on request)
- Props-vs-time deck (`<EXP_NAME>_props_vs_time.pptx`): samples, props, trend; slope forest plot (ordered by mass slope) / boxplots: color / marker columns, samples skipped — or skipped (why)
- Statistics: `REFERENCES` = `{...}` (or none — declined); strata each comparison was made within;
  method: per-sample medians, hierarchical bootstrap 95% CI, Welch p on (log) per-sample medians
  (BH-adjusted), Cliff's δ on cells; tables in `<EXP_NAME>_fig/stats/`
- `CELL_SPLIT`: `{sheet, col, reference}` — or none
- QC deck (`<EXP_NAME>_qc.pptx`): cells-per-sample tables and bars; samples flagged
  (< 50% kept)
- Processed data (`processed_data/<EXP_NAME>_processed.xlsx`): plotted iFXM cells, per sample — or skipped (why)
- D2O-paired dry deck (`<EXP_NAME>_dry.pptx`): pair groups used (h2o / d2o runs) and skipped
  (why); medium density per run and its source (`FLUID_DENSITY` overrides and why); dry-property
  method (two-fluid model, or the user's doc — name it); stats reference — or no
  `pairing` sheet
- Cropped image cache (`processed_data/<EXP_NAME>_vqvae_cache.pt` + `_metadata.parquet`): yes (crops / cells kept) / no / no cache in the compiled dir
- Cropped transformer cache (`<source *_compiled>/<experiment>_vit_cache_out-rej/`; source bundle path): yes (frames / cells kept per sample) / no / no bundle found

## Customizations & data handling
- Outlier rejection: none / `reject_outliers(...)` spec
- Axis limits, palettes, excluded samples, label tweaks, anything non-default

## To reuse on a new dataset
- Columns the new dataset must have (or their equivalents) and how to map renamed ones
- Anything that was experiment-specific and should be re-decided rather than copied
