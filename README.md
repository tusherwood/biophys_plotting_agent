# biophys_plotting_agent

A Claude Code plugin for automated plotting of compiled biophysics experiments (integrated
FXM / SMR / Coulter — fluorescence-exclusion microscopy, suspended-microchannel-resonator buoyant
mass, and Coulter-counter volume).

The plugin ships a skill, **`plot-experiment`**, that:

1. inspects a compiled/annotated experiment's schema (conditions, drug treatments, time points),
2. generates a short, self-contained plotting driver on top of a bundled toolkit, and
3. runs it to produce the standard figure grid — ridge histograms, box+jitter plots, timecourse
   scatters, and per-cell property-vs-property scatters (e.g. volume vs mass / density), plus
   replicate-aware statistics against a control you confirm (per-sample medians, % change with
   bootstrap CIs, decile shifts, effect sizes and p-values) — as a PowerPoint deck, with separate
   decks for per-cell properties over run time and for QC
   (cells per sample, as tables and bar graphs); every figure is sized to stay legible
   on its slide (dense grids are split into pages). A breakouts deck of per-group ridge and box
   figures is made when you ask for it,
4. writes a short `<exp>_analysis_notes.md` next to the deck describing the data structure and
   plotting choices.

You then fine-tune the generated driver in normal Claude Code. To analyze a new dataset the same
way as a past one, point Claude at the past analysis dir ("plot this like `<past exp>`") — it reads
that analysis's notes and recapitulates the analysis, flagging any schema differences.

## Install

On any machine:

```
/plugin marketplace add tru489/biophys_plotting_agent
/plugin install biophys-plotting@biophys-tools
```

The plugin is copied into the local plugin cache at install (no per-use fetch). Invoke the skill
as `/biophys-plotting:plot-experiment`, or just ask Claude to "plot my experiment" from a data
directory.

Python dependencies (for running generated drivers) are in [environment.yaml](environment.yaml)
(`numpy pandas matplotlib openpyxl python-pptx pillow`):

```
conda env create -f environment.yaml
conda activate biophys_plotting
```

Or reuse any existing analysis env that has those packages.

## Input data

The skill plots the **raw output** of the `biophys_helpers` pipeline directly (no reorg step), one
experiment at a time — whichever half exists:

```
<...>_compiled/experiment_data.xlsx                   # iFXM: paired mass/volume/density + annotations
                                                      #   (from compile_experiment.py)
<...>_coulter_sample_annotation/{metadata.csv, <input>.csv}  # Coulter: single-cell volumes + annotations
                                                      #   (from annotate_coulter_samples.py)
```

See [skills/plot-experiment/references/data_schema.md](skills/plot-experiment/references/data_schema.md)
for the full schema. Conditions, drugs, and time points are hand-annotated columns and vary per
experiment; the skill reads them from the metadata rather than assuming a fixed set.

> **Note:** density is always absolute (`pair_cell_density_g_per_mL`, computed by the hdf5 pipeline
> itself) — there is no baseline to supply.

If runs of one sample were paired across media in the analysis wizard (the workbook's `pairing`
sheet), h2o + d2o pair groups also get a `<exp>_dry.pptx` deck. It shows population dry mass, dry
volume, dry density and water content (two-fluid model), compared across the
annotation columns. D2O / optiprep runs stay out of the main figures.

## Layout

```
biophys_plotting_agent/
├── .claude-plugin/{plugin.json, marketplace.json}
├── skills/plot-experiment/
│   ├── SKILL.md                     # the workflow
│   ├── biophys_plot_toolkit.py      # reusable plotting library
│   ├── reference_driver.py          # driver template the skill adapts
│   └── references/
│       ├── data_schema.md                 # xlsx/csv/metadata schema
│       └── analysis_notes_template.md     # outline for per-analysis notes
└── environment.yaml                 # conda env for running generated drivers
```
