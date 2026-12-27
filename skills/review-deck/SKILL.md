---
name: review-deck
description: >-
  Use when the user wants to review, go through, annotate or iterate on the slides / decks made by
  plot-experiment: opens a local browser viewer (macOS and Windows) where they scroll the slides,
  mark slides to change or delete and write a note per slide, then applies the notes they send
  by editing the plotting driver. Triggers on "review the slides", "open the slide viewer", "let me
  go through the deck", "apply my slide review", or an analysis directory with `<exp>_figures.pptx`
  that the user wants to refine slide by slide.
---

# Review a deck slide by slide

`${CLAUDE_PLUGIN_ROOT}/skills/review-deck/review_deck.py` serves the viewer and carries the notes.
Run it with the Python env that runs the plotting drivers (it needs python-pptx only). `<dir>` below
is the analysis dir holding the decks; one `.pptx` also works. Quote paths: they often hold spaces.

## 1. Open the viewer
Find the driver that builds the decks first. It may not be beside them: check the "Driver" line of
`*_analysis_notes.md`. That path can come from another computer, so check that it exists here; if
not, look for the same experiment dir in the user's code folders, and ask if you can't find it.

Start both commands **in the background** (`run_in_background`), as two separate calls:

```
python "<...>/review_deck.py" serve "<dir>" --driver "<driver.py>"
python "<...>/review_deck.py" wait "<dir>"
```

- `serve` opens the browser and runs until stopped, or until its last tab has been closed for 10
  minutes. Read its output for the address and give it to
  the user. If a viewer is already running for that dir, it prints that address and exits.
- `wait` exits when the user clicks **Send to Claude**, and that wakes you. Its output is the notes.
  End your turn after starting it; don't poll. Exit code 3 means the viewer is closed.
- When the user closes the tab, both commands end and each wakes you. That is normal: say once, in a
  line, that the viewer closed and the notes are saved. Don't reopen it unasked. Running the same two
  commands later resumes at the same deck and slide, with all notes and drafts.

If the user says "apply my slide review" and nothing is waiting, run `show "<dir>"`: it prints every
note sent and not answered yet, including those from an earlier session.

## 2. Apply the notes
Each note has an id (`[n3]`), an action, the figure's file name and the user's words. Slides without
a note are kept unchanged. Read all the notes before changing anything, since one change may cover several.

- **Change the driver, never the pptx.** Every run rebuilds the decks, so an edit made in the pptx
  is lost. The figure's file name says which call made it (naming grid in plot-experiment's
  `references/data_schema.md`). Look at the PNG before you change it.
- **Follow plot-experiment's rules** (its SKILL.md): figures use the post-rejection records only and
  never re-read the xlsx or trim cells themselves; new figures are drawn inside
  `tk.collect_figures(...)`; legends go through `tk.place_legend`; figures are saved with `tk._save`.
- **Change only what the note asks.** Changing a shared setting (palette, `COMPARISONS`, a toolkit
  function) also changes slides the user left alone. For one slide, draw that figure separately under its
  existing file name, so its note history stays with it.
- **Delete** means the figure leaves the deck in every later run:
  - Main / aux / breakouts: list the file names in the driver (`DROP_FIGURES`) and filter `figures`
    just before `tk.save_decks`: `figures = [f for f in figures if f["path"].name not in DROP_FIGURES]`.
    In an older driver that builds the deck with `save_pptx(FIG_DIR, ...)`, delete those PNGs before
    that call instead.
  - QC deck: delete the PNG between `qc_report` and `save_pptx`. A table slide comes from
    `count_tables` / `sample_tables`; leave that argument out only if the user wants the table gone.
  - Props-vs-time deck: pass the remaining sample names as `samples=` to **both** `props_vs_time`
    and `time_slopes_summary`, and delete the dropped samples' old PNGs before either runs. The slope
    plots label samples by slide number, so the two must agree. This also takes the sample off the
    slope plots: tell the user in the reply.
  - Deleting a slide never removes cells or samples from any other figure or statistic.
- **Whole-deck notes** are new plots, reordering, or general requests.
- If a note is ambiguous, or would change which cells are used or a statistic, don't guess: answer it
  with `--status question` and carry on with the others.

Re-run the driver once for the whole batch. If it fails because a deck can't be written on Windows,
the deck is open in PowerPoint: ask the user to close it. The viewer never locks the decks.

## 3. Check and answer
Look at every changed or new PNG and confirm it does what the note asked, with no new legend or
legibility warnings. Check that slides without a note did not change. Then answer **each** note:

```
python "<...>/review_deck.py" reply "<dir>" n3 --status done --text "y axis now starts at 0"
python "<...>/review_deck.py" reply "<dir>" n4 --status question --text "median or mean per sample?"
```

One short sentence each; it shows beside the slide. The user can put the same comment on several
slides at once, which arrives as one note per slide; `reply "<dir>" n3 n5 n6 ...` answers them together. Never mark a note done that you skipped or that
failed. The viewer reloads the decks by itself.

Update `*_analysis_notes.md` to match the driver (dropped figures, custom figures, changed settings).
Then start `wait` again in the background for the next round, and tell the user it's ready. If the
viewer closed meanwhile, the replies are saved: say so and offer to reopen it.

## 4. Finish
When the user is done, stop the `serve` and `wait` tasks you started. `<dir name>_review.json` stays
beside the decks as the record of the review.
