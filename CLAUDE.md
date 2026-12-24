# biophys_plotting_agent

This repo IS the source of the `biophys-plotting` Claude Code plugin (marketplace `biophys-tools`,
installed from `github.com/tru489/biophys_plotting_agent`). Slash commands and skills invoked as
`biophys-plotting:*` run from a separate cached copy in `~/.claude/plugins/cache/`, not from this
working directory — editing files here has no effect on running sessions until that cache is
refreshed.

## Cell selection rule (applies to every analysis)

Every plot, statistic, derived quantity and exported file uses one set of cells per sample, chosen
in this order:

1. **Read** the cells from the compiled `experiment_data.xlsx` as written. They are already gated
   upstream by `compile_experiment.py`; the loaders only drop non-finite values.
2. **Exclude outliers** using the user's specification. The default is Tukey fences (`iqr`,
   k = 1.5) on every property the sample has (mass, volume, density). Fences are **always**
   computed per sample, from that sample's own gated cells; this is not an option. Never pool
   cells across samples to set a cutoff: perturbations often shift a sample's whole
   distribution, so a shared cutoff would trim some conditions far more than others.
3. **Combine across properties.** For a sample with matched cells (a `pair_` block), keep a cell
   only if it passes the fence on every property. A cell rejected on any one property is removed
   from all of them, so the removed cells are the union of each property's rejections. Fences are
   computed once from the untrimmed cells (single pass). Samples with one property per cell
   (mass-only or volume-only runs, stain samples, Coulter) are trimmed on that property alone.
4. **Use only those cells downstream.** That means every figure in every deck, the statistics,
   population-level calculations (e.g. means of buoyant mass or volume), the processed-data xlsx
   and the cropped image caches (VQ-VAE crops and the vision transformer bundle). A sample's
   mass, volume and density plots all show the same cells, and its cell count matches them.

In code:
- `reject_outliers(..., joint=True)` runs once on the loaded records.
- `reject_outliers` has no pooled option (no `scope` argument; an old `scope="per_sample"` is
  accepted with a note, anything else raises). Don't add one back.
- Every record set built from the same xlsx (`load_ifxm` and `load_ifxm_paired`) must end up with
  identical cells. Per-sample fences guarantee this.
- New functions take the post-rejection records as input. They never re-read the xlsx for cell
  values and never apply exclusion of their own.
- Any departure the user may choose (no rejection, `joint=False`, a subset of properties, a
  different method or k, log-space) is made only at the user's request and is recorded in the
  analysis notes. Per-sample fences are not among these choices.

## After completing any change to this plugin

Whenever a change here is finished (code, skill, or doc), **ask the user** whether to commit it,
push it and update the local install. Do not commit, push or update the plugin without their
approval, and treat approval as covering only the change it was asked about. Until the local
install is updated, slash/skill invocations keep using the old version.

The steps, for whichever of them the user approves:

1. Bump `version` in `.claude-plugin/plugin.json` (semver — patch for fixes, minor for features).
2. Commit, ending the commit message with `version: X.Y.Z` (matches this repo's existing commit
   history convention — see `git log`).
3. Push to `origin main` (the marketplace source is this GitHub repo).
4. Run `claude plugin marketplace update biophys-tools` then
   `claude plugin update biophys-plotting@biophys-tools` to refresh the local cache.
5. Tell the user a restart of Claude Code is needed for the update to take effect.

## Commit messages

Follow the Blockly / Conventional Commits style for the subject line:

    <type>(<optional-scope>): <summary>

- `<type>` is a short lowercase word for the kind of change. Reuse the types
  already in this repo's `git log` before inventing a new one (e.g. `feature`,
  `fix`, `refactor`, `docs`, `chore`).
- `(<scope>)` is optional. Use it to name the area touched, e.g.
  `fix(gating): ...` or `analysis(2026-11-27_pipeline-testing): ...`.
- After the colon, give a lowercase, imperative summary of what changed.
- Put extra detail in the body, after a blank line.
- One type per commit. If a change needs two types (e.g. `bugfix: ... feature: ...`),
  split it into two commits.
- This works alongside the `version: X.Y.Z` footer rule above: the subject
  line follows this format, and the message still ends with the version line.
