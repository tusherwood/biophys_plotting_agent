# biophys_plotting_agent

This repo IS the source of the `biophys-plotting` Claude Code plugin (marketplace `biophys-tools`,
installed from `github.com/tru489/biophys_plotting_agent`). Slash commands and skills invoked as
`biophys-plotting:*` run from a separate cached copy in `~/.claude/plugins/cache/`, not from this
working directory — editing files here has no effect on running sessions until that cache is
refreshed.

## After completing any change to this plugin

Whenever a change here is finished (code, skill, or doc), update the local install so future
slash/skill invocations use the current version:

1. Bump `version` in `.claude-plugin/plugin.json` (semver — patch for fixes, minor for features).
2. Commit, ending the commit message with `version: X.Y.Z` (matches this repo's existing commit
   history convention — see `git log`).
3. Push to `origin main` (the marketplace source is this GitHub repo).
4. Run `claude plugin marketplace update biophys-tools` then
   `claude plugin update biophys-plotting@biophys-tools` to refresh the local cache.
5. Tell the user a restart of Claude Code is needed for the update to take effect.

Do this automatically at the end of a change, without waiting to be asked each time.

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
