# Agent instructions

## Record task evidence

Use the latest snapshot available when work starts as the reference for private
task notes. Record its exact snapshot file, the machine or cluster, what was
done, why it was done, the results, and the paths or links needed to trace them.

- If this checkout is inside a compendium, keep its evidence notes at the
  compendium root. Look for an ancestor with a `repos.list` that lists this
  checkout or a top-level `comp` key in `_projr.yml`. Follow that compendium's
  `AGENTS.md` and use
  `.comp/notes/<snapshot-date-time>/<repo>/<task>/notes.md`
  there. Continue an existing note at its original snapshot path.
- In a standalone checkout, keep notes in this repository under
  `.comp/notes/<snapshot-date-time>/<task>/notes.md`. If the
  project has no snapshot yet, use `.comp/notes/<task>/notes.md`
  and record the starting Git commit.

Keep notes and small evidence in `.comp/notes/` and larger files under the
matching task path in `.comp/artefacts/`. Both trees are Git-ignored. Use the
corresponding paths in the configured private Hugging Face bucket when archiving
evidence.

Keep routine working material and intermediate outputs in the project's scratch
area. Archive only the task record and selected files that someone needs to
inspect, reproduce, or reuse the result. Check the total upload size first.
Include large files only when the result requires them.

Check the active account with `hf auth whoami`, using the
project's container and client when needed. Upload only as `MiguelRodo` with
write access to the intended bucket and prefix. If upload is needed and the
account, access, or destination is unclear, ask whether and where to upload.
Record uploaded file paths in the task note.
