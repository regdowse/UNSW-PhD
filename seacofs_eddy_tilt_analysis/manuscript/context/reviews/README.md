# Overleaf review exports

Store each export separately under
`overleaf-comments/<main-paper|supplement>/<UTC export timestamp>/`.
Use the timestamp supplied by the exporter, for example `2026-11-30T02-03-00Z`.

## Review rounds

| Manuscript | Export (UTC) | Contents | Manuscript reference |
|---|---|---|---|
| Main paper | [2026-11-17T02-58-08Z](overleaf-comments/main-paper/2026-11-17T02-58-08Z/comments-2026-11-17.md) | 14 open threads; 8 tracked changes | Historical baseline `67ddd6d`; see [resources](../resources.md) |
| Main paper | [2026-11-30T02-03-00Z](overleaf-comments/main-paper/2026-11-30T02-03-00Z/comments-2026-11-30.md) | 22 open threads; 3 tracked changes; includes 15 Shane comments | Reviewed against `683df98` on 2026-11-30 |

No supplement exports have been added yet. Commit references describe the local
review context; export files do not independently record a Git commit.

## Adding and using an export

1. Place the exported files directly in a new timestamp folder for the relevant
   manuscript. Keep `comments.json`, `comments-<date>.md`, `agents.md` and any
   `whats-new.md` together, with their original names and contents.
2. Add a row above recording the export and the manuscript revision used to
   review it. Keep new rounds beside older rounds, never inside them.
3. Record proposed responses and dispositions in the existing
   [revision checklist](../revision/checklist.md), leaving the exports unchanged.

Refer to comments by export timestamp plus short ID, e.g.
`2026-11-30T02-03-00Z / C001`. Short IDs can change between exports; use the JSON
thread ID to follow the same discussion across rounds. Keep all reviewers in
the original export. A disappearing comment does not establish that it was
resolved, and a local response does not resolve its Overleaf thread.

The export payloads under `overleaf-comments/` remain Git-ignored. This index
and the revision checklist are maintained with the project documentation.
