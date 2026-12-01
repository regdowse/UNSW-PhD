# Manuscript agent handoff

Scope: the manuscript, supplement review and independent analyses in this folder.
The upstream pipeline and legacy analyses are references; do not expand a focused
task into changes to them. Parent scientific conventions still apply.

## Start each task

1. Read `context/README.md` for current state and reading order.
2. Read the relevant topic instructions/code and experiment record, not the entire
   historical tree. `context/workflow/info.md` maps accepted figure generators.
3. Check Git status, remote and recent commits before editing. Preserve unrelated
   work. Verify source definitions and run provenance before making numerical claims.

## Manuscript and supervisor feedback

- Treat `text/main-paper/` and `text/supplement/` as read-only references. The user
  implements text and asset changes. Pull only when asked; record the checked commit.
  Never edit, commit, merge or push those repositories without an explicit scoped
  exception. Analysis permission does not grant manuscript-editing permission.
- Follow `context/revision/overleaf_workflow.md` for comment-to-evidence review.
  Give exact replacement boundaries and copyable LaTeX when proposing edits.
- Separate editorial preferences from scientific changes. Preserve the user's
  intended argument, explain material disagreements and keep causal claims within
  the evidence. An accepted suggestion is not a verified manuscript implementation.

## Keep this handoff current

The user explicitly authorises maintaining these context documents as work evolves.
After substantive work, update the affected existing records without waiting for a
separate documentation request. This does not authorise new science or manuscript edits.

- Update `context/README.md` when current state, next steps or blockers change.
- Update resources/figure mapping when paths, checked revisions or generators change.
- Record substantive experiments in `context/workflow/experiments.md`: question,
  rationale, definitions, status, evidence, interpretation and next step. Preserve
  useful negative or unselected results; do not record every cosmetic iteration.
- Update the revision checklist for comments and proposed/verified text changes.
- Record durable scientific decisions in `context/workflow/workflow_review.md`.
- Replace stale current statements; retain dated historical evidence as history.
  Do not create parallel progress logs or paste chat transcripts.
- Use explicit statuses: proposed, implemented, executed, validated, accepted for
  manuscript, manuscript-verified, superseded. Record dates and evidence separately;
  these states are not interchangeable and need not advance together.

## Reproducibility and completion

Keep source, settings and meaningful scientific checks trackable. Large products,
private original review exports and generated images/PDFs remain ignored. Preserve
small selected evidence snapshots with identities when needed to support a paper
claim; distinguish reproduction from saved evidence from independent recalculation.
Document external inputs, environment, units, keys, sample/weighting/QC, seeds,
commands, output locations and any expensive stage. No automatic archive rebuild.

Before finishing: run relevant checks, inspect intended diffs, ensure a new agent
can find the evidence and next step from the files, and report checks, limitations
and commit/push status. Do not commit or push merely to maintain the handoff unless
requested. See `context/workflow/reproducibility.md` for practical checks.
