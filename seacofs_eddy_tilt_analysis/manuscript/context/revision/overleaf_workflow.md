# Overleaf and local manuscript workflow

Applies separately to the main paper and supplement. Repository locations are in
[resources.md](../resources.md).

## Current agreement (2026-11-20)

The user implements all changes to the main manuscript and supplementary text.
Codex provides analysis, checks, explanations and proposed wording in conversation;
Codex must not directly edit, commit, merge or push manuscript text or assets in
these text repositories. Earlier authorisations to revise/push manuscripts are
historical and do not apply to future work.

One-off exception completed 2026-11-24: the user explicitly authorised editing,
committing and pushing the supplement's dataset-construction narrative. Baseline
`b8fdfa9` was revised to `a327d2f` and pushed to supplement `main`. This permission
was limited to that update; the read-only policy resumes for both text checkouts.

Second one-off exception completed 2026-11-25: after reviewing the latexdiff,
the user authorised applying its approved supplementary source and pushing it.
Only main.tex changed, from baseline `dc9b106` to `f0bb769`, pushed to supplement
`main`. The reviewed source omits rectangular preselection details and retains
Q smoothing. This permission is now complete; the standard read-only policy
again applies to both text checkouts.

One-off exception agreed 2026-12-04 for the Delta p=0.5 update. Reg requested
review PDFs first, then applying and pushing the reviewed main-paper and supplement
sources, bibliographies and figure replacements for an Overleaf pull. The review
used isolated copies based on main paper `84d27ee` and supplement `af285e3`.
Reg approved the wording correction and requested the push. GitHub `main` is
verified at `f76c035` and `7546683`. The exception is complete and the standard
read-only policy applies again. Reg will pull the updated branches in Overleaf.
See the [revision checklist](checklist.md#delta-p05-numerical-refresh-2026-12-04)
for review status and evidence.

## Synchronise on request

1. When the user wants Codex to see updated text, they push Overleaf to GitHub
   and ask Codex to pull locally.
2. Codex checks for local changes, fetches GitHub and updates the relevant checkout
   in `manuscript/text/`, preserving any pending work. Record the fetched commit.
3. Treat the checkout as a read-only reference between requested updates. Do not
   assume it includes later Overleaf edits or fetch routinely without a request.

## Suggestions and comparisons

- Present discrepancies and exact suggested replacements for the user to implement.
- Analysis/code work does not authorise changing manuscript text or copying updated
  figures into the text repositories. Report outputs and affected passages instead.
- The former automatic cumulative-diff workflow is retired. Preserve existing
  baselines and review artifacts as historical records; do not regenerate routinely.
- Provide Git comparisons when requested. Generate latexdiff PDFs only on explicit
  request, including replacement figures when requested. Build in an isolated
  review folder, preserve baseline/proposed source and verify the text checkout
  remains unchanged. Do not routinely compile review PDFs.
- Original pre-refresh tags remain recovery points.

## Preserve feedback

Keep exported supervisor comments and original backups unchanged. Record comment
dispositions in [checklist.md](checklist.md); an addressed item does not resolve its
Overleaf thread. Keep routine workflow notes here rather than adding more logs.

Store each comment export in its own
`context/reviews/overleaf-comments/<main-paper|supplement>/<UTC export timestamp>/`
folder. Preserve all exported filenames and contents, and keep later rounds beside
earlier ones. The [review index](../reviews/README.md) records dates and manuscript
references. Identify comments by round and short ID; use the stable JSON thread
ID when comparing rounds. Original export payloads remain Git-ignored.

## Review a supervisor comment

1. Identify the export round, short ID and stable thread ID when available. Read
   the selected passage and surrounding section in a specific local paper revision.
   If only pasted feedback is supplied, record that provenance; do not invent an
   export/thread ID. Never assume anchors still match a later revision.
2. Explain the scientific or editorial concern. Distinguish wording, missing
   explanation, factual inconsistency and a request requiring new analysis.
3. Check definitions, code/settings and executed evidence. Use the experiment
   register to understand why work was done and what was decided. A supervisor
   suggestion does not itself establish a scientific result.
4. Give a recommendation tied to that evidence. Preserve the user's argument and
   voice; avoid repetitive defensive qualifications. State necessary limitations
   where they help interpretation. If evidence is missing, explain the check needed
   and discuss substantive scientific changes before implementing them.
5. Give copyable LaTeX with precise edit boundaries: section, paragraph beginning
   and ending, whether to replace or append, and affected figure/caption references.
   Check methods, results, abstract and conclusion for consistency. Keep primary
   analyses prominent and sensitivity checks proportionate to their role.
6. Record disposition in the checklist: proposed, accepted, implemented by user,
   or verified at a checked commit. Separate these from live Overleaf thread state.
   On the next requested pull, check actual changes against the analysis, not just
   earlier wording. Report remaining numerical/unit/sign discrepancies.

Maintain these records after substantive reviews and requested pulls without an
additional documentation request. Record scope, checked commit and unresolved items;
do not infer that subsequent user edits are already correct or synchronised.

## Final-form writing priorities (2026-12-01)

Retain Shane's concern about repetitive generic or overly qualified prose as an
ongoing review preference, not a one-off edit. Prefer concrete results and physical
meaning; avoid recurring “not X / rather than Y” constructions and generic
framework/causality endings when they add no information. Preserve specific
scientific distinctions and necessary uncertainty. Read the full paragraph before
inserting a new comparison so the same finding is not repeated.

User preference clarified in the 2026-12-01 continuation: use “PV gradient” without
automatically adding “environmental”. The Section 2.4 equations and explanation of
the omitted internal-vorticity-gradient term provide the required scope. Add a
qualifier only where a specific comparison requires that distinction; do not
introduce it repeatedly as another name for the diagnostic.

Introduce physical environments in accessible language before the study-defined
planetary/topographic dominance labels, particularly in key points and abstract.
These labels describe relative contributions to the PV-gradient proxy on selected
eddy-days, not independently demonstrated weak/strong topographic dynamical effects.
Retain exact classification/depth thresholds in Methods. The user is preparing the
paper for the final supervisor; focus on readiness and consistency, not an unsolicited
expansion of the scientific scope. Record new suggestions as pending until observed
in a requested pull.
