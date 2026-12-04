# Manuscript coordination

Current-state check: **2026-12-04** (Australia/Sydney). Scope: manuscript and its
analyses. Historical review branches and pre-refresh tags remain recovery points;
the current text references are the local `main` checkouts listed in resources.

## Read first in a new session

1. This page and the applicable `AGENTS.md`: purpose, current state and permissions.
2. [Resources](resources.md), then only the relevant [figure source map](workflow/info.md)
   and [analysis usage](workflow/README.md).
3. [Experiment register](workflow/experiments.md) for the question, rationale,
   evidence and status of substantive investigations, including unselected work.
4. For writing/comment review, [Overleaf workflow](revision/overleaf_workflow.md)
   and the relevant items in the [revision checklist](revision/checklist.md).
5. [Reproducibility](workflow/reproducibility.md) before regenerating products.
   Consult historical decisions only as needed, not as a prerequisite for every task.

## Current state and next steps

- Figures 2–17 have independent manuscript workflows. Figure 11 now has an accepted
  experimental override: layer-mean zonal contrast, combined map, signed zonal tilt
  relationship. See the [Figure 11 record](workflow/experiments.md#zonal-shear-and-shared-eastward-tilt-figure-11).
  **The original background workflow still produces the previous surface-contrast
  figure.** Use the documented override; a normal background run can overwrite it.
- Approved figure refresh executed and validated 2026-12-01: current-paper
  Figures 3/8/9/16 have consistent PV/log notation; Figure 11b now uses
  purple–white–teal with white at zero. PNGs are in `figures/`; text repositories
  remain untouched, so user upload is pending. Figure 3 uses “Inner-core mean”
  without a colon; Figure 9 has only the mathematical x-label and its Topographic
  heading moved left. Targeted renderer and checks: [analysis usage](workflow/README.md).
- Both text repositories pulled on user request 2026-12-04: main paper
  **`84d27ee`** (from `38d1bb7`), supplement **`af285e3`** (from `04a2301`).
  Both fast-forwarded and are clean on `main`. Main-paper text, bibliography and
  figure assets changed; supplementary `main.tex` changed. New content has not
  yet been reviewed. Earlier Figure 11/Roughan/composite checks apply to
  `38d1bb7`. See
  [review status](revision/checklist.md#current-shane-and-final-supervisor-review-2026-12-01).
- Supplement wording and the AGU timestamp footer were finalised on request
  and pushed, with a detection-paragraph placement correction in `04a2301`. The PDF is linked from the
  [revision checklist](revision/checklist.md). Overleaf pull is pending.
- Controls figure selection (2026-12-01): combined
  `figures/eddy_tilt_control_twin_axes.png` replaces both separate structure PNGs.
  Latest 16-image ZIP: `figures/manuscript_figures_2026-12-01_updated_v3.zip`.
  Old separate PNGs are preserved outside `figures/`. This is an accepted override;
  ordinary `controls.py` still emits the old pair. See the experiment register.
- Latest stored supervisor export: main paper, 2026-11-30T02-03-00Z, 22 open
  threads/3 tracked changes. Stored review state is historical, not live Overleaf
  state. Reg C016 has now received analysis; other proposals need case-by-case review.
- Current figure discussion: user chose eddy-day counts throughout the manuscript,
  independently fitted radial limits for visibility, and automatic angular-bin
  selection for both Figures 10/12 (including the formerly fixed Figure 12).
  Figures 5/6/7 now have radial axes behind bars; Figure 6 adds D1 reference rays
  (AE 1000 at −45°, CE 800 at 135°). Coastal tick gaps are 100 in Figure 6,
  500 AE/1000 CE in Figure 7; original limits and offshore sizing/normalisation
  retained. Figure 11's colour bar is closer; Figure 13 has bold a) tags and
  normal-weight depths. Direct refresh/checks are in `census/refresh_rose_figures.py`
  and the existing Figure 11/13 generators; no new experiment folders.
  User accepted and promoted 2×2 Figures 10/12, with maps
  above roses, original a/b AE and c/d CE tags, no plot titles, expanded legends
  and reduced height, with matching soft outlines and closer colour bars; available
  as `figures/plan_dom_rose.png` and `figures/topo_dom_dtheta.png`;
  see [experiment record](workflow/experiments.md).
  Standard dominance generation now uses `pv_dominance/population_plots.py` and
  settings in `dominance.json`; exact approved PNG reproduction verified.
  Text repositories remain untouched; user upload/manuscript verification pending.
- Active text task: final-supervisor readiness review. Introduce broad, understandable
  descriptions of the PV environments before study-defined dominance labels,
  especially in key points/abstract. Retain precise definitions in Methods.
  Continue Shane's preference for concrete prose and specific, proportionate
  qualifications. Remaining suggestions are pending user implementation: terminology,
  a few generic phrases, missing abstract space, Text S1 grammar/editor URL and a
  caption typo. No new science or wholesale rewrite is requested.
- Active methods evaluation (2026-12-04): compare released Delta p=1 with candidate
  p=1/2 in scratch, preserving production code, datasets and manuscript sources.
  Published input hashes/settings verified; the unchanged p=1 benchmark matched
  all 450 rows from 12 complete tracks (290 finite, 160 missing). Reg clarified:
  use the published local p=1 table directly; recompute only p=1/2. No further
  dataset download or full p=1 rerun is needed. Full p=1/2 job `9915532` completed
  and initial paired tables/checks are validated: 120,348 rows with identical
  missingness, median absolute distance change 0.724 km; 1,234 upward/1,035 downward
  5 km crossings. Inspect profile/weight changes and manuscript-facing consequences
  next; no method change has been accepted for manuscript.
  Exploratory code and products stay in scratch until later promotion is agreed.
  See [evaluation plan](workflow/delta_weighting_evaluation.md) and the
  [experiment record](workflow/experiments.md#delta-weighting-baseline-verification-2026-12-04).
  Do not automatically compile manuscripts, rebuild other caches or resolve threads.

- [Resources](resources.md): text/code repositories, revision snapshots and analysis outputs.
- [Revision checklist](revision/checklist.md): one checklist for both manuscripts and supervisor feedback.
- [Analysis usage](workflow/README.md): notebooks, configurations, caches and generated reports.
- [Analysis decisions/history](workflow/workflow_review.md), [implementation plan](workflow/implementation_plan.md)
  and [figure source map](workflow/info.md).
- [Supervisor reviews](reviews/README.md): dated export index and storage instructions; original exports are retained unchanged and Git-ignored.
- [Backups](backups/README.md): original source/PDF/ZIP snapshots and their status.

## Manuscript workflow

Follow [Overleaf and local manuscript workflow](revision/overleaf_workflow.md).
As agreed on 2026-11-20, the user implements all manuscript/supplement edits.
Codex provides suggestions and uses the text repositories as read-only references;
pull the user's latest GitHub push only when asked. No direct text-repository edits,
commits, merges or pushes. Comparisons are on request; latexdiff PDFs require an
explicit request. Earlier manuscript-editing approvals are historical.

The supplementary methods should describe the code/configuration that produced
the dataset. Check that provenance before treating the latest repository as the
dataset-producing version. The main paper should match the agreed analysis
definitions and refreshed figures/numerical outputs. Discuss substantive
discrepancies before changing science or interpretation.

Earlier revision approvals apply to their dated scope, not all future suggestions.
Preserve original exports and record dispositions in the revision checklist; an
addressed item does not resolve its Overleaf thread. Analysis figure changes may
be implemented when requested; text-repository assets remain under user control.

Final figure PNGs go to the Git-ignored `manuscript/figures/` folder. Numerical
tables, reports and manifests stay in `manuscript/<topic>/outputs/`. Use those current reports rather than copying
historical numbers from workflow notes. Selected small evidence snapshots can be
tracked alongside an experiment when documented; large outputs remain ignored.

## Maintain this context as work evolves

Agents should update these existing documents after material decisions, experiment
runs, accepted figures, requested pulls and manuscript reviews. The user authorised
this ongoing maintenance on 2026-12-01. Keep this page short and current; put
evidence and rationale in the linked records. Distinguish suggestions, implemented
code, executed/validated results, user acceptance and manuscript verification.
Replace stale statements rather than adding contradictory updates. Do not create
another progress log or rely on access to an earlier chat.
