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

- Delta p=0.5 manuscript revision (2026-12-04): approved, implemented and pushed
  to GitHub `main` as `f76c035` (main paper) and `7546683` (supplement). Both tips
  were verified remotely. Changes include the revised weight and scaling
  explanation, checked results, 11 replacement figures, and both Zenodo DOIs.
  Recovery tags `pre-delta-p05-2026-12-04` retain the review bases `84d27ee`
  and `af285e3`. Reg will pull the new revisions into Overleaf. See the
  [revision checklist](revision/checklist.md#delta-p05-numerical-refresh-2026-12-04).

- Manuscript analysis refresh (2026-12-04): executed and validated with the active
  p=0.5 dataset at the existing unsuffixed path. All seven notebooks and topic
  reports are current. The 16 main-paper PNGs are in `figures/` and packaged in
  `figures/manuscript_figures_p05_2026-12-04.zip`. Figures 1/3/7–9 match the p=1
  versions byte-for-byte. Twelve numerical tables match the independent impact
  review. The 214 original products are archived and checksum-verified at
  `eddy_tilt_manuscript/archives/p1_dataset-v1.0.0_2026-12-04/` in scratch.
  See [resources](resources.md#analysis-and-writing-evidence) for run evidence and
  the [revision checklist](revision/checklist.md#delta-p05-numerical-refresh-2026-12-04)
  for the main-paper and supplement discussion.
- Delta illustration selection (2026-12-04):
  The independent Delta illustration/configuration defaults to p=0.5, with explicit
  p=1 support and numerical regressions; all 53 manuscript tests pass. Reg reviewed
  new candidates and chose to retain Eddy 2191 / Day 7923.
  Candidate screening/previews are executed/validated in scratch (job `9917080`):
  240 screened fits match saved p=0.5; six distinct tracks shortlisted. See
  `eddy_tilt_manuscript/illustration_candidates/2026-12-04_163255_p05/` for x/y
  overview and original-style previews; alternatives remain preserved as unselected
  evidence. The retained example is now regenerated with p=0.5: fitted tilt
  3.353447 km, projected extent 13.460419 km. Canonical PNG, topic report/tables and
  notebook inline outputs are refreshed and match saved tilt; original style retained.
  The one-off Delta revision is recorded above. Text and assets normally remain
  user-managed in the paper and supplement checkouts.
- Current paper Figures 2–16 have independent manuscript workflows. The standard
  background run now generates the approved layer-mean and signed-zonal-tilt
  Figure 11 and calculates the matched surface-contrast sensitivity. The standard
  controls run generates the approved combined Figure 13. The p=1 evidence and
  the historical output archive remain available.
- Historical styling refresh executed and validated 2026-12-01: current-paper
  Figures 3/8/9/16 have consistent PV/log notation; Figure 11b now uses
  purple–white–teal with white at zero. Those styles carry into the current
  analysis PNGs. Figure 3 uses “Inner-core mean”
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
  Historical 16-image ZIP: `figures/manuscript_figures_2026-12-01_updated_v3.zip`.
  Old separate PNGs are preserved outside `figures/`. The combined layout is now
  the standard controls output. See the experiment register.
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
  5 km crossings. Profile inspection is now executed/validated for 14 deterministic
  cases: identical reconstructions/support; reweighting can increase/decrease
  distance and reverse bearing even above 5 km. Latest user scope is simple visual
  review: x/depth and y/depth centreline panels with both fitted lines overlaid.
  Six-case comparison rendered in scratch (`2026-12-04_134441_xy_fit_plots`);
  3-D presentation was rejected. Broader population/uncertainty studies remain
  deferred; Reg subsequently requested the quick manuscript-impact review below.
  Reg indicated satisfaction with
  p=0.5 after visual review and authorised the maintained code/configuration
  update. Implemented locally in `ocean-eddy-pipeline`: `tilt.weight_power` and
  kernel `weight_power` default to 0.5; explicit 1.0 retains the released method.
  All 12 tests pass; code validation matches all 658 rows from 14 complete tracks
  exactly (607 finite/51 missing), job `9916168`. Pipeline changes are now committed
  and pushed as `95f0cc3`, annotated tag `v0.2.0`; Zenodo publication and manuscript
  implementation remain pending;
  acceptance does not establish unchanged manuscript results.
  Exploratory code and products stay in scratch until later promotion is agreed.
  See [evaluation plan](workflow/delta_weighting_evaluation.md) and the
  [experiment record](workflow/experiments.md#delta-weighting-baseline-verification-2026-12-04).
  Do not automatically compile manuscripts, rebuild other caches or resolve threads.
- Dataset archive/preparation completed on request 2026-12-04: the full original
  p=1 tree is now `SEACOFS_26yr_eddy_dataset_modular_v1.0.0` in the same scratch
  parent. Dataset version is 1.0.0; producing pipeline version is 0.1.1.
  The unsuffixed active tree contains 925 independent, checksum-verified upstream
  input copies and the grid; the final p=0.5 tilt/analysis outputs are now complete. Active comparison
  tools pin p=1 to the archive using `settings/dataset_paths.json` in scratch.
  Frozen run metadata/configs and saved plots remain unchanged. Current manuscript
  configs use the active unsuffixed path; the full analysis refresh used p=0.5.
- Final dataset stages executed and validated 2026-12-04: job `9916233` exited 0.
  Active `compute_tilt` output exactly matches all 120,348 evaluation rows
  (106,865 finite/13,483 missing). Both summaries are complete; raw-profile summary
  has 126,681 rows and agrees with the archive. All 925 upstream inputs and the
  archived p=1 tilt hash are unchanged; 932 active checksum entries independently
  checked. Status: `complete_validated_unreleased`. Actual config/source/input/
  output provenance and checksums are in the active root; run/source/log evidence:
  `2026-12-04_142243_final_tilt_dataset`. No new release/version or manuscript edit.
  Release-readiness review: computational work is complete; software version/citation
  updates, commit/tag and public dataset packaging/metadata remain. Final packages
  need verification before publication; no additional scientific rerun is indicated.
- Quick manuscript-impact review requested before release: executed/validated
  job `9916340`, scratch `runs/2026-12-04_150405_manuscript_impact/`. Existing
  manuscript functions reproduce saved p=1 summaries/intervals, then compare p=0.5
  using the same definitions and bootstrap settings. AE/CE median tilts change
  18.62/15.48 to 19.32/15.86 km; directional days 97,012 to 97,211. Checked central
  PV, structure, geographic and background-flow patterns persist; composite mean
  component changes are at most 0.059 km. This review preceded the full
  analysis refresh. Report, CSVs and
  three comparison plots stay in scratch; all 114 protected text/assets, figures
  and topic outputs remain byte-identical. Current paper numbering differs from
  old topic labels: Delta schematic is Figure 2, composites Figure 16. The
  independent manuscript Delta kernel used p=1 at that review; its p=0.5 update
  and new candidate review are recorded above. The subsequent full refresh also
  reran the matched surface-contrast background sensitivity.
- Release focus accepted by Reg after the impact review: happy with code and
  dataset; next work is preparing/publishing new versions, with README/citation/
  release-metadata updates. Discussed targets are software v0.2.0 and dataset
  v1.1.0. Reg chose to reserve both DOIs/save drafts, send DOIs/draft links here,
  have Katana finalise documentation/packages, then use a watched Mac Codex
  browser upload. This Katana session has no
  browser-control tool. Reserved DOIs supplied by Reg: software
  **`10.5281/zenodo.24812116`**, SEACOFS **`10.5281/zenodo.24812121`**. Reg has
  supplied both private draft edit links; they are recorded in the Mac handoff
  and target JSON. Draft contents/save state require authenticated browser
  verification. Remove screenshots/imported old files before publishing. Check
  GitHub–Zenodo automatic archiving before creating a GitHub Release for this manual code
  upload: built-in integration cannot pre-reserve a release DOI. Manuscript
  implementation remains separate.
  Release documentation must link software to both SEACOFS and AVISO datasets,
  and each dataset to its actual generating source; audit Nencioli et al. (2010),
  ESP and source-data references throughout. Both published datasets already have
  Nencioli related-work DOI entries; the software record/README/CITATION need
  completing. AVISO v1.0.0 DOI `10.5281/zenodo.24575702` bundles producing commit
  `32e7694`; its publication tag is `aviso-dataset-v1.0.0`. Preserve that provenance
  when linking it from new software. Scratch `settings/release_metadata_plan.json`
  records the DOIs and audit; no remote Zenodo metadata edits performed.
- Release preparation complete/validated (2026-12-04): job `9916883`, exit 0,
  1:51 wall time. Source `95f0cc39ab886f6a27e2621b4686b5b4af1fb459` and tag
  `v0.2.0` are pushed/verified; no GitHub Release was created. Software ZIP 59,414
  bytes; dataset v1.1.0 ZIP 672,594,274 bytes, all 941 members SHA/CRC checked.
  All 925 upstream files and 932 active checksum entries checked; 21 runtime
  source files map to the actual generation snapshot (only package-version metadata
  differs), configuration identical. Twelve tests pass and both CFF files validate.
  Source/data READMEs and citations include both dataset pointers, exact staged
  provenance, ESP and Nencioli references. The self-contained watched-upload
  handoff is `runs/2026-12-04_153950_release_preparation/handoff_bundle/` in the
  Delta scratch workspace: `MAC_HANDOFF.md`, four uploads per release, exact
  Zenodo metadata and AVISO description-only update. Twenty handoff file hashes
  checked; all 114 protected manuscript/assets/topic outputs unchanged. Status
  `handoff_verified_unpublished`. Await watched Mac upload/publication and public
  download verification; no new Zenodo upload/publication from Katana.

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
