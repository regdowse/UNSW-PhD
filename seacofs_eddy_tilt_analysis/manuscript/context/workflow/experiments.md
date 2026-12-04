# Manuscript experiment register

Maintained with the project; last checked 2026-12-04. This records substantive
questions and decisions, not a transcript. Read the relevant entry before extending
an experiment. Update it when evidence, acceptance or manuscript status changes.
An unselected experiment is still useful context; absence of a selected figure is
not evidence that the question was never investigated.

For new entries record: question/rationale; outcome and predictor; population/QC;
coordinates/depth support; estimator/weighting/uncertainty; input/run identities;
code/settings/checks/commands; result and limits; user decision; manuscript status;
remaining action. Unknowns stay explicit. Link numerical evidence rather than
copying a growing catalogue of statistics into this register.

## Delta weighting baseline verification (2026-12-04)

**Question/rationale:** can the released Delta estimator be reproduced before
assessing a weaker temporal-variance weighting, p=1/2 instead of p=1? The idealised
eddy motivates sensitivity testing, not adoption. **Status:** published input
identity, complete-track p=1 benchmark and full p=0.5 recomputation executed and
saved-output checks validated. Initial paired numerical comparison is available;
selected profile/weight interpretation is recorded below. Reg accepted p=0.5 in
principle and authorised maintained implementation and final dataset execution;
both are validated. The subsequently requested quick manuscript-impact review is
executed/validated below. Manuscript implementation and publication remain pending;
broader inferential studies remain deferred.

**User scope:** all exploratory code, settings and outputs live in scratch at
`/srv/scratch/z5297792/eddy_tilt_methods/delta_weighting/`. Later promotion of selected
reproducible code into `manuscript/` is deferred to the manuscript-implementation
stage. The maintained pipeline and active final-stage outputs are now updated as
authorised below; upstream inputs and manuscript text/assets remain unchanged. See
[evaluation plan](delta_weighting_evaluation.md) for the protocol and access/provenance details.

**Definitions:** use full confirmed tracks and released profile QC; preserve centred
five-calendar-day Gaussian sigma 1 day, reference-day support, 10 m intervals,
1000 m cap, 200 m minimum fitted span/five points, epsilon 1e-10 km², horizontal km
and depth m PCA scaling, and deep-to-shallow compass bearing with 20-degree offset.
The released tilt stage does not consult `min_track_length_days`; no new filter
was added. Comparisons outer-join `(Eddy, Day)`, retain missingness and compare
directions circularly (absolute tolerances 1e-9 km/1e-7 degrees).

**Evidence:** `reference/published_2026-12-04/verification.json` records exact
published SHA-256 matches for the local confirmed profiles, tilt and surface
table; pipeline archive MD5/kernel SHA-256 verified, generation config identical.
Dataset documentation/checksum members were fetched via HTTPS ZIP byte ranges
and CRC32/SHA-256 checked where listed; full dataset ZIP MD5 was not verified.
Benchmark `runs/2026-12-04_110057_baseline_benchmark/` retains source/settings,
PBS script/log, paired tables, all mismatches, metadata and report. Job `9915342`
exited 0 on `k156`. Three comparator checks and all eight output hashes passed.

**Result/limits:** 12 deterministic complete tracks across polarity/lifetime thirds
and gap/missing stress cases reproduced all 450 rows: 290 finite distances/bearings
exactly and 160 missing in both tables. This is not a representative impact sample.
All 120,348 population row keys agree with calendar-bound eligibility, across 3,097
eddies; this does not establish full numerical reproduction. Kernel time 3.85 s,
PBS wall time 10 s and about 0.67 GB memory. Estimated full p=1 serial kernel cost
17.1 minutes (observed-rate envelope 13.8–18.5 minutes; not a confidence interval,
excluding I/O/parallel overhead). Candidate runtime was unmeasured at that
benchmark stage; actual timing is recorded below.

**Updated instruction (2026-12-04):** Reg trusts the released p=1 code and results.
Use the checksum-verified local published p=1 table directly; no full p=1 rerun or
further dataset download is required. This supersedes the initial handover's full
baseline reproduction requirement; the completed benchmark remains evidence.

**Implemented/executed/validated:** full candidate run
`runs/2026-12-04_112554_full_p05/`, job `9915532`, 8 CPUs/8 GB/15 minutes. The
isolated kernel changes exactly one line (`1/(variance + eps)` to
`1/(variance + eps)**0.5`); exact diff and MIT licence retained. Five synthetic
distance/bearing/support/gap/zero checks passed. Job exited 0 on `k186`, PBS wall
time 84 s; compute wall 74.44 s/summed worker kernel 593.00 s. No full p=1 rerun.

**Full-population paired result:** all 3,097 confirmed tracks computed; 120,348
rows, 106,865 finite (3,058 eddies), 13,483 missing in each version; zero key,
finite/missing state or boundary mismatches. Eddy-day marginal medians: 16.9249 km
p=1 and 17.4743 km p=0.5; median paired distance change +0.0529 km, median absolute
change 0.7243 km (95th percentile 7.2076 km; maximum 80.0156 km). Among 95,977 days
eligible in both versions (distance >=5 km), median absolute circular direction
change 1.3417 degrees (95th percentile 12.3298 degrees). Threshold crossings:
1,234 up/1,035 down, affecting 1,138 eddies; eligibility 97,012 to 97,211 days.
These are descriptive day-weighted results; no inferential or manuscript-stability
claim. Per-eddy summaries are retained; uncertainty/profile interpretation pending.

All nine saved table hashes, input hashes, keys, finite masks, paired differences
and threshold counts were independently rechecked. Evidence in the candidate run:
`report.md`, `metadata.json`, `validation.json`, paired/output Parquet, crossing,
per-eddy, quantile/outlier tables, `figures/p1_p05_initial_diagnostics.png` and
run-local source/licence/patch/settings. Bulk products stay in scratch.

**Selected-profile inspection — executed/validated:**
`runs/2026-12-04_114350_profile_inspection/`, job `9915616`, exit 0 on `k157`,
63 s PBS wall time. Fourteen deterministic cases (seven categories x AE/CE, unique
tracks) cover extremes, crossings, typical and stable changes. All 28 traced fits
reproduce saved distances/bearings exactly; reconstructed points, depth support
and variance arrays are identical. Root-weight identity and independent covariance
eigenanalysis passed; fitted endpoints are invariant to eigenvector sign. All 21
original output hashes rechecked. Source/settings and 14-page profile/weight atlas,
captured arrays/endpoints and explanatory tables/report remain in scratch.

Largest CE increase (2452/8682): 34.64→114.65 km, with weight above 200 m changing
66.79→49.11%, at >=500 m 0.32→7.29%. Largest AE decrease (1777/6701):
64.25→23.20 km on a reconstruction that bends back with depth. AE 2345/8381:
7.11→6.78 km but 178.77-degree bearing change and 13.90 km vector difference;
both weighted x/depth and y/depth covariances change sign. A CE reversal also
retains >96% deep weight. Quiet-layer concentration is not universally shallow,
and mass fractions alone do not quantify PCA influence. These illustrations are
not population estimates or independent validation of a preferred exponent.

**Latest scope/presentation decision (2026-12-04):** Reg requested simple visual
comparisons rather than further population/uncertainty analyses. Centreline plus
both fitted lines should be shown in x/depth and y/depth panels; 3-D plots were
rejected. Broader population, bootstrap and manuscript-impact work is deferred.
Rendered/geometry-checked six-case figure:
`runs/2026-12-04_134441_xy_fit_plots/figures/centreline_fits_comparison.png` (also
PDF and individual two-panel PNGs). Uses saved arrays/endpoints, preserving both
intercepts/support with a common translation, model-grid x/y km and depth m.
Input hashes, identical centreline arrays and endpoint distances checked;
combined figure visually inspected. **User decision after review:** Reg indicated
satisfaction with p=0.5 and asked about next steps; accepted in principle for
implementation. Proposed sequence: maintained pipeline exponent setting/checks,
tilt/summary products from existing confirmed profiles, then affected manuscript
figures/numbers and reproducible source promotion. Maintained source implementation
is checked below; active dataset products and manuscript verification remain pending. This
decision does not establish unchanged manuscript conclusions.
Any production/release change requires later review. Reg authorised a context-only
commit/push on 2026-12-04; evaluation code/products remain in scratch. Production
dataset and manuscript files remain unchanged.

**Maintained implementation — explicitly authorised, implemented and checked:**
local pipeline HEAD `f96940f` plus uncommitted core/stage/config/README/changelog
and new tilt tests. `weight_power` / `tilt.weight_power` default to 0.5; explicit
1.0 retains the released weighting. Only exponent/validation changes the kernel,
and YAML changes only the exponent; all other scientific settings are retained.
All 12 repository tests pass (nine new tilt/stage tests). Job `9916168` on `k180`,
exit 0, validates exact maintained-code agreement with saved p=0.5 values on
658 rows from 14 complete tracks (607 finite/51 missing). Source/import/settings
identity and comparisons recorded in
`runs/2026-12-04_135633_pipeline_validation/validation.json`, logs and source
snapshots. No full p=1 rerun, production-data regeneration, version metadata
change, commit, push or manuscript edit in this implementation step.

**Dataset preservation/preparation — executed/verified:** Reg requested the old
dataset be archived under its correct version suffix. The full p=1 root is now
`/srv/scratch/z5297792/SEACOFS_26yr_eddy_dataset_modular_v1.0.0/` (dataset v1.0.0;
producing pipeline v0.1.1). All 10,119 original file identities/sizes/mtimes are
preserved by the rename; published input SHA-256 checks passed. The unsuffixed
active root has 925 independent, checksum-verified upstream/grid copies; old
tilt/analysis/overlays stay in the archive. New tilt/analysis are explicitly pending.
Archive/clone/relocation evidence:
`runs/2026-12-04_141206_dataset_archive/relocation_report.json` and manifests.
Active comparison scripts/settings pin old p=1 inputs to the archive via a
relocation helper; frozen run metadata/configs and plots retain original content
and hashes. Four active modules import/path-resolve correctly; saved comparison
outputs remain unchanged. Pipeline runtime config continues to target the active
unsuffixed root; README paths updated. This preparation was followed by the final
stages below; no release was created.

**Active dataset completion — executed/validated:** job `9916233`, exit 0 on
`k076`, PBS wall time 25:33. Maintained source/config snapshot and telemetry-only
wrappers run `compute_tilt` then `analyse_tilt`; no earlier stages or p=1 rerun.
Evidence: `runs/2026-12-04_142243_final_tilt_dataset/` (source/config/patch/logs,
validation, timings and completion check). The regenerated p=0.5 table matches
all 120,348 approved evaluation rows exactly: 106,865 finite, 13,483 missing.
Both summary tables are complete; the 126,681 raw-profile summaries agree with
the archive within 1e-12 absolute/relative tolerance. New tilt median/mean are
17.4742782296/23.0850579623 km. All 925 upstream hashes and archived p=1 tilt hash
are unchanged; 932 active checksum entries independently verified.

Active dataset status: `complete_validated_unreleased`; config, actual unreleased
source identity, input/output hashes/environment/runtime and status are retained
in the active root's generation metadata/checksums. No new release/version is
assigned. Existing manuscript outputs have not been refreshed, and no text/assets,
commit or push were changed by this execution.

**Quick manuscript impact — requested, executed/validated 2026-12-04:** before
release preparation, Reg requested a quick check against the current paper
`84d27ee` and supplement `af285e3`. Scratch run
`runs/2026-12-04_150405_manuscript_impact/`, job `9916340`, exit 0 (70 s), freezes
independent manuscript helpers/configuration. It reuses hash-verified PV/background
products and unchanged confirmed profiles; no model-archive or p=1-estimator build.
The existing functions reproduce saved p=1 census/direction/PV tables, environmental
fits, ellipse alignment/intervals, composite means/intervals and Figure 11 bins/
5,000-draw intervals within 1e-10. Then p=0.5 is evaluated with each workflow's
own membership/QC/depth/binning and existing 1,000/500/5,000 whole-track draws.

AE/CE medians: 18.6176/15.4807 to 19.3159/15.8613 km; normalised medians
0.22824/0.21412 to 0.23689/0.22043. Valid tilt counts unchanged; directional days
97,012 to 97,211. AE > CE and upstream > downstream orderings persist. Deep
planetary AE aligned fraction 37.76 to 37.60%; CE opposed fraction 48.56 to 48.18%.
Shallow topographic CE opposed fraction 47.60 to 48.14%; AE aligned/opposed remain
22.39/26.23% under p=0.5. Relative AE/CE shallow means become 110.15/-173.44°.
Subsurface rotation/deformation associations, their normalised versions and
equatorward increase persist; environmental R² values change and need updating
(notably normalised AE latitude 0.746 to 0.700 and beta 0.710 to 0.658).
Major-axis alignment rises slightly: matched surface AE/CE 0.309/0.195 to
0.318/0.203; depth/deformation ordering persists. Accepted layer-contrast Figure 11
retains its non-monotonic, non-universal pattern. Surface-contrast sensitivity was
not rerun and remains a refresh check. Across every composite level/regime/polarity,
largest mean-component change is 0.05877 km, deepest-level 0.04333 km; quoted deepest
CI zero-crossing interpretations persist. These comparisons support continuity of
the checked central findings, not estimator optimality or unchanged every detail.

Current paper Delta schematic is **Figure 2**, historically called Figure 3 by its
generator; its independent kernel still hard-codes p=1. Isolated exponent-only
illustration matches both saved methods: fitted distance 3.593 to 3.353 km;
projected extent 14.499 to 13.460 km because the projection axis also changes.
Methods, source implementation and captions require coordinated user-directed
refresh. Current Figures 4–6 and 10–16 depend on tilt; Figures 1/3/7–9 are unaffected
by this change. Existing canonical figures, topic outputs and both text checkouts
remain unchanged (114 protected file hashes checked). Review artifacts:
`outputs/report.md`, paired CSVs and overview/controls/composite PNG/PDF comparisons;
`manifest.json`, `outputs/validation.json`, `review_manifest.json` document checks.
No source promotion, manuscript edit, commit, push or release performed.

**Release preparation after acceptance — implemented/validated:** software
v0.2.0 commit `95f0cc3` and annotated tag pushed/verified. Reserved DOIs supplied
by Reg: software `10.5281/zenodo.24812116`, SEACOFS v1.1.0
`10.5281/zenodo.24812121`. Job `9916883` (exit 0, 1:51) verifies all retained
inputs, maps 21 runtime files/configuration to the generation snapshot, passes
12 tests and builds source/data archives. All 941 data-package members and CRCs
verified; CFF schema/reference checks pass. Run
`runs/2026-12-04_153950_release_preparation/` contains build/test logs, package
verification, source mapping and the self-contained `handoff_bundle/` for watched
Mac upload. All 20 handoff hashes checked; 114 manuscript/topic/figure files remain
unchanged. No new Zenodo upload/publication, GitHub Release or AVISO metadata edit
performed. Detailed release identities and remaining steps are in the evaluation
record; this preparation does not add scientific calculations or manuscript edits.

## New Delta illustration candidates (2026-12-04)

**Question:** find readable alternatives for current paper Figure 2 after adoption
of p=0.5. **Status:** implemented/executed/validated; Reg chose to retain the
original Eddy 2191 / Day 7923 after reviewing alternatives.
Before edits, all original figures, seven topic outputs/configurations and figure
experiment source/evidence/products were independently copied and SHA-256 verified
at scratch `eddy_tilt_manuscript/archives/p1_dataset-v1.0.0_2026-12-04/`:
214 files / 287,921,194 bytes, source `f8311b6`. Archive README/manifest preserve
the distinction between historical manifests' paths and the relocated p=1 inputs.

Independent manuscript estimator/config now defaults to p=0.5 with explicit 1.0,
finite/nonnegative validation and retained epsilon placement/support/PCA/bearing
conventions. Two additional regression tests lock both nonlinear numerical fits
and the sub-epsilon case; 53 manuscript tests pass. Notebook intro updated only;
during screening, saved outputs remained unchanged and were marked pre-refresh.
The later retained-case refresh is recorded below.

`tilt_method/review_candidates.py` screens saved 10–40 km tilts with finite surface
profiles reaching ≥600 m, ≥8 actual levels and all five days supporting the reference
range. Eligible AE/CE days: 20,445/20,489, from 1,092/1,333 tracks. For each eddy,
choose the day nearest 20 km, then sample 120 tracks per polarity (seed 20261204).
The 240 independent fits all reproduce saved p=0.5 distances/bearings (1e-9 km
absolute/relative and 1e-7° circular tolerances). Six distinct tracks selected by
explicit readability scores targeting straighter/curved/variable daily shape for
each polarity. This is a targeted illustration search, not a representative sample
or an estimator-superiority test. No ranking by p=1→p=0.5 improvement is used.

Run: scratch `eddy_tilt_manuscript/illustration_candidates/2026-12-04_163255_p05/`,
PBS `9917080` on k001, exit 0, 25 s. Frozen source/config and selection/metric CSVs,
x/depth+y/depth overview and six unchanged-style three-panel previews retained.
All archive/output hashes checked; canonical figures/topic outputs and saved
notebook outputs preserved. View/inspection suggests D (CE 2719 / Day 9569,
20.0 km fit vs 30.5 km projected extent) for curvature/measurement contrast, or
F (CE 1790 / Day 6727, 20.9 vs 23.0 km) for a simpler explanation. These suggestions
were suggestions only. Reg chose the original example instead.

**Retained case refresh — executed/validated:** canonical `figures/delta_schematic.png`,
`tilt_method/outputs/` and notebook outputs regenerated with p=0.5, retaining the
three-panel plotting style and Eddy 2191 / Day 7923. Fitted tilt 3.353447 km,
bearing 68.625826°, projected extent 13.460419 km; saved-distance and circular
bearing agreement pass 1e-9 km / 1e-7°. The projected extent changes because the
projection axis changes; constituent profiles remain unchanged. Figure visually
checked; notebook executed with myenv310 without errors. Only this topic/figure
and its configuration differ from the original product archive; paper asset
SHA remains unchanged. User caption/asset update pending: 3.6→3.4 km tilt and
14.5→13.5 km projected extent. Evidence: `retained_example_refresh.json` in the
candidate run and the fresh topic manifest. The broader analysis refresh followed below.

## Full p=0.5 manuscript analysis refresh (2026-12-04)

**Question and scope:** Reg requested refreshed manuscript analysis, tests and
figures using the completed active dataset. Retain Eddy 2191 / Day 7923 for
Figure 2 and the approved plotting styles. Main and supplementary text and their
figure assets are user-managed.

**Implemented, executed and validated:** all seven topic notebooks, reports and
tables were regenerated on Katana (job `9917612`, exit 0). Figure 11 now comes
from the standard background runner and Figure 13 from the standard controls
runner. The accepted whole-eddy bootstrap for Figure 11 uses 5,000 draws per
supported bin. The layer and surface contrasts use the same 6,321 eddy-days
(AE 4,449 from 509 eddies, CE 1,872 from 400 eddies). The sensitivity stays in
the background report and tables. The dominance report now includes signed
circular means (clockwise positive from the local reference) and resultant
lengths for the manuscript population. Existing PV, model-grid and background
sampling products were reused with their input/cache validation.

**Evidence:** scratch `eddy_tilt_manuscript/refresh_runs/2026-12-04_165336_p05/`
contains the staged configuration and execution, test, validation and installation
records. All 53 manuscript tests and three Figure 11 checks pass. Twelve
numerical tables match the independent p=0.5 comparison. AE/CE median distance
is 19.32/15.86 km, with 97,211 directional eddy-days. All 16 referenced PNGs were
verified, including five byte-identical to the p=1 archive (Figures 1/3/7–9).
All 214 archived files still match their checksums. The install manifest and
`figures/manuscript_figures_p05_2026-12-04.zip` identify the delivered figures.
The paper `84d27ee` and supplement `af285e3` remain the discussion baselines.

## Rose scaling and 2×2 layout trials (2026-12-01)

**Question:** should roses use counts or percentages, should the offshore roses in
Figures 6/7 have common scaling, and can Figures 10/12 be enlarged while preserving
their AE/CE map/rose relationship? User requests experimental figures before any
standard replacement. **Status:** user accepted both final figures on 2026-12-01;
promoted into `figures/plan_dom_rose.png` and `figures/topo_dom_dtheta.png`, and
integrated into standard `dominance.run`. Manuscript upload/verification pending.

Authoritative generator: `pv_dominance/population_plots.py`, settings in
`pv_dominance/dominance.json: plot.population_figures`. The trial renderer now
delegates to that shared function. Integration reproduced both approved PNGs
byte-for-byte; six dominance tests passed, settings equality and hashes verified.
Previous standard images are preserved in `previous/original_standard/`;
approved pre-integration source/settings in `previous/approved_before_integration/`.
Figure-only promotion provenance: `pv_dominance/outputs/population_figure_manifest.json`.
No numerical tables/caches or manuscript files were changed by promotion.

Source/settings: `figure_experiments/rose_layout_scaling/{render.py,settings.json}`.
Run from manuscript:

```bash
MPLBACKEND=Agg MPLCONFIGDIR=/tmp/seacofs-manuscript-mpl /home/z5297792/myenv310/bin/python -B figure_experiments/rose_layout_scaling/render.py
```

Outputs: that directory's ignored `outputs/`; manifest
records input/code identities, settings, versions, image hashes and preservation.

Current previews/full-resolution PNGs: `figure10_2x2_current_units.png` and
`figure12_2x2_current_units.png`, both raw eddy-day counts. Maps above roses; AE
left, CE right. Original panel identities retained: a/c top maps, b/d bottom
roses. No map/rose titles; legends read “AE/CE tilt distance (km)”. Size reduced
to 9×8.8 inches (from 9×10.2), with tighter row spacing; 600 dpi and 160 dpi
previews. Geographic/model-grid frames, magnitude stacks and mean arrows retained.
Both sets of maps show scatter directly over bathymetry: the user requested direct
removal of Figure 10's coloured 2-D histogram underlay after accepting the layout.
The standard helper and canonical Figure 10 were updated directly, with no new
experiment; Figure 12 and numerical outputs were preserved. The original accepted
trial image remains a layout reference; the promotion manifest records the direct
refresh's current PNG/code identities.
Both trials now use Figure 10's softer `seaborn-v0_8-whitegrid` styling, including
light-grey map/polar outlines and gridlines. Colour bars are attached to the CE
map's actual displayed edge (gap 4% of map width), replacing a separate outer
GridSpec column. Decorated columns are then packed with 0.12 inches of label
clearance, removing the excess gutter while maintaining map/rose alignment.
The packed exports are about 10% narrower than the preceding soft-style trials.
The packing preserves panel extents, samples and means. Layout/style assertions passed and
both final previews were visually checked. The previous count-based source,
settings and outputs are retained in `previous/counts_before_soft_style/`.
The first trials, including the unselected percentage alternative and their
source/settings snapshots, are preserved in `previous/initial_trials/`.

**Definitions/checks:** original deep-planetary/shallow-topographic selections,
daily weighting and keys unchanged. User explicitly retains optimised angular
bins using the existing automatic sample-size selector independently for each
polarity in **both figures**: Figure 10 AE 10°, CE 15°; Figure 12 AE/CE both 10°.
Figure 12's initial fixed-15° trial is superseded; its source/settings/outputs are
preserved in `previous/fixed_topographic_bins/`. The matching Figure 12 widths are
automatic outcomes, not a common-bin constraint. Exact totals: Figure 10 AE 4449/510, CE 1874/397 days/eddies;
Figure 12 AE 5574/346, CE 8855/615. Sector counts sum to population totals;
original means retained. Current independent limits (AE/CE) are 270/210 for
Figure 10 and 270/600 for Figure 12. Both d panels have at least 5% headroom above
their peak, rounded to nice limits. Figure 10d increased from 200 to 210; Figure
12's limits were recomputed after automatic rebinning (current peaks 264/556).
User requested matching 200-count radial tick intervals in both Figure 12 roses,
while retaining the independent 270/600 limits; this is configured separately
from radial-limit selection. Figure 10 retains its previous tick spacing.
Automatic-binning/wraparound and count-conservation checks passed. All 271 protected
canonical PNGs, numerical-output files and manuscript files were unchanged;
revised previews visually checked. All canonical PNGs,
topic numerical outputs and manuscript files preserved by hash checks. No cache
rebuild, manuscript edits or promotion. `rose_audit.csv` gives scales/bin widths;
`regional_rose_audit.csv` is from the initial audit of Figures 6/7, which are now
deferred; the current renderer does not regenerate it.

**Decision:** user selected counts rather than percentages for manuscript roses,
using automatic angular-bin selection in both figures and favouring independent radial
limits for filling/visibility. Prior percentage recommendation is superseded.
Figure 6 currently uses raw-count offshore sizing; Figure 7 offshore peaks are
rescaled equally; their subsequent direct styling/reference changes are recorded
in workflow_review.md (2026-12-01). Existing region-table counts
include <5 km tilt estimates, whereas tilt roses require >=5 km; table values are
not automatically the rose denominators. The 2×2 layouts improve size at equal
page width but take more vertical space. User to assess these revised prototypes
before any further changes. Standard layouts/scales now reproduce these accepted
figures. Existing panel references remain valid. Manuscript captions should identify
the radial units as eddy-day counts if not already explicit; the checked Figure 12
caption does not actually contain percentage wording requiring removal.

## Zonal shear and shared eastward tilt (Figure 11)

**Status:** implemented, executed and checked 2026-11-30; layer-mean figure accepted
by user and copied into `figures/plan_back_flow.png`. User incorporated figure and
text into main-paper `47ea804`; image verified byte-identical. Subsequent text
corrections were verified in requested pull `38d1bb7` on 2026-12-01. [Experiment source and reproduction](../../figure_experiments/zonal_shear_tilt/README.md).
The subsequently approved palette and tighter colour-bar layout were
executed/validated 2026-12-01 in `figures/`; manuscript upload remains pending.
Numerical summaries are unchanged. The bar is anchored to the actual map edge;
the adjacent panel is packed closer, with map aspect ratio preserved. Panel c's
y-axis ticks, tick labels and label are on the right. Saved
medians/support and both 5,000-draw bootstrap comparisons reproduced unchanged.

**Question:** can background zonal shear help explain the shared eastward tilt
component of deep planetary-dominated AEs and CEs? Their mean zonal components
have the same sign and comparable scale, while opposing meridional preferences are
more prominent. Do not describe AE and CE zonal components as equal or assume this
population result holds for every eddy. This was prompted by Reg's comment C016,
2026-11-30T02-03-00Z export (comment written 2026-11-26).

**Design:** begin with original surface-minus-200–500 m velocity contrast, then
compare 0–200 minus 200–500 m layer means on the identical cohort. User selected
the latter as the primary figure because it compares upper/deeper layer means.
Surface contrast is a supporting sensitivity, mentioned briefly in results.
Use the same signed deep-to-surface whole-column tilt, not absolute zonal tilt.

**Definitions:** unsmoothed factor-two planetary selection, footprint-mean h>=3000 m,
saved TiltDis>=5 km, valid tilt/PV bearings and complete matched background coverage.
AE: 4,449 days/510 eddies; CE: 1,874 days/397 eddies. Predictor is geographic zonal
U(0–200)−U(200–500), m/s, not a depth derivative. Outcome is TiltDis*sin(TiltDir), km,
east positive. Bearings already geographic; do not apply the grid rotation again.
Background uses centred 91-day seasonal climatology of monthly all-archive fields,
not event-year flow. Tilt's variable profile support reaches at most about 859 m;
it does not match the fixed 500 m predictor support.

**Statistics:** pooled day medians in fixed common 0.02 m/s bins, plotted at median
predictor; 5,000 whole-track bootstrap draws within polarity, seeds AE42/CE43.
Each drawn track retains its selected days across bins. Same draws across predictor
definitions, with membership allowed to change. Pointwise 95% intervals, not IQRs
or simultaneous bands. Fewer than 20 contributing eddies: open unconnected marker,
no interval. This explanation belongs in the caption, not inside the accepted plot.

**Evidence:** original saved background outputs dated 2026-11-17; selected evidence
and hashes are preserved under the experiment's `evidence/`. Original and alternative
bin summaries, sample medians and full-cohort predictor snapshot support reproduction
without a background archive rebuild. Scientific checks verify signs, exact weighted
medians and bootstrap agreement with explicit whole-track sampling.

**Interpretation:** layer-contrast medians are 0.0250341 AE / 0.0237482 CE m/s.
AE zonal tilt is about 3.6–3.9 km in the first three positive bins, then decreases.
CE medians are 3.4, 4.6, 6.0, 5.2 km in successive positive bins to 0.08 m/s.
There is no sustained increase shared by both polarities; the CE rise over part of
the range must remain visible in the interpretation. Do not claim a formally weak,
zero or absent association: no effect-strength/equivalence analysis was performed.
Do not infer beta causation from this comparison. The user's idealised beta tests
were motivation reported in conversation, not validated or incorporated here.

**Figure:** retain layer-summary panel a, combine AE/CE maps in b, relationship in c.
User approved the 2026-12-01 palette change in panel b: negative purple `#762A83`,
zero pure white, positive teal `#018571`, retaining the symmetric percentile limit
and original transparency. The maintained experiment renderer implements this;
the original accepted PNG hash below is historical. This is a presentation update
with unchanged cohort, velocity contrasts and estimates, not a new science run.
Map axes equal, land grey, shared 98th absolute percentile saturation. AE red/CE blue;
legend only in c; both zero lines solid black; ylabel “Zonal tilt (km)”; x range
−0.06 to 0.10 m/s. Original accepted PNG SHA256:
`373be9da0388a5d1f744b49cf9403910a2ddd8614c6d5c1e5f92cd120d51b3b5`.
Current purple–white–teal PNG SHA256:
`5b28b4dfee0c4668868f7b7dea3e635596100e9e1be9e9f6c2f9879f2ed38eec`.

**Next:** follow the final-supervisor terminology/style recommendations in the
[checklist](../revision/checklist.md#current-shane-and-final-supervisor-review-2026-12-01). Do not rerun the
original background figure workflow to reproduce this accepted figure. Source
integration into `background/` has not been requested; use the experiment renderer.

## Topographic relative-direction layout (Figure 12)

**Question:** present signed tilt/PV-angle distributions consistently with planetary
roses and explore the western/eastern split. Source:
`figure_experiments/topographic_relative_direction/`; original and combined/split
candidates remain local. Settings and scripts are retained in Git.

**Status/evidence:** per the 2026-11-23 workflow record, combined 1x4 map/rose layout
accepted and integrated into `pv_dominance/dominance_plots.py`; the standard
`pv_dominance/dominance.py` is now authoritative. Matched shallow-topographic sample
5,574 AE-days/8,855 CE-days; angle = wrapped TiltDir−PV direction, clockwise positive;
same counts and other figures/tables preserved, six dominance checks passed then.
The split candidate was not selected. This handoff preserves source but does not
claim a fresh full execution. `refresh_standard.py` executes and rewrites a notebook;
it is a historical maintenance script, not the normal reproduction command.

### AE rose versus composite direction check (2026-12-01)

User asked whether Figure 12b and shallow-topographic AE composites agree.
Read-only check of saved `figure_experiments/topographic_relative_direction/members.csv`
and `composites/outputs/{members.parquet,centre_statistics.csv}`: all 5,574 AE-days /
346 eddies in the rose exactly match the composite surface keys. The rose's circular
mean of relative saved tilt bearings is +108.5686 degrees, R=0.18683 (broad spread).
At 858.9185 m the composite retains 3,332 days / 270 eddies; mean surface-to-depth
along/perpendicular offsets are +2.82460/+8.92389 km. Perpendicular is positive CCW.
For deep-to-surface comparison reverse both components; clockwise relative angle
is atan2(mean_perp, -mean_along) = +107.5637 degrees. Thus the dominant transverse
component and its side relative to the gradient agree at this deepest level.

This is qualitative directional consistency, not equality of estimands or a formal
agreement/independence test. The rose averages unit directions of coherent whole-
column Delta tilt across all selected days; the composite angle is the direction
of a mean displacement vector with depth-dependent membership and magnitude effects.
The composite angle varies with depth. Keep “broad transverse tendency” for the
rose; do not call it a narrow exactly-perpendicular preference or assume every
member follows it. In Discussion 4.2 link Figure 12b to Figure 17c,f while retaining
these distinct direction conventions. No sources, figures or caches changed.

## Raw/normalised structural twin axes (Figures 13–14 topic)

**Question:** overlay raw and surface-radius-normalised tilt versus angular velocity
and ellipse axis ratio in a 2x3 depth layout. Source:
`figure_experiments/structure_twin_axes/render.py`, settings beside it.

**Status:** executed and visually checked 2026-11-23; explicitly selected by the
user on 2026-12-01 to replace both separate structure figures. The exact existing
PNG was promoted as `figures/eddy_tilt_control_twin_axes.png`, after verifying its
image and raw/normalised-summary hashes against the saved manifest. No rerender
or new statistical analysis. Superseded `eddy_tilt_control.png` and
`eddy_tilt_control_Rc.png` moved out of the canonical folder into
`figure_experiments/structure_twin_axes/previous/separate_controls/`.

Latest download bundle `figures/manuscript_figures_2026-12-01_updated_v3.zip` has
16 PNGs, including the combined figure and excluding both separate images.
Promotion/bundle identities: `controls/outputs/structure_figure_manifest.json`.
Manuscript update is the user's task and remains unverified. **Accepted override:**
ordinary `controls.py` still generates the two old separate PNGs; reproduce this
combined image using the experiment renderer until standard integration is requested.

Subsequent direct Figure 13 consistency edit: tags are bold a), b), etc., with
normal-weight 0/181/515 m depth titles. Existing renderer and canonical PNG updated;
summary CSV hashes remain unchanged. No new experiment folder.

Normalisation is per day before summarising, never a ratio of medians. Raw curves
have IQR shading; normalised curves use the opposite axis and dash-dot lines
without shading. See the dated workflow review for matching-support and
preservation checks.

## Merged ellipse-orientation layout (Figure 15)

**Question:** show surface angle, shape-dependent and matched-depth alignment for
AE/CE together in a 1x3 layout. Experimental source:
`figure_experiments/ellipse_orientation/render.py` delegates to the maintained helper.

**Status:** accepted and integrated 2026-11-23. Authoritative generator is
`controls/alignment_tools.py::plot_direction`, called by `controls/controls.py`;
settings in `controls/controls.json`. Existing estimates reused without cache rebuild.
Original record reports seven controls checks passing and preserved numerical CSVs.
Surface angle panel has no shading; alignment panels retain whole-eddy intervals.
No fresh full run is claimed by this register.
