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
profile/weight interpretation and manuscript consequences remain pending. No
method change accepted for manuscript or published releases.

**User scope:** all exploratory code, settings and outputs live in scratch at
`/srv/scratch/z5297792/eddy_tilt_methods/delta_weighting/`. Later promotion of selected
reproducible code into `manuscript/` is deferred to the manuscript-implementation
stage. Production pipeline, input tables and text/assets remain unchanged. See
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

**Next:** discuss paired results, inspect representative/extreme profiles and weight
concentration, then assess whole-eddy uncertainty and manuscript-facing consequences.
Any production/release change requires later review. Reg authorised a context-only
commit/push on 2026-12-04; evaluation code/products remain in scratch. Production
pipeline, dataset and manuscript files remain unchanged.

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
