# Delta weighting evaluation: published p=1 versus candidate p=1/2

Context updated **2026-12-04** (Australia/Sydney). Published input identity and a
complete-track p=1 benchmark are validated on Katana. **Reg's latest instruction
supersedes the original full-p=1 reproduction requirement:** trust the released
p=1 code/results, use the verified local published tilt table as the baseline,
and recompute only p=1/2 from the local confirmed profiles. No further dataset
download or full p=1 recalculation is needed. Full candidate job `9915532` completed
successfully; candidate tables and initial paired diagnostics are validated.
Selected profile/weight inspection is executed and validated (14 cases). Reg
subsequently narrowed the requested work to simple centreline/fit overlays, using
x/depth and y/depth panels; 3-D plots were rejected. Broader population/uncertainty
work was deferred; a quick manuscript-impact review was subsequently requested
and executed as recorded below. After reviewing the 2-D
plots, Reg indicated satisfaction with p=0.5 and asked about next steps: **accepted
in principle for implementation**. Reg then explicitly authorised updating local
`/home/z5297792/ocean-eddy-pipeline` code/configuration. That source update is now
implemented and checked. Reg subsequently authorised completing the active
computational dataset: p=0.5 final stages are executed and validated. The full
[manuscript analysis refresh](experiments.md#full-p05-manuscript-analysis-refresh-2026-12-04)
is validated with that dataset. Manuscript text and asset updates and Zenodo
publication remain pending.

## Objective and stop point

Reg selected inverse combined standard deviation (p=1/2) after the requested simple
x/depth and y/depth centreline/fit overlays. Reg then authorised maintained code/
configuration changes, archival of the p=1 dataset, and completion of the active
p=0.5 dataset. **Current requested outcome is achieved:** maintained source is
updated and the active tilt/summary products are complete and validated. Source
changes are now committed/pushed as `95f0cc3`, tag `v0.2.0`; dataset v1.1.0 and
software v0.2.0 upload packages are verified with reserved DOIs. Watched Mac
Zenodo upload/publication remains pending; see the final release record below.

The original handover's broad population/uncertainty/manuscript-impact programme
was deferred by the user. Method selection and numerical reproduction do not
establish a universal optimum or unchanged manuscript conclusions. Exploratory
products stay in scratch and published p=1 content remains in its archive.
The refreshed manuscript figures and reports are available for text review.
The dataset-run request alone did not authorise publication. Reg subsequently
authorised release preparation and chose watched Mac publication, recorded below.

The idealised MOM6 workflow already has a provisional p=1/2 variant; it is not the released climatology method. Reg's eventual goal, subject to reviewing the full comparison, is a consistent update to (1) climatology code, (2) dataset and (3) manuscript, preserving earlier published versions and reproducibility.

## Exact proposed change

For each 10 m interval, let `v = sample_var(delta_x) + sample_var(delta_y)` across valid days in the five-day window, and let `eps=1e-10` **km²** in the current kilometre convention. The published depth-fit weight is

```
w_original = (v + eps)**(-1)
w_candidate = (v + eps)**(-0.5)
```

The exponent applies to the variance sum plus epsilon; epsilon remains **inside** the square root, with the same numerical value and units. The weighted PCA implementation multiplies each centred point by `sqrt(w)`; do not apply p a second time. Retain existing invalid-data handling, sample-variance convention and normalization. The root-sum-square is `sqrt(s_x² + s_y²)`; do not substitute `s_x+s_y`. Under matching finite observations it is invariant to horizontal coordinate rotation. It describes temporal variability, not necessarily measurement uncertainty. It does not by itself bound weights without epsilon.

Rationale: p=1/2 reduces the dominance of very small increment variance while retaining preference for temporally consistent intervals. The isolated bathtub eddy has nearly identical shallow centres, making the p=1 weights strongly concentrated near the surface and the reported straight-line distance very small relative to its curved centreline. SEACOFS often has more variable upper layers, motivating the hypothesis that changes may often be modest, but that is unverified for the full climatology. The p=1/2 choice is provisional; do not claim a universal optimum or that the inverse-standard-deviation weighting guarantees a representative tilt in every case.

## Do not change these method conventions

- Same published Ocean Eddy Pipeline v0.1.1 input and accepted vertical profiles, profile QC and eddy identity.
- Retain the calendar-centred five-day window, Gaussian sigma 1 day, per-depth normalization, 10 m depth intervals, max 1000 m, reference-day depth support and no extrapolation; use released settings for minimum points and depth span.
- Preserve the original **numerical PCA scaling**: horizontal x/y in km and positive-down depth in m, equivalent to 1000-fold vertical scaling when using common physical units. This is a deliberate metric choice for this comparison; do not silently change it to equal physical units.
- For SEACOFS retain the existing `bearing_offset_deg=20` and deep-to-surface bearing clockwise from north. Zero bearing offset applies to the idealised Cartesian MOM6 case only.
- Preserve unavailable vs zero, first/last-two-day behaviour and existing screening; record which rows are excluded and why. Compare directions circularly.

## Authoritative sources

- Published Ocean Eddy Pipeline v0.1.1: https://doi.org/10.5281/zenodo.24457378 . Its `src/seacofs_eddy_dataset/core/tilt.py` SHA-256 is `9a0dfb7bb8f436a0ab00fd87507f430a3221716330e6738dfd012397fda39104`.
- Published SEACOFS eddy dataset v1.0.0: https://doi.org/10.5281/zenodo.24486070 . The ZIP includes `vertical_profiles_confirmed/profiles.parquet` (276,228,553 bytes uncompressed), `tilt/tilt_dataset.parquet`, generation config, other products, manifest and checksums. The relevant local input hashes are verified below; use those local files without another dataset download. Do not rerun the ocean model, detection, tracking or ESP fitting: existing confirmed profiles suffice.
- Climatology manuscript (private; read-only this phase): https://github.com/regdowse/Tilting-of-Mesoscale-Ocean-Eddies-in-The-Tasman-Sea . Its `agujournaltemplate.tex` describes Delta, 5 km direction threshold, PV-gradient, background-flow, deformation/major-axis and regional comparisons. Read the actual current sources and scripts; do not assume a historical snapshot is current. Do not modify this repository without further instruction.
- Shared idealised experiment repository: https://github.com/regdowse/mom6-eddy-experiments ; local `/g/data/fu5/users/rd7475/github/mom6-eddy-experiments/`. Its `analysis/delta_tilt.py` is an MIT-attributed p=1/2 variant of the released routine, and `analysis/test_delta_tilt.py` checks p=1 against the published source. Read `analysis/ESP_ANALYSIS.md` for the idealised workflow and conventions. At handover commit `2105100`; verify actual HEAD, source SHA and settings before use. The MOM6-specific bearing setting must not be carried over to SEACOFS.
- Idealised continuation configuration: https://github.com/regdowse/mom6-eddy-experiments/tree/beta-33s-day90-to-day200 . The other agent reports that the nonzero-beta experiment ran for 90 days and continued from its own restart for another 110 days; the zero-beta control ran for 30 days. This run history was supplied in the handoff, not independently checked on Katana.
- This methods study: [PhD_gadi — eddy_tilt_methods/delta_weighting](https://github.com/regdowse/PhD_gadi/tree/main/eddy_tilt_methods/delta_weighting); Gadi checkout `/g/data/fu5/users/rd7475/github/phd/eddy_tilt_methods/delta_weighting/`. Read its `README.md`, scripts and settings. Generated figures and tables are absent from the current GitHub tree, according to the other agent. Keep reproducible code and descriptions in Git, generated figures/tables outside Git under `/g/data/fu5/users/rd7475/eddy-tilt-methods/delta-weighting/` on Gadi with a new unique directory and provenance. A Katana evaluation needs its own explicitly recorded output location; do not assume Gadi paths are mounted there.
- Retained MOM6 experiments, ESP profiles, source release ZIPs and prior Delta investigation: `/g/data/fu5/users/rd7475/mom6-eddy-experiments/retained-2026-12/`; see its README and `SHA256SUMS`. This is project storage, not an independent backup. Some historical diagnostic scripts contain obsolete scratch paths.
- Existing feasibility results: `/g/data/fu5/users/rd7475/eddy-tilt-methods/delta-weighting/climatology-p05-feasibility/` (paired CSV, plot and metadata); source script `scripts/compare_climatology_sample.py` in this study. Inputs are three retained `vertical_profiles/fnumber=*.parquet` partitions and the published tilt table.

## Katana access and baseline inventory — checked 2026-12-04

Initial read-only inspection on host `katana1` established (later verification below supersedes pending checks):

- Authenticated GitHub access retrieved the methods-study `README.md` and the
  provisional `analysis/delta_tilt.py` from their default branches. Returned Git
  blob SHAs were `c4348e1938694117b51aa62f31233bb832d4f412` and
  `2c1cce705634323ec7d614d990051c7b3007c23b`, respectively. These identify the
  inspected files, not repository HEAD commits or the source used for prior runs.
- The inspected variant applies `1 / (total_var + eps) ** weight_power`, defaults
  to `weight_power=0.5`, and retains square-root weighting of centred PCA points.
  Its function defaults to a 20-degree bearing offset; the idealised caller must
  explicitly select zero. Inspect call settings rather than assuming that the
  file's MOM6 origin implies a zero-offset default.
- `/g/data/fu5/users/rd7475` is not present here. Retained Gadi diagnostics have
  not been inspected or transferred in this session.
- On Reg's request, both local text references were fast-forward pulled on
  2026-12-04: main paper `84d27eef4987ac9531cd855f04ae56b6cea281f5` (from
  `38d1bb7`), supplement `af285e3c1f492208a3848e951891ca37a44b88f4` (from
  `04a2301`). Both checkouts are clean. These are the current fetched manuscript
  baselines; the new text and assets have not yet been reviewed for the evaluation.
- Under `/srv/scratch/z5297792/SEACOFS_26yr_eddy_dataset_modular/`, the local
  `vertical_profiles_confirmed/profiles.parquet` exists (276,228,553 bytes), as
  does `tilt/tilt_dataset.parquet` (2,331,832 bytes). These are candidate inputs;
  existence and matching reported profile size do **not** establish identity
  with the published dataset. Archive/member checksum, generation-setting and
  QC verification remain pending before calculation.
- Local `/home/z5297792/ocean-eddy-pipeline/src/seacofs_eddy_dataset/core/tilt.py`
  has SHA-256
  `9a0dfb7bb8f436a0ab00fd87507f430a3221716330e6738dfd012397fda39104`, exactly
  matching the published-source hash recorded above. The checkout was on `main`,
  one commit ahead of its local `origin/main` reference, at `f96940f`
  (`docs: link published SEACOFS data and pipeline software`), with no working-tree
  changes reported. No fetch or pull was performed; this is not a fresh remote
  HEAD check or verification of the entire released pipeline/configuration.

These were initial access checks; subsequent identity verification and benchmark
results are recorded below. This evaluation record was renamed and moved from
`context/AGENT_HANDOVER.md` on Reg's request, 2026-12-04. Reg subsequently
authorised committing and pushing these context records; evaluation code and
products remain in scratch until later promotion is agreed.

## Agreed scratch workspace and baseline benchmark — 2026-12-04

**User agreement:** keep exploratory scripts, settings, reference evidence and
generated products entirely in scratch for now. Promote selected reproducible
code into `manuscript/` later, when moving toward manuscript implementation after
review. Context maintenance here continues; production code and text repositories
remain unchanged.

Workspace: `/srv/scratch/z5297792/eddy_tilt_methods/delta_weighting/`, containing
`README.md`, `scripts/`, `settings/`, `reference/` and uniquely named `runs/`.
Source data are read at their existing paths; no evaluation writes there.

**Validated input identity:** the local confirmed profiles, saved tilt and processed
surface table all match the published dataset's SHA-256 list exactly. The
archived pipeline ZIP MD5 and frozen `core/tilt.py` SHA-256 also match. The
dataset's `generation_config.yaml` equals the archived pipeline configuration.
See `reference/published_2026-12-04/verification.json`, the retained checksum list,
generation config, licences and frozen kernel/stage sources. Full dataset ZIP
download was stopped because of low throughput; selected documentation/manifest
members were fetched via HTTPS byte ranges and checked against ZIP CRC32 and
the published SHA-256 list where listed. The complete dataset ZIP MD5 was **not**
verified. A `.zip.partial` is retained and must not be treated as a usable archive.

**Executed and validated baseline benchmark:**
`runs/2026-12-04_110057_baseline_benchmark/`, PBS job `9915342`, node `k156`, exit 0.
The frozen, unchanged published p=1 kernel ran on 12 complete tracks selected
deterministically across AE/CE, lifetime thirds and gap/missingness stress cases.
This is not a representative population-impact sample. All 450 rows matched:
290 finite distances/bearings were numerically exact; 160 rows were missing in
both tables. No key, finite-state, missing-state or numerical mismatches were
filtered out. First/last-two-calendar-day exclusions were checked. Three comparator
checks passed (circular wraparound/zero/missing, unmatched keys, duplicate keys);
all eight output-table hashes and the saved paired results were rechecked.

The population inventory contains 3,097 eddies, 126,681 confirmed-profile days
(2,994,569 depth rows), and 120,348 published tilt rows, including 106,865 finite
estimates. Calendar bounds predict all published row keys with zero discrepancies;
this key check is **not** a full numerical reproduction. Benchmark kernel time was
3.85 s; elapsed analysis 6.65 s; PBS wall time 10 s, peak memory about 0.67 GB.
Calendar-span extrapolation suggests 17.1 serial CPU minutes for full p=1, with
13.8–18.5 minutes across observed track rates. This is a planning estimate, not
a confidence interval; I/O/parallel overhead and candidate runtime were unmeasured
at that benchmark stage. Actual candidate runtime is recorded below.

Released settings are retained: five-day Gaussian sigma 1 day; 10 m intervals;
1000 m cap; minimum 200 m fitted span and five points; epsilon 1e-10 km²; reference
support; horizontal km/depth m PCA metric; 20-degree deep-to-shallow bearing offset.
QC is preserved through the verified confirmed profiles (minimum three recorded
depths per profile). The released tilt stage does not consult the configured
`min_track_length_days` key; no additional track-length filter was introduced.

Evidence: run `report.md`, `metadata.json`, `logs/pbs.log`, paired Parquet,
`tables/mismatches.csv`, `tables/selected_tracks.csv`, `tables/timing.csv` and
population-support tables. Interpreter `/home/z5297792/myenv310/bin/python`:
Python 3.10.8, NumPy 2.2.6, pandas 2.3.3, PyArrow 24.0.0, PyYAML 6.0.3; one BLAS
thread. Run-local `source/` and `benchmark.pbs` preserve execution and settings.

**Candidate implementation/execution:** run
`runs/2026-12-04_112554_full_p05/`, PBS job `9915532`, node `k186`, exit 0;
8 CPUs/8 GB requested, 84 seconds PBS wall time and about 0.83 GB reported memory.
Its isolated `source/tilt_p05.py` changes exactly one line of the released kernel:
`1 / (total_var + eps)` becomes `1 / (total_var + eps) ** 0.5`. All other kernel
source is unchanged; exact patch, MIT licence, settings and source hashes are
retained per run. Five synthetic checks passed for straight-line distance/bearing,
reference-day depth support, missing reference day, calendar gaps/boundaries and
zero displacement. Workers receive complete tracks; no temporal partitions or
additional scientific filters are introduced. Source kernel SHA-256:
`50316549d424edf18d0535ea3b1b0fe5362ac7eb2b0f155ac797ecb4f3954827`.
The full p=0.5 computation took 74.44 seconds wall time, 593.00 summed worker
kernel seconds. It processed all 3,097 complete confirmed tracks, preserving
120,348 output rows. Both versions have 106,865 finite estimates (3,058 eddies)
and 13,483 missing rows. Key, finite/missing state and boundary discrepancies:
zero. The published p=1 table was read directly; no full p=1 rerun was submitted.

**Initial paired results (eddy-day weighted, descriptive):** marginal median
distances 16.9249 km (p=1) and 17.4743 km (p=0.5); median paired distance change
+0.0529 km. Median absolute distance change 0.7243 km, 95th percentile 7.2076 km,
maximum 80.0156 km. Among 95,977 days where both distances are at least 5 km,
median absolute circular bearing change is 1.3417 degrees (95th percentile
12.3298 degrees). Eligibility counts change from 97,012 to 97,211: 1,234 upward
crossings and 1,035 downward, affecting 1,138 distinct eddies. These numbers do
not establish unchanged manuscript conclusions or a preferable estimator.

**Saved-output validation:** all nine table hashes, unchanged input hashes,
all 120,348 snapshot keys, finite masks, signed/circular differences and threshold
crossings rechecked. Evidence: `metadata.json`, `validation.json`, `report.md`,
`logs/pbs.log`, `tables/tilt_dataset_p05.parquet`, `tables/paired_p1_p05.parquet`,
crossing/mismatch/per-eddy/quantile/outlier tables and
`figures/p1_p05_initial_diagnostics.png`. Diagnostic source is retained in
`source/validate_and_plot.py`; run artifacts are checksummed. Five candidate
synthetic checks passed. No whole-eddy bootstrap or manuscript regeneration has
been performed yet.

**Selected profile inspection — executed/validated 2026-12-04:**
`runs/2026-12-04_114350_profile_inspection/`, job `9915616`, node `k157`, exit 0,
63 s PBS wall time (56.07 s analysis), about 0.56 GB reported memory. Fourteen
distinct tracks cover seven deterministic categories x AE/CE: largest distance
increase/decrease, largest bearing change with both distances >=5 km, typical
up/down threshold crossing, typical change and stable-distance control. Rules and
pool sizes are in `tables/selected_cases.csv`; these are illustrations, not a
representative sample. Diagnostic tracing captures actual intermediate arrays
from unchanged kernels on selected complete tracks only; it is not a full p=1
population recalculation. All 28 captured estimates match saved distances and
bearings exactly. The reconstruction, variance and supported-depth arrays agree
exactly; normalised p=0.5 weights equal normalised square roots of p=1 weights.

**Case interpretation:** CE Eddy 2452 / Day 8682 increases 34.64 to 114.65 km while
weight above 200 m falls 66.79% to 49.11% and weight at >=500 m rises 0.32% to
7.29%. AE Eddy 1777 / Day 6701 decreases 64.25 to 23.20 km on a reconstruction
that bends back with depth. AE Eddy 2345 / Day 8381 changes 7.11 to 6.78 km but
reverses bearing by 178.77 degrees: the two tilt vectors differ by 13.90 km.
Weights at >=500 m change 95.32% to 83.55%, and both weighted x/depth and y/depth
covariances change sign. CE Eddy 2272 / Day 8186 also reverses (167.98 degrees)
while both fits retain >96% weight at >=500 m. Quiet layers can be shallow or
deep; total shallow/deep weight fractions alone do not establish slope influence.
These observations do not select a preferable exponent or establish frequencies.

Independent covariance eigenanalysis reproduces all 28 captured endpoint pairs,
and explicitly reversing eigenvector sign leaves the fitted endpoints unchanged;
the selected directional reversals are not arbitrary SVD sign flips. All 21
original diagnostic output hashes passed, with maximum saved-estimate errors zero.
Diagnostic source, hashes/settings, `report.md`, `validation.json`,
`figures/selected_profile_atlas.pdf`, 14 PNGs, captured intervals/endpoints, case
summaries, `pca_moments.csv` and `case_vector_changes.csv` remain in that scratch
run. N_eff describes depth-weight concentration, not independent sample size or
PCA influence. Horizontal residuals against the smoothed reconstruction provide
no independent truth; their own-weighted form is not the exact 3-D PCA objective.

**Current visual comparison — rendered/geometry-checked 2026-12-04:**
`runs/2026-12-04_134441_xy_fit_plots/`, using saved arrays/endpoints from the
14-case inspection without refitting. Six cases: typical AE/CE, largest CE increase,
largest AE decrease, AE direction reversal and a nearly unchanged CE. Each case
has x/depth and y/depth panels; black is the shared five-day centreline, orange
solid the original p=1 line, teal dashed p=0.5. Both intercepts and depth support
are retained under a common horizontal translation. Coordinates remain model-grid
x/y in km and depth in m; they are not relabelled zonal/meridional. Source/settings,
input/output hashes, combined PNG/PDF and individual two-panel PNGs are in that run.
Source-array identity and saved endpoint distance checks passed; the combined
figure was visually inspected. The earlier 3-D version is retained only as an
unselected presentation trial.

**Next:** discuss these plots with Reg; wider population, uncertainty and manuscript
comparisons are deferred under the latest instruction. Retain earlier diagnostic
evidence as history. No manuscript, production code or published product was changed.
The authorised context commit/push does not include scratch evaluation code or
products and does not adopt the candidate method.

## Known evidence, not full-climatology conclusions

The feasibility sample contains 583 matched valid eddy-days from the first 10 eligible eddy IDs in each of three partitions (30 eddies total); it is deterministic and **not random or representative**. Local p=1 and the published table matched on all 583 sampled records; local p=1 implementation also matched the local variant run at p=1. Median distances were 14.47 km (p=1) and 14.88 km (p=1/2); median paired difference +0.013 km, median absolute paired difference 0.46 km, median absolute bearing change 1.30°, with six sampled eddy-days crossing the 5 km threshold. Some individual changes were much larger. Treat these as a feasibility check, not a prediction of full climatology effects. Compare only like-for-like eddy-days; report finite/missing mismatches and all exclusions, and do not count temporal eddy-days as independent eddies.

The idealised 200-day p=1/2 analysis was recalculated from existing profiles with the p=1 reference verified; its results are at `/g/data/fu5/users/rd7475/mom6-eddy-experiments/derived/delta-p05/beta_33s_200d/`. The zero-beta counterpart is beside it. Exponent sweep/figures and source checksums are documented in the methods README. These tests justify investigating the proposed change, not editing the manuscript before the full comparison.

## Current completion and review boundary

Input/code/settings checks, full p=0.5 computation, paired diagnostics, selected
profile inspection and the requested 2-D overlays are complete. Published p=1 is
the direct baseline; no further p=1 population reproduction or dataset download.
The original larger investigation plan is superseded by the visual-review scope.

Reg indicated satisfaction with p=0.5 after visual review and asked about the
implementation sequence, then explicitly authorised the maintained code/config
update. Implemented against local pipeline HEAD `f96940f` (pre-existing unpushed
commit preserved): kernel `weight_power=0.5`, stage `tilt.weight_power` fallback 0.5
and explicit local YAML setting. `1.0` retains the released weighting; finite
nonnegative powers are accepted. Epsilon remains inside the power, with the
original square-root PCA weighting and all other scientific settings unchanged.
README/Unreleased changelog distinguish development code from published v0.1.1.
Release metadata, notebooks, dataset files and manuscript text/assets are unchanged.
The six pipeline file changes (core, stage, config, README, changelog and new
`tests/test_tilt.py`) are uncommitted and unpushed.

**Implementation checks:** all 12 repository tests pass, including nine new
tilt/stage tests. Controlled nonlinear references lock the archived p=1 and
evaluated p=0.5 values (including epsilon placement and mixed PCA units); other
checks cover defaults/config forwarding, support/span, gaps/missingness,
bearings/offsets, zero and invalid powers. AST comparison confirms only the
exponent argument, validation and weight expression change the kernel. YAML
comparison confirms that the exponent is the only setting change.

Selected real-track validation passed as job `9916168` on `k180`, exit 0, 23 s
PBS wall time. Maintained-code p=0.5 outputs match the saved evaluation **exactly**
on all 658 rows from 14 complete tracks (607 finite, 51 missing), including keys,
distances and circular bearings. Evidence:
`runs/2026-12-04_135633_pipeline_validation/validation.json`, logs, source/config/test
snapshots and result Parquet; exact kernel import path is checked. Current kernel
SHA-256 `d344e6eb0bd63ae0a94388a5de48b7227fa939b0c69610df508fe2e2e2c098ef`;
config SHA-256 `cd8164b827c0afa77897ae999a370c9563613644deddcdac7a9439b49d6959e0`.

**Dataset archive and input preparation — executed/verified 2026-12-04:** Reg
authorised preserving the current dataset under the correct version suffix and
reusing the unsuffixed path for the new working dataset. Cached version-specific
Zenodo metadata and published input hashes identify **dataset v1.0.0**, produced
with **pipeline v0.1.1**; suffix `_v1.0.0` is used. The earlier local `_v0.1.0`
archive is untouched.

The entire original tree is preserved at
`/srv/scratch/z5297792/SEACOFS_26yr_eddy_dataset_modular_v1.0.0/`: 10,119 files,
5,126,974,065 bytes, including original tilt/analysis/daily overlays. Same-filesystem
rename preserves the original directory/files; full relative-path, size, inode,
device and modification-time inventories match exactly, with published profile,
tilt and surface SHA-256 checks passed. No original archive file was rewritten.

The active unsuffixed root contains 925 independent upstream/grid copies,
715,473,527 bytes, each SHA-256 verified against the original. Independent inodes
avoid shared hard links. Old tilt, analysis and overlay products are kept only in
the archive; the active tree has no tilt table or analysis directory yet.
`DATASET_STATUS.json` explicitly records inputs prepared / p=0.5 tilt pending,
without assigning a new release version. Pipeline config retains the unsuffixed
active path; its README now explains both locations.

Comparison baseline paths are pinned to the archive in scratch
`settings/dataset_paths.json` and `scripts/delta_weighting_paths.py`. Active
benchmark/candidate/inspection/source-verification scripts use that resolver;
an active validation/plot script copy resolves old verified-input paths too.
Frozen run sources, release configs, metadata, manifests and existing plots were
not edited. Historical literal paths retain their original provenance; use the
relocation map or active scripts for new executions. The x/y renderer reads saved
captured arrays and needed no pointer change. Existing candidate/inspection/x-y
plot/code-validation output hashes were checked; four active modules import and
resolve the archived p=1 inputs correctly. Source verification no longer assumes
the later authorised maintained kernel equals the old release; it still verifies
the archived kernel hash.

Evidence: `runs/2026-12-04_141206_dataset_archive/relocation_report.json`, original
inventory, copied-input checksum manifest, relocation mapping and source script.
These are local storage operations; no new scientific calculations, manuscript
edits, release, commit or push occurred.

**Active dataset completion — executed/validated 2026-12-04:** Reg authorised
the final two stages. Job `9916233` exited 0 on `k076`, one CPU, 25:33 PBS wall
time (compute_tilt 1,182.58 s; analyse_tilt 307.77 s). Scratch run
`runs/2026-12-04_142243_final_tilt_dataset/` retains frozen maintained source/config,
working-tree patch, PBS script/logs, progress, track timings and validation.
Stages run without scientific modification; telemetry-only wrappers preserve
arguments/returns and original writers. No earlier stage or full p=1 calculation
was run.

All 120,348 regenerated tilt rows match the approved evaluation exactly in keys,
distances, bearings, dtypes and missingness: 106,865 finite/13,483 missing, from
3,097 processed tracks. Summary counts/mean/median agree with that table:
median 17.4742782296 km, mean 23.0850579623 km. The 126,681-row raw-profile summary
agrees with the archive within 1e-12 absolute/relative tolerance; it remains a raw
per-profile diagnostic, not Delta. All 925 upstream hashes and the archived p=1
tilt hash remain unchanged. A separate completion check verified all 932 active
checksum entries. Evidence: run `validation.json`, `completion_check.json`, logs
and source snapshot.

The active root now includes `tilt/tilt_dataset.parquet`,
`analysis/tilt_summary.parquet`, `analysis/profile_tilt_summaries.parquet`, actual
`generation_config.yaml`, `generation_manifest.json`, `DATASET_STATUS.json`,
`DATASET_README.md` and `checksums.sha256`. Status is
`complete_validated_unreleased`, with no new dataset release/version assigned.
The source snapshot/hashes identify the unreleased p=0.5 working-tree change;
package metadata still says 0.1.1 and must not be mistaken for the unchanged
published v0.1.1 source. Current path settings identify the complete active table;
historical archive/plot/config records remain untouched.

Computational dataset completion is achieved. Manuscript figures/reports/text
have not been refreshed and remain a separate user-directed step. Text/assets
remain user-managed. No commit, push or release was performed.
Preserve published versions and obtain the applicable scoped instruction before
publication/release actions. The method selection is accepted in principle;
production execution is validated; manuscript verification and release remain pending.

**Release-readiness review — 2026-12-04:** computational validation is complete;
remaining work is release preparation. Pipeline source changes are uncommitted,
and package/citation metadata still identifies 0.1.1. Assign consistent new software
and dataset versions, record the final source commit against the frozen generation
source hashes, and prepare the dataset's public documentation, variable dictionary,
static grid, citation/licence, release manifest, checksums and archive. These
packaging files accompanied v1.0.0 but are not all present in the new working tree.
Verify the final packages before publication and preserve existing releases/DOIs.
No further scientific calculation is indicated by this review; manuscript refresh
remains separate. No version choice or publication was authorised by the readiness
question.

**Quick manuscript-impact review — executed/validated 2026-12-04:** before releases,
Reg requested a quick comparison with the current manuscript. Run
`runs/2026-12-04_150405_manuscript_impact/`, job `9916340` on `k076`, exited 0
in 70 s. Frozen manuscript helpers/configurations reproduce the saved p=1 summary
tables and intervals within 1e-10, then calculate p=0.5 with each existing
workflow's own QC, bins, depth selection and whole-eddy bootstrap settings. No
full p=1 estimator rerun or PV/background archive rebuild occurred; reused
covariate inputs, scientific source and product hashes were checked.

AE/CE median distances become 19.3159/15.8613 km (from 18.6176/15.4807), and
normalised medians become 0.23689/0.22043 (from 0.22824/0.21412). Directional
days change 97,012 to 97,211; finite tilt support is unchanged. Checked central
findings persist: AE > CE, upstream > downstream, deep planetary AE alignment/
CE opposition, shallow topographic CE opposition with weaker AE along-gradient
preferences, subsurface rotation/deformation associations and their normalised
versions, equatorward magnitude increase, and no consistent sustained shared
zonal-flow/tilt increase. Major-axis alignment strengthens slightly. All four
target-population aligned/opposed fractions change by <1 percentage point.
Composite mean component changes are ≤0.05877 km across all levels; quoted
deepest-level confidence-interval zero-crossing interpretations persist. These
results concern the checked summaries, not estimator optimality or every detail.
Surface-contrast background sensitivity was not rerun and remains a refresh check.

Review outputs: `outputs/report.md`, numerical CSVs, and
`manuscript_impact_overview_review.png`, `manuscript_controls_comparison.png`,
`manuscript_composite_comparison.png` (also PDFs). Source/settings/provenance and
checks: `manifest.json`, `outputs/validation.json`, `review_manifest.json`.
All 114 protected text/assets, canonical figures and topic outputs remain
byte-identical. No manuscript/analysis-source implementation or release occurred.
Current paper `84d27ee` numbers Delta schematic as Figure 2 and composites as
Figure 16; historical source labels differ. The independent Delta illustration
still uses p=1 and needs an explicit source/settings update before regenerating.
Its isolated comparison gives 3.593→3.353 km fit and 14.499→13.460 km projected
extent (projection axis changes). Refresh equation/caption, affected figures,
counts, percentages, R² and release references during user-directed implementation.

**Release discussion after impact review — 2026-12-04:** Reg accepted the code/
dataset and asked to focus on publishing both new versions. Discussed version
targets: software v0.2.0, dataset v1.1.0. Preferred preparation order is reserve
version-specific DOIs, insert them in README/citation/release metadata, finalise
and verify packages, then upload/publish. Reg may use a watched Mac browser
session or perform uploads using exact prepared text/files; this Katana session
has no browser-control tool. At that discussion stage no new DOI/package existed;
the later reserved DOIs and prepared packages are recorded below. Check the
code repository's GitHub–Zenodo integration before selecting the upload route:
Zenodo's built-in integration does not support advance DOI reservation, while
manual deposits do. Use existing records' New version drafts to retain version
lineage. Retain truthful staged provenance: unchanged upstream products from
dataset v1.0.0 plus new final-stage tilt calculation; do not imply all stages were
rerun with the new software version. Manuscript sources/assets remain read-only.

**Publication workflow agreed — 2026-12-04:** Reg will create the two new-version
drafts, reserve DOIs and send the DOI/draft links. Katana then finalises documents,
versions and archives; a handoff to Reg's Mac Codex session will support a watched
browser upload. Reg explicitly requests improved descriptions/link pointers and
relevant related/reference works, particularly Nencioli et al. (2010).

Public API audit snapshots: scratch `reference/release_metadata_2026-12-04/`;
current preparation plan `settings/release_metadata_plan.json`. Existing software
Zenodo description already links both datasets, but local README/CITATION only
lists SEACOFS. Both dataset Zenodo records already reference Nencioli DOI
`10.1175/2009JTECHO725.1`; software record lacks this entry. Add/verify the detector,
ESP method paper/actual dependency version, source inputs and generating code in
release documentation and related-work metadata. Link the new SEACOFS release to
its new final-stage software and retained upstream provenance.

AVISO v1.0.0 DOI `10.5281/zenodo.24575702` has 9,002 surface eddies/454,519 days,
no profile/tilt products, and bundles its exact producing source commit
`32e769460fb34284df7ab8d1972d52df2f524dd0`. Publication tag
`aviso-dataset-v1.0.0` resolves locally to `4b3bab35c1ce7a99685bfc99bb7ea73bc5b99880`.
The older `archive/aviso-tasman-sea-1994-2019` README is not current generating
provenance. Existing AVISO record already links the producing commit/tag and
related SEACOFS software. New software should prominently link AVISO as a related
application with its own preserved source, without attributing its data to v0.2.0.
Description/reference improvements for AVISO are metadata-only; no new AVISO data
version or regenerated data was requested. DOIs were subsequently supplied and
release substitutions completed below; both private draft links are now recorded
in the Mac handoff/target JSON.
No published files or remote metadata changed in this audit.

**Release preparation — completed/validated 2026-12-04:** Reg supplied software
DOI **10.5281/zenodo.24812116** and dataset DOI **10.5281/zenodo.24812121**. Reg
will use dummy screenshots if needed to save the new-version drafts; remove them
and imported old archives before publication. Reg subsequently supplied the exact
software/dataset draft edit URLs; these are recorded in the private Mac handoff
and `zenodo_metadata/draft_targets.json`. Draft contents/save state still require
authenticated browser verification. The requested final source/docs/metadata are prepared.

Pipeline release commit **95f0cc39ab886f6a27e2621b4686b5b4af1fb459**, annotated tag
**v0.2.0**, pushed and verified on GitHub. Checkout clean; no GitHub Release was
created. Versions, READMEs/changelog/citations and reserved DOI references updated;
both datasets and original generation versions linked. Nencioli citation details
verified against publisher/Crossref; new software and dataset CFF files validate
against the official 1.2.0 schema (including correct `data` reference types).
Archived previous files/metadata were not rewritten.

Run **runs/2026-12-04_153950_release_preparation/**, PBS **9916883** on `k118`,
exit 0, 1:51 wall. All 12 tests pass. All 925 active/archive upstream hashes and
932 active checksum entries verified. All 21 tracked runtime Python files match
the actual generation source, except the isolated package-version string change;
configuration is byte-identical. All 928 data/grid members retain validated
identity/support. Dataset ZIP contains 941 files (928 data/grid + 13 metadata),
all SHA-256/CRC checked; public formats reopened. Original run manifest/config
remain verbatim, with separate release/source mapping and retained upstream config.
Static grid/native depths unchanged. README/dictionary and source/data citations
explain p=0.5, retained conventions, staged provenance and related AVISO source.

Verified uploads:

- `ocean-eddy-pipeline-v0.2.0.zip`: 59,414 bytes, SHA-256
  `67725dedbf236f53ce894903bf004913acde620433cda1b931d08710ca409c46`.
- `seacofs_eddy_dataset_v1.1.0.zip`: 672,594,274 bytes, SHA-256
  `81eebea5794b532f0b357a77952e0e1fe043d1ebd3af699b7747f2d76f988d93`.

Self-contained Mac delivery: **handoff_bundle/MAC_HANDOFF.md** in that run,
software/seacofs upload sets (ZIP/README/CITATION/checksum file), exact Zenodo
descriptions/related-work JSON/HTML/tables, and existing AVISO description-only
improvement. Twenty handoff file hashes checked; README/CITATION sidecars equal
their archived versions. AVISO prepared metadata differs only in `description`;
files/version/DOI/date/other fields preserved. All 114 protected manuscript text,
assets, canonical figures and topic outputs remain unchanged.

Evidence: `status.json`, `final_review.json`, `handoff_manifest.json`,
`dataset_metadata/package_verification.json`, `release_source_mapping.json`,
`software_metadata/validation.json` and PBS/test/build logs. Status
**handoff_verified_unpublished**. Scratch `settings/release_metadata_plan.json`
and `runs/latest_release_preparation.json` locate the current package. No new
Zenodo upload/publication or AVISO remote edit performed here; watched Mac upload
and public download/reference verification remain. Preserve manual reserved-DOI
workflow; check automatic integration before any optional GitHub Release.
