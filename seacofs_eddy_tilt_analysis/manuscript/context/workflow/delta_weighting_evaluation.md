# Delta weighting evaluation: published p=1 versus candidate p=1/2

Context updated **2026-12-04** (Australia/Sydney). Published input identity and a
complete-track p=1 benchmark are validated on Katana. **Reg's latest instruction
supersedes the original full-p=1 reproduction requirement:** trust the released
p=1 code/results, use the verified local published tilt table as the baseline,
and recompute only p=1/2 from the local confirmed profiles. No further dataset
download or full p=1 recalculation is needed. Full candidate job `9915532` completed
successfully; candidate tables and initial paired diagnostics are validated.
Detailed profile/weight inspection and manuscript-impact assessment remain pending.

## Objective and stop point

Reg wants to assess changing the published climatology Delta estimator from inverse variance (p=1) to inverse combined standard deviation (p=1/2). First complete a full, reproducible old-versus-new climatology comparison, evaluate all manuscript-facing consequences, and present the impact for review **before editing the manuscript or preparing/publishing a new code or dataset release**. This is a methodological evaluation; do not assume the change is small or scientifically preferable. Temporary evaluation scripts and derived analysis products are in scope. The published releases must remain unchanged. Do not change manuscript files or production pipeline code during this phase. Do not send emails, publish, push or create a release without the appropriate explicit instruction.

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

**Next:** discuss the paired comparison, inspect extreme/representative profile
and weight changes, then assess manuscript-facing selections/results and whole-eddy
uncertainty as appropriate. Retain the completed baseline benchmark as historical
evidence. No manuscript, production code or published product was changed.
The authorised context commit/push does not include scratch evaluation code or
products and does not adopt the candidate method.

## Known evidence, not full-climatology conclusions

The feasibility sample contains 583 matched valid eddy-days from the first 10 eligible eddy IDs in each of three partitions (30 eddies total); it is deterministic and **not random or representative**. Local p=1 and the published table matched on all 583 sampled records; local p=1 implementation also matched the local variant run at p=1. Median distances were 14.47 km (p=1) and 14.88 km (p=1/2); median paired difference +0.013 km, median absolute paired difference 0.46 km, median absolute bearing change 1.30°, with six sampled eddy-days crossing the 5 km threshold. Some individual changes were much larger. Treat these as a feasibility check, not a prediction of full climatology effects. Compare only like-for-like eddy-days; report finite/missing mismatches and all exclusions, and do not count temporal eddy-days as independent eddies.

The idealised 200-day p=1/2 analysis was recalculated from existing profiles with the p=1 reference verified; its results are at `/g/data/fu5/users/rd7475/mom6-eddy-experiments/derived/delta-p05/beta_33s_200d/`. The zero-beta counterpart is beside it. Exponent sweep/figures and source checksums are documented in the methods README. These tests justify investigating the proposed change, not editing the manuscript before the full comparison.

## Work plan and acceptance checks

1. Input/code/settings identity and baseline benchmark are complete as recorded above. Use the existing local confirmed full-track profiles and published p=1 table; no further dataset download or full p=1 reproduction is requested. Preserve all inputs and previous outputs.
2. Prepare an isolated evaluation copy of the verified released kernel, changing only the depth-weight exponent to 0.5. Preserve its licence, source hash and an exact diff; check the intended change and meaningful geometry/support invariants. The original pipeline stays unchanged. Use the published p=1 table directly as the authoritative baseline.
3. Recompute p=1/2 from the same profiles and settings in a separate versioned evaluation directory. Record exact input and code hashes, software versions, settings, timestamps and output checksums. Verify only the intended weighting difference.
4. Produce paired diagnostics for all matched eddy-days and whole eddies: signed and absolute distance changes, circular direction changes, distributions and outliers, missingness, changes in 5 km eligibility in each direction, and depth/weight concentration. Quantify how consistently conclusions hold across eddies; use whole-eddy grouping/bootstrap where appropriate. Inspect representative and extreme profiles and PCA lines. Report equal-weight/other exponents only as explicitly labelled sensitivity analyses, not the requested primary update.
5. Audit manuscript dependencies and use the published p=1 table for baseline summaries before regenerating comparable summaries and plots from candidate outputs in an isolated evaluation space. No p=1 tilt recalculation is required. Include sample sizes, eddy-day/eddy definitions, masks, thresholds, regional/PV groups, angular-velocity and deformation relationships, major-axis alignment, background-flow comparisons and uncertainty procedures where they actually depend on Delta. Identify any figures or results requiring external inputs or unavailable data; never invent or silently approximate a result.
6. Deliver a reviewable impact report with methods, provenance, baseline reproducibility, computational costs, paired results, changed selections and figures, statistical and scientific differences, limitations, unexpected or unresolved cases, and a precise proposed list of changes to code, dataset and manuscript. Preserve all baselines and explicitly label p=1/2 exploratory.
7. **Stop for Reg's review.** Do not modify manuscript, production pipeline or published dataset/releases during this assessment. Do not assert the new method is validated or that results are unchanged without evidence. A later authorized update must separately implement and test the code, version and regenerate affected datasets and manuscript products, and handle publication/provenance with appropriate approval.

No need to ask again for read-only inspection or reversible local evaluation steps already requested. The full comparison and report are the concrete reviewable deliverable.
