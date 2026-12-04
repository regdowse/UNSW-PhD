# Coordinated manuscript revision

The pre-Delta review baselines were pulled on user request on 2026-12-04. Main-paper
`main` fast-forwarded from `38d1bb7` to
**`84d27eef4987ac9531cd855f04ae56b6cea281f5`**; supplementary `main` fast-forwarded
from `04a2301` to **`af285e3c1f492208a3848e951891ca37a44b88f4`**. The approved
Delta revisions were subsequently pushed as recorded below.

The ongoing review prepares the main
paper for the final supervisor's feedback, with emphasis on accessible terminology
and Shane's concern about repetitive, generic or overly qualified prose.

[Resources](../resources.md) records references; [context README](../README.md)
records current priorities. Historical branch and approval records apply only
to their dated revisions.

## Delta p=0.5 numerical refresh (2026-12-04)

Both GitHub repositories have the annotated recovery tag
`pre-delta-p05-2026-12-04`. The tagged targets were verified remotely at main
paper `84d27ee` and supplement `af285e3`.

**Approved and pushed to GitHub `main`; Overleaf pull pending.** Main paper
`f76c035a875d39e2f08f6e7044a91a46b186ae26` and supplement
`75466839c306eecfcdccedd400dffe50ee1cf0c8` were verified remotely. Both clean
proposals compiled. The final main-paper source also trims trailing spaces
from five revised paragraphs. The impact check reproduced the
p=1 summaries before comparing p=0.5. The full refresh regenerated all seven
topic reports and notebooks. See
[experiment evidence](../workflow/experiments.md#full-p05-manuscript-analysis-refresh-2026-12-04).

- Implemented/executed/validated: Delta schematic source/config/tests and canonical
  PNG/report/notebook use p=0.5; user retained Eddy 2191 / Day 7923.
- Implemented: Methods exponent -1/2 (epsilon inside), PCA coordinate scaling,
  Figure 2 caption/asset (3.4 km tilt; 13.5 km projected extent), and release references.
- Implemented: abstract/key-point/results/conclusion median values (AE 19.3 km,
  CE 15.9 km), normalised medians, tail fractions, directional sample counts,
  regional bearings/percentages, PV-direction samples and fractions, alignment
  scores, environmental R² and composite values/intervals.
- Validated: refreshed current Figures 2/4–6/10–16 and packaged the 16 referenced
  PNGs. Figures 1/3/7–9 are byte-identical to the archived p=1 versions.
- Validated: the Figure 11 layer- and surface-contrast results use the same 6,321
  days. The background report gives the matched sensitivity and intervals.
- Review evidence: [main-paper latexdiff](outputs/delta-p05-review-20261204/main-paper-latexdiff.pdf),
  [supplement latexdiff](outputs/delta-p05-review-20261204/supplement-latexdiff.pdf), and
  [source and numerical review guide](outputs/delta-p05-review-20261204/review-guide.md).
  Each PDF uses the proposed bibliography. The main-paper PDF shows the 11 revised
  figures. The pushed versions use the exact formula in Table S1 and “weighted
  principal-axis fit” in the main-paper caption, as agreed after PDF review.
  `validation.json` records the review compilation and figure checks.

Subsequent user-authorised release preparation is complete: source `95f0cc3`,
tag `v0.2.0` pushed, reserved software DOI `10.5281/zenodo.24812116` and data
v1.1.0 DOI `10.5281/zenodo.24812121` embedded in verified packages.
Reg reported the Zenodo uploads and asked us to proceed with both version DOIs
while the dataset upload finishes. Public-download verification is pending.
Both review bibliographies use the supplied DOIs. Nencioli et al. (2010) remains
cited in the detection text. Release evidence is in the Delta evaluation record.

## AGU Supporting Information format (2026-12-02)

Prepared and validated a review copy from `268d454` in the ignored
`outputs/agu-supplement-268d454/` directory (`main.pdf`, `overleaf-files.zip`).
The ZIP contains `main.tex`, `references.bib` and `agutexSI2019.cls`. The class
came from a public mirror of AGU's 2019 SI template because the publisher's ZIP
returned HTTP 403. The template uses `apacite`. Adapted citation commands,
protected the caption citation, and wrapped the matching-distance equation.
Source comparison confirmed the methods, math, table and BibTeX entries were
preserved. The 13-page pdfLaTeX build resolved citations and references and Table
S1 continued on its second page. On 2026-12-02 the user authorised pushing the
verified `main.tex` and `agutexSI2019.cls` to supplement `origin/main` as `dc5b52f`.
The user supplied AGU's September 2025 LaTeX ZIP, now kept at
`outputs/agu-publisher-template/Latex-templates.zip`. Its `agutexSI2019.cls` is
byte-identical to the earlier class, and its SI template selects `draft,jgrga`.
The updated `main.tex` follows the publisher's `si_template_2019.tex` and retains
the existing methods and table blocks verbatim. The rebuild at
`outputs/agu-publisher-template/build/main.pdf` has identical extracted text on
all 13 pages apart from the compile timestamp. Pushed to supplement `origin/main`
as `97a84e7`.
Submit the SI PDF with the main paper in the same GEMS submission.

Final wording review on request (2026-12-02): fast-forwarded the supplement
from `97a84e7` to `274a221` (clean). The later edits retain the AGU template.
Table S1 is listed in the contents and cited once in the Text S1 introduction.
Proposed: label its role as a settings reference in the introduction and add
one local pointer to stages 2--6 in the dense surface-fitting section. Keep
the distinction between shallow acceptance and moving vertical reconstruction,
and between confirmed profiles and Delta eligibility. Tighten the opening and
repetitive qualifications, define the centre displacement as $\epsilon$, and fold the
two informal mesoscale-filter asides into normal prose. `Leys2013` is the only
citation key in this supplement absent from the locally checked main paper
`38d1bb7`; carry it into the main paper's supporting-information references if
it remains absent in the submission revision. No wording changes applied to
the supplement and no new PDF compiled for this review.

User accepted the proposed opening, Table S1 pointer and mesoscale-filter
wording. Application and push are deferred at the user's request. When the
user gives the go-ahead, the scope is supplementary text only. For the final
supplement pass, apply Shane's original C014 feedback (2026-11-30) to the
repeated assertion-then-negation construction, with examples in S1.2, S1.3,
and S1.4--S1.5. Preserve operational distinctions and consolidate qualifications
where they are already explained, such as confirmed-profile versus Delta
eligibility. The user agreed with the full proposed supplement pass, with
$\epsilon$ for the horizontal distance from the VG candidate centre to the
DOPPIO fitted centre and consistent notation in the screening transform. The
user specified that $R_c$ should
retain the ESP term “characteristic radius”, distinct from the mean directional
peak-speed radius $\bar R$.

The user subsequently authorised applying and pushing the agreed supplement
edits, including suppression of the AGU draft timestamp. Implemented and pushed
as `940bfb7` to supplement `origin/main`. The [13-page PDF](outputs/agu-supplement-final/main.pdf)
compiled without undefined references or overfull boxes. Verified no timestamps,
page numbering retained, equation and Table S1 source unchanged, and the table
still continues across two pages. Overleaf pull is pending. Main-paper text was
outside the editing scope.
Follow-up `04a2301` restored the original opening paragraph and placed the
approved detection wording in S1.2. The spacing trial used a separate temporary
copy. The pushed supplement still uses the template's original line spacing.

## Figure 11 manuscript follow-up

- [x] `38d1bb7` contains the accepted PNG, byte-identical to the layer-mean experiment.
- [x] Results now correctly describe 0–200 minus 200–500 m, with **0.0250 AE /
  0.0237 CE m/s** medians; original numerical and “surface” mistakes are fixed.
- [x] AE/CE bin values, brief surface sensitivity, plural confidence intervals,
  velocity units and range dashes verified in the new revision.
- [x] Discussion 4.1 contains the specific climatological/fixed-layer limitation.
- [ ] Live status of Reg C016 in Overleaf remains unverified; source changes do not
  establish thread resolution.

Scientific context and reproduction:
[experiment register](../workflow/experiments.md#zonal-shear-and-shared-eastward-tilt-figure-11).

## Working rules

Describe the dataset-producing code/configuration in the supplement. Check
provenance rather than assuming current public code and the local producing
version are identical. Align the main paper with agreed analyses and current
outputs. Bring substantive code/text discrepancies and proposed structural
changes back for discussion before implementation.

Earlier flow/text approvals are historical. The current rule is read-only text
review: user edits paper/supplement; agent proposes evidence-based changes. Pull
only on request; isolated review copies only when requested. Analysis figures can
be changed within the user-authorised scope. Preserve original exports/backups.
See overleaf_workflow.md for the comment-to-evidence review procedure.

## Read-only review

- [x] Confirm paper/supplement revisions and match supervisor anchors to the paper.
- [ ] Record/locate the original source ZIP and verify the recovery baseline.
- [x] Establish current pipeline/config/ESP identities and compare with public code; historical exact source revision remains qualified below.
- [x] Check supplement descriptions against detection, fitting, QC, tracking,
      processing, vertical reconstruction and tilt code/settings.
- [x] Check main-paper methods, results, captions and claims against current topic reports/tables.
- [x] Check shared terminology, units, coordinates, thresholds, depth support,
      temporal treatment, weighting and uncertainty across both manuscripts.
- [x] Propose a concise paper/supplement structure, including what to move or shorten.
- [x] Agree the discrepancy resolutions and revision scope before editing either text.

## Findings and proposed changes

Evidence baselines: paper `67ddd6d`, supplement `44623fb`, public pipeline `f95e42b`;
full hashes/locations are in [resources](../resources.md). P/S line numbers below
refer to `agujournaltemplate.tex` / supplementary `main.tex` at those revisions.
The following findings were recorded in the read-only review; their status column
now records the draft response. Analysis definitions and original feedback are unchanged.
No literature-wide novelty audit or journal-format compliance check was performed.

### Main paper

| ID | Text / section | Finding and code/result/comment evidence | Proposed action | Decision / status |
|---|---|---|---|---|
| M01 | Key points, abstract, Results; P48,75,436–508 | Old 2,982 eddies / 127,426 days / 101,656 valid tilts. [Current census](../../census/outputs/report.md): 3,097 / 133,038 / 106,865 (80.33% of all days), AE/CE median 18.62/15.48 km and median normalised tilt 0.228/0.214. Regional counts, tails, directional fractions and per-eddy comparisons also need replacement. | Update every occurrence from the current CSVs, with explicit denominators; retain per-eddy comparison panels. | Addressed in paper draft; analysis unchanged. |
| M02 | Tilt availability; P419,436; C010 | A failed/unavailable tilt estimate is not a zero-tilt eddy. The paper also quotes an edge-adjusted 'possible estimates' denominator absent from current census outputs. | Separate estimator coverage from tilt prevalence; use all-day coverage, or explicitly derive and justify a different denominator before quoting it. | Addressed in paper draft; analysis unchanged. |
| M03 | Regions; P440,475,484; C011 | Regional labels are not defined in methods. `census.region_grid` uses the shared -33°/157° boundaries, a restricted <4000 m/<400 km/<154.85°E shelf mask plus 80 km expansion. Upstream pools S1/U1/U2; downstream S2/D1/D2. | Give a short operational definition and map reference before regional Results. | Addressed in paper draft; analysis unchanged. |
| M04 | Direction methods/caption; P468 | Caption implies magnitude-weighted mean tilt vectors; `census.per_eddy` uses circular means of unit daily directions. Directional population also excludes tilt <5 km. | State equal-day unit-vector circular mean and directional QC, consistently in methods and caption. | Addressed in paper draft; analysis unchanged. |
| M05 | Delta methods; P362–419; C005–C009 | Core five-day Gaussian/SVD description agrees with code, including its horizontal-km/depth-m numerical convention. Missing: reference-day interval support restriction before averaging/variance/cumsum. Neighbours cannot extend a reference profile. | Add that restriction; explain SVD extracts a representative axis and endpoint distance; streamline notation and explicitly define sample variances. Preserve the existing algorithm and units. | Addressed in paper draft; analysis unchanged. |
| M06 | Figure 3 caption; P424 | Editorial REG NOTE and ±5 km characterisation remain. Updated pinned example 2191/7923 gives 3.593093 km tilt / 14.498783 km projected extent; [report](../../tilt_method/outputs/report.md). Ribbon is fit weight, not a CI. | Replace image and caption; retain the definition of projected extent and avoid claiming one selected noisy profile establishes robustness. | Addressed in paper draft; analysis unchanged. |
| M07 | PV methods; P145–357; C004 | Surface geometry/amplitude, Laplacian reconstruction and weighted completed vectors broadly agree with current code. Q is not sufficiently defined. Omission of internal ∇ζ/h is a diagnostic choice despite reconstructing spatially varying ζ; it should not imply that field is literally uniform. 'Local grid angle' is actually one reference angle; core-mean water depth drives target selection. | Define Q and the environmental proxy succinctly; retain surface amplitude, raw magnitude classification, local-before-mean calculation and distinction from full Ertel PV. | Addressed in paper draft; analysis unchanged. |
| M08 | Target populations; P528,533,546,751 | Text conflates magnitude category with a depth-selected population and uses strict >/< wording. Current code uses magnitude-only categories, then footprint-mean h≥3000 m / h≤3000 m and tilt≥5 km; excluded other-depth dominated days are not mixed. | State category and target filters separately; retain all-depth Figures 7–9; give sample counts from current reports. | Addressed in paper draft; analysis unchanged. |
| M09 | Figure 12 and interpretation; P549,553 | Caption defines on/off shelf by the 3 km isobath; actual Figure 12 split is longitude 154.75°E. It also writes a non-wrapped absolute angle difference and calls opposition 'alignment'. | Describe the actual longitude groups (or agree a later analysis change); use shortest circular separation 0–180°; call ≥135° opposition. Keep footprint depth selection distinct from the local plotted contour. | Addressed in paper draft; analysis unchanged. |
| M10 | Background methods/results; P536,540,700 | 'Centred three-month window' is imprecise; code uses a centred 91-day seasonal window of monthly climatological fields. The 200–500 m expression needs thickness weighting. Current daily contrast medians are AE 0.0473 / CE 0.0485 m/s, not ~0.06; [background report](../../background/outputs/report.md). | Define monthly climatology, layer coverage, (500U0–500−200U0–200)/300 and surface-minus-deep contrast in m/s. Separate median contrast from difference of medians. Keep 31/61/91 checks internal as agreed. | Addressed in paper draft; analysis unchanged. |
| M11 | Controls and ellipse methods; P565–602,588,707 | Current matched samples, exact depths, support thresholds, day weighting and track bootstrap are largely missing from methods. Ω is angular velocity (s⁻¹), not rotational speed. Five ellipse levels end at 327.44 m, not 300 m. Zero mean cos(2φ) is not an environment-matched independence test. | Add concise analysis protocol; update R²/medians from [controls tables](../../controls/outputs/), label Ω and exact analysed depth range, distinguish IQR from uncertainty. | Addressed in paper draft; analysis unchanged. |
| M12 | Latitude/β interpretation; P565,568,694 | Latitude and β are intrinsically linked; the binned-median regressions do not identify β independently of geography. Current fits are descriptive, unadjusted associations. | Retain observed trends, soften the claim that their correspondence rules out latitude being a geographic descriptor; do not turn binned R² into individual-day evidence or causal attribution. | Addressed in paper draft; analysis unchanged. |
| M13 | Composite methods, caption, discussion; P751,758 | [Composites](../../composites/outputs/report.md) are surface-to-depth offsets, opposite to saved deep-to-shallow tilt. At 858.92 m planetary AE/CE along-PV means are -6.63/+11.41 km; topographic CE +11.90 km. Current prose describes them as AE with / CE against without defining the reverse convention. Also shares the saved tilt≥5 km selection. | Explain own-surface referencing, signed PV frame, depthwise day means/support and track CIs. Translate signs before comparing to tilt; describe complementary geometry evidence, not an independent validation. | Addressed in paper draft; analysis unchanged. |
| M14 | Slope mechanism; P521,553,713–724,766 | Opposition to the total proxy gradient is not universally equivalent to motion up a continental slope. Bathymetric direction, signed f+ζ, cancellation and the chosen geographic groups matter. AE 'loss' of preference is descriptive, not a tested transition/competition mechanism. | Keep slope competition explicitly as a hypothesis; restrict slope-direction statements to supported environments and avoid implying a causal or track-transition test. | Addressed in paper draft; analysis unchanged. |
| M15 | Figure placement, refs, placeholders | Figures 15/16 appear in Discussion after Results use them. `\ref{fig:composites}` is undefined because caption uses `\label{fig}`. Plain-language summary, hypothesis caption, dataset subsection, Open Research Statement and appendix contain placeholders/internal notes. | Move result figures beside their results, repair the label, replace placeholders, add formal supplement/code/data references; retain excluded Figure 1 but finish its caption. | Addressed in paper draft; public product archive remains pending. |
| M16 | Figure 7 caption; P490 | The caption says "same as" the tilt rose figure. Figure 6 requires directional tilt QC; Figure 7 uses valid positive PV vectors across all depths without requiring a valid tilt. | Explicitly distinguish populations/scales and display-only grid rotation; do not imply identical samples. | Addressed in paper draft; analysis unchanged. |
| M17 | Time coverage; P75,108,129 | The inspected archive contains 9,189 consecutive daily records, 1994-01-02 to 2019-02-28. "26-year" denotes inclusive calendar-year labels, not 26 complete years of analysed daily output. | State the actual analysed dates and distinguish simulation coverage from available archive coverage. | Addressed in paper draft; analysis unchanged. |

### Supplement and producing stack

The sequence and most configured thresholds are already broadly faithful to the
pipeline. This is a compression/precision task, not a reason to redesign the code.

| ID | Text / section | Finding and code/result evidence | Proposed action | Decision / status |
|---|---|---|---|---|
| S01 | Source/config provenance; S22,169–171 | Public/current checkout is pipeline `f95e42b` (release 0.1.1). New checkout config uses `paths.esp_root`; older workspace copy uses `esp_zonodo`. Nineteen shared Python files are byte-identical; the ESP loader, config, package metadata and runner notebook differ. User intended the new ESP directory; PBS log `seacofs_eddy.o9801291` confirms both functions loaded there. Current functions match ESP v1.1 blob `2c75ec9` (SHA-256 `1c6b574f…212da9d`). | Cite public pipeline and version-specific ESP, pin used settings. Current configuration/hash comparison and historical path evidence are strong; logs/Parquet do not independently record the complete historical commit/config hashes. Do not manufacture them. | Addressed; historical source-hash limitation retained in resources. |
| S02 | Coordinates/depths; S31,136 | Code rotates geographic velocity into the model-aligned analysis frame using the single reference grid angle. Actual default depths are abs(z_r[150,150,1:]), shared physical targets, not each cell's native depth labels. | State these transformations and target levels precisely; distinguish the selected fitting depths from native sigma levels and the later 10 m Delta grid. | Addressed in supplementary draft; pipeline unchanged. |
| S03 | Detection/fitting/tracking; S29–113 | 1 km VG grid, a=4/b=3, ±30 km transects, bounded observation-selection radius and normalised KD-tree match largely agree with code. 200 km caps the selected fitting domain, not necessarily the optimised Rc. Look-back prioritises the nearest earlier available day before distance within that day. | Keep concise operational descriptions and one threshold table; do not call tracking a global optimum or a strict daily-continuity guarantee. | Addressed in supplementary draft; pipeline unchanged. |
| S04 | Post-processing; S118–127 | Only Q components have a centred three-observation mean (min_periods=1), not all ellipse/radius variables or necessarily consecutive calendar days. Duration filter is max(Day)−min(Day)≥21, not 21 observed samples. AR failures invalidate parameters before interpolation. | Describe the actual smoothing, elapsed-span filter, gap filling and final recalculation order. Distinguish upstream preprocessing from the unsmoothed daily PV classification. | Addressed in supplementary draft; pipeline unchanged. |
| S05 | Processed vorticity; absent after S127 | `stages/processing.py` finally recomputes w=Ω(q11+q22) after smoothing/interpolation and recomputes AR. Surface vorticity is not simply an unchanged raw DOPPIO output. The seeded surface profile uses these processed values; deeper fits are fitted separately. | Add one explicit sentence defining the final fields used by paper PV/controls; keep w, Ω0 and Ω distinct. | Addressed in supplementary draft; pipeline unchanged. |
| S06 | QC and failure semantics; S85–95,149–162 | Surface cleaning explicitly requires finite Ω0/sign/error, not finite every outer-fit parameter. ESP v1.1 can return NaN outer fits without raising; a row/centre can therefore survive. Full vertical reconstruction stops on `None` from continuity/core/fitting checks, but NaN returned outer parameters do not automatically stop it. Ten-point guards count geometric domain points before ESP finite/rotation filtering. Confirmed-profile QC is ≥3 recorded levels; tilt eligibility is stricter. | Separate centre-following acceptance, optional outer-fit availability, profile-count QC and downstream analysis QC. Do not claim every missing outer fit removes an eddy/day. | Addressed in supplementary draft; pipeline unchanged. |
| S07 | Physical parameters and units; S42,65–80,125 | R is the mean available directional peak-speed radius, not Rc. Pipeline coordinates/radii are km; angular quantities receive 10⁻³ scaling. ψ0 is retained in the implementation's mixed horizontal units; cutoff 300 must not be labelled SI without checking conversion. Poor outer fits may fall back to Ω0 and interpolate missing Rc/ψ0 later. | Define symbols/units and the fallback/interpolation sequence; distinguish observation-domain bounds from physical radius estimates. | Addressed in supplementary draft; pipeline unchanged. |
| S08 | Reproducibility/link; S22,171 | Intro links the older UNSW-PhD folder. Resume-by-existence is conditional, not input/config validation; supplied config has skip_existing=false and QC/consolidation regenerate. | Link/cite ocean-eddy-pipeline and pinned configuration/ESP; describe rerun behaviour accurately without shell/path clutter in the scientific narrative. | Addressed in supplementary draft; pipeline unchanged. |
| S09 | Structure/figures; S12–38,128–132,165–166 | Rough working title, three dot-only figure captions, no established updated supplementary-figure provenance, and 'Detailed in paper' placeholder. These figures were not included in the main Figure 2–17 refresh. | Convert into supporting information with one compact parameter table and focused stage descriptions; retain supplementary figures only if useful and verified against current dataset. Cross-reference the main Delta method. | Text rewritten; three unverified rough figures omitted, files retained. |

## Approved flow

Main paper: concise motivation/gap/objectives → model and dataset overview with
supplement reference → Delta estimator → PV/regions/populations and concise analysis
protocol → census → polarity/PV regimes and background-flow association → eddy
structure/ellipse associations → discussion, limits and conclusion. Put each result
figure with its results; consider introducing the composite beside the PV-regime
results and referring back in limitations. Keep Figure 1 explicitly conceptual.
Remove the duplicated Knowledge gap subsection rather than maintaining both versions.

Supplement: scope/data coordinates and settings → detection/surface fitting/QC →
tracking/post-processing → vertical reconstruction/profile QC → reproducibility and
versioned resources. Keep Delta derivation in the main paper and cross-reference it;
do not duplicate the long PV derivation. No new analysis is implied by this proposal.

## Agreed revision scope and remaining work

- Paper: update methods, numbers, captions, interpretation and flow from current
  outputs. Keep the existing Figure 12 longitude partition and describe it explicitly.
- Supplement: concise code-faithful Text S1 and settings table. The three rough
  supplementary images remain in the repository but are omitted from the active
  draft because their updated provenance has not been established. Revisit if needed.
- Keep all 16 refreshed main-paper assets unchanged. The user will handle C012–C015
  presentation requests. Introducing Delta before PV swaps their automatic numbers
  to Figures 2 and 3 respectively; other figure numbers and all filenames are stable.
- Pending submission work: persistent public archive/DOI for processed data and
  analysis products, final journal formatting, figure presentation, and locating
  the downloaded original ZIP. No new analyses were introduced.

## Draft validation and publication

- Recovered the completed edits from persistent session records after a compute-node
  change made the original node-local `/tmp` checkouts inaccessible. The editing
  repositories now live in shared `manuscript/text/`; see [resources](../resources.md).
- All 16 main-paper PNG files match current analysis exports byte-for-byte.
- Numerical anchors, author/affiliation wording, citation keys, labels and image
  paths checked. Both repository diffs pass whitespace checks.
- Both branches published and remote refs verified: paper `1f34525ebe316a49bd8d56bb1357a8fd4e73abcf`;
  supplement `db362ad1be810394e4b2fb6f2e33d4be64d5bee3`.
- PDFs rebuilt successfully: [paper](outputs/main-paper.pdf), 18 pages;
  [supplement](outputs/supplement.pdf), 3 pages. No unresolved citations/references
  or missing glyphs. One 2.91 pt overfull box remains in a model paragraph; final
  layout review is separate. [Validation record](outputs/validation.json) includes
  commits, artifact hashes and unchanged feedback fingerprints. Outputs are ignored.
- Original `main` baselines and Overleaf are unchanged. Original export files are
  retained verbatim; addressing text does not resolve a thread in Overleaf.

## Supervisor feedback (2026-11-17 export)

Export inventory: 14 open comment threads and eight tracked changes. Original
files are in [reviews/overleaf-comments](../reviews/overleaf-comments/).
Export stable IDs identify entries; do not rename the original IDs or edit exports.

| Export ID | Passage / section | Relevant finding or revision | Disposition |
|---|---|---|---|
| C001 | Introduction: systematic quantification claim | M12/M14 and proposed introduction; distinguish EAC-specific gap from global literature. Literature verification still required. | Addressed in draft; original Overleaf thread retained. |
| C002 | Duplicated Knowledge gap | Proposed flow removes repetitive subsection, retains one gap/objective passage. | Addressed in draft; original Overleaf thread retained. |
| C004 | Definition of Q | M07; define shape matrix/eigenstructure in the paper, not only via a previous publication. | Addressed in draft; original Overleaf thread retained. |
| C005 | 'Vertical eddy-center positions' | M05; use horizontal centre coordinates as a function of depth and time. | Addressed in draft; original Overleaf thread retained. |
| C006 | Delta notation | M05; propose x(d,t), y(d,t), with explicit increment intervals. | Addressed in draft; original Overleaf thread retained. |
| C007 | Translation explanation | M05; shorten to one purpose clause if retained. | Addressed in draft; original Overleaf thread retained. |
| C008 | Undefined s | M05; explicit sample-variance definition and available-day support. | Addressed in draft; original Overleaf thread retained. |
| C009 | Why SVD/PCA | M05; explain representative line, deep-to-shallow direction and endpoint distance, with current unit convention. | Addressed in draft; original Overleaf thread retained. |
| C010 | Missing estimates versus untilted days | M02; estimator coverage is not a physical zero-tilt classification. | Addressed in draft; original Overleaf thread retained. |
| C011 | Upstream/downstream definitions | M03; operational regions before Results, with map reference. | Addressed in draft; original Overleaf thread retained. |
| C012 | Enlarge planetary figure | M15; layout/readability decision when placing Figure 10. | Deferred to user figure presentation work. |
| C013 | Equivalent topographic roses | M09; absolute PV direction varies, so a relative-angle rose is possible; no extra panel produced. | Deferred to user figure presentation work. |
| C014 | Relative-angle wind rose | M09; current figure uses absolute separation. A directional relative rose would require agreeing signed versus folded angles and preserving numerical meaning. | Deferred to user figure presentation work. |
| C015 | Positive South latitude | M11/M12; display-axis relabelling can preserve calculations, but slope interpretation/sign must remain explicit. | Deferred to user figure presentation work. |
| T001 | Insert Christopher C. | Present in current P18; preserve during editing. Review state is not encoded in plain Git text. | Accepted by user; intent retained in revised wording. |
| T002 | Insert affil{4} | Present in current P18; preserve. | Accepted by user; intent retained in revised wording. |
| T003 | Insert Canberra affiliation | Present in current P31; preserve. | Accepted by user; intent retained in revised wording. |
| T004 | Insert 'well validated' | Reflected in P75; retain intent, verify supporting validation citations during final wording. | Accepted by user; intent retained in revised wording. |
| T005 | Insert 'of the water column' | Reflected in P75; preserve meaning while correcting sampled depth/support. | Accepted by user; intent retained in revised wording. |
| T006 | Delete 'strongly' | Target abstract clause currently omits it; retain moderated wording. | Accepted by user; intent retained in revised wording. |
| T007 | Insert 'the' | Reflected in P105; preserve when consolidating introduction. | Accepted by user; intent retained in revised wording. |
| T008 | Delete 'its' | Target clause in P105 reflects the deletion. | Accepted by user; intent retained in revised wording. |

Use `pending`, `discuss`, `addressed` or `retained with reason`. An addressed
checklist entry does not resolve the original Overleaf thread. All 14 anchors occur
exactly once in the paper snapshot; C003 is absent from the export and has not been
invented. All eight tracked suggestions are reflected in current source wording,
and the user has accepted all eight for this revision. Their actual Overleaf UI
state is separate. Original threads and exported files remain unchanged; no item
has been marked resolved in Overleaf.

## Text comparison (2026-11-17)

- User pushed annotated original tags and merged the paper revision into `main`.
  Fetched paper `main` is `067fbea233add3f91ece28979e2cb38f8c0b257e`; local
  paper checkout fast-forwarded to it without editing source.
- [Text comparison PDF](outputs/main-paper-latexdiff.pdf): original tagged
  `67ddd6d` versus GitHub `main` `067fbea`, 29 pages. Figure images omitted as
  requested; captions, equations, tables and key points retained. Blue underline
  denotes additions; red strikeout denotes deletions. Moved passages can appear
  deleted and added. Review layout and revised bibliography are used.
- Build script, source snapshots, logs and commit/hash metadata are retained in
  `outputs/main-paper-latexdiff/`. Compilation passed with no unresolved references
  or citations; no images embedded. Two modest overfull boxes remain within page
  margins. Original source repositories and feedback exports were not edited.
- Latest Overleaf push was not confirmed for this task: this compares the latest
  fetched GitHub version. Before future manuscript tasks, follow the push reminder
  in [context README](../README.md).

## Read-only main-paper review, 2026-11-23

Baseline: `70e1b2daed87ddac15116bdb71a757f43e9601a2` (user-requested pull). No text-repository edits.
Checked all active figure paths and LaTeX reference/bibliography keys: none missing;
all 16 referenced PNGs match the corresponding current local renders. Numerical
spot checks against census, dominance, controls and composite outputs agree.

Corrections to suggest in Overleaf:
- Gaussian streamfunction prefactor needs Rc squared, matching ESP
  `psi0_opt = -0.5 * Omega_opt * Rc_opt**2`; current text has Rc.
- Environmental PV proxy cannot equal the full gradient of (f+zeta)/h when the
  internal grad(zeta)/h contribution is deliberately omitted. Define the proxy
  explicitly with that term subtracted or use approximation notation.
- Delta SVD numerical coordinate units (horizontal km, depth m) and epsilon units
  are missing; scaling is part of the implemented estimator.
- Environment caption still says negative latitude denotes south; plot uses
  positive degrees south, decreasing to the right.
- Normalised medians are dimensionless tilt/Rc, not numerical values times Rc.
- Ellipse caption should restore AR<=5 and explain identical-day matching in c
  versus separate qualifying surface/AR-class samples.
- Topographic rose caption should identify within-polarity percentages and
  tilt-distance colour classes.
- Remove active draft placeholders in Eddy dataset heading/intro and replace
  Overleaf project URL with a publication-appropriate SI cross-reference.

Discussion/conclusion suggestions: include the AE perpendicular component in
shallow topographic composites; connect planetary eastward components to the
background contrast without claiming isolated advection; keep mixed panels
PV-relative rather than calling them meridional; remove stale reference to an
eastern longitude group now absent from the main figure; describe potential
weak-net-gradient/cancellation sensitivity as untested, with bootstrap bands not
propagating PV-bearing uncertainty. No scientific rerun authorised in this review.

Workflow follow-up: manuscript now uses eddy_tilt_control_twin_axes.png, but the
standard controls workflow still emits the two older raw/normalised figures.
Its renderer/settings remain in ignored figure_experiments; integration is
needed before claiming the manuscript figures are fully reproduced by the
tracked workflow. Canonical ellipse/topographic/environment updates are integrated.

## Dataset release audit, 2026-11-24 (steps 1–2)

Source: `/srv/scratch/z5297792/SEACOFS_26yr_eddy_dataset_modular`.
Pipeline DOI 10.5281/zenodo.24457378 archive checksum verified; archived commit
143b9a3 matches local checkout, all 21 shared Python files and supplied config.
No source data, code/config, manuscript or supplementary text edited.
Audit scripts, file SHA256 inventory, archived YAML and results are in
`outputs/dataset_release_audit/` (ignored). This is an inspection of existing
products, not a regeneration or independent validation of extraction algorithms.

Verified:
- 928 files, 720,598,921 bytes. All three partitioned stages cover the same
  307 model files without missing/extra partitions; one schema per stage.
- 414,949 detections and surface-fit rows; surface rows include failed fits.
  Tracked rows: 260,761. Processed: 133,038 days / 3,097 eddies, with no null
  stored fields, unique Eddy/Day keys, contiguous daily tracks and >=21-day span.
- Raw profiles: 3,003,294 rows; confirmed: 2,994,569 rows / 126,681 days.
  Confirmed keys exactly reproduce raw >=3-recorded-level QC; no duplicate
  Eddy/Day/Depth keys, no orphan days and every confirmed profile has surface.
- All available profile surface seeds match processed xc/yc, w, Omega, Rc,
  psi0, R and Q components. Confirmed subsurface Omega/Rc can remain missing
  (62,054 rows); recorded centres are not equivalent to complete outer fits.
- Tilt: 120,348 unique rows, 106,865 valid estimates. Tilt keys exactly match
  the confirmed-profile temporal-window eligibility interval, including missing
  reference days. Other processed days are absent, not encoded as zero tilt.
  Saved analysis summary agrees with tilt counts and median.
- Dates match days since 1990-01-01, spanning 1994-01-02 to 2019-02-28.
  Reference NetCDF time units agree. z_r is (272,317,30), with 29 default
  subsurface target depths; profile levels match these plus the surface.
  Full profile data extend to 4748.92 m; the 1000 m cap applies only to Delta.

README must explain (supplement is broadly consistent with extraction code):
- Processed IDs are renumbered after tracking/filtering; do not join tracked
  IDs directly to final IDs. Detection/surface tables precede final IDs.
- Age is total processed-track day count, not per-row elapsed age.
- Day is absolute day index, Date is timestamp, fnumber is model-file label;
  fname is a machine-local original path, not a portable data URL.
- Surface preprocessing includes Q smoothing and daily parameter gap filling;
  final table does not provide a per-variable observed/interpolated flag.
- R is mean available directional peak-speed radius, distinct from Gaussian Rc;
  psi0 retains m km/s units while Omega/w are rescaled to 1/s.
- Profile QC is recorded-level count, not complete finite-parameter screening.
- analysis/profile_tilt_summaries is raw surface-relative profile geometry,
  not Delta; tilt missing rows versus absent rows have different meanings.
- Depth is positive physical reference depth; z is a reference-level index;
  x/y in km, ic/jc refer to the transposed model grid. The reference NetCDF
  angle is -20 degrees; stored tilt bearings include the configured +20 offset.
- min_track_length_days appears in YAML but compute_tilt does not consume it;
  do not describe it as an additional applied filter.

Remaining release/documentation decisions: whether to include small static grid
metadata so x/y, ic/jc and z_r can be interpreted without retrieving the original
model reference file; dataset author list/licence/version before publication.
Otherwise link the exact model reference file/DOI and explain reconstruction.
Preserve the recorded ESP v1.1 generation evidence; the v1.2 computational file
is identical. The run log does not pin all historical package/config hashes.
No README, ZIP or Zenodo draft created yet: return audit findings for discussion.

## Dataset documentation/static-grid preparation, 2026-11-24

User approved a small static grid and proceeding with README/reference files.
Created dataset_release/README.md (~2,200 words), variables.csv (130 file/field
definitions), generation_config.yaml (exact archived copy), and prepare_metadata.py.
README adapts Text S1 into an independent dataset guide: all extraction/QC stages,
file roles, coordinates, units, joins, interpolation/failure semantics, Delta
settings, dependencies/provenance and reuse/citation. Supplement/text repositories
remain unchanged. Author list, dataset licence/version and DOI remain review items.

Generated dataset_release/outputs/review/static_grid.nc (949,722 bytes): original
rho-grid lon/lat, bathymetry, mask/full angle, exact pipeline x/y coordinate
vectors, scalar reference angle and profile-level/depth lookup. x/y orientation
and every copied array exactly match the production grid loader. z_r remains
a separate original input; no duplicate 3-D depth array or velocities in NetCDF.
README distinguishes the uppermost native velocity level from the surface's
Depth=0 label. Metadata includes the reference filename and source/pipeline DOIs.

Generated release_manifest.json and checksums.sha256 in the same ignored review
output directory. All 928 original source-file SHA256 values agree with audit;
variable definitions cover every stored Parquet field and every static variable.
No data regeneration, source edits, ZIP, upload, publication, commit or push.
Next: review documentation and creator/licence choices, then assemble final archive.

Dataset README clarification (2026-11-24): added an early ESP/DOPPIO-versus-Delta
explanation, separate ESP methods/software and pipeline DOI links, and explicit
XXXX placeholder for the forthcoming Delta manuscript DOI. Updated review
manifest/checksums for the documentation change; data/grid unchanged.

## Dataset archive assembly, 2026-11-24

Created dataset_release/package_release.py and local ignored draft archive
outputs/seacofs_eddy_dataset_v1.0.0.zip (672,580,431 bytes; 934 members).
Includes all 928 audited source files and README, variable dictionary, archived
configuration, static grid, release manifest and checksum list. Source hashes
checked during writing; every ZIP member read back with SHA256/CRC verification.
Primary Parquet tables, NumPy depths and NetCDF grid also read successfully from
the archive, with matching horizontal dimensions. External ZIP SHA256 and package
verification report saved alongside/in outputs/review. README/variables/config
copied to review outputs for separate upload/preview if desired. All generated
files remain ignored. No upload/publication/commit/push or source modifications.
Await dataset creators/order and licence; version 1.0.0 remains proposed and
README explicitly marks the package as a local draft. Manuscript DOI XXXX remains
an intentional placeholder. Rebuild after metadata choices before publishing.

Dataset metadata confirmed by user (2026-11-24): sole creator Reg W. Dowse;
CC BY 4.0 selected explicitly. Added dataset_release/CITATION.cff (dataset,
version 1.0.0) and LICENSE.txt; README/manifest now record the creator/licence.
Source model record 12703063 confirms CC BY 4.0 and credits Junde Li, Colette
Kerry and Moninya Roughan; this attribution is retained for static geometry/depths
without adding them as creators of the derived eddy dataset. Preparation and
packaging scripts include both new files; archive rebuilt with 936 members.
Dataset DOI remains to be reserved/inserted before publication; Delta manuscript
XXXX remains intentional. Nothing uploaded or published.

Dataset DOI reserved by user (2026-11-24): 10.5281/zenodo.24486070.
Added to README citation, CITATION.cff and release manifest. Preparation and
packaging scripts preserve this DOI and distinguish preparation from publication.
README uses publication-ready version/creator/licence wording; provenance and
verification records retain local/unpublished status. Delta manuscript XXXX is
unchanged and refers to a different forthcoming paper. Archive rebuilt with the
same 936 members; user must upload this latest build rather than earlier ZIPs.
No external upload or publication performed.

## Supplement workflow rewrite, 2026-11-24

User explicitly granted a one-off text-edit/commit/push exception. Pulled supplement
main from 3c21176 to b8fdfa9, then revised only main.tex around velocity inputs,
surface detection/ESP mapping, temporal tracking/processing, downward following,
and released products/Delta eligibility. Kept both literature citations and
software provenance; added dataset DOI 10.5281/zenodo.24486070 (user upload still
in progress). Simplified settings table and deferred implementation details to
the release README/configuration. Cross-checked tracking, surface processing and
vertical reconstruction against pipeline v0.1.1 code/configuration. No analysis,
source data, release package or main-paper text changed.

LaTeX/BibTeX compilation passed using texlive/20220321: four pages, no unresolved
citations/references or layout warnings; git diff --check passed. Review PDF/log
are ignored outputs/supplement-review-20261124/main.{pdf,log}. Commit a327d2f
pushed successfully to supplement origin/main; user can pull into Overleaf.
One-off authorisation is complete; standard read-only text policy resumes.

## Requested manuscript refresh, 2026-11-24

Pulled main-paper main 70e1b2d -> 2b210b0 and supplement main a327d2f ->
4291227; both fast-forward with clean starting worktrees. Read updated Text S1
and main Eddy dataset subsection. Proposed replacement in conversation only: brief
VG/ESP extraction, retained track/profile population and dataset documentation
links, with detailed workflow left in S1. Flagged Overleaf URL for removal and
stale Open Research archive-pending statement for update after publication.
No manuscript text edited, committed or pushed.

## Dataset publication verified, 2026-11-25

Public Zenodo API confirms dataset 10.5281/zenodo.24486070 is published,
version 1.0.0, dated 2026-11-24, CC BY 4.0; ZIP size 672,582,360 bytes
matches final local package. Metadata snapshot /tmp/eddy-dataset-published-24486070.json.
No manuscript, release package or published metadata changed. Suggested dataset
citation/Open Research wording supplied in conversation for user implementation.

Requested text refresh 2026-11-25: main-paper: bbc45f0 (main, clean); supplement: 9a47149 (main, clean). Both fast-forward pulled from origin/main; no manuscript edits.

Requested supplement refresh 2026-11-25: 9a47149 -> dc9b106, fast-forward
from origin/main. Read updated draft for discussion of publication-level review:
ESP inner/outer terminology, directional radius definition, missing outer-fit
settings in Table S1, gap-filling scope, and ordered acceptance/termination
conditions. No manuscript edits. Full code/paper cross-check remains pending.

Publication-focused supplement audit 2026-11-25: see
supplement_scientific_review.md. Verified archived ESP v1.1 checksum and
computational-file identity, pipeline science/config unchanged since release,
and tracked/processed source hashes. Discuss radius/normalised-velocity distinction,
processed Q determinant, stage-specific vorticity provenance and effective sample
requirements before drafting. User wants only text-only latexdiff after decisions;
no clean final PDF. No manuscript/code/data edits or PDF generation.

Supplement review delivered 2026-11-25: user retained Q smoothing/interpolation
and accepted explanatory qualification. Separate proposed source plus requested
text-only latexdiff against dc9b106 in ignored outputs/supplement-review-20261125/.
Diff PDF 7 pages, compiled with citations/references resolved and no overfull
boxes; one minor table-spacing warning. Citation keys/bibliography preserved,
selected math/table pages visually checked. No clean PDF, manuscript edits,
commit/push or code/data changes. See supplement_scientific_review.md.

Approved supplement applied/pushed 2026-11-25 under explicit one-off permission.
Reviewed source copied exactly to main.tex, baseline dc9b106 confirmed unchanged
on origin before edit. Bibliography and assets unchanged. Clean-source LaTeX/
BibTeX compile passed (6 pages), no unresolved references/citations or overfull
boxes; one underfull table-spacing warning. Commit f0bb769 pushed to origin/main;
working tree clean. User can pull into Overleaf. Standard read-only policy resumes.

## Current Shane and final-supervisor review (2026-12-01)

Baseline for verification: paper **`38d1bb7`**, compared against `47ea804` and the
2026-11-30T02-03-00Z export. This replaces the earlier pending per-passage notes;
accepted recommendations are now assessed against actual source. Original exports
remain unchanged and no live thread status is assumed.

- **C001–C005, C007–C009, C012–C014, C017:** proposed clarifications/deletions are
  present, including plain-language estimator/bootstrap explanations, study-group
  names, direct alignment-score interpretation and removal of repetitive endings.
- **C006:** drafting note removed; user also added Dowse2026ESP to the observational
  tilt citations. The existing ESP methods citation remains.
- **C010 partially addressed:** parentheses are fixed, but the Overleaf editor URL
  remains and the sentence says “Text S1 ... describe”. Propose plain
  `Supporting Information Text~S1 describes ...` without the editor URL.
- **C011:** positive feedback, no edit required.
- Broader accepted style edits verified: abstract framework ending removed;
  planetary result tail shortened; composite opening/conclusion simplified;
  Discussion 4.1 repeated compatibility sentence removed; 4.2 now includes the
  109/108 degree PV-relative comparison; 4.3 physical interpretation, Roughan
  magnitude comparison and diagnostic limitations updated; Conclusion generic
  “regional basis” sentence removed. User deliberately omitted the composite
  shared-data sentence; do not automatically restore it.

### Terminology discussion, 2026-12-01 continuation

User accepted the proposed key points describing deep water with weak topographic
influence versus shallower water with stronger topographic influence, with
deep-to-surface stated in the first directional key point. Do not reintroduce the
formal dominance labels in these introductory descriptions. Corresponding abstract
and Methods replacements were proposed in conversation; implementation remains
unverified at the unchanged local paper reference `38d1bb7`.

User explicitly accepted retaining **mixed**, explained in Methods as “when neither
contribution is at least twice the other”. Prefer “mixed-category eddy-days” where
needed, not “mixed eddies”. Current composite code and caption were checked: both
use magnitude-defined mixed at all depths, not the complement of depth-selected
dominant populations. Plain-language summary and remaining small corrections are
next for discussion. No manuscript source has been edited.

Continuation: the user proceeded past the plain-language-summary proposal
(describe deep water versus shallower areas near continental slopes and seamounts)
and explicitly approved deleting the Introduction's “providing regional examples…”
tail and the conceptual-caption sentence beginning “The diagram represents…”.
These are agreed suggestions, not manuscript-verified edits. Remaining small
corrections are the abstract space, Text S1/editor URL, tilt-direction caption
grammar and the shallow-topographic results' seamount wording.

PV notation discussion (proposed; implementation unverified): retain local
`\pmb g` and core-averaged `\overline{\pmb g}` in Section 2.4; explicitly define
`\nabla\mathrm{PV}` in subsequent text/figures as shorthand for the core-averaged
estimate, and `|\nabla\mathrm{PV}|` as its magnitude. Then harmonise bearing notation
in Section 2.5/captions and magnitude notation in the controls result. Proposed
opening-equation correction removes the literal equality `g = nabla_h PV`, since
the diagnostic omits `nabla_h zeta / h`; component definitions remain unchanged.
User explicitly rejected adding “environmental” before “PV gradient” in this text;
retain this writing preference (see overleaf_workflow.md). Figure-source audit
also found `mean |nabla q|` in pv/pv_plots.py; other relevant plots use nabla PV.
The user subsequently authorised the figure changes; execution is recorded below.

Figure-label audit against actual paper PNGs at `38d1bb7`: Figure 3
(`pv_measurement_demo.png`, current paper numbering) uses “mean |nabla q|” for
the magnitude of the averaged vector; replace q with PV and avoid implying mean
local magnitude. Figure 8 (`beta_dom_map.png`) uses unspecified log on its colour
bar; Figure 9 (`topo_plan_ratio.png`) uses unspecified log on its ratio axis and
factor-two tick labels. Use ln and match Methods' core-averaged component symbols.
Figure 16 (`env_tilt_control.png`) already has log10 and nabla PV; only upright PV
formatting is needed for typographic consistency. Figure 12's zero-angle label
already uses upright nabla PV. Figure 1 also uses nabla PV. This audit does not
constitute regeneration or a new scientific review of those figures.

User accepted replacing “target-population water depth” with the general
definition: “The Gaussian-weighted mean water depth across the surface core is
denoted by $\overline h$.” This is not solely a selection variable: retain local
`h` in cellwise PV calculations and `\overline h` for representative core-mean
depth. Applying the deep/shallow criteria is one use. Manuscript implementation
remains unverified.

Logarithm convention explicitly retained by the user in the continuation:
natural log (`\ln`) for the topographic/planetary magnitude ratio, with thresholds
`\pm\ln 2`; base 10 (`\log_{10}`) for PV-gradient magnitude in the controls analysis.
Do not convert the dominance plots or thresholds to base 10. Keep the base explicit
in equations and axis labels; surrounding prose can use “log-transformed” after
definition. PV figure notation updates were subsequently authorised and executed.

**Figure refresh — implemented, executed and validated 2026-12-01:** current-paper
Figures 3, 8, 9, 11 and 16 regenerated into `figures/`, using the amended standard
plot helpers and Figure 11 experiment renderer. User selected “Inner-core mean”
without a colon for Figure 3; Figure 9's Topographic heading moves left by 6% of
the x-span and its xlabel is the mathematical expression only. Figure 11b uses
purple `#762A83` / white / teal `#018571`, with a 257-entry lookup table placing
white exactly at zero; original symmetric 98th-percentile limits retained.
Figures 8/9 use ln and core-averaged component symbols; Figure 16 uses upright PV.

Reproduction: `figure_experiments/notation_refresh/reproduce.py --promote`, with
the myenv310 environment/command documented in workflow/README.md. Saved PV
cache/input identities validated; example magnitudes/arrow scales, dominance
counts, controls fit coefficients and both Figure 11 bootstrap comparisons agree
with saved evidence. All 51 existing tests passed; changed Python syntax and
`git diff --check` passed. All 284 protected files (including numerical topic
outputs, text repositories and unrelated canonical PNGs) unchanged. Figure 11
panels a/c remain pixel-identical to the paper reference; revised images visually
checked. Outputs/input/code/settings hashes are in the ignored refresh manifest.
No cache rebuild, manuscript-repository edits, commit or push. **User upload and
manuscript verification remain pending.**

### Remaining recommendations (original review; see decisions above)

Figure 10/12 replacements accepted and promoted on 2026-12-01 after rose review:
canonical `figures/plan_dom_rose.png` and `figures/topo_dom_dtheta.png` now contain
the compact 2×2 count layouts. Standard generation integrated through
`pv_dominance/population_plots.py`; exact approved-image reproduction and six
dominance tests passed. Original panel references remain valid; captions can state
that radii are eddy-day counts. Text repositories were not edited; user upload and
manuscript verification remain pending.

Subsequent direct consistency changes accepted/executed: Figures 5/6/7 radial
axes/labels behind bars; Figure 6 coastal gaps 100 plus D1 raw-count references
(AE 1000 at −45°, CE 800 at 135°); Figure 7 coastal gaps 500 AE/1000 CE, without
offshore references. Original limits and offshore sizing/normalisation preserved.
Figure 6 reference rays also have perpendicular T-shaped end caps. Figure 11
colour bar tightened with map aspect preserved, and panel c's y-axis ticks,
tick labels and label moved right; combined Figure 13
has bold a) labels and regular-weight depths. Canonical PNGs and standard helpers
or accepted override generators updated. All 51 tests passed; saved directions,
PV-cache compatibility, raw/normalised summaries and Figure 11 bootstrap estimates
checked unchanged. Latest 16-image bundle:
`figures/manuscript_figures_2026-12-01_updated_v3.zip` (contents hash-verified).
No new experiment folder, cache rebuild, text-repository change, commit or push.

User specifically flagged possible reviewer confusion about Figure 10 points on
the shallow side of the 3000 m isobath. Classification uses Gaussian-weighted
inner-core mean depth, so a qualifying deep-planetary day's centre can have local
depth <3000 m. The caption checked at `38d1bb7` already states that the local
isobath need not coincide with footprint-mean depth selection. Retain that
explanation; proposed clearer replacement for its final sentence: “The depth
criterion uses the Gaussian-weighted mean depth across the inner core, so selected
eddy centres can lie over local depths shallower than 3000~m.” No new manuscript
edit or centre-depth count audit was performed.

1. Introduce the study-defined dominance labels through broad physical descriptions
   before formal definitions. Key points/abstract currently use “deep planetary-
   dominated” and “shallow topographic-dominated” without explanation. Prefer
   descriptions of relatively weak versus prevailing topographic **PV-gradient
   contributions** there; retain precise names after Methods defines them.
   Do not equate factor-two component dominance with negligible/strong dynamical
   effects, universal eddy types or immutable whole-track categories. Classify days.
2. Add one short lead-in to the Methods classification: these are study-defined
   categories based on the relative planetary/topographic contributions, followed
   by the existing factor-two and depth rules. The Introduction can motivate the
   physical contrast without introducing another taxonomy or new thresholds.
3. Plain-language summary: replace “surrounding planetary and topographic
   environment” with an explanation in terms of Earth's rotation and seafloor
   shape, as appropriate to the paragraph's claims.
4. Remaining local style examples: conceptual-schematic caption's “rather than an
   additional measurement or a tested causal model”; Introduction's “providing
   regional examples against which a population description can be considered”.
   Keep specific scientific limits; avoid a blanket purge of negative statements.
5. Small fixes: missing space in abstract `column.We`; C010 `describe`/editor URL;
   caption `Magenta arrows shown mean` -> `show mean`; consider “including
   seamounts” instead of `features e.g. seamounts` in shallow-topographic results.

Static checks on the pulled source: no missing included images, undefined/duplicate
reference labels or undefined bibliography keys. Figure 11 SHA matches the accepted
image. No LaTeX compilation or exhaustive literature/number re-audit was performed.
User wants final-supervisor readiness, not an unrequested broad rewrite. Next:
agree accessible early terminology and remaining small corrections; user applies.

### Ongoing writing preference from Shane's C014

Prefer concrete findings and physical explanations. Avoid stock “framework / organise
/ modify its expression” summaries, repeated result–compatibility–generic disclaimer
paragraph endings, and qualifications explaining what the reader already sees in
reported percentages. State a necessary limitation once where it affects interpretation,
using the actual missing measurement/design rather than a generic causality warning.
Read whole paragraphs before adding sentences to avoid repetition. These preferences
apply to future agent suggestions as well as manuscript review; they are not an
instruction to remove precise units, selections, sign conventions or uncertainty.

## Shane review awareness, 2026-11-30

Requested main-paper pull bbc45f0 -> 683df98 (main, clean). Export
2026-11-30T02-03-00Z: 22 open threads/3 tracked changes, including 15 Shane
threads (one positive note), six older Chris threads and one Reg thread.
All Shane anchors located in current source: 13 unique after whitespace
normalisation; generic C009/C011 anchors located using section/line context.
No manuscript edits or review-folder moves.

Storage structure approved and implemented on 2026-11-30:
reviews/overleaf-comments/{main-paper,supplement}/<original UTC export timestamp>/.
The 17 and 30 November main-paper exports are now sibling review rounds; the
newer export is no longer nested inside the older one. All seven export files
and two existing Finder metadata files were preserved byte-for-byte (SHA256
comparison before/after). Empty obsolete wrapper directories were removed.
See [review index](../reviews/README.md) for source references and future imports.
Original exports remain Git-ignored; this checklist retains dispositions.
Short IDs vary across exports: identify round plus ID, and use stable thread IDs
across rounds. Disappearing threads are not automatically resolved.

| Round | ID | Stable thread | Proposed response (not implemented) |
|---|---|---|---|
| 2026-11-30T02-03-00Z | C001 | 6b0cc27c9c6f127b4c000001 | Make tilt the subject of regional variability and environmental associations. |
| 2026-11-30T02-03-00Z | C002 | 6b0cc2b2a44c635aee000001 | Explain regional-climatology motivation and scientific gap. |
| 2026-11-30T02-03-00Z | C003 | 6b0cc2cd727f1c5be9000001 | Explain estimator in plain terms before/instead of Delta name in abstract. |
| 2026-11-30T02-03-00Z | C004 | 6b0cc4235b33494a9a000001 | Remove redundant abstract closing limitation; keep necessary scope in discussion. |
| 2026-11-30T02-03-00Z | C005 | 6b0cc4b420d9722529000001 | Replace velocity-defined population jargon with a specific regional tilt question. |
| 2026-11-30T02-03-00Z | C006 | 6b0cc4d1f06819355a000001 | Remove internal ESP-paper note; preserve scientific citations. |
| 2026-11-30T02-03-00Z | C007 | 6b0cc5bc208b9e0798000001 | Explain velocity-based centres describe rotating flow and provide geometry/rotation at depth; avoid claiming exclusivity. |
| 2026-11-30T02-03-00Z | C008 | 6b0cc645d959ed3815000001 | Delete calendar-year/26-complete-years clarification; retain exact dates. |
| 2026-11-30T02-03-00Z | C009 | 6b0cc6860454524722000001 | Avoid undefined population in Model; rephrase/delete or move scope qualification. |
| 2026-11-30T02-03-00Z | C010 | 6b0cc71426ad143046000001 | Fix unmatched parenthesis; remove Overleaf editor URL from publication prose. |
| 2026-11-30T02-03-00Z | C011 | 6b0cc92a3f923513dc000001 | Positive feedback; no requested change. |
| 2026-11-30T02-03-00Z | C012 | 6b0cc9bb87720716c1000001 | Depth criteria select targeted subsets without changing magnitude-defined PV classes. |
| 2026-11-30T02-03-00Z | C013 | 6b0cca3d7f74a30fb1000001 | Explain whole-eddy bootstrap resampling with replacement, repeated 5,000 times, preserving qualifying days together. |
| 2026-11-30T02-03-00Z | C014 | 6b0ccad18b0d31313b000001 | Reduce repetitive defensive contrast clauses; integrate necessary scope limits directly. |
| 2026-11-30T02-03-00Z | C017 | 6b0cd318e016ca6071000001 | Replace stilted interpretation sentence with direct language. |

Reg C016 prompted the completed 2026-11-30 zonal-shear experiment. The user accepted
the layer-mean figure; manuscript verification and remaining corrections are
tracked at the top of this checklist. AE/CE behaviour differs and beta causation
is not established. This is separate from Shane editorial feedback; original
exports remain unchanged and live thread resolution is unverified.
