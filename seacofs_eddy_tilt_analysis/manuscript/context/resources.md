# Resources

Updated 2026-12-04 (Australia/Sydney). Both text repositories were fast-forward
pulled on request today and are clean on `main`. The new text and assets have not
yet received a scientific/content review. Older pipeline identities are dated evidence, not a fresh remote check
or proof of the dataset-producing revision. Update when a review baseline changes.

## Text and code repositories

| Resource | Repository / entry point | Checked `main` revision |
|---|---|---|
| Main paper | [Tilting-of-Mesoscale-Ocean-Eddies-in-The-Tasman-Sea](https://github.com/regdowse/Tilting-of-Mesoscale-Ocean-Eddies-in-The-Tasman-Sea), `agujournaltemplate.tex` | `84d27eef4987ac9531cd855f04ae56b6cea281f5` (pulled 2026-12-04) |
| Supplementary manuscript | [seacofs_eddy_dataset_modular](https://github.com/regdowse/seacofs_eddy_dataset_modular), `main.tex`, `references.bib`, `Figures/` | `af285e3c1f492208a3848e951891ca37a44b88f4` (pulled 2026-12-04) |
| Dataset pipeline | [ocean-eddy-pipeline](https://github.com/regdowse/ocean-eddy-pipeline), `README.md`, `config/local.yaml`, `src/seacofs_eddy_dataset/` | `f95e42b33a8e30318f119a8bff74f041c1a2a780` |
| Local analysis/workspace | [UNSW-PhD](https://github.com/regdowse/UNSW-PhD), `seacofs_eddy_tilt_analysis/manuscript/` | `d8b0cd7` before the 2026-12-04 context update; later context changes are separate |

Local workspace: `/home/z5297792/UNSW-PhD`.

- [Manuscript analysis](..): `/home/z5297792/UNSW-PhD/seacofs_eddy_tilt_analysis/manuscript/`.
- Maintained public-pipeline checkout: `/home/z5297792/ocean-eddy-pipeline/`, previously
  checked at `f95e42b33a8e30318f119a8bff74f041c1a2a780` (historical review, not
  revalidated in this handoff). Configuration:
  `/home/z5297792/ocean-eddy-pipeline/config/local.yaml`.
- The old workspace pipeline folder `UNSW-PhD/seacofs_eddy_dataset_modular/` was
  removed on 2026-11-26. Legacy-required functions are frozen under
  `seacofs_eddy_tilt_analysis/legacy_analysis/legacy_seacofs_eddy_dataset_modular_functions/`.
  Its README records provenance. It is a reference for legacy workflows, not a
  runtime dependency of independent manuscript code.
- Main-paper editing checkout: `manuscript/text/main-paper/`.
- Supplementary-text editing checkout: `manuscript/text/supplement/`.
  These are independent Git repositories. Main paper is clean on `main` at
  `84d27eef4987ac9531cd855f04ae56b6cea281f5`, fetched/fast-forwarded on user request
  2026-12-04 from `38d1bb7`; supplement is clean on `main` at
  `af285e3c1f492208a3848e951891ca37a44b88f4`, fast-forwarded the same day from
  `04a2301`.
  Both are read-only references. Later Overleaf edits are not assumed synchronised.
  Figure 11 image and prior numerical/wording corrections were verified at
  `38d1bb7`. The latest pull changes main-paper text, bibliography and figure
  assets, and supplementary `main.tex`; content verification against prior
  suggestions and analysis remains pending. See the revision checklist.
  `manuscript/text/` is ignored by the
  enclosing analysis repository. Both live on shared storage. Never keep the
  sole editing checkout in node-local `/tmp`.

Review branches: [paper](https://github.com/regdowse/Tilting-of-Mesoscale-Ocean-Eddies-in-The-Tasman-Sea/tree/revision/analysis-refresh-2026-11-17),
[supplement](https://github.com/regdowse/seacofs_eddy_dataset_modular/tree/revision/analysis-refresh-2026-11-17).
See the [checklist](revision/checklist.md) for publication status and commit IDs.
Compiled review PDFs and validation records belong in `context/revision/outputs/`
(ignored). Paper compilation uses XeLaTeX; the supplement uses pdfLaTeX,
with Katana module `texlive/20220321`. The isolated Figure 11 review build supplies
a review-local fontconfig file pointing to TeX's OpenType directory for STIX fonts;
do not assume a global account font configuration exists.

The supplementary **text repository** shares its name with the removed old
workspace pipeline folder. Always distinguish text, frozen legacy subset and
maintained upstream pipeline.
Current remote HEAD alone is insufficient to establish historical producing code.

### Producing-stack evidence checked during review

The user confirmed `/home/z5297792/elliptical_streamfunction_parametrisation` was
the intended ESP dependency. The current public-checkout configuration points there.
More directly, `/home/z5297792/ocean-eddy-pipeline/seacofs_eddy.o9801291` records both
`doppio` and `out_core_param_fit` loading from that directory's `functions.py`;
the job reports exit status 0. The PBS script prepends the checkout's `src/` and
checks both imported function paths before running the pipeline.

A separate read-only import-path check resolves both functions to the same file.
Current config SHA-256: `678bdb34df2f478503310c2fbb55698bf566617a302c5d70ee68ce8e3fd98efe`.
Job-log SHA-256: `59db69e8ed3fb228df7baa47d079e392dcb242ec5ea25d2d594e1f9afbede72b`.

The ESP file's current SHA-256 is `1c6b574f1084e9ee4eadfd01553464ff6fc5ae514e60180e7e804d09f212da9d`;
Git blob SHA `2c75ec9466c43e2c277aafedab60a9b5d14470a7` matches
[published ESP v1.1](https://github.com/regdowse/elliptical_streamfunction_parametrisation/tree/v1.1).
The public pipeline README names release 0.1.1 and ESP v1.1.

Nineteen shared Python files match the older workspace copy byte-for-byte.
Differences include the ESP loader (`esp_root` versus `esp_zonodo`), config,
package/release metadata, README and runner notebook. The environment also contains
stale editable-package metadata pointing at an older MRes path; that metadata is
not proof the job imported the older code, since the PBS script controls `PYTHONPATH`.

The processed Parquet has no embedded producing commit/config record. The log
establishes the dependency path, not a complete historical source/config hash.
Use this evidence with that limitation; do not assert undocumented historical
identities. Versioned current code/settings are sufficient to audit the described
operations, while any final provenance statement should retain the qualification.

## Analysis and writing evidence

Most entries below are standard topic workflows with notebook, JSON settings,
Python code and an `outputs/` folder containing numerical tables,
`report.md` and a provenance manifest. Final PNG figures are centralised in
`manuscript/figures/` (Git-ignored); topic runs no longer export figure PDFs.
Manuscript/latexdiff PDFs and the text repositories retain their separate locations.

| Figures | Topic | Writing report |
|---|---|---|
| 2 | [Surface PV](../pv/) | [report](../pv/outputs/report.md) |
| 3 | [Tilt method](../tilt_method/) | [report](../tilt_method/outputs/report.md) |
| 4–6 | [Census](../census/) | [report](../census/outputs/report.md) |
| 7–10, 12 | [PV dominance](../pv_dominance/) | [report](../pv_dominance/outputs/report.md) |
| 11 | [Layer-mean experiment](../figure_experiments/zonal_shear_tilt/README.md), using [background](../background/) outputs | [tracked evidence](../figure_experiments/zonal_shear_tilt/evidence/) and [interpretation](workflow/experiments.md#zonal-shear-and-shared-eastward-tilt-figure-11) |
| 13–16 | [Controls](../controls/) | [report](../controls/outputs/report.md) |
| 17 | [Composites](../composites/) | [report](../composites/outputs/report.md) |

Figure numbers above identify the analysis workflows and original paper. The
revision introduces Delta before PV, swapping their automatic paper numbers
(Delta becomes Figure 2; PV becomes Figure 3). Stable figure labels and filenames
are unchanged; Figures 4–17 retain their sequence.

The seven notebooks were refreshed on 2026-11-17 after the source dataset update.
The output manifests record source/config/code hashes and run revisions; those
identities, not the current workspace HEAD alone, establish what each run used.
Outputs are Git-ignored local artifacts. Figures 1 and the extra post-composite
figure were excluded from recreation as agreed.

Figure 11 has a later accepted experiment override; the original background
report describes the earlier surface-contrast figure. Reproduce the accepted PNG
with `figure_experiments/zonal_shear_tilt/reproduce.py`. Trackable source/settings,
checks and a small frozen derived snapshot now accompany the experiment. Full
source datasets and the reference grid remain external. See the experiment README.

Source dataset: `/srv/scratch/z5297792/SEACOFS_26yr_eddy_dataset_modular/`;
processed surface table, saved tilt and confirmed profiles are configured in the
topic JSON files. Independent derived products:

- PV: `/srv/scratch/z5297792/eddy_tilt_manuscript/surface_pv/surface_fit_v1/`.
- Background: `/srv/scratch/z5297792/eddy_tilt_manuscript/background_flow/monthly_v1/`.
- Model archive: `/srv/scratch/z3533156/26year_BRAN2020/`.

Exploratory Delta weighting evaluation (2026-12-04): source/settings/products are
entirely in `/srv/scratch/z5297792/eddy_tilt_methods/delta_weighting/` for now.
Candidate run `runs/2026-12-04_112554_full_p05/` contains the full p=0.5 tilt table,
paired diagnostics/report and provenance. Baseline is the verified local published
p=1 table, used directly. See the [evaluation record](workflow/delta_weighting_evaluation.md)
for status and limits; no production or manuscript method change is accepted.

## Supervisor feedback and backups

Review exports are grouped by manuscript and UTC export timestamp; see the
[review index](reviews/README.md). The latest main-paper export is
[2026-11-30T02-03-00Z](reviews/overleaf-comments/main-paper/2026-11-30T02-03-00Z/comments-2026-11-30.md),
reviewed against main-paper commit `683df98`. It contains 22 open threads and
three tracked changes, including 15 comments from Shane. Proposed responses
are recorded in the revision checklist. That feedback review did not edit the
manuscript; the user subsequently implemented Figure 11 changes in `47ea804`.

Original export: [2026-11-17T02-58-08Z](reviews/overleaf-comments/main-paper/2026-11-17T02-58-08Z/).
Its Markdown and `comments.json` contain 14 open threads and eight tracked
changes; the export reports zero stale anchors. All 14 selected passages were
verified to occur exactly once in the checked paper source. The eight tracked
suggestions are reflected in current source wording and accepted by the user for
the revision; their Overleaf review state is not recoverable from plain Git text.
Retain the original export files unchanged; track
decisions separately in [revision/checklist.md](revision/checklist.md).

The user reports saving the Overleaf version to GitHub and downloading the original
source ZIP. The checked paper revision above is a recovery reference; its alignment
with the feedback export and downloaded ZIP remains to be verified. The ZIP has
not been located in `context/`; see [backups status](backups/README.md).

### Pipeline archive checked 2026-11-23

User-provided DOI 10.5281/zenodo.24272876 is the version-specific v0.1.0
archive (zip prefix regdowse-ocean-eddy-pipeline-ab41f9c). It documents ESP
v1.01, paths.esp_zonodo and /home/z5297792/ESP_zonodo. Current local pipeline
0.1.1 and SI describe ESP v1.1, paths.esp_root and the intended ESP checkout.
Archive checksum verified; 19 shared Python files are identical. Changes include
ESP adapter/config dependency selection, version metadata, README and runner
notebook. This is not an exact archived reproduction of the current dependency
setup. Publish the matching pipeline release before citing that DOI as v0.1.1.
The live local config still matches the previously recorded SHA256 and import
checks resolve both ESP functions to the intended checkout. README's statement
that the v0.1.1 dataset has not yet been generated is historical/stale relative
to the successful run log. Audit/metadata saved in revision/outputs. No pipeline
code/config or manuscript text was changed during this read-only review.

### Published eddy dataset, verified 2026-11-25

SEACOFS mesoscale eddy dataset for the East Australian Current region
(1994–2019), version 1.0.0: https://doi.org/10.5281/zenodo.24486070.
Zenodo API confirms submitted=true/state=done, publication date 2026-11-24,
CC BY 4.0, creator Dowse, Reg (ORCID 0009-0000-6856-3115). One uploaded ZIP:
seacofs_eddy_dataset_v1.0.0.zip, 672,582,360 bytes, server MD5
f5975036bc7ea4311541333633d02e6e. Size matches the prepared final package;
no download/content re-audit performed. Dataset is now published, superseding
earlier reserved-DOI/upload-pending notes. Main-paper Open Research statement
was updated by the user: checked main-paper `47ea804` cites the published dataset.
Earlier archive-pending instructions are historical.
