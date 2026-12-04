# Reproduction and handoff checks

Scope: manuscript analyses and review. Maintain after material changes; last checked
2026-12-01. Use this with the topic code/settings and experiment record.

## What is preserved

- Git: scientific source, settings, meaningful checks, context and selected small
  evidence snapshots. Source/version identity is not proof a calculation was run.
- Local ignored artifacts: most topic outputs, figure PNGs, review PDFs and original
  comment exports. A clone will not contain them; do not link to them as the only
  evidence for an accepted scientific change.
- External inputs: processed surface/tilt/vertical tables, grid and sigma depths,
  scratch PV/background products and the model archive. Exact paths are in topic
  settings/resources; these are not bundled by this handoff. Record which are
  required and fail clearly when unavailable. Do not rewrite committed HPC defaults
  for a different machine. Use an explicit local configuration instead.
- Evidence snapshots are selected derived outputs, not a replacement for external
  source datasets or a claim to archive the full producing environment. Preserve
  their hashes, source/run identities and the command used to recompute them.

## Environment and commands

Katana interpreter used for the Figure 11 checks:
`/home/z5297792/myenv310/bin/python` (Python 3.10; scientific packages in run manifests).
The shell's `python` may not exist; system `python3` may lack pandas. Use the
relevant environment. For headless work set `MPLBACKEND=Agg`; a writable
`MPLCONFIGDIR=/tmp/seacofs-manuscript-mpl` avoids home-cache permission warnings.

Run the maintained scientific checks from `manuscript/`:

```bash
MPLBACKEND=Agg MPLCONFIGDIR=/tmp/seacofs-manuscript-mpl /home/z5297792/myenv310/bin/python -B -m unittest discover -s tests -p 'test_*.py' -v
MPLCONFIGDIR=/tmp/seacofs-manuscript-mpl /home/z5297792/myenv310/bin/python -B figure_experiments/zonal_shear_tilt/verify.py -v
```

Some topic checks need external data or dependencies; distinguish a failed import
or unavailable data from a scientific invariant failure. Select focused checks for
ordinary changes; a global multi-year run is not routine verification. Validate
notebook JSON/cell syntax separately from real-data execution.

Figure 11 saved-evidence reproduction and independent recalculation are described
in its [README](../../figure_experiments/zonal_shear_tilt/README.md). Other topic
commands are in [analysis usage](README.md). Expensive archive jobs belong on
compute nodes; lightweight rendering may use the login node. Do not automatically
rebuild caches to read, review or regenerate a presentation from valid summaries.

Paper review compilation uses `module load texlive/20220321`, XeLaTeX/latexmk;
supplement uses pdfLaTeX. Review copies belong in ignored
`context/revision/outputs/`. TeX's OpenType font directory may need a review-local
fontconfig file for STIX. The 2026-11-30 Figure 11 latexdiff build script remains in
that dated local review folder; PDFs/build artifacts are not guaranteed in a clone.
Compile a review only when requested, without writing to `text/`.

## Completion record for a substantive analysis

Record the question and why it matters; output/predictor definitions and signs/units;
sample keys and exclusions; depth/time support; weighting, bins and resampling;
input/settings/code/environment identities; commands and computational requirements;
what ran and what passed; numerical evidence and limits; user decision and exact
manuscript status. Preserve source/config/checks for unselected substantive experiments.

When promoting an experimental figure, update the source map and document whether
the standard workflow reproduces it or can overwrite it. Promotion of a PNG alone
does not integrate the generator. Verify the copied image identity and preserve
the previous version. Never infer Overleaf updates from an analysis-folder copy.

## Test a handoff

The 2026-12-04 full p=0.5 analysis refresh is in scratch at
`/srv/scratch/z5297792/eddy_tilt_manuscript/refresh_runs/2026-12-04_165336_p05/`.
`build.pbs` and `execute_notebooks.py` record the job's commands and `myenv310`
environment. `check_manuscript_p05.py` records the numerical and archive checks.
`install_manuscript_p05.py` records the copy and packaging procedure. Read
`submission.json`, `validation.json` and `installation.json` for the input,
output and archive identities. Individual topics can be rerun from their tracked
notebooks or Python entry points with the adjacent JSON settings. Review the
recorded run before replacing outputs or rebuilding caches.

A new session, without the earlier chat, should be able to identify permissions,
current paper revision and pending corrections, the accepted Figure 11 source,
its scientific definitions and caveats, external prerequisites and reproduction
commands. Check those answers against files/code; do not ask an agent to guess.
On 2026-12-01, a clean temporary tree containing only the required source modules,
settings and tracked evidence (no earlier figures, topic outputs or experiment
manifests) reproduced both 5,000-draw analyses and the accepted Figure 11 PNG
**byte-for-byte**, using the external reference grid. All 51 manuscript scientific
checks and the three Figure 11 checks passed. Local verification details are in
`figure_experiments/zonal_shear_tilt/outputs/clean_tree_check.json` (ignored).
Source/JSON syntax, local Markdown links and ignore rules were also checked.
This does not claim an independent new-agent review, an archive rebuild or a test
on a machine without Katana data access. Library changes may alter PNG encoding;
validate numerical and visual agreement rather than assuming byte identity forever.
