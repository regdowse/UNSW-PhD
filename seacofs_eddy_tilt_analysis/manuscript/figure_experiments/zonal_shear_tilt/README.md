# Figure 11: zonal velocity contrast and tilt

Accepted figure: 0–200 minus 200–500 m zonal flow, paired with signed zonal tilt.
User-approved palette update (2026-12-01): panel b uses purple `#762A83` for
negative contrast, pure white at zero and teal `#018571` for positive contrast.
The original symmetric 98th-absolute-percentile limits and point transparency
remain unchanged. This intentionally changes the PNG hash relative to the
historical accepted image in `evidence/provenance.json`; preserve that evidence.
The approved tighter layout attaches panel b's colour bar to the map edge and
packs panel c closer with map aspect unchanged (`experiment.compact_figure`).
The portable and layer-mean renderers both apply it after setting final labels.
Scientific rationale, result and manuscript status are maintained in the
[experiment register](../../context/workflow/experiments.md#zonal-shear-and-shared-eastward-tilt-figure-11).
Original tests and settings are preserved here, including the surface comparison.

## Reproduce the accepted figure

From `manuscript/`, using an environment with NumPy, pandas, Matplotlib, netCDF4
and pyarrow (the local `/home/z5297792/myenv310/bin/python` has these):

```bash
MPLCONFIGDIR=/tmp/seacofs-manuscript-mpl /home/z5297792/myenv310/bin/python -B figure_experiments/zonal_shear_tilt/reproduce.py --verify-statistics
```

Output: `outputs/figure11_layer_mean.png`, plus a reproduction manifest. No
canonical figure, topic output or text repository is modified. A separately approved
promotion copies the PNG to `figures/plan_back_flow.png`; do not automatically copy
it to the text repository. This renderer reproduces the historical p=1 evidence.
Run `background/background.py` to regenerate the current Figure 11 and both
contrast summaries from the active tilt table using the same accepted layout.

The renderer uses tracked `evidence/` and the source run's reference-grid NetCDF,
whose path and SHA256 are recorded in `evidence/provenance.json`. On another machine
provide the identical file via `--grid /path/to/outer_avg_01461.nc`. The full archive,
PV cache and earlier ignored experiment artifacts are not needed for this route.
The grid is not bundled. Missing external inputs must not be fabricated.

Check numerical reproduction without the grid or rendering:

```bash
MPLCONFIGDIR=/tmp/seacofs-manuscript-mpl /home/z5297792/myenv310/bin/python -B figure_experiments/zonal_shear_tilt/reproduce.py --verify-statistics --check-only
MPLCONFIGDIR=/tmp/seacofs-manuscript-mpl /home/z5297792/myenv310/bin/python -B figure_experiments/zonal_shear_tilt/verify.py -v
```

`evidence/members.csv.gz` is the 6,323-row selected 91-day cohort, retaining source
row order and round-trip float precision. It includes keys, centres, tilt, saved
layer velocities and original contrast. Small CSVs preserve layer summaries,
both binned analyses and sample summaries. These are frozen derived evidence from
the 2026-11-17 background run and 2026-11-30 experiment; they are not a new independent
background calculation. Hashes and source/run identities are in provenance.json.
Do not overwrite snapshots when changing an experiment: use a new version and
record the changed inputs/definitions. Accepted figure SHA256 is recorded there.

## Recalculate from background outputs

`experiment.py` computes the original surface-contrast experiment from saved
`background/outputs/`; `sensitivity.py` checks the layer-mean alternative with the
same sample, bin edges, seeds and track draws. `render_layer_figure.py` preserves
the original local promotion path and its preservation checks. These original
scripts expect prior local figures/manifests; `reproduce.py` is the portable path.

For a full staged rerun, first supply/regenerate the independent background and PV
products using topic instructions and configurations; regenerate topic outputs with
`background/background.py` (which emits the old figure), then run, in order:

```bash
/home/z5297792/myenv310/bin/python -B figure_experiments/zonal_shear_tilt/experiment.py
/home/z5297792/myenv310/bin/python -B figure_experiments/zonal_shear_tilt/sensitivity.py
/home/z5297792/myenv310/bin/python -B figure_experiments/zonal_shear_tilt/render_layer_figure.py
```

Full archive rebuild is expensive and requires compute-node scheduling; it is not
necessary merely to reproduce this plot. After a source-data refresh, reassess
population membership and provenance before replacing evidence or manuscript numbers.
Source snapshot IDs are not guaranteed stable across dataset regeneration.

## Handoff validation (2026-12-01)

Both saved statistical comparisons reproduced at 1e-12 tolerance. A clean temporary
tree with only the needed modules/settings/evidence and the external grid regenerated
the accepted PNG byte-for-byte; no earlier ignored artifacts were supplied. All
three scientific checks passed, as did the 51 maintained manuscript tests. This is
saved-evidence reproduction, not a new calculation from the raw model archive.

The 2026-11-30 manuscript latexdiff is a local ignored review artifact under
`context/revision/outputs/zonal-shear-review-20261130/`; it compares against paper
`683df98`. It is historical, not a diff against current Overleaf.
