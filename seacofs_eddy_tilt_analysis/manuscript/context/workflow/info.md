Figure source map. Inline paths below are relative to `manuscript/`.
See [resources.md](../resources.md) for repository and current-output locations.

Numbering check against current paper `84d27ee` (2026-12-04): **Figure 2 is the
Delta schematic, Figure 3 the PV demonstration, Figure 13 combined structural
controls, Figure 14 ellipse alignment, Figure 15 environment and Figure 16
composites.** The topic labels below retain older numbering. Generators/filenames
identify the workflow; use the current paper order for edits and captions.
The p=0.5 impact comparison lives in scratch, not in canonical outputs; see the
Delta experiment record. `tilt_method/tilt_kernels.py` and configuration now
default to p=0.5, retaining explicit p=1. After candidate review Reg retained
Eddy 2191 / Day 7923; its canonical PNG/report and notebook are regenerated with
p=0.5 (3.4 km fit, 13.5 km projected extent). Paper asset upload/caption update
remain user-managed. Unselected candidate previews stay in scratch.

2026-12-01 approved label/palette refresh: current paper Figures 3, 8, 9, 11,
16 are reproduced together by `figure_experiments/notation_refresh/reproduce.py`;
see [analysis usage](README.md) for command, preservation checks and output manifest.
Figure 11b now uses purple–white–teal; the original Figure 11 evidence PNG hash
remains a historical reference. Standard topic helpers retain the label updates.

Current census workflow (Figures 4–6): `census/census.ipynb`, settings in `census/census.json`.
Generated figures, CSV tables and writing report: `census/outputs/`.
The paths below identify legacy source material.

Current surface-PV workflow (Figure 2 and fresh PV covariates): `pv/pv.ipynb`,
settings in `pv/pv.json`; figures, tables and writing report in `pv/outputs/`.

Current PV-dominance workflow (Figures 7–10/12): `pv_dominance/dominance.ipynb`,
settings in `pv_dominance/dominance.json`; outputs in `pv_dominance/outputs/`.
Accepted Figures 10/12 (2026-12-01): `population_plots.py::population_figure`,
called by the standard `dominance.py` run, settings `plot.population_figures`.
Maps above count roses; original panel identities, automatic angular bins,
independent radial limits, shared soft styling. Canonical PNGs promoted and exact
reproduction checked; text-repository upload remains pending.

Current controls workflow (Figures 13–16): `controls/controls.ipynb`, settings in
`controls/controls.json`; outputs in `controls/outputs/`.
Accepted structure-figure override (2026-12-01):
`figure_experiments/structure_twin_axes/render.py` produces
`figures/eddy_tilt_control_twin_axes.png` after manual promotion. This single
combined figure replaces `eddy_tilt_control.png` and `eddy_tilt_control_Rc.png`;
the old PNGs are archived under that experiment's `previous/separate_controls/`.
Ordinary controls generation still emits the old pair; integration is pending.
Manuscript numbering/asset implementation is unverified until a requested pull.

Current composites workflow (Figure 17): `composites/composites.ipynb`, settings in
`composites/composites.json`; outputs in `composites/outputs/`.

Current accepted Figure 11 (2026-11-30): layer-mean zonal contrast and signed tilt,
`figure_experiments/zonal_shear_tilt/reproduce.py`; settings/evidence beside it.
See that folder's README for numerical checks and rendering without ignored
intermediates. Background inputs still originate from `background/background.ipynb`
and `background/background.json`. The ordinary background run produces the previous
surface-contrast Figure 11 and can overwrite `figures/plan_back_flow.png`.
The accepted renderer writes to its own outputs/; canonical promotion is separate.
Do not rebuild the archive merely to reproduce the accepted figure.

Current tilt-method workflow (Figure 3): `tilt_method/tilt_method.ipynb`, settings in
`tilt_method/tilt_method.json`; outputs in `tilt_method/outputs/`. Fixed Eddy 2191,
Day 7923, matching the original manuscript example.

pv_measurement_demo.png FIG 2 '/home/z5297792/UNSW-PhD/seacofs_eddy_tilt_analysis/legacy_analysis/surface_pv_esp_gaussian'

delta_schematic.png FIG 3 '/home/z5297792/UNSW-PhD/seacofs_eddy_tilt_analysis/legacy_analysis/delta_tilt_method'

tilt_census.png FIG 4 '/home/z5297792/UNSW-PhD/seacofs_eddy_tilt_analysis/legacy_analysis/census'

tilt_dir_census.png FIG 5 '/home/z5297792/UNSW-PhD/seacofs_eddy_tilt_analysis/legacy_analysis/census'

sectioned_rose.png FIG 6 '/home/z5297792/UNSW-PhD/seacofs_eddy_tilt_analysis/legacy_analysis'

pv_gradient_rose.png FIG 7 '/home/z5297792/UNSW-PhD/seacofs_eddy_tilt_analysis/legacy_analysis'

beta_dom_map.png FIG 8 '/home/z5297792/UNSW-PhD/seacofs_eddy_tilt_analysis/legacy_analysis'

topo_plan_ratio.png FIG 9 '/home/z5297792/UNSW-PhD/seacofs_eddy_tilt_analysis/legacy_analysis/plan_topo_dom_eddies'

plan_dom_rose.png FIG 10 '/home/z5297792/UNSW-PhD/seacofs_eddy_tilt_analysis/legacy_analysis/plan_topo_dom_eddies'

plan_back_flow.png FIG 11 '/home/z5297792/UNSW-PhD/seacofs_eddy_tilt_analysis/legacy_analysis/beta_effect_background_flow'

topo_dom_dtheta.png FIG 12 '/home/z5297792/UNSW-PhD/seacofs_eddy_tilt_analysis/legacy_analysis/plan_topo_dom_eddies'

eddy_tilt_control.png FIG 13 '/home/z5297792/UNSW-PhD/seacofs_eddy_tilt_analysis/legacy_analysis/eddy_env_tilt_controls

eddy_tilt_control_Rc.png FIG 14 '/home/z5297792/UNSW-PhD/seacofs_eddy_tilt_analysis/legacy_analysis/eddy_env_tilt_controls'

ellipse_tilt2.png FIG 15 '/home/z5297792/UNSW-PhD/seacofs_eddy_tilt_analysis/legacy_analysis/ellipse_tilt_analysis'

env_tilt_control.png FIG 16 '/home/z5297792/UNSW-PhD/seacofs_eddy_tilt_analysis/legacy_analysis/eddy_env_tilt_controls'

composites.png CURRENTLY FIG 17 '/home/z5297792/UNSW-PhD/seacofs_eddy_tilt_analysis/legacy_analysis/esp_population_composites'



