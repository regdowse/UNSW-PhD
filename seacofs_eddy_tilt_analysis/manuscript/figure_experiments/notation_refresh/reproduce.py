"""Render the five approved label/palette updates without rebuilding analysis caches.

Outputs and provenance go beside this script. --promote copies only the five PNGs
to manuscript/figures; text repositories and numerical topic outputs stay untouched.
"""
from datetime import datetime, timezone
from pathlib import Path
import argparse
import gc
import json
import shutil
import subprocess
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for folder in ['pv', 'census', 'pv_dominance', 'controls']:
    sys.path.insert(0, str(ROOT / folder))
import pv
import pv_plots
import census
import dominance
import dominance_plots
import controls
import control_tools as ct

NAMES = ['pv_measurement_demo', 'beta_dom_map', 'topo_plan_ratio',
         'plan_back_flow', 'env_tilt_control']


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--promote', action='store_true')
    args = parser.parse_args()
    output = HERE / 'outputs'
    output.mkdir(parents=True, exist_ok=True)
    # Protect all numerical outputs, manuscript source/assets and unrelated PNGs.
    protected = [p for topic in ['pv', 'pv_dominance', 'controls', 'background']
                 for p in (ROOT / topic / 'outputs').glob('*') if p.is_file()]
    protected += [p for p in (ROOT / 'text').rglob('*')
                  if p.is_file() and '.git' not in p.parts]
    protected += [p for p in (ROOT / 'figures').glob('*.png') if p.stem not in NAMES]
    before = {str(p): pv.identity(p)['sha256'] for p in protected}
    previous = {name: pv.identity(ROOT / 'figures' / f'{name}.png') for name in NAMES}
    inputs = []

    pvc = pv.load_config(ROOT / 'pv/pv.json')
    product = pv.load_product(pvc)  # validates saved cache and input identities
    pv.validate(product)
    surface = pd.read_parquet(pvc['inputs']['surface'])
    pv.check_keys(surface)
    if not surface[pv.KEYS].equals(product[pv.KEYS]):
        raise ValueError('PV keys/order differ from the current source')
    grid = pv.load_grid(pvc['inputs']['grid'])
    inputs += [Path(pvc['inputs']['surface']), Path(pvc['inputs']['grid']),
               Path(pvc['product_dir']) / 'surface_pv.parquet',
               Path(pvc['product_dir']) / 'manifest.json']

    # Figure 3: same examples and local-field rendering as pv.run.
    requested = pd.DataFrame(pvc['figure']['examples'])
    selected = requested.merge(surface, on=pv.KEYS, validate='one_to_one').merge(
        product, on=pv.KEYS, validate='one_to_one')
    assert len(selected) == len(requested)
    vertical = pd.read_parquet(pvc['inputs']['vertical'])
    inputs.append(Path(pvc['inputs']['vertical']))
    f = pvc['figure']
    with plt.rc_context(matplotlib.rcParamsDefault):
        fig, axes, references = pv_plots.plot_gradient_examples(
            selected, grid, vertical=vertical, figsize=f['size_inches'],
            vert_lim=f['profile_depth_limit_m'], min_pad_km=f['min_pad_km'], pad_rc=f['pad_rc'],
            max_local_arrows=f['max_local_arrows'], reference_percentile=f['reference_percentile'],
            local_arrow_length_inches=f['local_arrow_length_inches'],
            net_arrow_fraction=f['net_arrow_fraction'], xq=f['quiver_key_position'][0],
            yq=f['quiver_key_position'][1], title=False, quiv_clr='magenta')
        for ax, label in zip(axes, ['a)', 'b)']):
            ax.text(-.06, 1.05, label, transform=ax.transAxes, ha='left', va='top',
                    fontsize=12, fontweight='bold')
        saved = pd.read_csv(ROOT / 'pv/outputs/examples.csv')
        assert selected[pv.KEYS].equals(saved[pv.KEYS])
        np.testing.assert_allclose(selected.PV_grad_mag, saved.PV_grad_mag, rtol=1e-12, atol=0)
        np.testing.assert_allclose(references, saved.local_arrow_reference, rtol=1e-12, atol=0)
        fig.savefig(output / 'pv_measurement_demo.png', dpi=f['dpi'], bbox_inches='tight')
        plt.close(fig)
    del vertical, axes

    # Figures 8/9: use validated existing inputs and the original preparation.
    dc = dominance.load_config(ROOT / 'pv_dominance/dominance.json')
    cc = census.load_config(dc['census_config'])
    tilt = pd.read_parquet(cc['inputs']['tilt'])
    inputs.append(Path(cc['inputs']['tilt']))
    data = dominance.prepare(surface, tilt, product, dc)
    inventory, _ = dominance.tables(data, dc)
    pd.testing.assert_frame_equal(inventory, pd.read_csv(ROOT / 'pv_dominance/outputs/regime_counts.csv'),
                                  check_dtype=False, rtol=1e-12, atol=1e-12)
    settings = dict(dc['plot'], dominance_factor=dc['dominance_factor'])
    with plt.rc_context(matplotlib.rcParamsDefault):
        fig = dominance_plots.plot_map(data, grid, settings)
        fig.savefig(output / 'beta_dom_map.png', dpi=dc['plot']['dpi'], bbox_inches='tight')
        plt.close(fig)
    with plt.rc_context(matplotlib.rcParamsDefault), plt.style.context('seaborn-v0_8-whitegrid'):
        fig = dominance_plots.plot_distribution(data, grid, settings)
        fig.savefig(output / 'topo_plan_ratio.png', dpi=dc['plot']['dpi'], bbox_inches='tight')
        plt.close(fig)

    # Figure 16: redraw saved bin summaries; no structural analysis or bootstrap.
    ec = controls.load_config(ROOT / 'controls/controls.json')
    bins_path = ROOT / 'controls/outputs/environment_bins.csv'
    saved_bins = pd.read_csv(bins_path)
    actual_fits = controls.fit_table(saved_bins)
    pd.testing.assert_frame_equal(actual_fits, pd.read_csv(ROOT / 'controls/outputs/environment_fits.csv'),
                                  check_dtype=False, rtol=1e-10, atol=1e-12)
    inputs += [bins_path, ROOT / 'controls/outputs/environment_fits.csv']
    plot = ec['plot']
    with plt.rc_context(matplotlib.rcParamsDefault):
        ct.style()
        fig, axs = plt.subplots(2, 3, figsize=plot['figure16_size_inches'], layout='constrained')
        for row, outcome in enumerate(['TiltDis', 'tilt_over_surface_Rc']):
            for ax, metric in zip(axs[row], ['lat', 'beta', 'log10_PV_grad_mag']):
                table = saved_bins[saved_bins.outcome.eq(outcome) & saved_bins.metric.eq(metric)]
                ct.environment_panel(ax, table, metric)
                ax.set_ylim(plot['figure16_raw_ylim'] if row == 0 else plot['figure16_normalised_ylim'])
            axs[row, 0].set_ylabel('Tilt distance (km)' if row == 0 else 'Tilt distance / surface $R_c$')
        for ax, label in zip(axs.flat, ['a)', 'b)', 'c)', 'd)', 'e)', 'f)']):
            ax.text(-.1, 1.09, label, transform=ax.transAxes, ha='left', va='top',
                    fontsize=11, fontweight='bold')
        fig.savefig(output / 'env_tilt_control.png', dpi=plot['dpi'], bbox_inches='tight')
        plt.close(fig)

    # Figure 11: use the maintained accepted layer-mean renderer and frozen evidence.
    del data, product, surface, grid, selected, tilt, fig, axs
    gc.collect()
    experiment = ROOT / 'figure_experiments/zonal_shear_tilt'
    subprocess.run([sys.executable, '-B', str(experiment / 'reproduce.py'), '--verify-statistics'], check=True)
    shutil.copy2(experiment / 'outputs/figure11_layer_mean.png', output / 'plan_back_flow.png')
    inputs += list((experiment / 'evidence').glob('*')) + [experiment / 'settings.json']
    assert before == {p: pv.identity(p)['sha256'] for p in before}, 'Protected files changed'

    if args.promote:
        for name in NAMES:
            shutil.copy2(output / f'{name}.png', ROOT / 'figures' / f'{name}.png')
    code = [Path(__file__), Path(pv_plots.__file__), Path(dominance_plots.__file__),
            Path(ct.__file__), experiment / 'experiment.py', experiment / 'reproduce.py']
    manifest = dict(created_utc=datetime.now(timezone.utc).isoformat(),
                    note='Labels/palette only; numerical summaries and text repositories unchanged.',
                    promoted=args.promote, previous_figures=previous,
                    inputs=[pv.identity(p) for p in inputs], code=[pv.identity(p) for p in code],
                    settings={topic: pv.identity(ROOT / path) for topic, path in
                              [('pv', 'pv/pv.json'), ('dominance', 'pv_dominance/dominance.json'),
                               ('controls', 'controls/controls.json')]},
                    outputs=[pv.identity(output / f'{name}.png') for name in NAMES],
                    versions=dict(numpy=np.__version__, pandas=pd.__version__, matplotlib=matplotlib.__version__),
                    protected_files=len(before), protected_files_unchanged=True)
    (output / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print('Refreshed:', ', '.join(NAMES), flush=True)
    print('Examples, dominance counts, control fits, Figure 11 statistics and protected files verified.', flush=True)


if __name__ == '__main__':
    main()
