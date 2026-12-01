"""Experimental Figures 10/12: maps above roses; automatic angular bins per polarity.

Writes only to this experiment's outputs/. No standard figure or text edits.
"""
from datetime import datetime, timezone
from pathlib import Path
import gc
import json
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for folder in ['pv', 'census', 'pv_dominance']:
    sys.path.insert(0, str(ROOT / folder))
import pv
import census
import census_plots as cp
import dominance as dom
import population_plots


# The accepted figure generator lives with the standard dominance workflow.
count_rose = population_plots.count_rose
radial_limits = population_plots.radial_limits


def render(sample, grid, config, options, kind, stem):
    with plt.rc_context(matplotlib.rcParamsDefault), plt.style.context(options['style']):
        fig, audit = population_plots.population_figure(sample, grid, config, options, kind)
        output = HERE / 'outputs'
        fig.savefig(output / f'{stem}.png', dpi=options['dpi'], bbox_inches='tight')
        fig.savefig(output / f'{stem}_preview.png', dpi=options['preview_dpi'], bbox_inches='tight')
        plt.close(fig)
    return audit


def regional_audit(data, config, census_config, grid, output):
    """Inspect existing Figure 6/7 bins without changing them or rendering either."""
    rows = []
    for kind in ['tilt', 'pv']:
        selection = data[data.direction_valid] if kind == 'tilt' else data[
            data.valid_pv_direction & np.isfinite(data.log_PV_grad_mag)]
        for (cyc, region), sample in selection.groupby(['Cyc', 'Region']):
            if kind == 'tilt':
                directions = sample.TiltDir + census_config['plot']['figure6_display_rotation_deg']
                magnitudes = sample.TiltDis
                edges = [0, 10, 20, 30, 40, np.inf]
            else:
                directions = sample.PV_grad_theta + np.degrees(grid.angle)
                magnitudes = sample.log_PV_grad_mag
                e = config['plot']['pv_log_magnitude_edges']
                edges = [-np.inf] + e[1:-1] + [np.inf]
            counts, _, width = cp.windrose_counts(directions, magnitudes, mag_bins=edges)
            assert counts.sum() == len(sample)
            rows.append(dict(figure=6 if kind == 'tilt' else 7, Cyc=cyc, Region=region,
                             eddy_days=len(sample), eddies=sample.Eddy.nunique(),
                             bin_width_deg=np.rad2deg(width), peak_count=counts.sum(axis=0).max(),
                             peak_percent=counts.sum(axis=0).max()*100/len(sample),
                             offshore_peak_normalised=(kind == 'pv' and region not in ['S1', 'S2'])))
    pd.DataFrame(rows).to_csv(output / 'regional_rose_audit.csv', index=False)


def main():
    options = json.loads((HERE / 'settings.json').read_text())
    assert options['angular_binning'] == 'automatic_per_polarity'
    assert options['radial_unit'] == 'eddy_day_count'
    output = HERE / 'outputs'
    output.mkdir(parents=True, exist_ok=True)
    protected = list((ROOT / 'figures').glob('*.png'))
    protected += [p for topic in ['census', 'pv', 'pv_dominance']
                  for p in (ROOT / topic / 'outputs').glob('*') if p.is_file()]
    protected += [p for p in (ROOT / 'text').rglob('*') if p.is_file() and '.git' not in p.parts]
    before = {str(p): pv.identity(p)['sha256'] for p in protected}
    config = dom.load_config(HERE / options['dominance_config'])
    pvc = pv.load_config(config['pv_config'])
    cc = census.load_config(config['census_config'])
    product = pv.load_product(pvc)
    pv.validate(product)
    source = pd.read_parquet(pvc['inputs']['surface'])
    tilt = pd.read_parquet(cc['inputs']['tilt'])
    grid = pv.load_grid(pvc['inputs']['grid'])
    data = dom.prepare(source, tilt, product, config)
    counts = {}
    samples = {}
    for kind, target, expected in [('planetary', 'deep_planetary', {'AE': 4449, 'CE': 1874}),
                                    ('topographic', 'shallow_topographic', {'AE': 5574, 'CE': 8855})]:
        sample = data[data.direction_valid & data.target_population.eq(target)].copy()
        assert sample.groupby('Cyc').size().to_dict() == expected
        samples[kind] = sample
        counts[kind] = {cyc: len(sample[sample.Cyc.eq(cyc)]) for cyc in expected}
    del source, tilt, product, data
    gc.collect()
    audit = []
    for kind, figure in [('planetary', 10), ('topographic', 12)]:
        stem = f'figure{figure}_2x2_current_units'
        result = render(samples[kind], grid, config, options, kind, stem)
        audit.extend(dict(figure=figure, variant='counts_tight_original_tags', **row) for row in result)
        print('Saved', stem, flush=True)
        gc.collect()
    pd.DataFrame(audit).to_csv(output / 'rose_audit.csv', index=False)
    assert before == {p: pv.identity(p)['sha256'] for p in before}, 'Protected figures or outputs changed'
    manifest = dict(created_utc=datetime.now(timezone.utc).isoformat(), settings=options,
                    code=pv.identity(__file__), plotting_code=pv.identity(population_plots.__file__), protected_files=len(before), protected_files_unchanged=True,
                    inputs=dict(pv_manifest=pv.identity(Path(pvc['product_dir']) / 'manifest.json'),
                                surface=pv.identity(pvc['inputs']['surface']),
                                tilt=pv.identity(cc['inputs']['tilt']), grid=pv.identity(pvc['inputs']['grid'])),
                    samples=counts, angular_binning='Sample-size-based selector applied separately to each polarity in both figures',
                    outputs=[pv.identity(output / f'figure{figure}_2x2_current_units{suffix}.png')
                             for figure in [10, 12] for suffix in ['', '_preview']],
                    versions=dict(numpy=np.__version__, pandas=pd.__version__, matplotlib=matplotlib.__version__))
    (output / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print('All rose counts conserved; independent limits cover every bar; canonical files unchanged.', flush=True)


if __name__ == '__main__':
    main()
