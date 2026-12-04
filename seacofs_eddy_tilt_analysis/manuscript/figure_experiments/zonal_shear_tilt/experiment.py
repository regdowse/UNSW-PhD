"""Figure 11 experiment from saved outputs; writes only beside this script."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'pv'))
sys.path.insert(0, str(ROOT / 'census'))
import pv
import census_plots
sys.path.insert(0, str(ROOT / "background"))
from zonal_tilt import (SHEAR, TILT, COLOURS, MAP_COLOURS, signed_zonal_tilt,
                       weighted_medians, bin_statistics, make_figure, compact_figure)

KEYS = ['Eddy', 'Day']


def identity(path):
    path = Path(path).resolve()
    return dict(path=str(path), bytes=path.stat().st_size,
                sha256=hashlib.sha256(path.read_bytes()).hexdigest())



def run():
    settings = json.loads((HERE / 'settings.json').read_text())
    paths = {k: (HERE / settings[k]).resolve() for k in
             ['members', 'flow_summary', 'sample_audit', 'source_manifest']}
    source_manifest = json.loads(paths['source_manifest'].read_text())
    # Resolve the same reference grid used by the source run, without invoking
    # any production calculation or cache builder.
    pv_config_path = Path(source_manifest['pv_config']['path'])
    pv_config = json.loads(pv_config_path.read_text())
    grid_path = Path(pv_config['inputs']['grid'])
    expected_grid = source_manifest['background_product']['signature']['grid']
    if identity(grid_path) != expected_grid:
        raise ValueError('Reference grid differs from the grid in the source manifest')
    protected = list(paths.values()) + [ROOT / 'figures/plan_back_flow.png',
                ROOT / 'background/background.py', ROOT / 'background/background_plots.py',
                ROOT / 'background/background_kernels.py']
    before = {str(p): identity(p) for p in protected}

    all_members = pd.read_parquet(paths['members'])
    data = all_members[all_members.window_days.eq(settings['primary_window_days'])].copy()
    pv.check_keys(data)
    if data.empty or set(data.Cyc) != set(COLOURS):
        raise ValueError('Both polarities must be present')
    if not np.isfinite(data[[SHEAR, 'TiltDis', 'TiltDir', 'xc', 'yc']].to_numpy()).all():
        raise ValueError('Nonfinite selected values')
    if not data.TiltDis.ge(5).all():
        raise ValueError('Unexpected source directional selection')
    np.testing.assert_allclose(data[SHEAR], data.u_surface - data.u_200_500, atol=1e-14)
    np.testing.assert_allclose(data.u_200_500, (500 * data.u_500 - 200 * data.u_200) / 300, atol=1e-14)
    audit = pd.read_csv(paths['sample_audit'])
    selected = audit[audit.selection_status.eq('selected')]
    if set(map(tuple, selected[KEYS].to_numpy())) != set(map(tuple, data[KEYS].to_numpy())):
        raise ValueError('Saved sample membership differs from source audit')
    data[TILT] = signed_zonal_tilt(data.TiltDis, data.TiltDir)
    data, bins = bin_statistics(data, settings)
    if not bins.groupby('Cyc').eddy_days.sum().eq(data.groupby('Cyc').size()).all():
        raise ValueError('Binning did not retain all selected days')
    flow = pd.read_csv(paths['flow_summary'])
    flow = flow[flow.window_days.eq(settings['primary_window_days'])].copy()
    for (cyc, component, level), row in flow.set_index(['Cyc', 'component', 'level']).iterrows():
        q = data[data.Cyc.eq(cyc)]
        if row.eddy_days != len(q) or row.eddies != q.Eddy.nunique():
            raise ValueError('Saved flow summary has different population support')
        prefix = 'u' if component == 'east' else 'v'
        np.testing.assert_allclose(row['median'], q[f'{prefix}_{level}'].median(), atol=1e-14)
    threshold = source_manifest['dominance_config']['water_depth_threshold_m']
    margin = source_manifest['config']['plot']['summary_y_margin']
    fig, limit = make_figure(data, flow, bins, pv.load_grid(grid_path), settings, threshold, margin)
    figure_path = HERE / 'zonal_shear_tilt.png'
    fig.savefig(figure_path, dpi=settings['plot']['dpi'], bbox_inches='tight')
    fig.savefig(HERE / 'preview.png', dpi=settings['plot']['preview_dpi'], bbox_inches='tight')
    plt.close(fig)
    bins.to_csv(HERE / 'bin_summary.csv', index=False)
    data[KEYS + ['Cyc', 'xc', 'yc', 'TiltDis', 'TiltDir', SHEAR, TILT, 'shear_bin']].to_csv(HERE / 'members.csv', index=False)
    lines = ['Figure 11 zonal-shear experiment', '',
             'Source: saved background outputs from ' + source_manifest['created_utc'] + '.',
             'Same deep-planetary directional sample, total tilt >=5 km; 91-day seasonal climatology.',
             'Predictor: geographic surface minus 200–500 m zonal background velocity (m/s).',
             'Outcome: saved whole-column deep-to-surface TiltDis * sin(TiltDir), km; eastward positive.',
             'Tilt fits use actual profile support within the upper kilometre; the outcome and predictor have different depth support.',
             'Panel a reuses the original saved layer medians and intervals. Panel b pools both polarities.',
             f'Map colour saturation: shared {settings["plot"]["colour_percentile"]:g}th absolute percentile, +/-{limit:.6f} m/s; all days retained.',
             'Panel c: fixed common 0.02 m/s bins, plotted at each polarity/bin median predictor.',
             f'Day-weighted medians; pointwise 95% whole-track bootstrap CIs, {settings["bootstrap_replicates"]} replicates.',
             'Tracks are resampled within polarity across the full selected sample, preserving all days and their bin memberships.',
             'Seeds: AE 42, CE 43. Bin edges are held fixed in bootstrap draws.',
             f'Open markers indicate <{settings["minimum_eddies_for_interval"]} contributing eddies; these estimates have no displayed CI or connecting line.',
             'Binned IQRs are retained in the CSV as population spread; they are not plotted as confidence intervals.', '',
             'Support and signed zonal tilt:']
    for cyc, q in data.groupby('Cyc'):
        negative = q[q[SHEAR].lt(0)]
        lines.append(f'{cyc}: {len(q):,} days / {q.Eddy.nunique():,} eddies; median zonal tilt {q[TILT].median():.3f} km. '
                     f'Negative shear: {len(negative)} days / {negative.Eddy.nunique()} eddies.')
    lines += ['', 'The main supported shear range is 0 to 0.12 m/s. Inspect bin_summary.csv for estimates, confidence intervals and support.',
              'These descriptive curves assess the climatological contrast. No linear fit, equivalence test or causal attribution is made.',
              'A flat or weak relationship would not by itself establish beta as the cause of eastward tilt.',
              'No data products were rebuilt. Existing workflow source, canonical figure and saved inputs were checked unchanged.']
    (HERE / 'report.txt').write_text('\n'.join(lines) + '\n')
    after = {str(p): identity(p) for p in protected}
    if before != after:
        raise RuntimeError('A protected source file changed during this run')
    manifest = dict(created_utc=datetime.now(timezone.utc).isoformat(), settings=settings,
                    inputs=list(before.values()), grid=identity(grid_path),
                    source_output_revision=source_manifest['git_revision'],
                    code=[identity(__file__), identity(HERE / 'settings.json'), identity(HERE / 'verify.py'),
                          identity(pv.__file__), identity(census_plots.__file__)],
                    outputs=[identity(HERE / name) for name in
                             ['zonal_shear_tilt.png', 'preview.png', 'bin_summary.csv', 'members.csv', 'report.txt']],
                    protected_files_unchanged=True,
                    versions=dict(python=sys.version, numpy=np.__version__, pandas=pd.__version__, matplotlib=matplotlib.__version__))
    (HERE / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print('\n'.join(lines))
    print('Image:', figure_path)


if __name__ == '__main__':
    run()
