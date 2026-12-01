"""Three-panel layer-mean candidate, rendered from completed sensitivity outputs."""
from pathlib import Path
from datetime import datetime, timezone
import json

import experiment as exp
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
OUT = HERE / 'layer_mean_sensitivity'


def run():
    settings = json.loads((HERE / 'settings.json').read_text())
    source = (HERE / settings['members']).resolve()
    flow_path = (HERE / settings['flow_summary']).resolve()
    manifest_path = (HERE / settings['source_manifest']).resolve()
    bins_path = OUT / 'bin_comparison.csv'
    paired_path = OUT / 'paired_members.csv'
    protected = [source, flow_path, manifest_path, bins_path, paired_path,
                 HERE / 'zonal_shear_tilt.png', OUT / 'comparison.png']
    before = [exp.identity(p) for p in protected]
    saved = json.loads((OUT / 'manifest.json').read_text())
    for path in [bins_path, paired_path]:
        expected = next(p for p in saved['outputs'] if p['path'] == str(path.resolve()))
        assert exp.identity(path) == expected
    data = pd.read_parquet(source)
    data = data[data.window_days.eq(settings['primary_window_days'])].copy()
    paired = pd.read_csv(paired_path)
    exp.pv.check_keys(data)
    exp.pv.check_keys(paired)
    matched = data.merge(paired[exp.KEYS + ['upper_minus_deep_east_ms']],
                         on=exp.KEYS, validate='one_to_one', how='outer', indicator=True)
    assert matched['_merge'].eq('both').all()
    np.testing.assert_allclose(matched.upper_minus_deep_east_ms,
                               matched.u_200 - matched.u_200_500, atol=1e-14)
    matched[exp.SHEAR] = matched.upper_minus_deep_east_ms
    summary = pd.read_csv(bins_path)
    summary = summary[summary.contrast.eq('0_200_minus_200_500')].copy()
    assert summary.groupby('Cyc').eddy_days.sum().equals(matched.groupby('Cyc').size())
    flow = pd.read_csv(flow_path)
    flow = flow[flow.window_days.eq(settings['primary_window_days'])]
    source_manifest = json.loads(manifest_path.read_text())
    grid_path = source_manifest['background_product']['signature']['grid']['path']
    assert exp.identity(grid_path) == source_manifest['background_product']['signature']['grid']
    fig, limit = exp.make_figure(matched, flow, summary, exp.pv.load_grid(grid_path), settings,
                                 source_manifest['dominance_config']['water_depth_threshold_m'],
                                 source_manifest['config']['plot']['summary_y_margin'])
    # Four axes: layer summary, equal-scale map, colourbar, tilt comparison.
    a, b, colour_ax, c = fig.axes
    label = '0–200 m − 200–500 m zonal flow (m s$^{-1}$)'
    colour_ax.set_ylabel(label)
    c.set_xlabel(label)
    for note in list(c.texts):
        if note.get_text().startswith('Open symbols:'):
            note.remove()
    # The shared comparison range extends to 0.16 m/s for the surface
    # contrast. This standalone layer-mean candidate needs only occupied bins.
    occupied = summary[summary.eddy_days.gt(0)]
    x_limits = (float(occupied.shear_left_ms.min()), float(occupied.shear_right_ms.max()))
    c.set_xlim(x_limits)
    c.set_xticks([v for v in [-.04, 0, .04, .08, .12, .16] if x_limits[0] <= v <= x_limits[1]])
    assert b.get_aspect() == 1
    exp.compact_figure(fig)
    assert a.get_legend() is None
    fig.savefig(OUT / 'figure11_layer_mean.png', dpi=settings['plot']['dpi'], bbox_inches='tight')
    fig.savefig(OUT / 'figure11_layer_mean_preview.png', dpi=settings['plot']['preview_dpi'], bbox_inches='tight')
    plt.close(fig)
    assert before == [exp.identity(p) for p in protected]
    provenance = dict(created_utc=datetime.now(timezone.utc).isoformat(), inputs=before,
                      code=[exp.identity(__file__), exp.identity(exp.__file__), exp.identity(HERE / 'settings.json')],
                      predictor='u_200 minus u_200_500; 91-day seasonal climatology; m/s',
                      tilt_panel_x_limits_ms=x_limits,
                      map_saturation_absolute_ms=limit, map_colour_percentile=settings['plot']['colour_percentile'],
                      eddy_days=len(matched), eddies=int(matched.Eddy.nunique()),
                      original_artifacts_unchanged=True,
                      outputs=[exp.identity(OUT / name) for name in
                               ['figure11_layer_mean.png', 'figure11_layer_mean_preview.png']])
    (OUT / 'figure11_layer_mean_manifest.json').write_text(json.dumps(provenance, indent=2) + '\n')
    print('Saved:', OUT / 'figure11_layer_mean.png')
    print('Matched days:', len(matched), '; map colour limit:', limit, 'm/s')
    print('Existing figures and scientific summaries unchanged.')


if __name__ == '__main__':
    run()
