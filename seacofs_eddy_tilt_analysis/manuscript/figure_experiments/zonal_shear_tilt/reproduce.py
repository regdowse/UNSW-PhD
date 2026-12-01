"""Reproduce accepted Figure 11 from tracked evidence plus the reference grid.

Does not need earlier experiment PNGs, ignored manifests or full background caches.
Writes only to outputs/, never canonical figures or text repositories.
"""
from pathlib import Path
import argparse
import json

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import experiment as exp

HERE = Path(__file__).resolve().parent


def load_evidence():
    metadata = json.loads((HERE / 'evidence/provenance.json').read_text())
    for record in [metadata['settings']] + metadata['artifacts']:
        path = exp.ROOT / record['path']
        actual = exp.identity(path)
        if actual['sha256'] != record['sha256'] or actual['bytes'] != record['bytes']:
            raise ValueError(f'Evidence identity changed: {path}')
    settings = json.loads((HERE / 'settings.json').read_text())
    data = pd.read_csv(HERE / 'evidence/members.csv.gz', float_precision='round_trip')
    exp.pv.check_keys(data)
    data[exp.TILT] = exp.signed_zonal_tilt(data.TiltDis, data.TiltDir)
    np.testing.assert_allclose(data[exp.SHEAR], data.u_surface - data.u_200_500, atol=1e-14)
    np.testing.assert_allclose(data.u_200_500, (500 * data.u_500 - 200 * data.u_200) / 300, atol=1e-14)
    data['upper_minus_deep_east_ms'] = data.u_200 - data.u_200_500
    flow = pd.read_csv(HERE / 'evidence/flow_summary.csv')
    flow = flow[flow.window_days.eq(settings['primary_window_days'])].copy()
    bins = pd.read_csv(HERE / 'evidence/bin_comparison.csv')
    for _, group in bins.groupby('contrast'):
        assert group.groupby('Cyc').eddy_days.sum().equals(data.groupby('Cyc').size())
    assert data.groupby('Cyc').size().to_dict() == {'AE': 4449, 'CE': 1874}
    assert data.groupby('Cyc').Eddy.nunique().to_dict() == {'AE': 510, 'CE': 397}
    return metadata, settings, data, flow, bins


def verify_statistics(data, bins, settings):
    for contrast, column in [('surface_minus_200_500', exp.SHEAR),
                              ('0_200_minus_200_500', 'upper_minus_deep_east_ms')]:
        work = data.copy()
        work[exp.SHEAR] = work[column]
        _, actual = exp.bin_statistics(work, settings)
        expected = bins[bins.contrast.eq(contrast)].drop(columns='contrast').reset_index(drop=True)
        pd.testing.assert_frame_equal(actual, expected, check_dtype=False, atol=1e-12, rtol=1e-12)
    print('Both contrasts: saved medians, support and 5000-draw intervals reproduced.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify-statistics', action='store_true')
    parser.add_argument('--check-only', action='store_true', help='No grid or figure needed')
    parser.add_argument('--grid', type=Path, help='Same reference-grid file at another location')
    args = parser.parse_args()
    metadata, settings, data, flow, bins = load_evidence()
    if args.verify_statistics:
        verify_statistics(data, bins, settings)
    if args.check_only:
        print('Evidence identities, keys, layer algebra and sample counts verified.')
        return
    grid_path = args.grid or Path(metadata['grid']['path'])
    if not grid_path.is_file():
        raise FileNotFoundError(f'Reference grid required: {grid_path}; use --grid for a relocated identical file')
    grid_identity = exp.identity(grid_path)
    if grid_identity['sha256'] != metadata['grid']['sha256']:
        raise ValueError('Reference grid does not match the source run')
    data[exp.SHEAR] = data.upper_minus_deep_east_ms
    primary = bins[bins.contrast.eq('0_200_minus_200_500')].copy()
    fig, limit = exp.make_figure(data, flow, primary, exp.pv.load_grid(grid_path), settings, 3000, .1)
    a, b, colour_ax, c = fig.axes
    label = '0–200 m − 200–500 m zonal flow (m s$^{-1}$)'
    colour_ax.set_ylabel(label)
    c.set_xlabel(label)
    for note in list(c.texts):
        if note.get_text().startswith('Open symbols:'):
            note.remove()
    occupied = primary[primary.eddy_days.gt(0)]
    left, right = float(occupied.shear_left_ms.min()), float(occupied.shear_right_ms.max())
    c.set_xlim(left, right)
    c.set_xticks([v for v in [-.04, 0, .04, .08, .12, .16] if left <= v <= right])
    assert b.get_aspect() == 1 and a.get_legend() is None
    assert c.yaxis.get_label_position() == 'right' and c.yaxis.get_ticks_position() == 'right'
    exp.compact_figure(fig)
    output = HERE / 'outputs'
    output.mkdir(exist_ok=True)
    image = output / 'figure11_layer_mean.png'
    fig.savefig(image, dpi=settings['plot']['dpi'], bbox_inches='tight')
    plt.close(fig)
    identity = exp.identity(image)
    manifest = dict(source='tracked evidence/provenance.json', grid=grid_identity,
                    code=[exp.identity(__file__), exp.identity(exp.__file__)], output=identity,
                    matches_accepted_png_bytes=identity['sha256'] == metadata['accepted_figure_sha256'],
                    map_colours=exp.MAP_COLOURS,
                    comparison_yaxis_side=c.yaxis.get_label_position(),
                    map_limit_ms=limit, versions=dict(numpy=np.__version__, pandas=pd.__version__, matplotlib=exp.matplotlib.__version__))
    (output / 'reproduction.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print('Saved', image)
    print('Matches historical accepted PNG bytes:', manifest['matches_accepted_png_bytes'])
    print('The approved 2026-12-01 palette/layout refresh intentionally changes the original PNG identity.')


if __name__ == '__main__':
    main()
