"""Figure 11 experiment from saved outputs; writes only beside this script."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.transforms import Bbox
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'pv'))
sys.path.insert(0, str(ROOT / 'census'))
import pv
import census_plots

KEYS = ['Eddy', 'Day']
SHEAR = 'surface_minus_deep_east_ms'
TILT = 'zonal_tilt_km'
COLOURS = {'AE': 'firebrick', 'CE': 'royalblue'}
MAP_COLOURS = ('#762A83', '#FFFFFF', '#018571')


def identity(path):
    path = Path(path).resolve()
    return dict(path=str(path), bytes=path.stat().st_size,
                sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def signed_zonal_tilt(distance, bearing):
    """Geographic deep-to-surface east component; saved bearings already geographic."""
    return np.asarray(distance) * np.sin(np.deg2rad(bearing))


def weighted_medians(values, weights):
    """Exact medians of integer-frequency-expanded sorted values, one per row."""
    cumulative = np.cumsum(weights, axis=1)
    total = cumulative[:, -1]
    lower = np.argmax(cumulative >= ((total + 1) // 2)[:, None], axis=1)
    upper = np.argmax(cumulative >= (total // 2 + 1)[:, None], axis=1)
    result = (values[lower] + values[upper]) / 2
    result[total == 0] = np.nan
    return result


def bin_statistics(data, settings):
    """Resample whole tracks in each polarity, retaining their days across all bins.

    The fixed bins use predictor values only. Draws include every selected track,
    including those without observations in a particular bin. Repeated sampled
    tracks repeat all their selected days; the estimator remains day weighted.
    """
    edges = np.asarray(settings['shear_edges_ms'])
    if not np.all(np.diff(edges) > 0):
        raise ValueError('Shear edges must increase')
    data = data.copy()
    data['shear_bin'] = np.searchsorted(edges, data[SHEAR], side='right') - 1
    if not data.shear_bin.between(0, len(edges) - 2).all():
        raise ValueError('Fixed bins must cover every selected day')
    rows = []
    for polarity_index, cyc in enumerate(COLOURS):
        group = data[data.Cyc.eq(cyc)].copy()
        track_codes, tracks = pd.factorize(group.Eddy, sort=True)
        group['track_code'] = track_codes
        seed = settings['seed'] + polarity_index
        rng = np.random.default_rng(seed)
        n_boot = settings['bootstrap_replicates']
        multiplicities = rng.multinomial(len(tracks), np.full(len(tracks), 1 / len(tracks)), size=n_boot)
        for b, (left, right) in enumerate(zip(edges[:-1], edges[1:])):
            q = group[group.shear_bin.eq(b)].sort_values(TILT)
            n_eddies = q.Eddy.nunique()
            row = dict(Cyc=cyc, bin=b, shear_left_ms=left, shear_right_ms=right,
                       eddy_days=len(q), eddies=n_eddies,
                       shear_median_ms=q[SHEAR].median(), tilt_median_km=q[TILT].median(),
                       tilt_q25_km=q[TILT].quantile(.25), tilt_q75_km=q[TILT].quantile(.75),
                       ci_low_km=np.nan, ci_high_km=np.nan, bootstrap_valid_replicates=0,
                       bootstrap_seed=seed,
                       interval_shown=n_eddies >= settings['minimum_eddies_for_interval'])
            if len(q):
                values = q[TILT].to_numpy()
                codes = q.track_code.to_numpy()
                estimates = np.empty(n_boot)
                # Limit temporary memory while sharing identical track draws across bins.
                for start in range(0, n_boot, 128):
                    stop = min(n_boot, start + 128)
                    estimates[start:stop] = weighted_medians(values, multiplicities[start:stop, codes])
                finite = estimates[np.isfinite(estimates)]
                row['bootstrap_valid_replicates'] = len(finite)
                if row['interval_shown']:
                    if len(finite) != n_boot:
                        raise ValueError('An adequately supported bin has empty bootstrap samples')
                    row['ci_low_km'], row['ci_high_km'] = np.quantile(finite, [.025, .975])
            rows.append(row)
    return data, pd.DataFrame(rows)


def make_figure(data, flow, bins, grid, settings, threshold, margin):
    plot = settings['plot']
    with plt.rc_context(matplotlib.rcParamsDefault), plt.style.context(plot['style']):
        fig = plt.figure(figsize=plot['size_inches'], layout='constrained')
        gs = fig.add_gridspec(1, 4, width_ratios=[1, 1, .045, 1.2], wspace=.08)
        a, b, colour_ax, c = [fig.add_subplot(gs[0, k]) for k in range(4)]
        colour_ax.set_in_layout(False)
        colour_ax.set_axes_locator(lambda axis, renderer: Bbox.from_bounds(
            b.get_position().x1+.04*b.get_position().width, b.get_position().y0,
            .045*b.get_position().width, b.get_position().height))
        levels = {'surface': 'Surface', '200': '0–200 m', '200_500': '200–500 m'}
        east = flow[flow.component.eq('east')]
        # Exact saved estimates and intervals from the existing panel (a).
        for offset, (cyc, colour) in zip((-.08, .08), COLOURS.items()):
            q = east[east.Cyc.eq(cyc)].set_index('level').reindex(levels)
            med = q['median']
            a.errorbar(np.arange(3) + offset, med, [med - q.ci_low, q.ci_high - med],
                       fmt='o-', capsize=3, color=colour, label=cyc)
        a.axhline(0, color='k', lw=.8)
        a.set(xticks=range(3), ylabel='Zonal background flow (m s$^{-1}$)')
        a.set_xticklabels(levels.values(), rotation=15)
        a.margins(y=margin)

        limit = float(np.percentile(abs(data[SHEAR]), plot['colour_percentile']))
        q = data.sort_values(SHEAR, key=abs)
        # An odd-sized lookup table places pure white exactly at zero.
        cmap = LinearSegmentedColormap.from_list('purple_white_teal', MAP_COLOURS, N=257)
        scatter = b.scatter(q.xc, q.yc, c=q[SHEAR], s=9, alpha=.7,
                            cmap=cmap, vmin=-limit, vmax=limit)
        b.contour(grid.X_grid, grid.Y_grid, grid.h, [threshold], colors='k', linewidths=.7)
        census_plots.lat_lon_contours(b, grid, land_mask=True, land_clr='0.6')
        b.set(xlabel='x (km)', ylabel='y (km)', aspect='equal')
        fig.colorbar(scatter, cax=colour_ax, label='Surface − 200–500 m zonal flow (m s$^{-1}$)')

        for cyc, colour in COLOURS.items():
            q = bins[bins.Cyc.eq(cyc)]
            supported = q.interval_shown
            x = q.shear_median_ms.to_numpy()
            y = q.tilt_median_km.where(supported).to_numpy()
            c.plot(x, y, 'o-', color=colour, label=cyc, markersize=5, lw=1.2)
            s = q[supported]
            # Explicit interval segments also handle a percentile interval that
            # does not bracket the original sample estimate.
            c.vlines(s.shear_median_ms, s.ci_low_km, s.ci_high_km, color=colour, lw=1)
            for bound in ['ci_low_km', 'ci_high_km']:
                c.plot(s.shear_median_ms, s[bound], '_', color=colour, markersize=5)
            sparse = q[q.eddy_days.gt(0) & ~supported]
            c.scatter(sparse.shear_median_ms, sparse.tilt_median_km,
                      edgecolor=colour, facecolor='none', s=26, zorder=3)
        c.axhline(0, color='k', lw=.8)
        c.axvline(0, color='k', lw=.8)
        c.set(xlabel='Surface − 200–500 m zonal flow (m s$^{-1}$)',
              ylabel='Zonal tilt (km)',
              xlim=(settings['shear_edges_ms'][0], settings['shear_edges_ms'][-1]),
              xticks=[-.04, 0, .04, .08, .12, .16])
        c.yaxis.tick_right()
        c.yaxis.set_label_position('right')
        c.tick_params(axis='y',left=False,labelleft=False,right=True,labelright=True)
        c.legend(handles=[Line2D([], [], color=v, marker='o', label=k)
                          for k, v in COLOURS.items()], loc='upper right')
        c.text(.03, .025, f"Open symbols: <{settings['minimum_eddies_for_interval']} eddies",
               transform=c.transAxes, va='bottom', fontsize=8)
        for axis, label in zip((a, b, c), ('a)', 'b)', 'c)')):
            axis.text(-.1, 1.04, label, transform=axis.transAxes,
                      ha='left', va='top', fontsize=12, fontweight='bold')
        return fig, limit


def compact_figure(fig):
    """Keep map proportions and attach the colourbar tightly to the actual map."""
    a,b,colour_ax,c = fig.axes
    fig.canvas.draw()
    fig.set_layout_engine('none')
    renderer=fig.canvas.get_renderer()
    occupied=Bbox.union([b.get_tightbbox(renderer),colour_ax.get_tightbbox(renderer)])
    right=c.get_tightbbox(renderer)
    shift=min(0.,(occupied.x1+.12*fig.dpi-right.x0)/fig.bbox.width)
    box=c.get_position()
    c.set_position([box.x0+shift,box.y0,box.width,box.height])
    fig.canvas.draw()
    assert b.get_aspect()==1
    map_box,bar_box=b.get_position(),colour_ax.get_position()
    np.testing.assert_allclose((bar_box.x0-map_box.x1)/map_box.width,.04)
    np.testing.assert_allclose([bar_box.y0,bar_box.y1],[map_box.y0,map_box.y1])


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
