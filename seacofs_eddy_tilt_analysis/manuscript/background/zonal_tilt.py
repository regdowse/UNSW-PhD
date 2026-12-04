"""Signed eastward tilt and the approved background-flow figure."""
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.transforms import Bbox
import numpy as np
import pandas as pd

import census_plots

SHEAR = 'surface_minus_deep_east_ms'
TILT = 'zonal_tilt_km'
COLOURS = {'AE': 'firebrick', 'CE': 'royalblue'}
MAP_COLOURS = ('#762A83', '#FFFFFF', '#018571')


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
        multiplicities = (rng.multinomial(len(tracks), np.full(len(tracks), 1 / len(tracks)), size=n_boot)
                          if len(tracks) else np.empty((n_boot, 0), dtype=int))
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


def layer_mean_figure(data, flow, bins, grid, settings, threshold, margin):
    """Render the accepted layout using the upper-minus-deep layer contrast."""
    display = data.assign(**{SHEAR: data.u_200 - data.u_200_500})
    fig, limit = make_figure(display, flow, bins, grid, settings, threshold, margin)
    _, _, colourbar, comparison = fig.axes
    label = '0–200 m − 200–500 m zonal flow (m s$^{-1}$)'
    colourbar.set_ylabel(label)
    comparison.set_xlabel(label)
    for note in list(comparison.texts):
        if note.get_text().startswith('Open symbols:'):
            note.remove()
    occupied = bins[bins.eddy_days.gt(0)]
    left, right = float(occupied.shear_left_ms.min()), float(occupied.shear_right_ms.max())
    comparison.set_xlim(left, right)
    comparison.set_xticks([v for v in [-.04, 0, .04, .08, .12, .16] if left <= v <= right])
    compact_figure(fig)
    return fig, limit
