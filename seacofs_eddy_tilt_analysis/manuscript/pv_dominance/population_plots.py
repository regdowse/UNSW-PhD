"""Approved Figures 10/12: count roses below maps, automatic bins per polarity."""
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.transforms import Bbox
import numpy as np
import census
import census_plots as cp

def count_rose(sample, kind, config):
    """Apply the existing sample-size selector separately to each polarity."""
    edges = [config['direction_min_tilt_km'], 10, 20, 30, 40, np.inf]
    if kind == 'planetary':
        direction = sample.TiltDir
    else:
        direction = (sample.TiltDir - sample.PV_grad_theta + 180) % 360 - 180
    result = cp.windrose_counts(direction, sample.TiltDis, mag_bins=edges)
    counts, angles, width = result
    assert counts.sum() == len(sample), 'Rose bins do not cover selected days'
    assert np.isclose((100 * counts / counts.sum()).sum(), 100)
    return counts, angles, width, edges, direction

def radial_limits(roses):
    """Independent nice count limits just above each rose's highest stacked bar."""
    limits = {}
    for cyc, (counts, *_) in roses.items():
        peak = float(counts.sum(axis=0).max())
        if peak <= 0:
            raise ValueError('Cannot scale an empty rose')
        target = peak / 4
        candidates = np.array([1, 2, 2.5, 5, 10]) * 10 ** np.floor(np.log10(target))
        step = max(1., float(candidates[np.argmin(abs(candidates - target))]))
        quantum = max(1., step / 5)
        limit = quantum * np.ceil(peak / quantum)
        assert limit >= peak
        limits[cyc] = (step, limit)
    return limits

def draw_map(ax, sample, all_days, grid, kind, config):
    cyc = sample.Cyc.iloc[0]
    if kind == 'planetary':
        artist = ax.contourf(grid.lon_rho, grid.lat_rho,
                            np.where(grid.mask_rho, grid.h / 1000, np.nan), cmap='Greys_r')
        ax.scatter(sample.lon, sample.lat, s=3, c='r' if cyc == 'AE' else 'dodgerblue',
                   alpha=.5, edgecolors='none')
        ax.contour(grid.lon_rho, grid.lat_rho, grid.h,
                   levels=[config['water_depth_threshold_m']], colors='yellow')
        ax.set(xlabel='Longitude (°E)', ylabel='Latitude (°N)',
               xlim=(all_days.lon.min() - .3, all_days.lon.max() + .3),
               ylim=(all_days.lat.min() - .3, all_days.lat.max() + .3), aspect='equal')
    else:
        artist = ax.contourf(grid.X_grid, grid.Y_grid,
                            np.where(grid.mask_rho, grid.h / 1000, np.nan), cmap='Greys_r')
        ax.scatter(sample.xc, sample.yc, s=3, c='r' if cyc == 'AE' else 'dodgerblue',
                   alpha=.5, edgecolors='none', zorder=3)
        ax.contour(grid.X_grid, grid.Y_grid, grid.h,
                   levels=[config['water_depth_threshold_m']], colors='yellow', zorder=2)
        ax.set(xlabel='x (km)', ylabel='y (km)', aspect='equal',
               xlim=(grid.X_grid.min(), grid.X_grid.max()),
               ylim=(grid.Y_grid.min(), grid.Y_grid.max()))
        ax.set_axisbelow(True)
        ax.grid(True)
        cp.lat_lon_contours(ax, grid)
    return artist

def population_figure(sample, grid, config, options, kind):
    roses = {cyc: count_rose(sample[sample.Cyc.eq(cyc)], kind, config) for cyc in ['AE', 'CE']}
    limits = radial_limits(roses)
    for cyc, fraction in options.get('radial_peak_headroom', {}).get(kind, {}).items():
        assert fraction >= 0
        step, limit = limits[cyc]
        peak = roses[cyc][0].sum(axis=0).max()
        quantum = max(1., step / 5)
        buffered_limit = quantum * np.ceil(peak * (1 + fraction) / quantum)
        limits[cyc] = (step, max(limit, buffered_limit))
    tick_step = options.get('radial_tick_step_overrides', {}).get(kind)
    if tick_step is not None:
        assert tick_step > 0
        limits = {cyc: (tick_step, limit) for cyc, (_, limit) in limits.items()}
    with plt.rc_context(matplotlib.rcParamsDefault), plt.style.context(options['style']):
        fig = plt.figure(figsize=options['size_inches'], layout='constrained')
        gs = fig.add_gridspec(2, 2,
                              height_ratios=options['height_ratios'],
                              hspace=options['row_spacing'], wspace=0)
        maps = [fig.add_subplot(gs[0, i]) for i in range(2)]
        polar = [fig.add_subplot(gs[1, i], projection='polar') for i in range(2)]
        # Attach to the actual equal-aspect CE map, rather than a distant
        # GridSpec cell. The gap follows the visible map edge at every DPI.
        cax = maps[1].inset_axes([1 + options['colourbar_gap_fraction'], 0,
                                  options['colourbar_width_fraction'], 1])
        audit = []
        for col, cyc in enumerate(['AE', 'CE']):
            selected = sample[sample.Cyc.eq(cyc)]
            bath = draw_map(maps[col], selected, sample, grid, kind, config)
            rose = polar[col]
            counts, angles, width, edges, direction = roses[cyc]
            values = counts
            step, limit = limits[cyc]
            bottom = np.zeros(len(angles))
            colours = plt.get_cmap('Reds' if cyc == 'AE' else 'Blues')(
                np.linspace(.15, 1, len(edges) - 1))
            for j, (heights, colour) in enumerate(zip(values, colours)):
                hi = r'$\infty$' if np.isinf(edges[j+1]) else f'{edges[j+1]:g}'
                rose.bar(angles, heights, bottom=bottom, width=width, color=colour,
                         edgecolor=(0, 0, 0, .2), label=f'[{edges[j]:g}–{hi})')
                bottom += heights
            np.testing.assert_allclose(bottom, values.sum(axis=0))
            rose.set_theta_zero_location('N')
            rose.set_theta_direction(-1)
            if kind == 'topographic':
                rose.set_xticks(np.deg2rad(np.arange(0, 360, 45)),
                    ['0°\n' + r'$\nabla\mathrm{PV}$', '45°', '90°', '135°',
                     '180°', '−135°', '−90°', '−45°'])
            rose.set_ylim(0, limit)
            rose.set_yticks(np.arange(step, limit + 1e-9, step))
            rose.set_rlabel_position(225 if cyc == 'AE' else 315)
            mean, _ = census.circular_mean(direction)
            rose.annotate('', xy=(np.deg2rad(mean), .9 * limit), xytext=(0, 0),
                          arrowprops=dict(arrowstyle='->', lw=2.5, color='magenta'))
            if kind == 'planetary':
                mean_pv, _ = census.circular_mean(selected.PV_grad_theta)
                rose.annotate('', xy=(np.deg2rad(mean_pv), .9 * limit), xytext=(0, 0),
                              arrowprops=dict(arrowstyle='->', lw=2.5, color='limegreen'))
            rose.legend(title=f'{cyc} tilt distance (km)', loc='upper center',
                        bbox_to_anchor=(.5, -.10), ncol=3, frameon=False, fontsize=9, title_fontsize=10)
            audit.append(dict(Cyc=cyc, eddy_days=len(selected), eddies=selected.Eddy.nunique(),
                              bin_width_deg=np.rad2deg(width), radial_limit=limit,
                              radial_tick_step=step,
                              radial_unit='eddy_day_count',
                              maximum_sector_count=counts.sum(axis=0).max(),
                              peak_fill_fraction=counts.sum(axis=0).max()/limit,
                              mean_direction_deg=mean))
        fig.colorbar(bath, cax=cax, label='Depth (km)')
        for ax, label in zip(maps + polar, ['a)', 'c)', 'b)', 'd)']):
            ax.text(-.10, 1.04, label, transform=ax.transAxes,
                    fontsize=12, fontweight='bold', va='top', ha='left')
        fig.canvas.draw()
        # Pack the decorated columns without shrinking the maps or roses.
        # Fixed-aspect axes can otherwise leave an unnecessarily broad gutter.
        fig.set_layout_engine('none')
        renderer = fig.canvas.get_renderer()
        left_box = Bbox.union([ax.get_tightbbox(renderer) for ax in [maps[0], polar[0]]])
        right_box = Bbox.union([ax.get_tightbbox(renderer) for ax in [maps[1], polar[1]]])
        target_gap = options['column_gap_inches'] * fig.dpi
        shift = min(0., (left_box.x1 + target_gap - right_box.x0) / fig.bbox.width)
        for ax in [maps[1], polar[1]]:
            box = ax.get_position()
            ax.set_position([box.x0 + shift, box.y0, box.width, box.height])
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        right_box = Bbox.union([ax.get_tightbbox(renderer) for ax in [maps[1], polar[1]]])
        assert right_box.x0 >= left_box.x1, 'Column labels overlap'
        map_box, colourbar_box = maps[1].get_position(), cax.get_position()
        gap = (colourbar_box.x0 - map_box.x1) / map_box.width
        assert np.isclose(gap, options['colourbar_gap_fraction'])
        np.testing.assert_allclose([colourbar_box.y0, colourbar_box.y1],
                                   [map_box.y0, map_box.y1])
        for ax in maps + polar:
            for spine in ax.spines.values():
                np.testing.assert_allclose(spine.get_edgecolor(),
                                           matplotlib.colors.to_rgba(plt.rcParams['axes.edgecolor']))
    return fig, audit
