"""Two PNG-only candidates; never replaces the canonical or text-repository figures."""
from pathlib import Path
import hashlib
import json
import sys
from datetime import datetime, timezone

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT/'pv_dominance'))
import dominance as dom


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def relative_bearing(tilt, pv):
    return (np.asarray(tilt)-np.asarray(pv)+180) % 360-180


def rose_counts(data, width, edges):
    angles = data.relative_bearing_deg.to_numpy() % 360
    bins = ((angles+width/2) % 360/width).astype(int)
    mag = np.searchsorted(edges, data.TiltDis, side='right')-1
    counts = np.zeros((len(edges)-1, int(360/width)), dtype=int)
    np.add.at(counts, (mag, bins), 1)
    assert counts.sum() == len(data)
    return counts


def map_panel(ax, data, grid, settings, split=False):
    bath = ax.contourf(grid.X_grid, grid.Y_grid,
                       np.where(grid.mask_rho, grid.h/1000, np.nan), cmap='Greys_r')
    cyc = data.Cyc.iloc[0]
    ax.scatter(data.xc, data.yc, s=3, c='r' if cyc=='AE' else 'dodgerblue',
               alpha=.5, edgecolors='none', zorder=3)
    ax.contour(grid.X_grid, grid.Y_grid, grid.h,
               levels=[settings['water_depth_threshold_m']], colors='yellow', zorder=2)
    dom.census_plots.lat_lon_contours(ax, grid)
    if split:
        ax.contour(grid.X_grid, grid.Y_grid, grid.lon_rho,
                   levels=[settings['shelf_longitude_deg']], colors='black',
                   linestyles='--', linewidths=1.2, zorder=4)
    ax.set(xlabel='x (km)', ylabel='y (km)', aspect='equal', title=cyc)
    return bath


def rose_panel(ax, data, counts, colours, width, limit, title):
    percent = counts*100/len(data)
    centres = np.deg2rad(np.arange(counts.shape[1])*width)
    bottom = np.zeros(counts.shape[1])
    for values, colour in zip(percent, colours):
        ax.bar(centres, values, width=np.deg2rad(width), bottom=bottom,
               color=colour, edgecolor=(0, 0, 0, .2))
        bottom += values
    ax.set_theta_zero_location('N')
    ax.set_theta_direction(-1)
    ax.set_xticks(np.deg2rad([0, 90, 180, 270]),
                  ['0°\nPV gradient', '+90°', '±180°\nopposed', '−90°'])
    ax.set_ylim(0, limit)
    ax.set_yticks(np.arange(5, limit+.1, 5))
    ax.yaxis.set_major_formatter(PercentFormatter(100, decimals=0))
    ax.set_rlabel_position(225)
    ax.set_title(f'{title}\n{len(data):,} days; {data.Eddy.nunique():,} eddies', pad=16, fontsize=10)


def run():
    options = json.loads((HERE/'settings.json').read_text())
    width = options['angular_bin_width_deg']
    assert width > 0 and np.isclose(360/width, round(360/width))
    # Known bearings verify wraparound and preserve the clockwise sign convention.
    np.testing.assert_allclose(relative_bearing([10,350,90,270,180], [350,10,0,0,0]),
                               [20,-20,90,-90,-180])
    config = dom.load_config(HERE/options['dominance_config'])
    pc = dom.pv.load_config(config['pv_config'])
    cc = dom.census.load_config(config['census_config'])
    original = ROOT/'figures/topo_dom_dtheta.png'
    original_sha = sha(original)
    product = dom.pv.load_product(pc)
    data = dom.prepare(pd.read_parquet(pc['inputs']['surface']),
                       pd.read_parquet(cc['inputs']['tilt']), product, config)
    sample = data[data.direction_valid & data.target_population.eq('shallow_topographic')].copy()
    sample['relative_bearing_deg'] = relative_bearing(sample.TiltDir, sample.PV_grad_theta)
    np.testing.assert_allclose(sample.relative_bearing_deg.abs(), sample.dtheta_PV_grad)
    grid = dom.pv.load_grid(pc['inputs']['grid'])
    edges = [np.inf if x is None else x for x in options['magnitude_edges_km']]
    groups = {}
    counts = {}
    inventory = []
    references = pd.read_csv(ROOT/'pv_dominance/outputs/direction_summary.csv')
    for cyc in ['AE', 'CE']:
        d = sample[sample.Cyc.eq(cyc)]
        for label, s, scope in [('All', d, 'All'),
                ('Western', d[d.lon.lt(config['shelf_longitude_deg'])], 'On-shelf'),
                ('Eastern', d[d.lon.ge(config['shelf_longitude_deg'])], 'Off-shelf')]:
            reference = references[(references.Cyc==cyc) & (references.scope==scope)
                & references.population.eq('shallow_topographic')].iloc[0]
            assert len(s)==reference.eddy_days and s.Eddy.nunique()==reference.eddies
            groups[cyc,label] = s
            counts[cyc,label] = rose_counts(s, width, edges)
            inventory.append(dict(Cyc=cyc, group=label, eddy_days=len(s), eddies=s.Eddy.nunique(),
                aligned_pct=100*s.relative_bearing_deg.abs().le(45).mean(),
                opposed_pct=100*s.relative_bearing_deg.abs().ge(135).mean(),
                clockwise_pct=100*s.relative_bearing_deg.between(0,180,inclusive='neither').mean(),
                counterclockwise_pct=100*s.relative_bearing_deg.between(-180,0,inclusive='neither').mean()))
    limit = max(10, 5*np.ceil(max(c.sum(axis=0).max()*100/c.sum() for c in counts.values())/5))
    colours = {cyc:plt.get_cmap(cmap)(np.linspace(.15,1,len(edges)-1))
               for cyc,cmap in [('AE','Reds'),('CE','Blues')]}
    rows = []
    for (cyc,label), array in counts.items():
        for mi, ai in np.ndindex(array.shape):
            rows.append(dict(Cyc=cyc, group=label, angle_centre_deg=(ai*width+180)%360-180,
                magnitude_lower_km=edges[mi], magnitude_upper_km=edges[mi+1],
                count=int(array[mi,ai]), percent=100*array[mi,ai]/array.sum()))
    pd.DataFrame(rows).to_csv(HERE/'rose_counts.csv',index=False)
    pd.DataFrame(inventory).to_csv(HERE/'sample_summary.csv',index=False)
    sample[dom.KEYS+['Cyc','lon','xc','yc','h','TiltDis','TiltDir','PV_grad_theta',
                     'relative_bearing_deg']].to_csv(HERE/'members.csv',index=False)
    images = []
    for split, filename in [(False,'topo_relative_combined.png'), (True,'topo_relative_west_east.png')]:
        ncol = 3 if split else 2
        size = options['split_size_inches' if split else 'combined_size_inches']
        # Explicit boxes prevent fixed-aspect map/polar axes from introducing
        # excessive whitespace in the constrained-layout solver.
        fig = plt.figure(figsize=size)
        maps=[]
        for row,cyc in enumerate(['AE','CE']):
            bottom = .58 if row==0 else .18
            ax = fig.add_axes([.07,bottom,.19 if split else .28,.29]);maps.append(ax)
            bath = map_panel(ax, groups[cyc,'All'], grid, config, split)
            ax.text(-.16,1.04,f'{chr(97+row*ncol)})',transform=ax.transAxes,fontweight='bold',fontsize=12)
            for col,label in enumerate(['Western','Eastern'] if split else ['All'],1):
                left = (.31 if col==1 else .63) if split else .46
                polar = fig.add_axes([left,bottom,.26 if split else .36,.29],projection='polar')
                rose_panel(polar,groups[cyc,label],counts[cyc,label],colours[cyc],width,limit,
                           cyc if label=='All' else f'{cyc} — {label}')
                polar.text(-.15,1.12,f'{chr(97+row*ncol+col)})',transform=polar.transAxes,
                            fontweight='bold',fontsize=12)
        colourbar_ax = fig.add_axes([.94 if split else .9,.23,.012,.56])
        fig.colorbar(bath,cax=colourbar_ax,label='Depth (km)')
        handles = [Patch(facecolor=colour,edgecolor='grey',label=f'{cyc} [{edges[i]:g}–{edges[i+1]:g})')
                   for cyc in ['AE','CE'] for i,colour in enumerate(colours[cyc])]
        # Matplotlib fills legend columns first: interleave AE/CE to form rows.
        handles = [handles[j] for i in range(len(edges)-1) for j in [i,i+len(edges)-1]]
        fig.legend(handles=handles,loc='lower center',ncol=len(edges)-1,
                   title='Tilt distance (km); clockwise relative angles are positive',
                   fontsize=9,title_fontsize=9,frameon=False,bbox_to_anchor=(.5,.005))
        subtitle = (f'Western: longitude < {config["shelf_longitude_deg"]}°E; Eastern: ≥ {config["shelf_longitude_deg"]}°E'
                    if split else 'PV-relative tilt direction: shallow topographic-dominated eddy-days')
        fig.suptitle(subtitle,y=.998,fontsize=12)
        fig.savefig(HERE/filename,dpi=options['dpi'],bbox_inches='tight')
        plt.close(fig);images.append(filename)
        print('Saved',filename,flush=True)
    assert sha(original)==original_sha
    manifest = dict(created_utc=datetime.now(timezone.utc).isoformat(),options=options,
        selection=dict(dominance_factor=config['dominance_factor'],water_depth_max_m=config['water_depth_threshold_m'],
                       tilt_min_km=config['direction_min_tilt_km'],longitude_split=config['shelf_longitude_deg']),
        convention='wrap(tilt bearing - PV bearing), clockwise positive; graphical north means PV direction, not geographic north',
        radial_limit_pct=limit,canonical_figure_unchanged_sha256=original_sha,
        source_paths=pc['inputs'],tilt_path=cc['inputs']['tilt'],
        pv_product_manifest=json.loads((Path(pc['product_dir'])/'manifest.json').read_text()),
        code_sha256=sha(__file__),images={name:sha(HERE/name) for name in images})
    (HERE/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Complete; canonical figure unchanged.',flush=True)


if __name__=='__main__':
    run()
