"""Restyle the validated combined sample; preserve the split and canonical PNGs."""
from pathlib import Path
import hashlib
import json
from datetime import datetime, timezone
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import experiment as exp

HERE = Path(__file__).resolve().parent


def run():
    options = json.loads((HERE/'settings.json').read_text())
    manifest = json.loads((HERE/'manifest.json').read_text())
    paths = [exp.ROOT/'figures/topo_dom_dtheta.png',
             exp.ROOT/'figures/plan_dom_rose.png', HERE/'topo_relative_west_east.png']
    protected = {str(p): exp.sha(p) for p in paths}
    sample = pd.read_csv(HERE/'members.csv')
    np.testing.assert_allclose(exp.relative_bearing(sample.TiltDir, sample.PV_grad_theta),
                               sample.relative_bearing_deg)
    counts_expected = {'AE':5574, 'CE':8855}
    config = exp.dom.load_config(HERE/options['dominance_config'])
    pc = exp.dom.pv.load_config(config['pv_config'])
    grid = exp.dom.pv.load_grid(pc['inputs']['grid'])
    edges = [config['direction_min_tilt_km'],10,20,30,40,np.inf]
    width = options['angular_bin_width_deg']
    assert (sample.TiltDis>=edges[0]).all()
    assert not sample.duplicated(['Eddy','Day']).any()
    counts = {cyc:exp.rose_counts(sample[sample.Cyc.eq(cyc)],width,edges) for cyc in ['AE','CE']}
    for cyc in counts:
        assert counts[cyc].sum()==counts_expected[cyc]
    limit = max(10,5*np.ceil(max(c.sum(axis=0).max()*100/c.sum() for c in counts.values())/5))
    mean_bearings = {}
    # Match the planetary figure's default Matplotlib styling and 1x4 geometry.
    with plt.rc_context(matplotlib.rcParamsDefault):
        fig = plt.figure(figsize=options['combined_size_inches'],constrained_layout=True)
        axes = [fig.add_subplot(1,4,k+1,projection='polar' if k%2 else None) for k in range(4)]
        for i,cyc in enumerate(['AE','CE']):
            ax,rose = axes[2*i:2*i+2]
            d = sample[sample.Cyc.eq(cyc)]
            cmap = 'Reds' if cyc=='AE' else 'Blues'
            colours = plt.get_cmap(cmap)(np.linspace(.15,1,len(edges)-1))
            bath = ax.contourf(grid.X_grid,grid.Y_grid,
                np.where(grid.mask_rho,grid.h/1000,np.nan),cmap='Greys_r')
            ax.scatter(d.xc,d.yc,s=3,c='r' if cyc=='AE' else 'dodgerblue',
                       alpha=.5,edgecolors='none')
            ax.contour(grid.X_grid,grid.Y_grid,grid.h,
                       levels=[config['water_depth_threshold_m']],colors='yellow')
            ax.set(xlabel='x (km)',ylabel='y (km)',
                   xlim=(grid.X_grid.min(),grid.X_grid.max()),
                   ylim=(grid.Y_grid.min(),grid.Y_grid.max()),aspect='equal')
            ax.set_axisbelow(True)
            ax.grid(True)
            # Exact overlay routine used in Figure 8c.
            exp.dom.census_plots.lat_lon_contours(ax,grid)
            percent = counts[cyc]*100/len(d)
            assert np.isclose(percent.sum(),100)
            centres = np.deg2rad(np.arange(counts[cyc].shape[1])*width)
            bottom = np.zeros(len(centres))
            for j,(values,colour) in enumerate(zip(percent,colours)):
                hi = 'inf' if np.isinf(edges[j+1]) else f'{edges[j+1]:g}'
                rose.bar(centres,values,width=np.deg2rad(width),bottom=bottom,
                         color=colour,edgecolor=(0,0,0,.2),label=f'[{edges[j]:g}–{hi})')
                bottom += values
            rose.set_theta_zero_location('N');rose.set_theta_direction(-1)
            rose.set_xticks(np.deg2rad(np.arange(0,360,45)),
                ['0°\n'+r'$\nabla\mathrm{PV}$','45°','90°','135°','180°','−135°','−90°','−45°'])
            rose.set_yticks(np.arange(5,limit+.1,5));rose.set_ylim(0,limit)
            rose.yaxis.set_major_formatter(PercentFormatter(100,decimals=0))
            rose.set_rlabel_position(225 if cyc=='AE' else 315)
            mean,resultant = exp.dom.census.circular_mean(d.relative_bearing_deg)
            mean_bearings[cyc] = {'bearing_deg':float(mean),'R':float(resultant)}
            if np.isfinite(mean):
                rose.annotate('',xy=(np.deg2rad(mean),.9*limit),xytext=(np.deg2rad(mean),0),
                    arrowprops=dict(arrowstyle='->',lw=2.5,color='magenta'))
            rose.legend(title=f'{cyc}\ntilt dist. (km)',loc='upper left',
                        bbox_to_anchor=(1.,1.25),frameon=False)
        colourbar = fig.colorbar(bath,ax=axes,orientation='vertical',fraction=.02,pad=.01)
        colourbar.set_label('Depth (km)')
        for ax,label in zip(axes,['a)','b)','c)','d)']):
            ax.text(-.1,1.01,label,transform=ax.transAxes,ha='left',va='top',
                    fontsize=12,fontweight='bold')
        fig.savefig(HERE/'topo_relative_combined.png',dpi=options['dpi'],bbox_inches='tight')
        plt.close(fig)
    assert protected=={str(p):exp.sha(p) for p in paths}
    manifest['combined_render'] = dict(created_utc=datetime.now(timezone.utc).isoformat(),
        code_sha256=exp.sha(__file__),members_sha256=exp.sha(HERE/'members.csv'),
        size_inches=options['combined_size_inches'],radial_limit_pct=limit,
        mean_relative_bearings=mean_bearings,green_arrow=False,
        layout='1x4, planetary styling; model xy maps with Figure 8c geographic contours',
        protected_hashes=protected)
    manifest['images']['topo_relative_combined.png'] = exp.sha(HERE/'topo_relative_combined.png')
    (HERE/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Combined PNG updated; split experiment and canonical figures unchanged.',flush=True)


if __name__=='__main__':run()
