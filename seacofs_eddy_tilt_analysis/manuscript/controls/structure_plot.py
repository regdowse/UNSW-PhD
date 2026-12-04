"""Approved combined raw and radius-normalised structural controls figure."""
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

import control_tools as ct


def plot_structure(raw, normal, depths, settings):
    """Draw the shared-support summaries on the paper's two vertical scales."""
    # Preserve per-day normalisation already computed upstream; never rescale medians.
    support=['Cyc','bin','eddy_days','eddies','x','displayed','metric','depth_m']
    pd.testing.assert_frame_equal(raw[support],normal[support])
    # Retain the approved limits unless the new summaries would clip.
    raw_upper = max(settings['raw_ylim'][1], float(raw.q75.max()))
    normal_upper = max(settings['normalised_ylim'][1], float(normal['median'].max()))
    with plt.rc_context(matplotlib.rcParamsDefault):
        ct.style()
        fig,axes=plt.subplots(2,3,figsize=settings['size_inches'],sharex='row',
                              sharey=True,layout='constrained')
        twins=[]
        for row,metric in enumerate(ct.METRICS):
            for col,depth in enumerate(depths):
                ax=axes[row,col]
                r=raw[raw.metric.eq(metric)&np.isclose(raw.depth_m,depth)]
                n=normal[normal.metric.eq(metric)&np.isclose(normal.depth_m,depth)]
                ct.curve(ax,r,metric,shade=True)
                twin=ax.twinx()
                twins.append(twin)
                twin.patch.set_visible(False)
                twin.grid(False)
                for cyc,color in ct.COLORS.items():
                    g=n[n.Cyc.eq(cyc)].sort_values('bin')
                    twin.plot(g.x.to_numpy()*ct.SCALE[metric],g['median'],
                        color=color,linestyle=settings['normalised_linestyle'],
                        alpha=settings['normalised_alpha'],lw=settings['normalised_linewidth'],
                        marker='.',ms=settings['normalised_markersize'])
                twin.set_ylim(settings['normalised_ylim'][0], normal_upper)
                twin.set_yticks(np.arange(0,.41,.1))
                twin.tick_params(axis='y',right=col==2,labelright=col==2)
                twin.spines['right'].set_visible(col==2)
                ax.tick_params(axis='y',left=col==0,labelleft=col==0)
                ax.spines['left'].set_visible(col==0)
                twin.spines['left'].set_visible(False)
                ax.set_ylim(settings['raw_ylim'][0], raw_upper)
                ax.set_title(fr'$\mathbf{{{chr(97+row*3+col)})}}$ {depth:.0f} m',
                             loc='left',fontweight='normal')
                assert len(twin.collections)==0, 'Normalised curves must have no shading'
        fig.supylabel('Tilt distance (km)',x=.005,fontsize=10)
        fig.text(.995,.5,r'Tilt distance / surface $R_c$',rotation=90,
                 va='center',ha='right',fontsize=10,in_layout=True)
        # Reserve matching margins for the two outer labels.
        fig.get_layout_engine().set(rect=(.035,0,.93,1))
        axes[0,2].legend(handles=[
            Line2D([],[],color='black',lw=1.7,linestyle='-',label='TD'),
            Line2D([],[],color='black',lw=settings['normalised_linewidth'],
                   linestyle=settings['normalised_linestyle'],
                   alpha=settings['normalised_alpha'],label=r'TD/$R_c$')
        ],loc='upper right',frameon=False,handlelength=3)
    return fig
