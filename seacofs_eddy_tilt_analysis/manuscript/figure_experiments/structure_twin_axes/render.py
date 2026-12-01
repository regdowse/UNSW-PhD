"""Experimental twin-axis controls figure using the existing numerical summaries."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import sys
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0,str(ROOT/'controls'))
import control_tools as ct


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run():
    settings=json.loads((HERE/'settings.json').read_text())
    config=json.loads((HERE/settings['controls_config']).read_text())
    raw_path=HERE/settings['raw_summary']
    normal_path=HERE/settings['normalised_summary']
    raw=pd.read_csv(raw_path)
    normal=pd.read_csv(normal_path)
    # Preserve per-day normalisation already computed upstream; never rescale medians.
    support=['Cyc','bin','eddy_days','eddies','x','displayed','metric','depth_m']
    pd.testing.assert_frame_equal(raw[support],normal[support])
    protected=list((ROOT/'figures').glob('*.png'))
    protected+=list((ROOT/'controls/outputs').glob('*'))
    before={str(p):sha(p) for p in protected if p.is_file()}
    with plt.rc_context(matplotlib.rcParamsDefault):
        ct.style()
        fig,axes=plt.subplots(2,3,figsize=settings['size_inches'],sharex='row',
                              sharey=True,layout='constrained')
        twins=[]
        for row,metric in enumerate(ct.METRICS):
            for col,depth in enumerate(config['structure_depths_m']):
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
                twin.set_ylim(settings['normalised_ylim'])
                twin.set_yticks(np.arange(0,.41,.1))
                twin.tick_params(axis='y',right=col==2,labelright=col==2)
                twin.spines['right'].set_visible(col==2)
                ax.tick_params(axis='y',left=col==0,labelleft=col==0)
                ax.spines['left'].set_visible(col==0)
                twin.spines['left'].set_visible(False)
                ax.set_ylim(settings['raw_ylim'])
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
        output=HERE/'eddy_tilt_control_twin_axes.png'
        fig.savefig(output,dpi=settings['dpi'],bbox_inches='tight')
        plt.close(fig)
    assert before=={p:sha(p) for p in before}, 'Standard figures/analysis outputs changed'
    manifest=dict(created_utc=datetime.now(timezone.utc).isoformat(),settings=settings,
        code_sha256=sha(__file__),raw_summary_sha256=sha(raw_path),
        normalised_summary_sha256=sha(normal_path),image_sha256=sha(output),
        description='Raw medians/IQR on left; dash-dot normalised medians on right; style key in axes[0,2].',
        protected_hashes=before)
    (HERE/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Saved',output,flush=True)
    print('Standard figures and controls outputs unchanged; bin supports identical.',flush=True)


if __name__=='__main__':
    run()
