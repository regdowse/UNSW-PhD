"""Merge AE/CE ellipse-orientation panels using unchanged saved statistics."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import sys
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'controls'))
import alignment_tools as at


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run():
    settings=json.loads((HERE/'settings.json').read_text())
    config=json.loads((HERE/settings['controls_config']).read_text())
    source=HERE/settings['summary_dir']
    ar=pd.read_csv(source/'alignment_ar.csv')
    depth=pd.read_csv(source/'alignment_depth.csv')
    hist={cyc:pd.read_csv(source/f'alignment_histogram_{cyc}.csv') for cyc in at.et.COLOURS}
    inputs=[source/name for name in ['alignment_ar.csv','alignment_depth.csv',
                                   'alignment_histogram_AE.csv','alignment_histogram_CE.csv']]
    protected=list((ROOT/'figures').glob('*.png'))+[p for p in source.iterdir() if p.is_file()]
    before={str(p):sha(p) for p in protected}
    data=dict(ar=ar,depth=depth,histograms=hist,
              settings=dict(depths=config['ellipse_depths_m']))
    fig=at.plot_direction(data,settings)
    assert len(fig.axes)==3 and len(fig.axes[0].collections)==0
    assert fig.axes[0].get_legend() is not None
    assert all(ax.get_ylim()[0]==0 for ax in fig.axes[1:])
    assert all(line.get_marker()=='None' for ax in fig.axes[1:] for line in ax.lines)
    output=HERE/'ellipse_orientation_combined.png'
    fig.savefig(output,dpi=settings['dpi'],bbox_inches='tight')
    plt.close(fig)
    assert before=={p:sha(p) for p in before}, 'Canonical figures or summaries changed'
    manifest=dict(created_utc=datetime.now(timezone.utc).isoformat(),settings=settings,
        code_sha256=sha(__file__),inputs={str(p):sha(p) for p in inputs},
        image_sha256=sha(output),protected_hashes=before,
        description='Existing AE/CE statistics overlaid in 1x3; no shading in a, bands/bars without markers in b/c; legend in a; b/c start at zero with no zero-reference lines.')
    (HERE/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Saved',output)
    print('Canonical figures and numerical outputs unchanged.')


if __name__=='__main__':run()
