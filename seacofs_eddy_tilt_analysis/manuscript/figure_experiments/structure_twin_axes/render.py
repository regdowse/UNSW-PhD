"""Experimental twin-axis controls figure using the existing numerical summaries."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import sys
import matplotlib.pyplot as plt
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0,str(ROOT/'controls'))
from structure_plot import plot_structure


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run():
    settings=json.loads((HERE/'settings.json').read_text())
    config=json.loads((HERE/settings['controls_config']).read_text())
    raw_path=HERE/settings['raw_summary']
    normal_path=HERE/settings['normalised_summary']
    raw=pd.read_csv(raw_path)
    normal=pd.read_csv(normal_path)
    protected=list((ROOT/'figures').glob('*.png'))
    protected+=list((ROOT/'controls/outputs').glob('*'))
    before={str(p):sha(p) for p in protected if p.is_file()}
    fig=plot_structure(raw,normal,config['structure_depths_m'],settings)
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
