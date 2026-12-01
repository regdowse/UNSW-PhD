from pathlib import Path
import hashlib,json,sys,os
os.environ["PATH"] = str(Path(sys.executable).parent)+os.pathsep+os.environ["PATH"]
import numpy as np
import pandas as pd
root=Path.cwd()
sys.path.insert(0,str(root/'pv_dominance'))
import dominance as dom
import matplotlib.pyplot as plt
exp=root/'figure_experiments/topographic_relative_direction'
protected=[p for p in (root/'figures').glob('*.png') if p.name!='topo_dom_dtheta.png']
protected += list((root/'pv_dominance/outputs').glob('*.csv'))
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
before={str(p):sha(p) for p in protected}
config=dom.load_config(root/'pv_dominance/dominance.json')
pc=dom.pv.load_config(config['pv_config']);cc=dom.census.load_config(config['census_config'])
data=dom.prepare(pd.read_parquet(pc['inputs']['surface']),pd.read_parquet(cc['inputs']['tilt']),dom.pv.load_product(pc),config)
sample=data[data.direction_valid & data.target_population.eq('shallow_topographic')].copy()
reference=pd.read_csv(exp/'members.csv')
assert sample[dom.KEYS].sort_values(dom.KEYS).reset_index(drop=True).equals(reference[dom.KEYS].sort_values(dom.KEYS).reset_index(drop=True))
relative=(sample.TiltDir-sample.PV_grad_theta+180)%360-180
np.testing.assert_allclose(abs(relative),sample.dtheta_PV_grad)
# Execute the normal notebook entry point, refreshing its figures, report and provenance.
import nbformat
from nbclient import NotebookClient
notebook=root/'pv_dominance/dominance.ipynb'
nb=nbformat.read(notebook,as_version=4)
for cell in nb.cells:
    if cell.cell_type=='code':cell.outputs=[];cell.execution_count=None
NotebookClient(nb,timeout=1200,kernel_name='python3',resources={'metadata':{'path':str(notebook.parent)}}).execute()
nbformat.write(nb,notebook)
assert before=={str(p):sha(p) for p in protected}, 'Unrelated figures or numerical tables changed'
print('Updated standard figure and notebook; all other canonical PNGs and CSV tables unchanged.',flush=True)
print(sample.groupby('Cyc').size().to_dict(),flush=True)
