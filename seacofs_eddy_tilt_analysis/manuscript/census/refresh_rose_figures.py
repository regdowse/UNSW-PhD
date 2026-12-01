"""Direct presentation-only refresh of Figures 5/6/7 from existing inputs/cache.

Run from manuscript. Does not recalculate PV, overwrite statistical tables or
write to either text repository. The standard topic plotting helpers are reused.
"""
from pathlib import Path
from datetime import datetime, timezone
import gc
import json
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
for folder in ['pv','census','pv_dominance']:
    sys.path.insert(0,str(ROOT/folder))
import pv
import census
import census_plots as cp
import dominance as dom


def validate_rose_metadata(metadata,steps,expected_references=None):
    records={}
    for (cyc,region),ax in metadata['shelf_axes'].items():
        assert ax.yaxis.get_zorder() < ax.patches[0].get_zorder()
        np.testing.assert_allclose(ax.get_yticks(),
            np.arange(steps[cyc],ax.get_ylim()[1]+1e-9,steps[cyc]))
        records[f'{cyc}_S{region}']=dict(limits=ax.get_ylim(),ticks=ax.get_yticks().tolist())
    for key,(counts,*_) in metadata['counts_raw'].items():
        if counts is not None:
            assert counts.sum()>0
    if expected_references is not None:
        assert {c:v['count'] for c,v in metadata['offshore_references'].items()}==expected_references
    return dict(coastal=records,map_radial_limit=float(metadata['rmax_map']),
                offshore_references=metadata['offshore_references'])


def main():
    targets=['tilt_dir_census','sectioned_rose','pv_gradient_rose']
    manifest_path=ROOT/'census/outputs/rose_figure_manifest.json'
    protected=[p for p in (ROOT/'figures').glob('*.png') if p.stem not in targets]
    protected += [p for topic in ['census','pv','pv_dominance','controls']
                  for p in (ROOT/topic/'outputs').glob('*') if p.is_file() and p!=manifest_path]
    protected += [p for p in (ROOT/'text').rglob('*') if p.is_file() and '.git' not in p.parts]
    before={str(p):pv.identity(p)['sha256'] for p in protected}
    previous={name:pv.identity(ROOT/'figures'/f'{name}.png') for name in targets}
    cc=census.load_config(ROOT/'census/census.json')
    dc=dom.load_config(ROOT/'pv_dominance/dominance.json')
    pc=pv.load_config(dc['pv_config'])
    product=pv.load_product(pc);pv.validate(product)
    source=pd.read_parquet(cc['inputs']['surface'])
    tilt=pd.read_parquet(cc['inputs']['tilt'])
    grid=census.load_grid(cc['inputs']['grid'])
    all_days=census.prepare(source,tilt,grid,cc)
    direction=all_days[all_days.valid_direction]
    summary,per=census.direction_summaries(direction)
    pd.testing.assert_frame_equal(summary,pd.read_csv(ROOT/'census/outputs/direction.csv'),
                                  check_dtype=False,atol=1e-12,rtol=1e-12)
    # Figure 5: same global limits and data, radial axis drawn behind the bars.
    with plt.rc_context(cp.STYLE):
        fig=census.plot_direction(direction,per,cc['plot'])
        for ax in fig.axes[:2]:
            assert ax.yaxis.get_zorder()<ax.patches[0].get_zorder()
            assert ax.get_ylim()==(0,cc['plot']['figure5_radial_limit'])
        fig.savefig(ROOT/'figures/tilt_dir_census.png',dpi=cc['plot']['dpi'],bbox_inches='tight')
        plt.close(fig)
    gc.collect()
    with plt.rc_context(matplotlib.rcParamsDefault):
        fig,meta=census.plot_regional(direction,grid,cc,return_metadata=True)
        figure6=validate_rose_metadata(meta,cc['plot']['figure6_radial_tick_steps'],{'AE':1000.,'CE':800.})
        # All offshore roses keep their original common raw-count limit.
        assert np.isclose(meta['rmax_map'],932)
        fig.savefig(ROOT/'figures/sectioned_rose.png',dpi=cc['plot']['dpi'],bbox_inches='tight')
        plt.close(fig)
    del fig,meta,grid
    gc.collect()
    data=dom.prepare(source,tilt,product,dc)
    data=data.drop(columns='Region',errors='ignore').merge(
        all_days[dom.KEYS+['Region']],on=dom.KEYS,validate='one_to_one')
    grid=pv.load_grid(pc['inputs']['grid'])
    with plt.rc_context(matplotlib.rcParamsDefault):
        fig,meta=dom.plot_pv_roses(data,grid,dc,cc,return_metadata=True)
        figure7=validate_rose_metadata(meta,dc['plot']['figure7_radial_tick_steps'])
        assert not meta['offshore_references']
        for (cyc,region),(values,*_) in meta['counts'].items():
            if region in [3,4,5,6] and values is not None:
                assert np.isclose(values.sum(axis=0).max(),dc['plot']['figure7_map_normalisation'])
        fig.savefig(ROOT/'figures/pv_gradient_rose.png',dpi=dc['plot']['dpi'],bbox_inches='tight')
        plt.close(fig)
    assert before=={p:pv.identity(p)['sha256'] for p in before},'Protected files changed'
    record=dict(created_utc=datetime.now(timezone.utc).isoformat(),
                previous_figures=previous,figures=[pv.identity(ROOT/'figures'/f'{n}.png') for n in targets],
                code=[pv.identity(p) for p in [__file__,census.__file__,cp.__file__,dom.__file__]],
                settings=[pv.identity(ROOT/p) for p in ['census/census.json','pv_dominance/dominance.json']],
                pv_cache=pv.identity(Path(pc['product_dir'])/'manifest.json'),
                figure6=figure6,figure7=figure7,protected_files_unchanged=len(before),
                note='Presentation only: unchanged counts/means, radial limits and offshore sizes/normalisation. No cache rebuild.')
    manifest_path.write_text(json.dumps(record,indent=2)+'\n')
    print('Figures 5/6/7 refreshed; references, ticks, layering and preserved data checked.',flush=True)
    print(json.dumps({'figure6':figure6,'figure7':figure7},indent=2),flush=True)


if __name__=='__main__':
    main()
