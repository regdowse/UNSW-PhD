"""Shortlist illustrative p=0.5 profiles in scratch; never replace paper figures.

Run with --output /path/to/new/scratch/run. Selection is descriptive and cannot
establish method superiority or population frequencies. Frozen source/config and
source identities should accompany a compute-node execution.
"""
from pathlib import Path
from datetime import datetime, timezone
import argparse,json,sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parent))
import tilt_method as method

KEY=['Eddy','Day']
SEED=20261204

def metrics(result,profiles,day):
    trace=result['trace'];ends=result['fit']['ends']
    z=trace.Depth.to_numpy();f=(z-ends[0,2])/(ends[1,2]-ends[0,2])
    xy=ends[0,:2]+f[:,None]*(ends[1,:2]-ends[0,:2])
    rmse=np.sqrt(np.mean(np.sum((trace[['x','y']].to_numpy()-xy)**2,axis=1)))
    normal=profiles[profiles.Depth.le(result['summary']['ReferenceDepthMax_m'])].copy()
    normal[['xc','yc']]-=normal.groupby('Day')[['xc','yc']].transform('first')
    spread=normal.groupby('Depth')[['xc','yc']].std().dropna()
    temporal=float(np.sqrt((spread**2).sum(axis=1).mean()))
    s=result['summary'];distance=s['TiltDis_km']
    return dict(**s,relative_fit_rmse=rmse/distance,fit_rmse_km=rmse,
                relative_temporal_spread=temporal/distance,
                extent_ratio=s['MaxProjectedExtent_km']/distance)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',type=Path,default=Path(__file__).with_name('tilt_method.json'))
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--sample-per-polarity',type=int,default=120)
    args=parser.parse_args();out=args.output.resolve();out.mkdir(parents=True,exist_ok=True)
    (out/'figures').mkdir(exist_ok=True)
    c=method.load_config(args.config);a=c['calculation'];assert a['weight_power']==.5
    tilt=pd.read_parquet(c['inputs']['tilt']);method.pv.check_keys(tilt)
    root=Path(c['inputs']['tilt']).parents[1]
    surface=pd.read_parquet(root/'processed/eddy_dataset_processed.parquet',columns=KEY+['Cyc'])
    vertical=pd.read_parquet(c['inputs']['profiles'],columns=KEY+['Depth','xc','yc'])
    vertical=vertical[vertical.Depth.between(0,a['max_depth_m'])].sort_values(KEY+['Depth'])
    stats=vertical.groupby(KEY).agg(deepest=('Depth','max'),shallowest=('Depth','min'),levels=('Depth','size'))
    finite=vertical.assign(good=np.isfinite(vertical[['Depth','xc','yc']]).all(axis=1)).groupby(KEY).good.all()
    stats['finite']=finite
    q=tilt.merge(surface,on=KEY,validate='one_to_one').merge(stats.reset_index(),on=KEY,validate='one_to_one')
    q=q[q.TiltDis.between(10,40)&np.isfinite(q.TiltDir)&q.deepest.ge(600)&q.shallowest.eq(0)&q.levels.ge(8)&q.finite].copy()
    for offset in [-2,-1,1,2]:
        n=stats.reset_index();n.Day-=offset
        n=n.rename(columns={'deepest':'neighbour_deepest','finite':'neighbour_finite','shallowest':'neighbour_shallowest'})
        q=q.merge(n[KEY+['neighbour_deepest','neighbour_finite','neighbour_shallowest']],on=KEY,how='inner',validate='one_to_one')
        q=q[q.neighbour_finite&q.neighbour_shallowest.eq(0)&q.neighbour_deepest.ge(q.deepest)].drop(columns=['neighbour_deepest','neighbour_finite','neighbour_shallowest'])
    counts=q.groupby('Cyc').agg(days=('Day','size'),eddies=('Eddy','nunique')).reset_index()
    q['distance_to_20km']=abs(q.TiltDis-20)
    representatives=q.sort_values(['distance_to_20km','Eddy','Day']).drop_duplicates('Eddy')
    sampled=pd.concat([g.sample(min(len(g),args.sample_per_polarity),random_state=SEED)
                       for _,g in representatives.groupby('Cyc')]).sort_values(KEY)
    sampled.to_csv(out/'sampled_days.csv',index=False);counts.to_csv(out/'eligible_population.csv',index=False)
    indexed=vertical.set_index(KEY).sort_index();rows=[];results={}
    def calculate(eddy,day):
        p=indexed.loc[(eddy,slice(day-2,day+2)),:].reset_index()
        result=method.calculate(p,day,a)
        saved=tilt.set_index(KEY).loc[(eddy,day)]
        np.testing.assert_allclose(result['summary']['TiltDis_km'],saved.TiltDis,rtol=1e-9,atol=1e-9)
        difference=(result['summary']['TiltDir_deg']-saved.TiltDir+180)%360-180
        assert abs(difference)<1e-7,(eddy,day,difference)
        return p,result
    for row in sampled.itertuples():
        p,result=calculate(row.Eddy,row.Day)
        assert result['summary']['contributing_days_min']==5
        rows.append(dict(**metrics(result,p,row.Day),Cyc=row.Cyc))
    table=pd.DataFrame(rows);table.to_csv(out/'screened_candidates.csv',index=False)
    selected=[];used=set()
    for category in ['Straighter','Curved','Variable between days']:
        for cyc in ['AE','CE']:
            pool=table[table.Cyc.eq(cyc)&~table.Eddy.isin(used)].copy()
            if category=='Straighter':
                pool['score']=pool.relative_fit_rmse+pool.relative_temporal_spread+.2*abs(pool.extent_ratio-1)+.01*abs(pool.TiltDis_km-20)
            elif category=='Curved':
                pool['score']=abs(pool.relative_fit_rmse-.25)+.5*abs(pool.extent_ratio-1.6)+.2*pool.relative_temporal_spread
            else:
                pool['score']=abs(pool.relative_temporal_spread-.3)+pool.relative_fit_rmse+.1*abs(pool.extent_ratio-1.2)
            chosen=pool.sort_values(['score','Eddy','Day']).iloc[0].to_dict()
            chosen['category']=category;selected.append(chosen);used.add(int(chosen['Eddy']))
    selection=pd.DataFrame(selected);selection.to_csv(out/'shortlist.csv',index=False)
    oldp,oldresult=calculate(c['example']['Eddy'],c['example']['Day'])
    pd.DataFrame([oldresult['summary']]).to_csv(out/'current_example.csv',index=False)
    fig,axes=plt.subplots(6,2,figsize=(10,19),layout='constrained')
    colours=['#5399cf','#ff993e','#df2429','#a989d4','#a77b6b']
    for i,row in selection.iterrows():
        eddy,day=int(row.Eddy),int(row.Day);p,result=calculate(eddy,day)
        label=f'{chr(65+i)}: {row.Cyc} {eddy}, Day {day} — {row.category}'
        trace=result['trace'];ends=result['fit']['ends'];origin=trace[['x','y']].iloc[0].to_numpy()
        # A common translation for reconstruction and fit preserves intercepts;
        # daily profiles are each referenced to their own surface centre.
        for col,component in enumerate(['xc','yc']):
            ax=axes[i,col]
            for j,(d,g) in enumerate(p.groupby('Day')):
                g=g.sort_values('Depth');ax.plot(g[component]-g[component].iloc[0],g.Depth,color=colours[j],lw=2 if d==day else .8,alpha=.9,label='Reference day' if d==day else None)
            ax.plot(trace[['x','y'][col]]-origin[col],trace.Depth,color='#007f86',lw=2,label='Mean increments')
            ax.plot(ends[:,col]-origin[col],ends[:,2],'k--',lw=1.7,label='p = 0.5 fit')
            ax.set_xlabel(('Model x' if col==0 else 'Model y')+' displacement (km)')
            ax.set_ylim(900,0);ax.grid(alpha=.15)
            if col==0:ax.set_ylabel('Depth (m)')
            ax.set_title(label if col==0 else f'Tilt {row.TiltDis_km:.1f} km; extent {row.MaxProjectedExtent_km:.1f} km',fontsize=10)
            if i==0 and col==1:ax.legend(fontsize=8)
        settings=dict(**a,**c['plot']);settings['dpi']=150
        illustration=method.tilt_plots.plot(eddy,day,p,result['fit'],settings)
        illustration.savefig(out/'figures'/f'{chr(65+i)}_E{eddy}_D{day}_schematic.png',dpi=150,bbox_inches='tight')
        plt.close(illustration)
        p.to_csv(out/f'{chr(65+i)}_source_profiles.csv',index=False)
        for name in ['trace','endpoints']:result[name].to_csv(out/f'{chr(65+i)}_{name}.csv',index=False)
    for extension in ['png','pdf']:fig.savefig(out/'figures'/('candidate_xy_overview.'+extension),dpi=150,bbox_inches='tight')
    plt.close(fig)
    report=['# Delta illustration shortlist','',
        'Illustrative selection, not a representative population sample or estimator comparison.',
        'Eligibility: saved p=0.5 tilt 10–40 km, surface-to-at-least-600 m profiles, at least eight actual levels, finite centres and all five neighbouring days supporting the reference depth range.',
        f'One reference day per eligible eddy closest to 20 km, then up to {args.sample_per_polarity} tracks per polarity sampled with seed {SEED}.',
        'Six distinct tracks selected by explicit geometry/readability scores: straighter, curved, and variable daily shape for AE/CE. Scores and all screened cases are saved. Categories are presentation targets, not physical regimes.',
        'Every screened fit reproduced its saved p=0.5 distance/bearing. Temporal translation is removed; common fit/reconstruction offsets preserve the fitted intercept. x/y are model axes. Projected extent depends on the fitted axis and differs from 2-D maximum displacement.',
        'The current pinned example and canonical figures/config example IDs remain unchanged. Individual previews retain the existing three-panel manuscript style.', '',
        'Selection:', *[f'{chr(65+i)}: {r.Cyc} Eddy {int(r.Eddy)} Day {int(r.Day)}, {r.category}; tilt {r.TiltDis_km:.2f} km; projected extent {r.MaxProjectedExtent_km:.2f} km.' for i,r in selection.iterrows()]]
    (out/'README.md').write_text('\n\n'.join(report)+'\n')
    files=[method.pv.identity(p) for p in sorted(out.rglob('*')) if p.is_file()]
    manifest=dict(created_utc=datetime.now(timezone.utc).isoformat(),status='executed_validated',seed=SEED,screened=len(table),config=c,inputs=[method.pv.identity(Path(c['inputs'][k])) for k in ['profiles','tilt']],surface=method.pv.identity(root/'processed/eddy_dataset_processed.parquet'),code=[method.pv.identity(p) for p in [Path(__file__),Path(method.__file__),Path(method.kernels.__file__),Path(method.tilt_plots.__file__)]],outputs=files)
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(selection[['category','Cyc','Eddy','Day','TiltDis_km','MaxProjectedExtent_km']].to_string(index=False),flush=True)

if __name__=='__main__':main()
