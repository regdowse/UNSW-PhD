"""Layer coverage, seasonal calendar, pooling and matched-window selection."""
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'background'))
import background as b
import background_kernels as k


class BackgroundTests(unittest.TestCase):
    def test_physical_layer_weights_order_and_depth(self):
        z=-np.array([[[25.,125.,350.,750.],[10.,40.,70.,90.]]])
        h=np.array([[1000.,100.]])
        w=k.sigma_layer_weights(z,h,500)
        np.testing.assert_allclose(w.sum(axis=-1),[[500,100]])
        np.testing.assert_allclose(w,k.sigma_layer_weights(z[...,::-1],h,500))
        self.assertAlmostEqual(w[0,0,0],75.)

    def test_full_coverage_required_not_missing_depth_renormalisation(self):
        weights=np.array([[[100.,100.,300.]]])
        values=np.array([[[2.,4.,6.]]])
        self.assertAlmostEqual(k.weighted_mean(values,weights,500).item(),4.8)
        values[0,0,-1]=np.nan
        self.assertTrue(np.isnan(k.weighted_mean(values,weights,500).item()))
        self.assertTrue(np.isnan(k.weighted_mean(np.ones((1,1,3)),weights/2,500).item()))

    def test_window_calendar_wrap_and_leap_day(self):
        day=int((pd.Timestamp('2000-01-01')-k.ORIGIN).days)
        for window in [31,61,91]:
            weights=k.window_weights(day,window)
            self.assertEqual(weights.sum(),window)
            self.assertGreater(weights[11],0)
            self.assertGreater(weights[0],0)
        feb28=int((pd.Timestamp('2000-02-28')-k.ORIGIN).days)
        np.testing.assert_equal(k.window_weights(feb28,31),k.window_weights(feb28+1,31))
        with self.assertRaises(ValueError):k.window_weights(day,30)

    def test_attach_weights_and_daily_contrast(self):
        table=pd.DataFrame(dict(Eddy=[1],Day=[365],ic=[0],jc=[0]))
        climatology={f'm{m:02d}_{name}':np.array([[float(m)]]) for m in range(1,13) for name in k.FIELDS}
        d=k.attach(table,climatology,31)
        expected=np.dot(k.window_weights(365,31),np.arange(1,13))/31
        self.assertAlmostEqual(d.u_surface.iloc[0],expected)
        self.assertAlmostEqual(d.u_200_500.iloc[0],expected)
        self.assertAlmostEqual(d.surface_minus_deep_east_ms.iloc[0],0.)
        climatology['m01_u_500'][0,0]=np.nan
        self.assertTrue(np.isnan(k.attach(table,climatology,31).u_500.iloc[0]))

    def test_monthly_reduction_weights_days_not_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            paths=[]
            for index,(value,count) in enumerate([(2.,1),(10.,3)]):
                payload={}
                for month in range(1,13):
                    for name in k.FIELDS:
                        suffix=f'm{month:02d}_{name}'
                        payload['sum_'+suffix]=np.array([[value*count]])
                        payload['count_'+suffix]=np.array([[count]])
                path=Path(tmp)/f'{index}.npz';k.atomic_npz(path,**payload);paths.append(path)
            d=k.reduce_partitions(paths,Path(tmp)/'monthly.npz')
            self.assertEqual(d['m01_u_surface'].item(),8.)

    def test_match_windows_and_keep_depth_separate_from_dominance(self):
        s=pd.DataFrame(dict(Eddy=[1,2,3],Day=[1]*3,Cyc=['AE','CE','AE'],regime=['planetary']*3,
            target_population=['deep_planetary','deep_planetary','not_targeted'],
            direction_valid=[True]*3,h=[3500.,3500.,2000.],ic=[0,0,0],jc=[0,1,0]))
        bg=s[b.KEYS+['ic','jc']].copy()
        for field in k.FIELDS:bg[field]=1.
        backgrounds={w:bg.copy() for w in [31,61,91]}
        backgrounds[31].loc[1,'u_500']=np.nan
        grid=SimpleNamespace(h=np.array([[4000.,4000.]]),mask_rho=np.ones((1,2)))
        audit,samples=b.select(s,backgrounds,grid)
        for sample in samples.values():self.assertEqual(sample.Eddy.tolist(),[1])
        self.assertIn('incomplete background',audit.selection_status.iloc[1])
        self.assertEqual(audit.regime.tolist(),s.regime.tolist())
        self.assertIn('outside deep',audit.selection_status.iloc[2])

    def test_day_weighted_median_and_track_resampling(self):
        d=pd.DataFrame(dict(Eddy=[1,1,1,2],value=[0.,0.,0.,10.]))
        result=k.cluster_median(d,'value',n_boot=200,seed=42)
        self.assertEqual(result[0],0.)
        self.assertEqual(result,k.cluster_median(d,'value',n_boot=200,seed=42))
        self.assertEqual(result[1:],(0.,10.))

    def test_product_rejects_changed_sampling_indices(self):
        s=pd.DataFrame(dict(Eddy=[1],Day=[1],Cyc=['AE'],regime=['planetary'],
            target_population=['deep_planetary'],direction_valid=[True],h=[3500.],ic=[0],jc=[0]))
        bg=s[b.KEYS+['ic','jc']].copy();bg['jc']=1
        for field in k.FIELDS:bg[field]=1.
        grid=SimpleNamespace(h=np.ones((1,2))*4000,mask_rho=np.ones((1,2)))
        with self.assertRaises(ValueError):b.select(s,{91:bg},grid)


if __name__=='__main__':unittest.main()
