"""PV-frame geometry, profile support, population separation and day-weighted CIs."""
import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'composites'))
import composites as c


class CompositeTests(unittest.TestCase):
    def inputs(self):
        surface=pd.DataFrame(dict(Eddy=[1,2,3],Day=[1,1,1],Cyc=['AE','AE','CE'],
            regime=['planetary','mixed','topographic'],target_population=['deep_planetary','not_targeted','not_targeted'],
            direction_valid=[True]*3,PV_grad_theta=[0.,90.,0.]))
        profiles=pd.DataFrame(dict(Eddy=[1,1,1,2,2,3,3],Day=[1]*7,Depth=[0.,500.,1100.,0.,500.,0.,500.],
            xc=[10.,11.,999.,20.,21.,30.,31.],yc=[20.,20.,999.,30.,30.,40.,40.],
            Rc=[10.]*7,Omega=[1e-5]*7,q11=[1.]*7,q12=[0.]*7,q22=[1.]*7))
        return surface,profiles

    def test_depth_selection_does_not_relabel_other_depth_as_mixed(self):
        s,v=self.inputs();audit,m=c.prepare(s,v,0.,1000.)
        self.assertEqual(audit.regime.tolist(),s.regime.tolist())
        self.assertEqual(m.Eddy.unique().tolist(),[1,2])
        self.assertTrue((m.Depth<=1000).all())
        self.assertIn('outside targeted depth',audit.selection_status.iloc[2])

    def test_own_surface_reference_and_translation_invariance(self):
        s,v=self.inputs();_,a=c.prepare(s,v,0.,1000.)
        shifted=v.copy();shifted['xc']+=100.;shifted['yc']-=40.
        _,b=c.prepare(s,shifted,0.,1000.)
        np.testing.assert_allclose(a[['along_km','perp_km']],b[['along_km','perp_km']])
        np.testing.assert_allclose(a.loc[a.Depth.eq(0),['along_km','perp_km']],0,atol=0)

    def test_missing_surface_profile_does_not_manufacture_reference(self):
        s,v=self.inputs();v=v[~(v.Eddy.eq(1)&v.Depth.eq(0))]
        audit,m=c.prepare(s,v,0.,1000.)
        self.assertFalse(m.Eddy.eq(1).any())
        self.assertIn('no valid surface',audit.selection_status.iloc[0])

    def test_frame_projection_and_left_sign(self):
        angle=np.deg2rad(-20.)
        # North and west geographic vectors, independently rotated into model axes.
        east=np.array([0.,-1.]);north=np.array([1.,0.])
        x=np.cos(angle)*east+np.sin(angle)*north
        y=-np.sin(angle)*east+np.cos(angle)*north
        along,perp=c.rotate_centres(x,y,0.,angle)
        np.testing.assert_allclose(along,[1.,0.],atol=1e-15)
        np.testing.assert_allclose(perp,[0.,1.],atol=1e-15)
        np.testing.assert_allclose(np.hypot(along,perp),np.hypot(x,y))

    def test_day_weighted_bootstrap_and_reproducibility(self):
        m=pd.DataFrame(dict(Eddy=[1,1,1,2],Day=[1,2,3,1],Depth=[500.]*4,xc=[0.,0.,0.,10.],yc=[0.]*4))
        a=c.tools.centre_statistics(m,[500.],n_boot=100,seed=7)
        self.assertAlmostEqual(a.mean_xc.iloc[0],2.5)
        pd.testing.assert_frame_equal(a,c.tools.centre_statistics(m,[500.],n_boot=100,seed=7))
        m['xc']=[2.,-2.,2.,-2.]
        self.assertEqual(c.tools.centre_statistics(m,[500.],100,7).mean_xc.iloc[0],0.)
        self.assertGreater(m.xc.abs().mean(),0.)

    def test_duplicate_keys_rejected(self):
        s,v=self.inputs()
        with self.assertRaises(ValueError):c.prepare(s,pd.concat([v,v.iloc[:1]]),0.,1000.)

    def test_levels_outside_cap_do_not_enter_profile_qc(self):
        s,v=self.inputs();deep=v[v.Depth.eq(1100.)].copy();deep['q11']=-1.
        audit,a=c.prepare(s,v,0.,1000.)
        audit,b=c.prepare(s,pd.concat([v,deep]),0.,1000.)
        pd.testing.assert_frame_equal(a,b)


if __name__=='__main__':unittest.main()
