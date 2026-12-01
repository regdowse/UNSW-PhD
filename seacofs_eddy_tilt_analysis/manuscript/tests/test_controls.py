"""Fixed depths, sample matching, normalisation and track-clustered day weighting."""
import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'controls'))
import controls as c
import control_tools as ct
import shape_tools as st
import alignment_tools as at


class ControlsTests(unittest.TestCase):
    def test_fixed_levels_fail_instead_of_interpolating(self):
        profile=pd.DataFrame(dict(Depth=[0.,100.,200.]))
        c.require_levels(profile,[0.,100.])
        with self.assertRaises(ValueError):c.require_levels(profile,[0.,150.])

    def test_depth_matching_requires_all_properties_at_all_levels(self):
        data=pd.DataFrame(dict(Eddy=[1,1,2],Day=[1,1,1],Depth=[0.,100.,0.],
                              abs_Omega=[1.,1.,1.],AR=[2.,2.,2.],TiltDis=[10.]*3,Cyc=['AE']*3))
        matched=ct.matched_depths(data,[0.,100.])
        self.assertEqual(matched.Eddy.tolist(),[1,1])
        data.loc[1,'AR']=np.nan
        self.assertTrue(ct.matched_depths(data,[0.,100.]).empty)

    def test_normalise_before_summary_with_surface_radius(self):
        data=pd.DataFrame(dict(Eddy=[1,1],Day=[1,2],TiltDis=[10.,20.]))
        surface=data.assign(Rc=[10.,40.])
        a=ct.with_normalised_tilt(data,surface)
        np.testing.assert_allclose(a.tilt_over_surface_Rc,[1.,.5])
        self.assertAlmostEqual(a.tilt_over_surface_Rc.median(),.75)
        surface.loc[1,'Rc']=0
        self.assertTrue(np.isnan(ct.with_normalised_tilt(data,surface).tilt_over_surface_Rc.iloc[1]))

    def test_alignment_rotation_and_axial_sign_invariance(self):
        frame=pd.DataFrame(dict(q11=[.25,1.,.625,1.],q12=[0.,0.,-.375,0.],q22=[1.,.25,.625,1.]))
        g=st.ellipse_geometry(frame,20.)
        np.testing.assert_allclose(st.axial_difference(g.MajorBearing.iloc[:3],[110.,20.,65.]),0,atol=1e-10)
        self.assertTrue(np.isnan(g.MajorBearing.iloc[3]))
        np.testing.assert_allclose(st.axial_difference([10.,190.],[20.,20.]),[-10.,-10.])

    def test_day_weighting_and_reproducible_cluster_interval(self):
        kwargs=dict(equal_eddy=False,n_boot=100,seed=42,min_eddies=2)
        a=at.cluster_interval([0.,10.],[3,1],**kwargs)
        self.assertAlmostEqual(a[0][0],2.5)
        b=at.cluster_interval([0.,10.],[3,1],**kwargs)
        for x,y in zip(a,b):np.testing.assert_array_equal(x,y)
        equal=at.cluster_interval([0.,10.],[3,1],**dict(kwargs,equal_eddy=True))
        self.assertAlmostEqual(equal[0][0],5.)

    def test_environment_joins_current_latitude_and_requires_common_sample(self):
        s=pd.DataFrame(dict(Eddy=[1,2],Day=[1,1],Cyc=['AE','CE'],TiltDis=[10.,20.],lat=[-30.,-35.]))
        p=pd.DataFrame(dict(Eddy=[1,2],Day=[1,1],beta=[1.,1.],PV_grad_mag=[1e-13,0.]))
        e,audit=c.environment_data(s,p)
        self.assertEqual(e.lat.tolist(),[-30.]);self.assertEqual(audit.keep.tolist(),[True,False])

    def test_directional_axis_ratio_qc_precedes_depth_matching(self):
        data=pd.DataFrame(dict(Eddy=[1,1,2,2],Day=[1]*4,ShapeDepth=[0.,100.,0.,100.],
            Q_valid=[True]*4,AxisRatio=[1.3,1.05,1.3,1.4],TiltDis=[10.]*4,AlignmentDeg=[20.]*4))
        selected=st.select_rows(data,directional=True,min_ar=1.1,min_tilt=5.,max_ar=5.)
        matched=st.matched_depth_sample(selected,[0.,100.])
        self.assertEqual(matched.Eddy.tolist(),[2,2])


if __name__=='__main__':unittest.main()
