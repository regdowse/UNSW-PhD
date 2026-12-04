"""Reference support, temporal weights, fit geometry and projected-extent meaning."""
import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tilt_method'))
import tilt_method as t


class TiltMethodTests(unittest.TestCase):
    def settings(self):
        return dict(window_days=5,temporal_sigma_days=1.,depth_interval_m=10,max_depth_m=1000,
            min_depth_range_m=200,min_points=5,bearing_offset_deg=20.,variance_epsilon=1e-10)

    def fixture(self):
        z=np.arange(0,601,10.)
        return pd.concat([pd.DataFrame(dict(Eddy=1,Day=day,Depth=z,
            xc=100+day+z*.01,yc=300-day+z*.02)) for day in range(5)],ignore_index=True)

    def test_known_line_distance_bearing_and_upper_labels(self):
        result=t.calculate(self.fixture(),2,self.settings())
        s=result['summary']
        self.assertAlmostEqual(s['TiltDis_km'],590*np.hypot(.01,.02))
        self.assertAlmostEqual(s['TiltDir_deg'],(np.degrees(np.arctan2(-.01,-.02))+20)%360)
        self.assertEqual(s['FitDepthMax_m'],590)
        self.assertEqual(s['MaxProjectedExtent_km'],600*np.hypot(.01,.02))
        np.testing.assert_allclose(result['endpoints'].projected_position_km.diff().iloc[-1],s['TiltDis_km'])

    def test_reference_limit_precedes_reconstruction(self):
        p=self.fixture();p=p[~p.Day.eq(2)|p.Depth.le(400)]
        first=t.calculate(p,2,self.settings())
        changed=p.copy();changed.loc[changed.Depth.gt(400),'xc']+=10000
        changed.loc[changed.Depth.gt(400),'yc']-=9000
        second=t.calculate(changed,2,self.settings())
        np.testing.assert_allclose(first['fit']['ends'],second['fit']['ends'],atol=1e-10)
        self.assertEqual(first['summary']['FitDepthMax_m'],390)

    def test_shallow_and_missing_reference_cannot_borrow_neighbours(self):
        for p in [self.fixture().loc[lambda d:~d.Day.eq(2)|d.Depth.le(200)],
                  self.fixture().loc[lambda d:~d.Day.eq(2)]]:
            with self.assertRaises(ValueError):t.calculate(p,2,self.settings())

    def test_gaussian_mean_but_unweighted_depth_variance(self):
        p=self.fixture();p['xc']=np.where(p.Day.eq(2),p.Depth*.01,0.);p['yc']=0.
        result=t.calculate(p,2,self.settings())
        w=np.exp(-.5*np.arange(-2,3)**2)
        self.assertAlmostEqual(result['summary']['TiltDis_km'],590*.01*w[2]/w.sum())
        a=result['trace']
        self.assertAlmostEqual(a.mean_dx_km.iloc[0],.1*w[2]/w.sum())
        self.assertAlmostEqual(a.variance_dx_km2.iloc[0],np.var([0,0,.1,0,0],ddof=1))
        self.assertAlmostEqual(a.weight.iloc[0],1/np.sqrt(np.var([0,0,.1,0,0],ddof=1)+1e-10))

    def test_nonlinear_published_and_updated_regressions(self):
        # Independent numeric references; first-interval variance is below epsilon.
        x=np.array([.2,.4,-.1,.3,.6]);y=np.array([.1,-.2,.4,.1,-.3])
        ax=np.array([1e-6,.1,.5,.2,.05]);ay=np.array([2e-6,.02,.04,.1,.3])
        p=pd.concat([pd.DataFrame(dict(Eddy=1,Day=day,Depth=np.arange(0,51,10),
            xc=np.r_[0,np.cumsum(x+(day-2)*ax)],yc=np.r_[0,np.cumsum(y+(day-2)*ay)]))
            for day in range(5)],ignore_index=True)
        for power,expected in [(1.,(1.1074374837319254,289.8450576284933)),
                                (.5,(1.051820352710479,284.3579901113863))]:
            a=self.settings();a.update(max_depth_m=50,min_depth_range_m=40,weight_power=power)
            s=t.calculate(p,2,a)['summary']
            np.testing.assert_allclose([s['TiltDis_km'],s['TiltDir_deg']],expected,rtol=1e-11,atol=1e-11)

    def test_default_power_and_invalid_powers(self):
        a=self.settings();default=t.calculate(self.fixture(),2,a)
        a['weight_power']=.5;explicit=t.calculate(self.fixture(),2,a)
        pd.testing.assert_frame_equal(default['trace'],explicit['trace'])
        for power in [-.5,np.nan,np.inf]:
            a['weight_power']=power
            with self.assertRaises(ValueError):t.calculate(self.fixture(),2,a)

    def test_daily_translation_does_not_change_fit(self):
        p=self.fixture();first=t.calculate(p,2,self.settings())
        p['xc']+=p.Day**2*10;p['yc']-=p.Day*123
        second=t.calculate(p,2,self.settings())
        np.testing.assert_allclose(first['fit']['ends'],second['fit']['ends'],atol=1e-10)

    def test_incomplete_neighbours_remain_calendar_gaps(self):
        p=self.fixture().loc[lambda d:~d.Day.eq(1)]
        result=t.calculate(p,2,self.settings())
        self.assertTrue(result['intervals'].loc[lambda d:d.Day.eq(1),'dx_km'].isna().all())
        self.assertTrue(result['trace'].contributing_days.eq(4).all())

    def test_projected_extent_differs_from_pairwise_distance(self):
        result=t.calculate(self.fixture(),2,self.settings())
        d=result['projected'];ref=d[d.Day.eq(2)]
        span=np.ptp(ref.projected_position_km)
        self.assertAlmostEqual(span,result['summary']['MaxProjectedExtent_km'])
        # A perpendicular excursion contributes to 2-D distance but not this projection.
        axis=(result['fit']['ends'][1,:2]-result['fit']['ends'][0,:2])/result['summary']['TiltDis_km']
        perpendicular=np.array([-axis[1],axis[0]])
        self.assertAlmostEqual(perpendicular@axis,0.)
        self.assertAlmostEqual(np.ptp(np.array([[0.,0.],perpendicular*100])@axis),0.,places=10)

    def test_duplicate_profiles_and_invalid_sigma_rejected(self):
        p=self.fixture()
        with self.assertRaises(ValueError):t.calculate(pd.concat([p,p.iloc[:1]]),2,self.settings())
        a=self.settings();a['temporal_sigma_days']=0
        with self.assertRaises(ValueError):t.calculate(p,2,a)


if __name__=='__main__':unittest.main()
