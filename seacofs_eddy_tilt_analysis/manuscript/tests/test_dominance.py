"""Magnitude-only classifications and explicit directional sample contracts."""
import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'pv_dominance'))
import dominance as d


class DominanceTests(unittest.TestCase):
    def test_thresholds_and_invalid_inputs(self):
        labels=d.classify([2,1,1,0,1,0,-1,np.nan,np.inf],
                          [1,2,1,1,0,0,1,1,1])
        self.assertEqual(labels.tolist(),['planetary','topographic','mixed','topographic',
            'planetary','unclassified','unclassified','unclassified','unclassified'])
        with self.assertRaises(ValueError):d.classify([1],[1],1)

    def test_scaling_and_component_swap(self):
        p=np.array([2.,1.,3.,1.,0.]);t=np.array([1.,2.,2.,0.,1.])
        np.testing.assert_array_equal(d.classify(p,t),d.classify(p*1e-15,t*1e-15))
        swapped={'planetary':'topographic','topographic':'planetary','mixed':'mixed'}
        self.assertEqual(d.classify(t,p).tolist(),[swapped[x] for x in d.classify(p,t)])

    def inputs(self):
        s=pd.DataFrame(dict(Eddy=[1,1,1],Day=[1,2,3],Cyc=['AE']*3,lon=[154.,155.,154.75]))
        t=s[d.KEYS].assign(TiltDis=[4.99,5.,10.],TiltDir=[359.,1.,np.inf])
        p=s[d.KEYS].assign(PV_grad_plan_mag=[2.,1.,2.],PV_grad_topo_mag=[1.,2.,1.],
             PV_grad_mag=[1.,1.,1.],PV_grad_theta=[1.,359.,0.],h=[100.,5000.,100.])
        settings=dict(dominance_factor=2.,direction_min_tilt_km=5.,shelf_longitude_deg=154.75,
                      water_depth_threshold_m=3000.)
        return s,t,p,settings

    def test_raw_daily_classification_and_direction_threshold(self):
        s,t,p,settings=self.inputs();a=d.prepare(s,t,p,settings)
        self.assertEqual(a.regime.tolist(),['planetary','topographic','planetary'])
        self.assertEqual(a.direction_valid.tolist(),[False,True,False])
        self.assertAlmostEqual(a.dtheta_PV_grad.iloc[1],2.)
        self.assertEqual(a.shelf_class.iloc[2],'Off-shelf')
        # Depth affects target selection, never magnitude-only classification.
        p['h']=[9000.,1.,500.]
        np.testing.assert_array_equal(a.regime,d.prepare(s,t,p,settings).regime)

    def test_missing_and_duplicate_product_keys_rejected(self):
        s,t,p,settings=self.inputs()
        with self.assertRaises(ValueError):d.prepare(s,t,p.iloc[:2],settings)
        with self.assertRaises(ValueError):d.prepare(s,t,pd.concat([p,p.iloc[:1]]),settings)

    def test_missing_pv_reference_excludes_only_direction(self):
        s,t,p,settings=self.inputs();p['PV_grad_mag']=0.
        a=d.prepare(s,t,p,settings)
        self.assertEqual(a.regime.tolist(),['planetary','topographic','planetary'])
        self.assertFalse(a.direction_valid.any())

    def test_depth_boundaries_and_wrong_depth_not_relabelled_mixed(self):
        count=8
        s=pd.DataFrame(dict(Eddy=np.arange(count),Day=np.ones(count),Cyc=['AE']*count,lon=[155.]*count))
        t=s[d.KEYS].assign(TiltDis=5.,TiltDir=0.)
        p=s[d.KEYS].assign(PV_grad_plan_mag=[2.]*3+[1.]*3+[2.,1.],
            PV_grad_topo_mag=[1.]*3+[2.]*3+[1.,2.],PV_grad_mag=1.,PV_grad_theta=0.,
            h=[2999.,3000.,3001.,2999.,3000.,3001.,np.nan,-1.])
        settings=self.inputs()[-1];a=d.prepare(s,t,p,settings)
        self.assertEqual(a.regime.tolist(),['planetary']*3+['topographic']*3+['planetary','topographic'])
        self.assertEqual(a.target_population.tolist(),['not_targeted','deep_planetary','deep_planetary',
            'shallow_topographic','shallow_topographic','not_targeted','not_targeted','not_targeted'])
        self.assertEqual(a.depth_selection_status.iloc[6],'invalid water depth')
        self.assertEqual(a.depth_selection_status.iloc[7],'invalid water depth')
        inventory,summary=d.tables(a,dict(settings,alignment_tolerance_deg=45.))
        self.assertEqual(inventory.eddy_days.sum(),count)
        targets=summary[(summary.scope=='All')&summary.population.ne('all_depths')]
        self.assertEqual(targets.eddy_days.sum(),4)


if __name__=='__main__':unittest.main()
