"""PV units, geometry, vector averaging and peak-amplitude separation."""
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'pv'))
import pv
import pv_kernels as k
import pv_plots as plots


class PVTests(unittest.TestCase):
    def setUp(self):
        x=np.arange(-10.,11.)
        X,Y=np.meshgrid(x,x,indexing='ij')
        self.grid=SimpleNamespace(x_grid=x,y_grid=x,X_grid=X,Y_grid=Y,
            h=np.full(X.shape,4000.),f=-8e-5+Y*1000*2e-11,
            angle=0.,mask_rho=np.ones(X.shape))
        self.surface=pd.DataFrame([dict(Eddy=1,Day=1,xc=0.,yc=0.,Rc=8.,
                                       q11=1.,q12=0.,q22=1.,w=2e-5)])
        self.vertical=pd.DataFrame(dict(Eddy=[1,1,1,1],Day=[1]*4,
                                       Depth=[0.,200.,400.,1100.],w=[2e-5,-5e-5,5e-5,9e-5]))
        self.settings=dict(chunk_rows=10,peak_vorticity_max_depth_m=1000.)

    def test_flat_bottom_planetary_gradient_and_peak_separation(self):
        a=pv.calculate(self.surface,self.vertical,self.grid,self.settings)
        np.testing.assert_allclose(a.PV_grad_mag,2e-11/4000,rtol=1e-12,atol=0)
        np.testing.assert_allclose(a.PV_grad_topo_mag,0,atol=0)
        np.testing.assert_allclose(a.PV_grad_theta,0,atol=1e-12)
        self.assertEqual(a.w_surface.iloc[0],2e-5)
        self.assertEqual(a.w_peak_signed_s1.iloc[0],-5e-5)
        self.assertEqual(a.w_peak_depth_m.iloc[0],200.)
        self.assertFalse(any('smooth' in c or c.startswith('Tilt') for c in a))
        pv.validate(a)

    def test_vorticity_gradient_per_metre(self):
        args=(2e-5,8.,1.,.2,2.)
        x,y,eps=1.3,.7,1e-4
        a=k._esp_gaussian_vorticity(*args,x,y)
        plus=k._esp_gaussian_vorticity(*args,x+eps,y)['zeta']
        minus=k._esp_gaussian_vorticity(*args,x-eps,y)['zeta']
        np.testing.assert_allclose(a['dzeta_dx'],(plus-minus)/(2*eps*1000),rtol=1e-7)
        centre=k._esp_gaussian_vorticity(*args,0,0)
        self.assertEqual(centre['zeta'],args[0])

    def test_invalid_ellipse_not_assigned_gradient(self):
        bad=self.surface.assign(q11=-1.)
        a=pv.calculate(bad,self.vertical,self.grid,self.settings)
        self.assertTrue(a.PV_grad_mag.isna().all())
        self.assertEqual(a.PV_footprint_n.iloc[0],0)

    def test_duplicate_profile_keys_rejected(self):
        with self.assertRaises(ValueError):
            pv.calculate(self.surface,pd.concat([self.vertical,self.vertical.iloc[:1]]),
                         self.grid,self.settings)

    def test_slope_sign_and_vector_closure(self):
        self.grid.h=4000.+self.grid.X_grid*10
        a=pv.calculate(self.surface,self.vertical,self.grid,self.settings)
        self.assertGreater(a.PV_grad_topo_x.iloc[0],0)
        pv.validate(a)
        altered=a.copy();altered['PV_grad_y']+=1e-13
        with self.assertRaises(ValueError):pv.validate(altered)

    def test_geographic_cardinals_on_rotated_grid(self):
        # At +90 degrees, grid +x is north and grid +y is west.
        x,y=plots.geographic_to_grid([1.,0.],[0.,1.],np.pi/2)
        np.testing.assert_allclose(x,[0.,1.],atol=1e-15)
        np.testing.assert_allclose(y,[-1.,0.],atol=1e-15)
        # Actual grid: a geographic east arrow points +20 degrees from model +x.
        x,y=plots.geographic_to_grid(1.,0.,np.deg2rad(-20.))
        self.assertAlmostEqual(np.degrees(np.arctan2(y,x)),20.)

    def test_rotation_preserves_magnitude_and_inverts_grid_conversion(self):
        east=np.array([0.,1.,-2.,3.]);north=np.array([1.,0.,4.,-3.])
        for angle in [0.,-.3490658503988659,.7]:
            x,y=plots.geographic_to_grid(east,north,angle)
            np.testing.assert_allclose(np.hypot(x,y),np.hypot(east,north),rtol=1e-14)
            np.testing.assert_allclose(np.cos(angle)*x-np.sin(angle)*y,east,atol=1e-14)
            np.testing.assert_allclose(np.sin(angle)*x+np.cos(angle)*y,north,atol=1e-14)

    def test_both_plotted_arrow_types_use_model_coordinates(self):
        from matplotlib.quiver import Quiver
        from matplotlib.text import Annotation
        import matplotlib.pyplot as plt
        self.grid.angle=np.deg2rad(-20.)
        product=pv.calculate(self.surface,self.vertical,self.grid,self.settings)
        rows=self.surface.assign(Cyc='AE').merge(product,on=pv.KEYS,validate='one_to_one')
        fig,axes,_=plots.plot_gradient_examples(rows,self.grid,title=False)
        try:
            local=plots.local_esp_fields(rows.iloc[0],self.grid)
            arrows=local.iloc[::max(1,int(np.ceil(len(local)/120)))];ok=np.isfinite(arrows.environment_mag)
            # Independently invert the grid-to-geographic relation used by the kernel.
            a=self.grid.angle;c,s=np.cos(a),np.sin(a)
            expected_x=c*arrows.environment_east[ok]+s*arrows.environment_north[ok]
            expected_y=-s*arrows.environment_east[ok]+c*arrows.environment_north[ok]
            quiver=next(obj for obj in axes[0].collections if isinstance(obj,Quiver))
            np.testing.assert_allclose(quiver.U,expected_x,rtol=1e-12,atol=1e-28)
            np.testing.assert_allclose(quiver.V,expected_y,rtol=1e-12,atol=1e-28)
            arrow=next(obj for obj in axes[0].texts if isinstance(obj,Annotation))
            row=rows.iloc[0];dx,dy=np.array(arrow.xy)-[row.xc,row.yc]
            norm=np.hypot(dx,dy);m=np.hypot(row.PV_grad_x,row.PV_grad_y)
            np.testing.assert_allclose([dx/norm,dy/norm],
                [(c*row.PV_grad_x+s*row.PV_grad_y)/m,(-s*row.PV_grad_x+c*row.PV_grad_y)/m])
            self.assertAlmostEqual(norm,.38*max(40.,1.4*row.Rc))
        finally:plt.close(fig)


if __name__=='__main__': unittest.main()
