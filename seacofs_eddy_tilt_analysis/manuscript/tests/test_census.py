"""Scientific invariants for census selections and estimators."""
import unittest
from types import SimpleNamespace

import numpy as np
import pandas as pd

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "census"))
import census


class CensusTests(unittest.TestCase):
    def setUp(self):
        self.config = census.load_config(Path(census.__file__).with_suffix('.json'))
        self.grid = SimpleNamespace(
            X_grid=np.array([[0., 0.], [100., 100.]]),
            Y_grid=np.array([[0., 100.], [0., 100.]]),
            h=np.full((2, 2), 5000.), mask_rho=np.ones((2, 2)),
            lat_rho=np.array([[-32., -34.], [-32., -34.]]),
            lon_rho=np.array([[156., 156.], [158., 158.]]))
        self.surface = pd.DataFrame(dict(Eddy=[1, 1, 1, 2], Day=[1, 2, 3, 1],
                                         Cyc=['AE']*3+['CE'], Rc=[10., 10., 0., 20.],
                                         xc=[0., 0., 100., 100.], yc=[0., 100., 0., 100.]))
        self.tilt = self.surface[census.KEYS].assign(TiltDis=[4.99, 5., 10., 30.],
                                                   TiltDir=[359., 1., np.inf, 180.])

    def test_threshold_radius_and_regions(self):
        d = census.prepare(self.surface, self.tilt, self.grid, self.config)
        self.assertEqual(d.valid_tilt.sum(), 4)
        self.assertEqual(d.valid_direction.tolist(), [False, True, False, True])
        self.assertEqual(d.Region.tolist(), ['U1', 'D1', 'U2', 'D2'])
        self.assertTrue(np.isnan(d.loc[2, 'tilt_over_Rc']))

    def test_duplicate_and_orphan_keys_fail(self):
        with self.assertRaises(ValueError):
            census.prepare(self.surface, pd.concat([self.tilt, self.tilt.iloc[:1]]),
                           self.grid, self.config)
        orphan = self.tilt.copy()
        orphan.loc[0, 'Eddy'] = 99
        with self.assertRaises(ValueError):
            census.prepare(self.surface, orphan, self.grid, self.config)

    def test_land_fallback_starts_at_grid_point_not_eddy_centre(self):
        # The eddy at y=20 is nearest land (0,0). That land cell is nearest
        # wet (40,0), although the eddy itself is closer to wet (0,50).
        self.grid.X_grid = np.array([[0., 0.], [40., 40.]])
        self.grid.Y_grid = np.array([[0., 50.], [0., 50.]])
        self.grid.mask_rho[0, 0] = 0
        self.surface.loc[0, 'yc'] = 20.
        d = census.prepare(self.surface, self.tilt, self.grid, self.config)
        self.assertEqual(d.Region.tolist(), ['U2', 'D1', 'U2', 'D2'])
        self.assertEqual(d.valid_tilt.tolist(), [True]*4)
        self.assertEqual(d.valid_direction.tolist(), [False, True, False, True])

    def test_missing_centres_remain_unassigned(self):
        self.surface.loc[0, 'xc'] = np.nan
        d = census.prepare(self.surface, self.tilt, self.grid, self.config)
        self.assertTrue(pd.isna(d.loc[0, 'Region']))

    def test_circular_mean_and_cancellation(self):
        angle, r = census.circular_mean([359, 1])
        self.assertLess(abs((angle+180) % 360-180), 1e-10)
        self.assertGreater(r, .99)
        self.assertTrue(np.isnan(census.circular_mean([0, 180])[0]))

    def test_day_weighting_differs_from_eddy_weighting(self):
        d = pd.DataFrame(dict(Cyc=['AE']*4, Eddy=[1, 1, 1, 2], Day=[1, 2, 3, 1],
                              TiltDis=[0., 0., 0., 20.], tilt_over_Rc=[0., 0., 0., 2.],
                              Sector=['Upstream']*4, Region=['U1']*4))
        s = census.summaries(d)
        s = s[(s.scope == 'All') & (s.Cyc == 'AE') & (s.metric == 'TiltDis')]
        self.assertEqual(s.loc[s.unit == 'eddy_day', 'mean'].iloc[0], 5.)
        self.assertEqual(s.loc[s.unit == 'per_eddy_mean', 'mean'].iloc[0], 10.)

    def test_rose_wrap_and_count_conservation(self):
        d = pd.DataFrame(dict(TiltDis=[5., 10., 30., 100.], TiltDir=[359., 1., 180., 360.]))
        counts, _, _ = census.rose_counts(d, self.config['plot'])
        self.assertEqual(counts.sum(), 4)
        self.assertEqual(counts[:, 0].sum(), 3)


if __name__ == '__main__':
    unittest.main()
