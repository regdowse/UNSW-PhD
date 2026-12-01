"""Scientific checks for the isolated Figure 11 experiment."""
import unittest
import numpy as np
import pandas as pd
import experiment as exp


class ExperimentChecks(unittest.TestCase):
    def test_geographic_sign_and_units(self):
        np.testing.assert_allclose(
            exp.signed_zonal_tilt([10, 10, 10, 10, 10], [0, 90, 180, 270, 450]),
            [0, 10, 0, -10, 10], atol=1e-12)

    def test_integer_weighted_median_matches_explicit_repeated_days(self):
        values = np.array([-7., 1., 4., 20.])
        weights = np.array([[1, 1, 0, 0], [0, 3, 0, 1], [0, 0, 0, 0],
                            [2, 0, 3, 2], [1, 0, 0, 1]])
        expected = [np.median(np.repeat(values, w)) if w.sum() else np.nan for w in weights]
        np.testing.assert_allclose(exp.weighted_medians(values, weights), expected, equal_nan=True)

    def test_binned_bootstrap_matches_explicit_whole_track_resampling(self):
        # Unequal track lengths and tracks crossing bins make independent day
        # sampling or accidental equal-track weighting produce different results.
        data = pd.DataFrame([
            dict(Cyc=cyc, Eddy=eddy + offset, Day=day,
                 surface_minus_deep_east_ms=.01 if day % 2 else .03,
                 zonal_tilt_km=2. * eddy + day)
            for cyc, offset in [('AE', 0), ('CE', 100)]
            for eddy in range(5) for day in range(eddy + 1)])
        settings = dict(shear_edges_ms=[0., .02, .04], seed=42,
                        bootstrap_replicates=200, minimum_eddies_for_interval=2)
        members, summary = exp.bin_statistics(data, settings)
        self.assertEqual(summary.eddy_days.sum(), len(data))
        for polarity_index, cyc in enumerate(['AE', 'CE']):
            group = members[members.Cyc.eq(cyc)]
            tracks = [p for _, p in group.groupby('Eddy', sort=True)]
            rng = np.random.default_rng(settings['seed'] + polarity_index)
            weights = rng.multinomial(len(tracks), np.full(len(tracks), 1 / len(tracks)), size=200)
            for b in range(2):
                boot = []
                for w in weights:
                    sample = np.concatenate([np.tile(p.loc[p.shear_bin.eq(b), exp.TILT], count)
                                             for p, count in zip(tracks, w)])
                    if len(sample):
                        boot.append(np.median(sample))
                row = summary[summary.Cyc.eq(cyc) & summary.bin.eq(b)].iloc[0]
                np.testing.assert_allclose([row.ci_low_km, row.ci_high_km], np.quantile(boot, [.025, .975]))
                self.assertEqual(row.bootstrap_valid_replicates, len(boot))
        # Bin boundaries are left inclusive and right exclusive.
        boundary = data.copy()
        boundary[exp.SHEAR] = .02
        assigned, _ = exp.bin_statistics(boundary, settings)
        self.assertTrue(assigned.shear_bin.eq(1).all())


if __name__ == '__main__':
    unittest.main()
