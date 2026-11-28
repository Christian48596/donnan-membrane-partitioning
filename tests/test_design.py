"""Independent structural and statistical checks for prospective designs."""
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.linalg import solve_triangular

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
from hpm.design import (BASIS_NAMES, build_design, identifiability_diagnostics,
                        salinity_basis, simulate_power, simulate_smooth_power)


class IdentifiabilityDesign(unittest.TestCase):
    def setUp(self):
        self.I = np.geomspace(.1, 3., 5)

    def test_two_coion_identity_explains_degeneracy_for_every_basis(self):
        # Solve the two-ion contrast directly, independent of design assembly.
        z = np.array([-1., -2.])
        r = np.array([.181, .230])
        coefficients = np.linalg.solve(np.column_stack([-z, z*z/r]), z*z/2)
        np.testing.assert_allclose(coefficients, [-.371212121212, .157689393939], rtol=1e-10)
        for basis in BASIS_NAMES:
            for salts in (3, 4):
                d = identifiability_diagnostics(self.I, basis, salts, False)
                self.assertEqual(d["variance_rank_gain"], 0)
                self.assertEqual(d["smin_informative"], 0.)
        undefined = simulate_power(self.I, both_signs=False, trials=10)
        self.assertFalse(undefined["test_defined"])
        self.assertTrue(np.isnan(undefined["power"]))

    def test_both_signs_supply_basis_specific_independent_directions(self):
        for basis, gain in zip(BASIS_NAMES, (1, 1, 2, 4)):
            d = identifiability_diagnostics(self.I, basis)
            self.assertEqual(d["variance_rank_gain"], gain)
            self.assertEqual(d["rank_null"], 4 + 3*gain)
            self.assertEqual(d["rank_alt"], 4 + 4*gain)
            self.assertGreater(d["smin_informative"], 0.)
            np.testing.assert_array_equal(salinity_basis(self.I, basis)[0], 0.)

    def test_covariance_pairs_only_one_salt_and_concentration(self):
        d = build_design(self.I, rho=.5)
        covariance = d.cholesky @ d.cholesky.T
        for k, (salt, level, ion) in enumerate(d.rows):
            for j, (salt2, level2, ion2) in enumerate(d.rows):
                expected = 1. if k == j else (.5 if salt == salt2 and level == level2 else 0.)
                self.assertAlmostEqual(covariance[k, j], expected, 14)
        W = solve_triangular(d.cholesky, np.eye(len(d.rows)), lower=True)
        np.testing.assert_allclose(W @ covariance @ W.T, np.eye(len(d.rows)), atol=1e-14)

    def test_radius_rescaling_preserves_the_nuisance_span(self):
        base = identifiability_diagnostics(self.I)
        scaled = identifiability_diagnostics(self.I, radii={"Na": .204, "Mg": .144,
                                                           "Cl": .362, "SO4": .460})
        self.assertEqual(base["rank_alt"], scaled["rank_alt"])
        self.assertAlmostEqual(base["smin_informative"], scaled["smin_informative"], 12)

    def test_false_positive_and_inaccessible_onset(self):
        for rho in (-.5, 0., .5):
            null = simulate_power(self.I, amplitude=0., rho=rho, trials=1500)
            outside = simulate_power(self.I, onset=4., rho=rho, trials=1500)
            self.assertEqual(null["rejections"], outside["rejections"])
            self.assertGreater(null["power"], .025)
            self.assertLess(null["power"], .075)
            self.assertLess(null["wilson_low"], null["power"])
            self.assertGreater(null["wilson_high"], null["power"])

    def test_primary_design_numerical_regression_and_basis_penalty(self):
        result = simulate_power(self.I)
        self.assertEqual(result["rejections"], 1452)
        self.assertAlmostEqual(result["power"], .484, 14)
        smooth = simulate_smooth_power(self.I, "log")
        flexible = simulate_smooth_power(self.I, "free_levels")
        self.assertGreater(smooth["power"], flexible["power"])
        self.assertEqual(smooth["df_gain"], 1)
        self.assertEqual(flexible["df_gain"], 4)

    def test_invalid_inputs_cannot_silently_change_the_design(self):
        for I in ([.1], [.1, .1], [1., .1], [0., 1.], [.1, np.nan]):
            with self.assertRaises(ValueError):
                build_design(I)
        for kwargs in ({"rho": 1.}, {"rho": np.nan}, {"n_salts": 0},
                       {"n_salts": 3.5}, {"n_salts": True}, {"both_signs": "yes"},
                       {"radii": {"Na": 0.}}, {"radii": {"Mg": np.inf}},
                       {"radii": {"unknown": .1}}, {"basis_name": "unknown"},
                       {"both_signs": False, "rho": .5}):
            with self.assertRaises(ValueError):
                build_design(self.I, **kwargs)
        for kwargs in ({"amplitude": -1.}, {"onset": 0.}, {"onset": .05}, {"trials": 0},
                       {"trials": 2.5}, {"sigma": 0.}, {"alpha": 1.}):
            with self.assertRaises(ValueError):
                simulate_power(self.I, **kwargs)


if __name__ == "__main__":
    unittest.main()
