import contextlib
import io
import unittest

import numpy as np

from helpers import QuietWarnings, example_boat


class TestSteadyTrim(QuietWarnings, unittest.TestCase):

    def test_readme_example(self):
        """Values printed in the README example output."""
        boat = example_boat()
        boat.get_steady_trim()
        boat.get_forces()
        self.assertAlmostEqual(boat.tau, 2.878945, places=5)
        self.assertAlmostEqual(boat.z_wl, 0.1384811, places=6)
        np.testing.assert_allclose(boat.net_force[1:3], [0, 0], atol=1e-3)
        np.testing.assert_allclose(boat.net_force[0], 72980.79, rtol=1e-6)


class TestEquationsOfMotion(QuietWarnings, unittest.TestCase):

    def setUp(self):
        super().setUp()
        self.boat = example_boat()
        self.boat.get_steady_trim()
        self.boat.get_eom_matrices()

    def test_readme_matrices(self):
        np.testing.assert_allclose(self.boat.mass_matrix, [[501800.8, 67648.82], [67648.82, 2.046024e7]], rtol=1e-6)
        np.testing.assert_allclose(self.boat.damping_matrix, [[447299.8, -8182636], [3078703, 2.909537e7]], rtol=1e-6)
        np.testing.assert_allclose(self.boat.restoring_matrix, [[1325673, -2390482], [4940227, 5.375431e7]], rtol=1e-6)

    def test_restoring_heave_terms_match_finite_difference(self):
        step = 1e-6
        self.boat.eta_3 = step
        self.boat.get_forces()
        upper = self.boat.net_force[1:3].copy()
        self.boat.eta_3 = -step
        self.boat.get_forces()
        lower = self.boat.net_force[1:3].copy()
        np.testing.assert_allclose(self.boat.restoring_matrix[:, 0], -(upper - lower) / (2 * step), rtol=1e-4)

    def test_porpoising(self):
        self.boat.check_porpoising()
        (eigen_result, settling_time), (chart_result, tau_crit) = self.boat.porpoising
        self.assertFalse(eigen_result)
        self.assertFalse(chart_result)
        self.assertAlmostEqual(settling_time, 7.097941, places=5)
        self.assertAlmostEqual(tau_crit, 9.955598, places=5)

    def test_porpoising_time_domain_estimate(self):
        self.boat.check_porpoising(stepEstimateType=2)
        self.assertGreater(self.boat.porpoising[0][1], 0)

    def test_porpoising_computes_missing_matrices(self):
        boat = example_boat()
        with self.assertWarnsRegex(UserWarning, 'No Equation Of Motion'):
            boat.check_porpoising()
        self.assertEqual(boat.mass_matrix.shape, (2, 2))


class TestSeawayBehavior(QuietWarnings, unittest.TestCase):

    def test_savitsky_76(self):
        boat = example_boat()
        boat.get_steady_trim()
        boat.get_seaway_behavior()
        self.assertAlmostEqual(boat.R_AW, 29716.1, delta=0.1)
        np.testing.assert_allclose(boat.avg_impact_acc, [0.3082269, 0.754686], rtol=1e-5)

    def test_fridsma_71(self):
        # (tau, beta, H_sig, speed, R_AW). Reference values from the original
        # scipy.interpolate.interp2d implementation on SciPy 1.13.1.
        cases = [
            (3.5, 10, 1.4, 13.07, 26027.45052680),
            (5.3, 22.5, 3.0, 20, 98153.57398200),
            (4, 15, 1.4, 13.07, 35220.71331661),
            (9, 34, 5.0, 13.07, 49039.49908148),  # outside the chart range
        ]
        for tau, beta, H_sig, speed, R_AW in cases:
            with self.subTest(tau=tau, beta=beta, H_sig=H_sig, speed=speed):
                boat = example_boat(tau=tau, beta=beta, H_sig=H_sig, speed=speed, seaway_drag_type=2)
                boat.get_seaway_behavior()
                np.testing.assert_allclose(boat.R_AW, R_AW, rtol=1e-8)

    def test_missing_inputs_get_defaults(self):
        boat = example_boat(loa=None, H_sig=None)
        with self.assertWarnsRegex(UserWarning, 'has not been specified'):
            boat.get_seaway_behavior()
        self.assertEqual(boat.H_sig, 0.5 * boat.beam)
        self.assertEqual(boat.loa, 3 * boat.beam)


class TestPrintDescription(QuietWarnings, unittest.TestCase):

    def test_prints_all_sections(self):
        boat = example_boat()
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            boat.print_description()
        for section in ('---VESSEL---', '---ATTITUDE---', '---RUNNING GEOMETRY---', '---PORPOISING---', '---BEHAVIOR IN WAVES---'):
            self.assertIn(section, output.getvalue())


if __name__ == '__main__':
    unittest.main()
