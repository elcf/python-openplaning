import unittest

import numpy as np

from helpers import QuietWarnings, example_boat


def keel_length(boat):
    """Eq. 9.50 of Faltinsen 2005."""
    tau = np.radians(boat.tau)
    return boat.lcg + boat.vcg / np.tan(tau) - boat.z_wl / np.sin(tau)


class TestWettedLengths(QuietWarnings, unittest.TestCase):

    def check_common(self, boat):
        self.assertAlmostEqual(boat.L_K, keel_length(boat))
        self.assertAlmostEqual(boat.L_C, boat.L_K - boat.x_s)
        self.assertAlmostEqual(boat.T, boat.L_K * np.sin(np.radians(boat.tau)))

    def test_faltinsen_wave_rise(self):
        boat = example_boat(wetted_lengths_type=1, tau=4, z_wl=0.1)
        boat.get_geo_lengths()
        self.check_common(boat)
        x_s = 0.5 * boat.beam * np.tan(np.radians(15)) / ((1 + boat.z_max) * np.radians(4))
        self.assertAlmostEqual(boat.x_s, x_s)
        self.assertAlmostEqual(boat.lambda_W, (boat.L_K + boat.L_C) / (2 * boat.beam))

    def test_savitsky_64(self):
        boat = example_boat(wetted_lengths_type=2, tau=4, z_wl=0.1)
        boat.get_geo_lengths()
        self.check_common(boat)
        x_s = boat.beam / np.pi * np.tan(np.radians(15)) / np.tan(np.radians(4))
        self.assertAlmostEqual(boat.x_s, x_s)
        self.assertAlmostEqual(boat.lambda_W, (boat.L_K + boat.L_C) / (2 * boat.beam))

    def test_savitsky_76(self):
        boat = example_boat(wetted_lengths_type=3, tau=4, z_wl=0.1)
        boat.get_geo_lengths()
        self.check_common(boat)
        lambda_C = boat.L_C / boat.beam
        self.assertAlmostEqual(boat.lambda_W, (boat.L_K / boat.beam + lambda_C) / 2 + 0.03)

    def test_z_max_cubic_interpolation_matches_table(self):
        boat = example_boat(wetted_lengths_type=1, z_max_type=2)
        boat.get_geo_lengths()
        self.assertAlmostEqual(float(boat.z_max), 0.5361)  # Table 8.3, 15 deg

    def test_z_max_polynomial_is_close_to_table(self):
        boat = example_boat(wetted_lengths_type=1, z_max_type=1)
        boat.get_geo_lengths()
        self.assertAlmostEqual(boat.z_max, 0.5361, delta=0.005)

    def test_keel_length_is_never_negative(self):
        boat = example_boat(z_wl=10)
        boat.get_geo_lengths()
        self.assertEqual(boat.L_K, 0)

    def test_dry_chines_warn(self):
        for wetted_lengths_type in (1, 2, 3):
            with self.subTest(wetted_lengths_type=wetted_lengths_type):
                boat = example_boat(wetted_lengths_type=wetted_lengths_type, z_wl=2.4)
                with self.assertWarnsRegex(UserWarning, 'without wetted chines'):
                    boat.get_geo_lengths()
                self.assertEqual(boat.L_C, 0)
                self.assertAlmostEqual(boat.x_s, boat.L_K)

    def test_deadrise_outside_table_warns(self):
        boat = example_boat(wetted_lengths_type=1, beta=45)
        with self.assertWarnsRegex(UserWarning, 'outside the interpolation range'):
            boat.get_geo_lengths()


if __name__ == '__main__':
    unittest.main()
