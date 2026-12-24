import unittest

import numpy as np

from helpers import QuietWarnings, example_boat


class TestForces(QuietWarnings, unittest.TestCase):

    def solve_forces(self, **overrides):
        boat = example_boat(**{'tau': 4, 'z_wl': 0.1, **overrides})
        boat.get_forces()
        return boat

    def test_hydrodynamic_force_components(self):
        boat = self.solve_forces()
        F_x, F_z, M_cg = boat.hydrodynamic_force
        tau = np.radians(boat.tau)
        self.assertAlmostEqual(F_z, boat.C_Lbeta * 0.5 * boat.rho * boat.speed**2 * boat.beam**2, delta=1e-6)
        self.assertAlmostEqual(F_x, F_z * np.tan(tau), delta=1e-6)
        self.assertAlmostEqual(M_cg, -F_z / np.cos(tau) * (boat.lcg - boat.lcp), delta=1e-6)

    def test_thrust_balances_horizontal_force(self):
        boat = self.solve_forces()
        self.assertAlmostEqual(boat.thrust_force[0], -boat.net_force[0])

    def test_optional_forces_are_zero_when_disabled(self):
        boat = self.solve_forces(Lf=0, C_shape=0, LD_change=None)
        np.testing.assert_array_equal(boat.flap_force, [0, 0, 0])
        np.testing.assert_array_equal(boat.air_resistance, [0, 0, 0])
        np.testing.assert_array_equal(boat.lift_change, [0, 0, 0])
        self.assertEqual(boat.deltaC_L, 0)

    def test_flap_force(self):
        boat = self.solve_forces()
        F_x, F_z, M_cg = boat.flap_force
        self.assertGreater(F_z, 0)
        self.assertAlmostEqual(F_x, 0.0052 * F_z * (boat.tau + boat.delta))
        self.assertAlmostEqual(M_cg, -F_z * (boat.lcg - 0.6 * boat.beam))

    def test_air_resistance(self):
        boat = self.solve_forces(l_air=12, h_air=4, b_air=7, C_shape=0.5)
        tau = np.radians(boat.tau)
        height = np.sin(tau) * (boat.l_air - boat.L_K) + np.cos(tau) * boat.h_air
        area = max(height * boat.b_air * boat.C_shape, 0)
        self.assertAlmostEqual(boat.air_resistance[0], 0.5 * boat.rho_air * boat.C_D * area * boat.speed**2)
        self.assertEqual(boat.air_resistance[1], 0)

    def test_hull_roughness_increases_friction(self):
        for roughness_penalty_type in (1, 2):
            with self.subTest(roughness_penalty_type=roughness_penalty_type):
                smooth = self.solve_forces(ahr=0, roughness_penalty_type=roughness_penalty_type)
                rough = self.solve_forces(roughness_penalty_type=roughness_penalty_type)
                self.assertEqual(smooth.deltaC_f, 0)
                self.assertGreater(rough.deltaC_f, 0)
                self.assertGreater(rough.skin_friction[0], smooth.skin_friction[0])

    def test_roughness_lift_change(self):
        boat = self.solve_forces(LD_change=-1.1)
        self.assertGreater(np.linalg.norm(boat.lift_change), 0)
        self.assertAlmostEqual(boat.deltaC_L, boat.lift_change[1] / (0.5 * boat.rho * boat.speed**2 * boat.beam**2))

    def test_low_froude_number_warns(self):
        boat = example_boat(speed=4)
        with self.assertWarnsRegex(UserWarning, 'Beam Froude number'):
            boat.get_forces()


if __name__ == '__main__':
    unittest.main()
