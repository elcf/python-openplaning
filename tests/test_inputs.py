import dataclasses
import inspect
import unittest

import numpy as np

from openplaning import BoatInputs, PlaningBoat

from helpers import QuietWarnings, example_boat


def example_inputs(**overrides):
    """Returns the required inputs of the vessel from helpers.example_boat()."""
    boat = example_boat()
    values = {field.name: getattr(boat, field.name) for field in dataclasses.fields(BoatInputs)}
    values.update(overrides)
    return BoatInputs(**values)


class TestBoatInputs(unittest.TestCase):

    def test_fields_match_required_arguments(self):
        parameters = inspect.signature(PlaningBoat).parameters.values()
        required = [p.name for p in parameters if p.default is p.empty]
        self.assertEqual([field.name for field in dataclasses.fields(BoatInputs)], required)

    def test_is_immutable(self):
        with self.assertRaises(dataclasses.FrozenInstanceError):
            example_inputs().speed = 1

    def test_rejects_invalid_values(self):
        cases = [(name, value) for name in ('speed', 'weight', 'beam', 'r_g') for value in (0, -1, float('nan'))]
        cases += [('beta', value) for value in (0, 90, -5, float('nan'))]
        for name, value in cases:
            with self.subTest(name=name, value=value):
                with self.assertRaisesRegex(ValueError, name):
                    example_inputs(**{name: value})

    def test_replace_validates_again(self):
        with self.assertRaises(ValueError):
            dataclasses.replace(example_inputs(), speed=-1)


class TestFromInputs(QuietWarnings, unittest.TestCase):

    def test_matches_constructor(self):
        options = dict(loa=24.38, H_sig=1.402, Lf=0.3048, sigma=1.0, delta=5, wetted_lengths_type=3, roughness_penalty_type=2)
        boat = PlaningBoat.from_inputs(example_inputs(), **options)
        expected = example_boat()
        self.assertEqual(vars(boat).keys(), vars(expected).keys())
        boat.get_steady_trim()
        expected.get_steady_trim()
        self.assertEqual((boat.tau, boat.z_wl), (expected.tau, expected.z_wl))


class TestGravityForce(QuietWarnings, unittest.TestCase):

    def test_follows_weight(self):
        boat = example_boat()
        boat.weight = 500000
        np.testing.assert_array_equal(boat.gravity_force, [0, -500000, 0])

    def test_changing_weight_matches_new_boat(self):
        changed = example_boat()
        changed.get_steady_trim()
        changed.weight = 500000
        changed.get_steady_trim()
        new = example_boat(weight=500000)
        new.get_steady_trim()
        self.assertAlmostEqual(changed.tau, new.tau, places=5)
        self.assertAlmostEqual(changed.z_wl, new.z_wl, places=5)


if __name__ == '__main__':
    unittest.main()
