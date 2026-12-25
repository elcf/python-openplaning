"""Shared fixtures for the test suite."""
import warnings

from openplaning import PlaningBoat


def example_boat(**overrides):
    """Returns the Savitsky '76 example vessel used in the README."""
    beam = 7.315
    length = 24.38
    lcg = 10.67
    vcg = beam / 7
    params = dict(
        speed=13.07, weight=827400, beam=beam, lcg=lcg, vcg=vcg, r_g=0.25 * length,
        beta=15, epsilon=0, vT=vcg, lT=lcg, loa=length, H_sig=1.402,
        Lf=0.3048, sigma=1.0, delta=5,
        wetted_lengths_type=3, roughness_penalty_type=2,
    )
    params.update(overrides)
    return PlaningBoat(**params)


class QuietWarnings:
    """Mixin that hides the range-of-applicability warnings during each test.

    It also restores the global warning filters, which the library modifies.
    """

    def setUp(self):
        catcher = warnings.catch_warnings()
        catcher.__enter__()
        self.addCleanup(catcher.__exit__, None, None, None)
        warnings.simplefilter('ignore', UserWarning)
