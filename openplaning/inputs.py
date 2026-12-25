"""Input data for :class:`PlaningBoat`."""
from dataclasses import dataclass


@dataclass(frozen=True)
class BoatInputs:
    """Required input data for :class:`PlaningBoat`.

    Pass it to :meth:`PlaningBoat.from_inputs`. The instance is immutable; use :func:`dataclasses.replace` to make variations.

    Attributes:
        speed (float): Speed (m/s). Must be positive.
        weight (float): Weight (N). Must be positive.
        beam (float): Beam (m). Must be positive.
        lcg (float): Longitudinal center of gravity, measured from the stern (m).
        vcg (float): Vertical center of gravity, measured from the keel (m).
        r_g (float): Radius of gyration (m). Must be positive.
        beta (float): Deadrise (deg). Must be between 0 and 90, exclusive.
        epsilon (float): Thrust angle w.r.t. keel, CCW with body-fixed origin at 9 o'clock (deg).
        vT (float): Thrust vertical distance, measured from keel, and positive up (m).
        lT (float): Thrust horizontal distance, measured from stern, and positive forward (m).
    """

    # Operating condition
    speed: float
    # Hull and mass
    weight: float
    beam: float
    lcg: float
    vcg: float
    r_g: float
    beta: float
    # Propulsion
    epsilon: float
    vT: float
    lT: float

    def __post_init__(self):
        # Written as "not x > 0" so that NaN is rejected too
        for name in ('speed', 'weight', 'beam', 'r_g'):
            value = getattr(self, name)
            if not value > 0:
                raise ValueError('{0} must be positive, got {1}'.format(name, value))
        if not 0 < self.beta < 90:
            raise ValueError('beta must be between 0 and 90 deg, got {0}'.format(self.beta))
