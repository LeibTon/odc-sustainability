"""The proposed constellations and random positions for their satellites.

Paper: Methodology, "Orbits and Object Populations".
"""
from dataclasses import dataclass

import numpy as np

from . import orbits
from . import parameters as P

# the three choices of local time that are tested
ORBIT_CHOICES = {"same direction": [18.0],
                 "both directions": [6.0, 18.0],
                 "any local time": None}


@dataclass(frozen=True)
class ShellGroup:
    name: str
    lowest_km: float
    highest_km: float
    inclination_deg: float
    shells: int
    planes_per_shell: int
    satellites_per_plane: int

    @property
    def satellites(self):
        return self.shells * self.planes_per_shell * self.satellites_per_plane

    @property
    def middle_altitude_km(self):
        return 0.5 * (self.lowest_km + self.highest_km)

    @property
    def sun_synchronous(self):
        return self.inclination_deg > 90


def spacex_groups():
    return [ShellGroup(name, low, high, 0.5 * (inc_low + inc_high), shells, planes, per_plane)
            for name, low, high, inc_low, inc_high, shells, planes, per_plane
            in P.SPACEX_LAYOUT]


def random_fleet_states(local_times, rng):
    """Positions, velocities and operator of every proposed satellite.

    local_times  list of local times used by Sun-synchronous planes, or None
                 for any local time
    """
    # operator, satellites, lowest km, highest km, inclination (None = Sun-synchronous)
    parts = [("SpaceX", group.satellites, group.lowest_km, group.highest_km,
              None if group.sun_synchronous else group.inclination_deg)
             for group in spacex_groups()]
    parts += [(name, count, low, high, None)
              for name, (count, low, high) in P.PENDING_APPLICANTS.items()]
    half_spread = P.LOCAL_TIME_HALF_SPREAD_H
    positions, velocities, operators = [], [], []
    for operator, count, low, high, inclination_deg in parts:
        altitude = rng.uniform(low, high, count)
        if inclination_deg is None:
            inclination = np.radians(orbits.sun_synchronous_inclination_deg(altitude))
            if local_times is None:
                local_time = rng.uniform(0, 24, count)
            else:
                local_time = (rng.choice(local_times, count)
                              + rng.uniform(-half_spread, half_spread, count))
            node = orbits.node_for_local_time(local_time)
        else:
            inclination = np.radians(inclination_deg)
            node = rng.uniform(0, 2 * np.pi, count)
        position, velocity = orbits.circular_orbit_states(
            altitude, inclination, node, rng.uniform(0, 2 * np.pi, count))
        positions.append(position)
        velocities.append(velocity)
        operators += [operator] * count
    return np.vstack(positions), np.vstack(velocities), np.array(operators)


def band_satellite_states(rng, band, count):
    """Dawn-dusk satellites spread over an altitude band; these do the looking."""
    altitude = rng.uniform(band[0], band[1], count)
    local_time = 18.0 + rng.uniform(-P.LOCAL_TIME_HALF_SPREAD_H,
                                    P.LOCAL_TIME_HALF_SPREAD_H, count)
    inclination = np.radians(orbits.sun_synchronous_inclination_deg(altitude))
    return orbits.circular_orbit_states(altitude, inclination,
                                        orbits.node_for_local_time(local_time),
                                        rng.uniform(0, 2 * np.pi, count))
