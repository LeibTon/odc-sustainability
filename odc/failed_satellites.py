"""A satellite that fails: how long it stays up and whether it is hit.

Paper: Methodology, "Decay and Failed Satellites".

    decay rate    da/dt = -C_D (sigma/m) rho(h) sqrt(mu a)      (circular orbit)
    lifetime      tau = time to fall to the reentry altitude
    risk          P_f = 1 - exp( - integral of Gamma_f(h(t)) dt )

Gamma_f counts only objects that cannot maneuver. With R the failed
satellite's radius, Gamma_f = K0 R^2 + 2 K1 R + K2, so one set of
coefficients per altitude serves every satellite size.
"""
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from . import atmosphere, catalog, encounters, orbits
from . import parameters as P

STEP_KM = 5.0
SUN_SYNCHRONOUS_INCLINATION_DEG = 98.5


# ---- decay ----------------------------------------------------------------
def time_at_each_altitude(start_km, area_to_mass, density=None):
    """Altitudes (km) and years spent in each 5 km step on the way down."""
    if density is None:
        density = atmosphere.solar_cycle_average_density()
    edges = np.arange(P.REENTRY_ALTITUDE_KM, start_km + 1e-9, STEP_KM)
    if start_km - edges[-1] > 1e-6:            # last, partial step
        edges = np.append(edges, start_km)
    middles = 0.5 * (edges[:-1] + edges[1:])
    rho = np.exp(np.interp(middles, atmosphere.ALTITUDES_KM, np.log(density)))
    radius_m = (P.EARTH_RADIUS_KM + middles) * 1000
    fall_rate = (P.DRAG_COEFFICIENT * area_to_mass * rho
                 * np.sqrt(P.EARTH_GM * 1e9 * radius_m))            # m/s
    years = np.diff(edges) * 1000 / fall_rate / P.SECONDS_PER_YEAR
    return middles, years


def lifetime_years(start_km, area_to_mass, density=None):
    return float(time_at_each_altitude(start_km, area_to_mass, density)[1].sum())


def lowest_altitude_outlasting(years, area_to_mass):
    """Lowest starting altitude whose natural lifetime exceeds `years`."""
    for altitude in range(300, 1101, 5):
        if lifetime_years(altitude, area_to_mass) > years:
            return altitude
    return None


# ---- collision flux -------------------------------------------------------
def flux_coefficients(objects, altitude_km, inclination_deg, local_time=None,
                      seed=P.RANDOM_SEED):
    """(K0, K1, K2) per failed satellite per year at one altitude.

    local_time  local time of a Sun-synchronous orbit, or None for any plane
    """
    rng = np.random.default_rng(seed + int(altitude_km) + int(10 * inclination_deg))
    near = catalog.reaching_altitudes(objects, altitude_km, altitude_km)
    count = len(near["semi_major_axis"])
    totals = np.zeros(3)
    if count == 0:
        return totals
    targets = P.TARGETS_PER_SNAPSHOT
    spread = P.LOCAL_TIME_HALF_SPREAD_H
    for _ in range(P.SNAPSHOTS):
        if local_time is None:
            node = rng.uniform(0, 2 * np.pi, targets)
        else:
            node = orbits.node_for_local_time(local_time + rng.uniform(-spread, spread, targets))
        positions, velocities = orbits.circular_orbit_states(
            np.full(targets, altitude_km), np.radians(inclination_deg), node,
            rng.uniform(0, 2 * np.pi, targets))
        object_positions, object_velocities = orbits.random_catalog_states(near, rng)
        _, hit, speed = encounters.pairs_within_search_radius(
            positions, velocities, object_positions, object_velocities)
        radius = near["radius_km"][hit]
        totals += [speed.sum(), (speed * radius).sum(), (speed * radius**2).sum()]
    return totals * encounters.RATE_FACTOR / (targets * P.SNAPSHOTS)


def non_maneuverable_objects():
    population = catalog.load()
    return catalog.select(population, ~population["is_operational"])


def flux_profiles():
    """Coefficients on the altitude grid for the two kinds of orbit."""
    objects = non_maneuverable_objects()
    orbit_types = {"sun-synchronous": (SUN_SYNCHRONOUS_INCLINATION_DEG, 18.0),
                   "30 degree": (30.0, None)}
    profiles = {}
    with ProcessPoolExecutor(max_workers=P.PROCESSES) as pool:
        for name, (inclination, local_time) in orbit_types.items():
            jobs = [pool.submit(flux_coefficients, objects, h, inclination, local_time)
                    for h in P.FAILED_FLUX_ALTITUDES_KM]
            profiles[name] = np.array([job.result() for job in jobs])
    return profiles


def collision_risk_and_lifetime(start_km, satellite, profile):
    """(P_f, years in orbit) of one satellite that fails at start_km."""
    altitudes, years = time_at_each_altitude(start_km, satellite.area_to_mass)
    k0, k1, k2 = (np.interp(altitudes, P.FAILED_FLUX_ALTITUDES_KM, profile[:, i], left=0.0)
                  for i in range(3))
    radius = satellite.radius_km
    rate_per_year = k0 * radius**2 + 2 * k1 * radius + k2
    expected_hits = float(np.sum(rate_per_year * years))
    return float(1 - np.exp(-expected_hits)), float(years.sum())
