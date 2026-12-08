"""Comparisons with published numbers. Not pass/fail: the sources use other
dates, populations and methods, so the gap itself is the information."""
import json

import numpy as np
from scipy.spatial import cKDTree
from sgp4 import omm
from sgp4.api import Satrec, SatrecArray, jday

from odc import catalog, encounters, failed_satellites, orbits, satellite_design
from odc import parameters as P

ELEMENT_FILES = ["active", "cosmos-2251-debris", "iridium-33-debris", "fengyun-1c-debris"]
# Thiele et al. (arXiv 2512.09643): seconds between passes under 1 km in LEO, 2025
THIELE_ANALYTIC_S, THIELE_SIMULATED_S = 36.0, 44.0
# Starcloud filing: years to decay from 850 km at this area-to-mass ratio
STARCLOUD_ALTITUDE_KM, STARCLOUD_AREA_TO_MASS, STARCLOUD_YEARS = 850, 0.221, 16.2
STARLINK_REPORTED_MANEUVERS = 40.0           # per satellite per year


def seconds_between_close_approaches(snapshots=60, step_days=0.0274):
    """From real positions (SGP4) of active satellites and three debris clouds."""
    satellites = []
    for stem in ELEMENT_FILES:
        with open(P.DATA_DIR / f"{stem}.json", encoding="utf-8") as handle:
            for record in json.load(handle):
                satellite = Satrec()
                try:
                    omm.initialize(satellite, record)
                except (ValueError, KeyError):
                    continue
                satellites.append(satellite)
    day, fraction = jday(*P.ANALYSIS_EPOCH)
    error, positions, velocities = SatrecArray(satellites).sgp4(
        np.full(snapshots, day), fraction + step_days * np.arange(snapshots))
    altitude = np.linalg.norm(positions[:, 0, :], axis=1) - P.EARTH_RADIUS_KM
    keep = (error == 0).all(axis=1) & (altitude >= 450) & (altitude <= 1900)
    positions, velocities = positions[keep], velocities[keep]
    rate = 0.0
    for k in range(snapshots):
        pairs = cKDTree(positions[:, k]).query_pairs(P.SEARCH_RADIUS_KM, output_type="ndarray")
        speed = np.linalg.norm(velocities[pairs[:, 0], k] - velocities[pairs[:, 1], k], axis=1)
        rate += encounters.RATE_FACTOR * speed.sum() / snapshots
    return P.SECONDS_PER_YEAR / rate


def starlink_like_maneuvers(altitude_km, inclination_deg=53.0):
    """Against every tracked object except Starlink."""
    population = catalog.load()
    others = catalog.select(population, ~population["is_starlink"])
    near = catalog.reaching_altitudes(others, altitude_km, altitude_km)
    radius = satellite_design.communications_satellite().radius_km
    totals = encounters.EncounterTotals({"communications": radius})
    rng = np.random.default_rng(P.RANDOM_SEED)
    targets = P.TARGETS_PER_SNAPSHOT
    for _ in range(P.SNAPSHOTS):
        positions, velocities = orbits.circular_orbit_states(
            np.full(targets, altitude_km), np.radians(inclination_deg),
            rng.uniform(0, 2 * np.pi, targets), rng.uniform(0, 2 * np.pi, targets))
        other_positions, other_velocities = orbits.random_catalog_states(near, rng)
        _, hit, speed = encounters.pairs_within_search_radius(
            positions, velocities, other_positions, other_velocities)
        totals.add(speed, near["radius_km"][hit])
    counts = totals.per_year(targets * P.SNAPSHOTS)
    return counts["maneuvers"][encounters.case_name()]["communications"]


def run(report, results):
    report.section("Comparisons with published values")
    interval = seconds_between_close_approaches()
    report.compare("seconds between passes under 1 km (analytic)", interval, THIELE_ANALYTIC_S)
    report.compare("seconds between passes under 1 km (simulated)", interval, THIELE_SIMULATED_S)
    years = failed_satellites.lifetime_years(STARCLOUD_ALTITUDE_KM, STARCLOUD_AREA_TO_MASS)
    report.compare("lifetime from 850 km (years), Starcloud", years, STARCLOUD_YEARS)
    for altitude in (480.0, 550.0):
        report.compare(f"maneuvers per year at {altitude:g} km, Starlink",
                       starlink_like_maneuvers(altitude), STARLINK_REPORTED_MANEUVERS)
