"""Results, "Close Approaches": approaches and maneuvers of working satellites.

Two viewpoints:
    SpaceX satellite    meets today's objects and the four other fleets
    outside satellite   meets today's objects and all five fleets
"""
import numpy as np
from scipy.spatial import cKDTree

from odc import catalog, encounters, fleets, orbits, satellite_design
from odc import parameters as P

# viewpoint -> operator whose satellites are left out
VIEWPOINTS = {"SpaceX satellite": "SpaceX", "outside satellite": None}


def looking_radii():
    """Radius of the two satellites whose maneuvers are counted."""
    return {s.name: s.radius_km for s in satellite_design.area_study_satellites()}


def data_center_radius():
    return satellite_design.area_study_satellites()[1].radius_km


def among_todays_objects(band):
    objects = catalog.reaching_altitudes(catalog.load(), *band)
    rng = np.random.default_rng(P.RANDOM_SEED)
    totals = encounters.EncounterTotals(looking_radii())
    for _ in range(P.SNAPSHOTS):
        positions, velocities = fleets.band_satellite_states(rng, band, P.TARGETS_PER_SNAPSHOT)
        object_positions, object_velocities = orbits.random_catalog_states(objects, rng)
        _, hit, speed = encounters.pairs_within_search_radius(
            positions, velocities, object_positions, object_velocities)
        totals.add(speed, objects["radius_km"][hit])
    return totals.per_year(P.TARGETS_PER_SNAPSHOT * P.SNAPSHOTS)


def added_by_proposed_fleets(band, targets=20_000, draws=40):
    """For each viewpoint and orbit choice, what the fleets add."""
    margin = P.SEARCH_RADIUS_KM + 1
    other_radius = data_center_radius()
    results = {view: {} for view in VIEWPOINTS}
    for choice, local_times in fleets.ORBIT_CHOICES.items():
        rng = np.random.default_rng(P.RANDOM_SEED)
        totals = {view: encounters.EncounterTotals(looking_radii()) for view in VIEWPOINTS}
        for _ in range(draws):
            positions, velocities, operators = fleets.random_fleet_states(local_times, rng)
            altitude = np.linalg.norm(positions, axis=1) - P.EARTH_RADIUS_KM
            in_band = (altitude > band[0] - margin) & (altitude < band[1] + margin)
            positions, velocities = positions[in_band], velocities[in_band]
            operators = operators[in_band]
            own_positions, own_velocities = fleets.band_satellite_states(rng, band, targets)
            _, hit, speed = encounters.pairs_within_search_radius(
                own_positions, own_velocities, positions, velocities)
            for view, left_out in VIEWPOINTS.items():
                counted = operators[hit] != left_out if left_out else np.ones(len(hit), bool)
                totals[view].add(speed[counted], other_radius)
        for view in VIEWPOINTS:
            results[view][choice] = totals[view].per_year(targets * draws)
    return results


def between_operators(draws=5):
    """Approaches and maneuvers between different operators, each pair once."""
    combined_radius = 2 * data_center_radius()
    results = {}
    for choice, local_times in fleets.ORBIT_CHOICES.items():
        rng = np.random.default_rng(P.RANDOM_SEED)
        speeds, involves_inclined = [], []
        for _ in range(draws):
            positions, velocities, operators = fleets.random_fleet_states(local_times, rng)
            pairs = cKDTree(positions).query_pairs(P.SEARCH_RADIUS_KM, output_type="ndarray")
            pairs = pairs[operators[pairs[:, 0]] != operators[pairs[:, 1]]]
            first, second = pairs[:, 0], pairs[:, 1]
            # Sun-synchronous orbits are retrograde, the 30 degree shells are not
            retrograde = np.cross(positions, velocities)[:, 2] < 0
            speeds.append(np.linalg.norm(velocities[first] - velocities[second], axis=1))
            involves_inclined.append(~(retrograde[first] & retrograde[second]))
        speed = np.concatenate(speeds)
        inclined = np.concatenate(involves_inclined)
        approaches = float(encounters.RATE_FACTOR * speed.sum() / draws)
        maneuvers = {
            encounters.case_name(threshold, uncertainty): approaches * float(
                encounters.trigger_distance_km(combined_radius, uncertainty, threshold))**2
            for threshold in P.THRESHOLDS_TESTED
            for uncertainty in P.UNCERTAINTIES_TESTED_KM}
        results[choice] = dict(
            approaches_per_year=approaches,
            maneuvers_per_year=maneuvers,
            speed_between_sun_synchronous=encounters.mean_approach_speed(speed[~inclined]),
            speed_with_30_degree_shells=encounters.mean_approach_speed(speed[inclined]))
    return results


def trigger_distances_m():
    """Trigger distance against a small catalog object, for both satellites."""
    small_object = float(satellite_design.radius_km(P.DEFAULT_RADAR_AREA_M2))
    return {name: 1000 * float(encounters.trigger_distance_km(
        radius + small_object, P.POSITION_UNCERTAINTY_KM))
        for name, radius in looking_radii().items()}


def run():
    bands = {name: dict(today=among_todays_objects(band),
                        added_by_fleets=added_by_proposed_fleets(band))
             for name, band in P.SUN_SYNCHRONOUS_BANDS.items()}
    return dict(per_satellite=bands,
                between_operators=between_operators(),
                trigger_distance_m=trigger_distances_m())
