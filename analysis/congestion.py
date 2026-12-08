"""Results, "Congestion": objects by altitude today and with the proposals.

Density of N objects between altitudes h1 and h2:
    n = N / ( 4/3 pi [ (R_E + h2)^3 - (R_E + h1)^3 ] )
Averages over whole shells, so they understate crowding near the poles.
"""
import numpy as np

from odc import catalog, fleets, orbits
from odc import parameters as P

BIN_EDGES_KM = np.arange(500, 1051, 50)


def objects_per_bin(population, edges=BIN_EDGES_KM, samples=400):
    """Time-averaged number of catalogued objects in each altitude bin."""
    counts = np.zeros(len(edges) - 1)
    for mean_anomaly in np.linspace(0, 2 * np.pi, samples, endpoint=False):
        anomaly = orbits.eccentric_anomaly(
            np.full(len(population["semi_major_axis"]), mean_anomaly),
            population["eccentricity"])
        altitude = (population["semi_major_axis"]
                    * (1 - population["eccentricity"] * np.cos(anomaly))
                    - P.EARTH_RADIUS_KM)
        counts += np.histogram(altitude, bins=edges)[0]
    return counts / samples


def _spread_uniformly(count, low, high, edges):
    overlap = np.clip(np.minimum(edges[1:], high) - np.maximum(edges[:-1], low), 0, None)
    return count * overlap / (high - low)


def proposed_per_bin(edges=BIN_EDGES_KM):
    """Proposed satellites in each bin, by applicant."""
    by_applicant = {"SpaceX": sum(
        _spread_uniformly(g.satellites, g.lowest_km, g.highest_km, edges)
        for g in fleets.spacex_groups())}
    for name, (count, low, high) in P.PENDING_APPLICANTS.items():
        by_applicant[name] = _spread_uniformly(count, low, high, edges)
    return by_applicant


def shell_volume_km3(edges=BIN_EDGES_KM):
    radius = P.EARTH_RADIUS_KM + np.asarray(edges, dtype=float)
    return 4 / 3 * np.pi * (radius[1:]**3 - radius[:-1]**3)


def run():
    population = catalog.load()
    operational = objects_per_bin(catalog.select(population, population["is_operational"]))
    inactive = objects_per_bin(catalog.select(population, ~population["is_operational"]))
    proposed = sum(proposed_per_bin().values())
    return dict(bin_edges_km=BIN_EDGES_KM.tolist(),
                shell_volume_km3=shell_volume_km3().tolist(),
                operational_today=operational.tolist(),
                inactive_today=inactive.tolist(),
                proposed=proposed.tolist(),
                increase_factor=(proposed / (operational + inactive)).tolist())
