"""Do the sampled numbers depend on the sampling choices?"""
import numpy as np
from scipy.spatial import cKDTree

from odc import atmosphere, catalog, failed_satellites, fleets, orbits
from odc import parameters as P


def approaches_with_search_radius(radius_km, band, seed=5):
    objects = catalog.reaching_altitudes(catalog.load(), *band)
    rng = np.random.default_rng(seed)
    total = 0.0
    for _ in range(P.SNAPSHOTS):
        positions, velocities = fleets.band_satellite_states(rng, band, P.TARGETS_PER_SNAPSHOT)
        other_positions, other_velocities = orbits.random_catalog_states(objects, rng)
        near = cKDTree(positions).sparse_distance_matrix(
            cKDTree(other_positions), radius_km, output_type="ndarray")
        total += np.linalg.norm(velocities[near["i"]] - other_velocities[near["j"]], axis=1).sum()
    return (total * 3 / (4 * radius_km**3) * P.SECONDS_PER_YEAR
            / (P.TARGETS_PER_SNAPSHOT * P.SNAPSHOTS))


def run(report, results):
    report.section("Convergence")
    band = P.SUN_SYNCHRONOUS_BANDS[P.MAIN_BAND]
    reference = results["close_approaches"]["per_satellite"][P.MAIN_BAND]["today"]["approaches"]
    for radius in (5.0, 20.0):
        report.close(f"approaches today with search radius {radius:g} km",
                     approaches_with_search_radius(radius, band), reference, 0.04)

    objects = failed_satellites.non_maneuverable_objects()
    inclination = failed_satellites.SUN_SYNCHRONOUS_INCLINATION_DEG
    values = [failed_satellites.flux_coefficients(objects, 725.0, inclination, 18.0, seed=s)[0]
              for s in (1, 2, 3, 4)]
    report.close("failed-satellite flux, scatter across random seeds",
                 1 + float(np.std(values) / np.mean(values)), 1.0, 0.03)

    table = atmosphere.solar_cycle_average_density()
    for altitude in (400, 550, 725, 975):
        direct = np.mean([atmosphere.orbit_average(altitude, flux)
                          for flux in atmosphere.solar_cycle_levels()])
        stored = table[list(atmosphere.ALTITUDES_KM).index(altitude)]
        report.close(f"air density at {altitude} km, table vs direct model",
                     float(stored), float(direct), 0.01)
