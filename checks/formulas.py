"""Each equation of the Methodology against an exact or independent calculation."""
import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import ncx2

from analysis import congestion
from odc import atmosphere, encounters, failed_satellites, fleets, orbits, satellite_design
from odc import parameters as P


def check_satellite_design(report):
    # the floor case removes every loss and keeps only the sunlit fraction
    cases = {"base": {}, "floor": dict(power_management_efficiency=1, battery_efficiency=1,
                                       end_of_life_power_ratio=1, absorbed_heat_w_per_m2=0)}
    for case, changes in cases.items():
        array, radiator = satellite_design.panel_areas(1000.0, **changes)
        published_array, published_radiator = P.PUBLISHED_AREAS_1MW[case]
        report.close(f"array area, 1 MW {case} case, vs Turyshev", array, published_array, 5e-3)
        report.close(f"radiator area, 1 MW {case} case, vs Turyshev",
                     radiator, published_radiator, 5e-3)
    normals = np.random.default_rng(0).standard_normal((4_000_000, 3))
    shown = np.abs(normals[:, 2]) / np.linalg.norm(normals, axis=1)
    report.close("randomly turned plate shows half its area", float(shown.mean()), 0.5, 2e-3)


def check_orbits(report):
    altitude = 700.0
    inclination = math.radians(float(orbits.sun_synchronous_inclination_deg(altitude)))
    radius = P.EARTH_RADIUS_KM + altitude
    node_rate = (-1.5 * math.sqrt(P.EARTH_GM / radius**3) * P.EARTH_J2
                 * (P.EARTH_RADIUS_KM / radius)**2 * math.cos(inclination))
    report.close("Sun-synchronous plane turns once a year (rad/s)",
                 node_rate, 2 * math.pi / orbits.TROPICAL_YEAR_S, 1e-9)
    position, velocity = orbits.circular_orbit_states(
        np.array([altitude]), inclination, 1.0, np.array([2.0]))
    report.close("circular orbit radius", float(np.linalg.norm(position)), radius, 1e-12)
    report.close("circular orbit speed", float(np.linalg.norm(velocity)),
                 math.sqrt(P.EARTH_GM / radius), 1e-12)
    axis, eccentricity = np.array([7500.0]), np.array([0.05])
    angles = (np.array([1.1]), np.array([0.4]), np.array([2.2]))
    position, velocity = orbits.elliptical_orbit_states(
        axis, eccentricity, *angles, np.array([0.7]))
    distance = float(np.linalg.norm(position))
    report.close("elliptical orbit energy", float((velocity**2).sum()),
                 P.EARTH_GM * (2 / distance - 1 / 7500.0), 1e-9)


def check_maneuver_formula(report):
    """The short formula for the trigger distance against the exact integral."""
    radii = [s.radius_km for s in satellite_design.area_study_satellites()]
    combined_radii = [radii[0] + 0.0002, radii[0] + radii[1], radii[1] + radii[1]]
    worst = 0.0
    for combined in combined_radii:
        for uncertainty in P.UNCERTAINTIES_TESTED_KM:
            for threshold in P.THRESHOLDS_TESTED:
                distance = float(encounters.trigger_distance_km(combined, uncertainty, threshold))
                if distance == 0:
                    continue

                def excess(miss):
                    return ncx2.cdf((combined / uncertainty)**2, 2,
                                    (miss / uncertainty)**2) - threshold

                if excess(1e-9) <= 0:
                    continue
                exact = brentq(excess, 1e-9, 20 * uncertainty)
                worst = max(worst, abs((distance / exact)**2 - 1))   # counts go with d^2
    report.close("maneuver count, short formula vs exact integral (worst case)",
                 1 + worst, 1.0, 0.03)


def check_decay(report):
    density = atmosphere.solar_cycle_average_density()

    def years_per_km(altitude, area_to_mass):
        rho = math.exp(np.interp(altitude, atmosphere.ALTITUDES_KM, np.log(density)))
        rate = (P.DRAG_COEFFICIENT * area_to_mass * rho
                * math.sqrt(P.EARTH_GM * 1e9 * (P.EARTH_RADIUS_KM + altitude) * 1000))
        return 1000 / rate / P.SECONDS_PER_YEAR

    for start, area_to_mass in ((550.0, 0.51), (725.5, 0.0725), (850.0, 0.221), (984.5, 0.066)):
        nodes = [h for h in atmosphere.ALTITUDES_KM if P.REENTRY_ALTITUDE_KM < h < start]
        exact = sum(quad(years_per_km, low, high, args=(area_to_mass,))[0]
                    for low, high in zip([P.REENTRY_ALTITUDE_KM] + nodes, nodes + [start]))
        report.close(f"lifetime from {start:g} km, 5 km steps vs integral",
                     failed_satellites.lifetime_years(start, area_to_mass), exact, 2e-3)


def check_layout(report):
    report.close("SpaceX layout total", sum(g.satellites for g in fleets.spacex_groups()),
                 998_240, 0)
    rng = np.random.default_rng(1)
    sampled = sum(np.histogram(rng.uniform(low, high, count), congestion.BIN_EDGES_KM)[0]
                  for count, low, high in P.PENDING_APPLICANTS.values())
    computed = sum(v for name, v in congestion.proposed_per_bin().items() if name != "SpaceX")
    report.close("pending fleets per altitude bin vs random placement",
                 float(sampled.sum()), float(computed.sum()), 3e-3)


def run(report, results):
    report.section("Equations against exact calculations")
    check_satellite_design(report)
    check_orbits(report)
    check_maneuver_formula(report)
    check_decay(report)
    check_layout(report)
