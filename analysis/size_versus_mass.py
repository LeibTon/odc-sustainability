"""Results, "Satellite Size Versus Mass": change the area, then the mass."""
from odc import failed_satellites, satellite_design
from odc import parameters as P

ALTITUDES_KM = (550.0, 725.5, 984.5)


def run(profiles, close_approach_results):
    """Same mass, two areas; working-satellite counts come from today's objects."""
    today = close_approach_results["per_satellite"][P.MAIN_BAND]["today"]
    results = {}
    for satellite in satellite_design.area_study_satellites():
        after_failure = {}
        for altitude in ALTITUDES_KM:
            risk, years = failed_satellites.collision_risk_and_lifetime(
                altitude, satellite, profiles["sun-synchronous"])
            after_failure[str(altitude)] = dict(collision_risk=risk, lifetime_years=years)
        results[satellite.name] = dict(
            panel_area_m2=satellite.panel_area_m2,
            cross_section_m2=satellite.cross_section_m2,
            approaches_per_year=today["approaches"],
            collisions_per_year_without_maneuvers=today["collisions"][satellite.name],
            maneuvers_per_year={case: counts[satellite.name]
                                for case, counts in today["maneuvers"].items()},
            five_year_altitude_km=failed_satellites.lowest_altitude_outlasting(
                5, satellite.area_to_mass),
            after_failure=after_failure)
    return results
