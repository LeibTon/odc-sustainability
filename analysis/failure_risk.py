"""Results, "Decay and Collision Risk of a Failed Satellite"."""
from odc import failed_satellites, satellite_design

ALTITUDES_KM = list(range(500, 1001, 25))
GROUP_ALTITUDES_KM = (725.5, 984.5)        # middle of the Sun-synchronous bands


def run(profiles):
    profile = profiles["sun-synchronous"]
    satellites = (satellite_design.data_center_designs()
                  + [satellite_design.communications_satellite()])
    results = {}
    for satellite in satellites:
        def risk(altitude):
            return failed_satellites.collision_risk_and_lifetime(altitude, satellite, profile)[0]

        results[satellite.name] = dict(
            five_year_altitude_km=failed_satellites.lowest_altitude_outlasting(
                5, satellite.area_to_mass),
            risk_by_altitude={str(h): risk(h) for h in ALTITUDES_KM},
            risk_at_group_altitude={str(h): risk(h) for h in GROUP_ALTITUDES_KM})
    return results
