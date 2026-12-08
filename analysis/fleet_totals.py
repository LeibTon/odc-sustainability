"""Results, "Fleet Totals and Budgets"."""
from odc import failed_satellites, fleet_budgets, fleets, satellite_design
from odc import parameters as P

ONE_MILLION = 1_000_000
SHARE_FOR_ALTITUDE_TEST = 0.001
SINGLE_ALTITUDES_KM = (575, 725, 985)


def _profile_for(profiles, sun_synchronous):
    return profiles["sun-synchronous" if sun_synchronous else "30 degree"]


def spacex_layout_totals(satellite, profiles):
    """E and Y of the representative layout, and the shares its budgets allow."""
    groups = []
    for group in fleets.spacex_groups():
        risk, years = failed_satellites.collision_risk_and_lifetime(
            group.middle_altitude_km, satellite,
            _profile_for(profiles, group.sun_synchronous))
        groups.append(dict(name=group.name, satellites=group.satellites,
                           collision_risk=risk, lifetime_years=years))
    by_share = {}
    for share in P.FAILURE_SHARES:
        by_share[str(share)] = dict(
            expected_collisions=sum(fleet_budgets.expected_collisions(
                g["satellites"], share, g["collision_risk"]) for g in groups),
            object_years=sum(fleet_budgets.failed_object_years(
                g["satellites"], share, g["lifetime_years"]) for g in groups))
    # both totals are proportional to the share, so any share gives q_max
    base_share = P.FAILURE_SHARES[0]
    base = by_share[str(base_share)]
    total_satellites = sum(g["satellites"] for g in groups)
    scaled_limit = fleet_budgets.object_year_limit_scaled_to(total_satellites)
    allowed_share = {
        "100 object-years": base_share * P.GEN2_OBJECT_YEAR_LIMIT / base["object_years"],
        "object-years scaled to fleet size": base_share * scaled_limit / base["object_years"],
        "one expected collision": base_share * 1.0 / base["expected_collisions"]}
    return dict(groups=groups, by_failure_share=by_share, allowed_failure_share=allowed_share)


def all_at_one_altitude(satellite, profiles):
    results = {}
    for altitude in SINGLE_ALTITUDES_KM:
        risk = failed_satellites.collision_risk_and_lifetime(
            altitude, satellite, profiles["sun-synchronous"])[0]
        results[str(altitude)] = fleet_budgets.expected_collisions(
            ONE_MILLION, SHARE_FOR_ALTITUDE_TEST, risk)
    return results


def split_over_authorized_bands(satellite, profiles):
    total = 0.0
    for _, low, high, inclination in P.AUTHORIZED_BANDS:
        risk = failed_satellites.collision_risk_and_lifetime(
            0.5 * (low + high), satellite, _profile_for(profiles, inclination > 90))[0]
        total += fleet_budgets.expected_collisions(
            ONE_MILLION / len(P.AUTHORIZED_BANDS), SHARE_FOR_ALTITUDE_TEST, risk)
    return total


def run(profiles):
    return {satellite.name: dict(
        spacex_layout=spacex_layout_totals(satellite, profiles),
        all_at_one_altitude=all_at_one_altitude(satellite, profiles),
        split_over_authorized_bands=split_over_authorized_bands(satellite, profiles))
        for satellite in satellite_design.data_center_designs()}
