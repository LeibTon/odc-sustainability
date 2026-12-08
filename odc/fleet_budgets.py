"""Totals for a whole fleet.

Paper: Methodology, "Fleet Totals and Budgets".

    expected collisions    E = sum over groups of  N q P_f T / L
    failed object-years    Y = sum over groups of  N q tau
    allowed failure share  q_max = budget / (E or Y per unit share)
"""
from . import parameters as P


def expected_collisions(satellites, failure_share, collision_risk):
    generations = P.LICENSE_YEARS / P.DESIGN_LIFE_YEARS
    return satellites * failure_share * generations * collision_risk


def failed_object_years(satellites, failure_share, lifetime_years):
    """For the failures of one design-life generation."""
    return satellites * failure_share * lifetime_years


def object_year_limit_scaled_to(satellites):
    """The Gen2 limit scaled in proportion to fleet size."""
    return P.GEN2_OBJECT_YEAR_LIMIT * satellites / P.GEN2_LIMIT_FLEET_SIZE
