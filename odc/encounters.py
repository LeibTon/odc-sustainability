"""Close approaches, collisions and maneuvers from one flux formula.

Paper: Methodology, "Close Approaches, Collisions, and Maneuvers".

For every pair closer than D in a random snapshot, with relative speed v,
the expected passes within a distance d per year are

    Gamma(d) = sum 3 d^2 v / (4 D^3)      (averaged over targets and snapshots)

    close approach   d = 1 km
    collision        d = R    (sum of the two radii)
    maneuver         d = d*   (probability of collision above the threshold)

    P_c = R^2 / (2 s^2) * exp(-miss^2 / (2 s^2))
    d*  = s * sqrt( 2 ln( R^2 / (2 s^2 threshold) ) )
"""
import numpy as np
from scipy.spatial import cKDTree

from . import parameters as P

RATE_FACTOR = 3 / (4 * P.SEARCH_RADIUS_KM**3) * P.SECONDS_PER_YEAR


def collision_probability(miss_km, combined_radius_km, uncertainty_km):
    variance = uncertainty_km**2
    return combined_radius_km**2 / (2 * variance) * np.exp(-miss_km**2 / (2 * variance))


def trigger_distance_km(combined_radius_km, uncertainty_km,
                        threshold=P.MANEUVER_THRESHOLD):
    """Largest predicted miss that still calls for a maneuver (0 if none does)."""
    ratio = combined_radius_km**2 / (2 * uncertainty_km**2 * threshold)
    return uncertainty_km * np.sqrt(2 * np.log(np.maximum(ratio, 1.0)))


def pairs_within_search_radius(positions, velocities, other_positions, other_velocities):
    """Indices of both members and relative speed (km/s) of every close pair."""
    near = cKDTree(positions).sparse_distance_matrix(
        cKDTree(other_positions), P.SEARCH_RADIUS_KM, output_type="ndarray")
    first, second = near["i"], near["j"]
    speed = np.linalg.norm(velocities[first] - other_velocities[second], axis=1)
    return first, second, speed


def mean_approach_speed(speeds):
    """Faster pairs meet more often, so each is weighted by its speed."""
    return float((speeds**2).sum() / speeds.sum())


def case_name(threshold=P.MANEUVER_THRESHOLD, uncertainty_km=P.POSITION_UNCERTAINTY_KM):
    return f"threshold {threshold:.0e}, uncertainty {1000 * uncertainty_km:.0f} m"


class EncounterTotals:
    """Running sums of Gamma(d) for several satellite sizes at once."""

    def __init__(self, satellite_radii_km):
        """satellite_radii_km  dict of name -> radius of the satellite looking"""
        self.radii = dict(satellite_radii_km)
        self.approach_sum = 0.0
        self.collision_sum = {name: 0.0 for name in self.radii}
        self.maneuver_sum = {(threshold, uncertainty): {name: 0.0 for name in self.radii}
                             for threshold in P.THRESHOLDS_TESTED
                             for uncertainty in P.UNCERTAINTIES_TESTED_KM}

    def add(self, speeds, other_radius_km):
        self.approach_sum += speeds.sum() * P.APPROACH_DISTANCE_KM**2
        for name, radius in self.radii.items():
            combined = radius + other_radius_km
            self.collision_sum[name] += (combined**2 * speeds).sum()
            for (threshold, uncertainty), sums in self.maneuver_sum.items():
                distance = trigger_distance_km(combined, uncertainty, threshold)
                sums[name] += (distance**2 * speeds).sum()

    def per_year(self, samples):
        """Counts per satellite per year; samples = satellites x snapshots."""
        factor = RATE_FACTOR / samples
        return dict(
            approaches=float(self.approach_sum * factor),
            collisions={n: float(v * factor) for n, v in self.collision_sum.items()},
            maneuvers={case_name(*case): {n: float(v * factor) for n, v in sums.items()}
                       for case, sums in self.maneuver_sum.items()})
