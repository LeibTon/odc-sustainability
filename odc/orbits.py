"""Orbit geometry.

Paper: Methodology, "Orbits and Object Populations".

Angles are in radians unless the name says otherwise. Positions are in km and
velocities in km/s, one row per object.
"""
import datetime as dt
import math

import numpy as np

from . import parameters as P

TROPICAL_YEAR_S = 365.2422 * 86400


def sun_synchronous_inclination_deg(altitude_km):
    """Inclination at which the orbital plane turns once a year with the Sun."""
    semi_major_axis = P.EARTH_RADIUS_KM + np.asarray(altitude_km, dtype=float)
    mean_motion = np.sqrt(P.EARTH_GM / semi_major_axis**3)
    sun_rate = 2 * math.pi / TROPICAL_YEAR_S
    j2_factor = 1.5 * P.EARTH_J2 * (P.EARTH_RADIUS_KM / semi_major_axis) ** 2 * mean_motion
    return np.degrees(np.arccos(-sun_rate / j2_factor))


def sun_right_ascension_deg(epoch=P.ANALYSIS_EPOCH):
    """Low-precision position of the Sun, good to a fraction of a degree."""
    days = (dt.datetime(*epoch) - dt.datetime(2000, 1, 1, 12)).total_seconds() / 86400
    mean_longitude = (280.460 + 0.9856474 * days) % 360
    mean_anomaly = math.radians((357.528 + 0.9856003 * days) % 360)
    ecliptic_longitude = math.radians(mean_longitude + 1.915 * math.sin(mean_anomaly)
                                      + 0.020 * math.sin(2 * mean_anomaly))
    obliquity = math.radians(23.439)
    right_ascension = math.atan2(math.cos(obliquity) * math.sin(ecliptic_longitude),
                                 math.cos(ecliptic_longitude))
    return math.degrees(right_ascension) % 360


def node_for_local_time(local_time_hours, epoch=P.ANALYSIS_EPOCH):
    """Ascending node of an orbit that crosses the equator at this local time."""
    return np.radians((sun_right_ascension_deg(epoch)
                       + 15 * (np.asarray(local_time_hours) - 12)) % 360)


def circular_orbit_states(altitude_km, inclination, node, angle_along_orbit):
    """Positions and velocities on circular orbits."""
    radius = P.EARTH_RADIUS_KM + np.asarray(altitude_km, dtype=float)
    cos_node, sin_node = np.cos(node), np.sin(node)
    cos_inc, sin_inc = np.cos(inclination), np.sin(inclination)
    cos_u, sin_u = np.cos(angle_along_orbit), np.sin(angle_along_orbit)
    positions = np.stack([cos_node * cos_u - sin_node * cos_inc * sin_u,
                          sin_node * cos_u + cos_node * cos_inc * sin_u,
                          sin_inc * sin_u], axis=1) * np.reshape(radius, (-1, 1))
    speed = np.sqrt(P.EARTH_GM / radius)
    velocities = np.stack([-cos_node * sin_u - sin_node * cos_inc * cos_u,
                           -sin_node * sin_u + cos_node * cos_inc * cos_u,
                           sin_inc * cos_u], axis=1) * np.reshape(speed, (-1, 1))
    return positions, velocities


def eccentric_anomaly(mean_anomaly, eccentricity, iterations=12):
    """Newton solution of Kepler's equation."""
    anomaly = np.where(eccentricity < 0.8, mean_anomaly, np.pi)
    for _ in range(iterations):
        error = anomaly - eccentricity * np.sin(anomaly) - mean_anomaly
        anomaly = anomaly - error / (1 - eccentricity * np.cos(anomaly))
    return anomaly


def elliptical_orbit_states(semi_major_axis, eccentricity, inclination, node,
                            perigee_angle, mean_anomaly):
    """Positions and velocities on elliptical orbits."""
    anomaly = eccentric_anomaly(mean_anomaly, eccentricity)
    axis_ratio = np.sqrt(1 - eccentricity**2)
    radius = semi_major_axis * (1 - eccentricity * np.cos(anomaly))
    # coordinates in the plane of the orbit
    x = semi_major_axis * (np.cos(anomaly) - eccentricity)
    y = semi_major_axis * axis_ratio * np.sin(anomaly)
    x_speed = -np.sqrt(P.EARTH_GM * semi_major_axis) / radius * np.sin(anomaly)
    y_speed = np.sqrt(P.EARTH_GM * semi_major_axis) / radius * axis_ratio * np.cos(anomaly)
    cos_node, sin_node = np.cos(node), np.sin(node)
    cos_inc, sin_inc = np.cos(inclination), np.sin(inclination)
    cos_w, sin_w = np.cos(perigee_angle), np.sin(perigee_angle)
    x_axis = np.stack([cos_node * cos_w - sin_node * sin_w * cos_inc,
                       sin_node * cos_w + cos_node * sin_w * cos_inc,
                       sin_w * sin_inc], 1)
    y_axis = np.stack([-cos_node * sin_w - sin_node * cos_w * cos_inc,
                       -sin_node * sin_w + cos_node * cos_w * cos_inc,
                       cos_w * sin_inc], 1)
    positions = x_axis * x[:, None] + y_axis * y[:, None]
    velocities = x_axis * x_speed[:, None] + y_axis * y_speed[:, None]
    return positions, velocities


def random_catalog_states(population, rng):
    """One random arrangement of the catalogued objects on their orbits."""
    count = len(population["semi_major_axis"])
    node, perigee_angle, mean_anomaly = (rng.uniform(0, 2 * np.pi, count) for _ in range(3))
    return elliptical_orbit_states(population["semi_major_axis"], population["eccentricity"],
                                   population["inclination"], node, perigee_angle,
                                   mean_anomaly)
