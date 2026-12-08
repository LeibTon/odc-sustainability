"""Tracked objects from the public CelesTrak satellite catalog.

Paper: Methodology, "Sources and Data".

A population is a dict of arrays, one entry per object on orbit.
"""
import csv

import numpy as np

from . import parameters as P

CATALOG_FILE = P.DATA_DIR / "satcat.csv"
OPERATIONAL_STATUS_CODES = {"+", "P", "B", "S", "X"}


def _number(text, default):
    try:
        return float(text)
    except (TypeError, ValueError):
        return default


def load(max_perigee_km=2000.0):
    """Every catalogued object still in low Earth orbit."""
    rows = []
    with open(CATALOG_FILE, newline="", encoding="utf-8") as handle:
        for record in csv.DictReader(handle):
            if record["DECAY_DATE"] or record["ORBIT_CENTER"] != "EA":
                continue
            if record["ORBIT_TYPE"] != "ORB":
                continue
            apogee = _number(record["APOGEE"], None)
            perigee = _number(record["PERIGEE"], None)
            inclination = _number(record["INCLINATION"], None)
            if apogee is None or perigee is None or inclination is None:
                continue
            if perigee > max_perigee_km or perigee < 150:
                continue
            is_operational = (record["OBJECT_TYPE"] == "PAY"
                              and record["OPS_STATUS_CODE"] in OPERATIONAL_STATUS_CODES)
            radar_area = min(_number(record["RCS"], P.DEFAULT_RADAR_AREA_M2),
                             P.MAX_RADAR_AREA_M2)
            rows.append((apogee, perigee, inclination, radar_area, is_operational,
                         record["OBJECT_NAME"].startswith("STARLINK")))
    apogee, perigee, inclination, radar_area, is_operational, is_starlink = (
        np.array(column) for column in zip(*rows))
    semi_major_axis = P.EARTH_RADIUS_KM + 0.5 * (apogee + perigee)
    return dict(semi_major_axis=semi_major_axis,
                eccentricity=(apogee - perigee) / (2 * semi_major_axis),
                inclination=np.radians(inclination),
                radius_km=np.sqrt(radar_area / np.pi) / 1000,
                is_operational=is_operational.astype(bool),
                is_starlink=is_starlink.astype(bool))


def select(population, mask):
    return {name: values[mask] for name, values in population.items()}


def reaching_altitudes(population, lowest_km, highest_km):
    """Objects whose perigee-to-apogee range can reach the altitude range."""
    margin = P.SEARCH_RADIUS_KM + 1
    perigee_radius = population["semi_major_axis"] * (1 - population["eccentricity"])
    apogee_radius = population["semi_major_axis"] * (1 + population["eccentricity"])
    return select(population,
                  (perigee_radius <= P.EARTH_RADIUS_KM + highest_km + margin)
                  & (apogee_radius >= P.EARTH_RADIUS_KM + lowest_km - margin))
