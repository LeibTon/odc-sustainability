"""Air density from the NRLMSIS model (pymsis).

Paper: Methodology, "Decay and Failed Satellites".

Averaged around a dawn-dusk orbit and over a sinusoidal solar cycle. The table
is cached in data/ because it takes a minute to build.
"""
import math

import numpy as np

from . import parameters as P

ALTITUDES_KM = np.arange(150, 1101, 25)
SOLAR_FLUX_LEVELS = (70.0, 90.0, 110.0, 135.0, 160.0, 180.0, 200.0)
CACHE_FILE = P.DATA_DIR / "msis_density.npz"


def orbit_average(altitude_km, solar_flux, inclination_deg=98.0, samples=48):
    """Mean density (kg/m^3) around a dawn-dusk orbit at one solar flux."""
    import pymsis
    angle = np.linspace(0, 2 * np.pi, samples, endpoint=False)
    latitude = np.degrees(np.arcsin(np.sin(math.radians(inclination_deg)) * np.sin(angle)))
    latitude = np.clip(latitude, -89, 89)
    local_time = np.where(np.cos(angle) >= 0, 18.0, 6.0)
    date = np.datetime64("2026-12-01T12:00")
    densities = []
    for lat, hour in zip(latitude, local_time):
        output = pymsis.calculate(np.array([date]), [(hour - 12) * 15.0], [lat], [altitude_km],
                                  f107s=[solar_flux], f107as=[solar_flux],
                                  aps=[[P.GEOMAGNETIC_AP] * 7])
        densities.append(output.reshape(-1, output.shape[-1])[0, 0])
    return float(np.mean(densities))


def density_table():
    """Array [solar flux level, altitude]."""
    if CACHE_FILE.exists():
        return np.load(CACHE_FILE)["table"]
    table = np.array([[orbit_average(h, flux) for h in ALTITUDES_KM]
                      for flux in SOLAR_FLUX_LEVELS])
    np.savez(CACHE_FILE, table=table, altitudes=ALTITUDES_KM, f107=SOLAR_FLUX_LEVELS)
    return table


def density_at_solar_flux(solar_flux):
    log_table = np.log(density_table())
    flux = min(max(solar_flux, SOLAR_FLUX_LEVELS[0]), SOLAR_FLUX_LEVELS[-1])
    return np.exp(np.array([np.interp(flux, SOLAR_FLUX_LEVELS, log_table[:, i])
                            for i in range(len(ALTITUDES_KM))]))


def solar_cycle_levels(phases=22):
    return [P.SOLAR_FLUX_MEAN + P.SOLAR_FLUX_SWING * math.sin(2 * math.pi * k / phases)
            for k in range(phases)]


def solar_cycle_average_density():
    return np.mean([density_at_solar_flux(flux) for flux in solar_cycle_levels()], axis=0)
