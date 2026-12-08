"""Brute force: move every object forward in time and count the real passes.

This does not use the flux formula, so it tests it. Passes are counted within a
few km and rescaled to 1 km, because their number goes with distance squared.
"""
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.spatial import cKDTree

from analysis import close_approaches
from odc import catalog, fleets, orbits
from odc import parameters as P

MAX_RELATIVE_SPEED = 15.6        # km/s


def circular_motion(positions, velocities, time):
    rate = (np.linalg.norm(velocities, axis=1) / np.linalg.norm(positions, axis=1))[:, None]
    cos, sin = np.cos(rate * time), np.sin(rate * time)
    return (positions * cos + velocities / rate * sin,
            velocities * cos - positions * rate * sin)


def count_passes(targets_at, objects_at, steps, step_s, distance_km):
    passes = 0
    for k in range(steps):
        time = (k + 0.5) * step_s
        positions, velocities = targets_at(time)
        other_positions, other_velocities = objects_at(time)
        near = cKDTree(positions).sparse_distance_matrix(
            cKDTree(other_positions), distance_km + MAX_RELATIVE_SPEED * step_s / 2,
            output_type="ndarray")
        i, j = near["i"], near["j"]
        offset = other_positions[j] - positions[i]
        speed = other_velocities[j] - velocities[i]
        closest_time = -(offset * speed).sum(1) / (speed * speed).sum(1)
        inside = (closest_time >= -step_s / 2) & (closest_time < step_s / 2)
        miss = np.linalg.norm(offset[inside] + speed[inside] * closest_time[inside, None], axis=1)
        passes += int((miss < distance_km).sum())
    return passes


def per_year(passes, targets, seconds, distance_km):
    return passes / targets * P.SECONDS_PER_YEAR / seconds / distance_km**2


def today(band, seed, targets=20_000, steps=450, step_s=10.0, distance_km=5.0):
    rng = np.random.default_rng(seed)
    objects = catalog.reaching_altitudes(catalog.load(), *band)
    count = len(objects["semi_major_axis"])
    node, perigee_angle, start_anomaly = (rng.uniform(0, 2 * np.pi, count) for _ in range(3))
    mean_motion = np.sqrt(P.EARTH_GM / objects["semi_major_axis"]**3)
    positions, velocities = fleets.band_satellite_states(rng, band, targets)

    def objects_at(time):
        return orbits.elliptical_orbit_states(
            objects["semi_major_axis"], objects["eccentricity"], objects["inclination"],
            node, perigee_angle, np.mod(start_anomaly + mean_motion * time, 2 * np.pi))

    passes = count_passes(lambda t: circular_motion(positions, velocities, t), objects_at,
                          steps, step_s, distance_km)
    return per_year(passes, targets, steps * step_s, distance_km), passes


def proposed(band, local_times, left_out, targets, steps, step_s=10.0, distance_km=5.0,
             seed=12):
    rng = np.random.default_rng(seed)
    positions, velocities, operators = fleets.random_fleet_states(local_times, rng)
    altitude = np.linalg.norm(positions, axis=1) - P.EARTH_RADIUS_KM
    keep = (altitude > band[0] - distance_km - 1) & (altitude < band[1] + distance_km + 1)
    if left_out:
        keep &= operators != left_out
    positions, velocities = positions[keep], velocities[keep]
    own_positions, own_velocities = fleets.band_satellite_states(rng, band, targets)
    passes = count_passes(lambda t: circular_motion(own_positions, own_velocities, t),
                          lambda t: circular_motion(positions, velocities, t),
                          steps, step_s, distance_km)
    return per_year(passes, targets, steps * step_s, distance_km), passes


def run(report, results):
    report.section("Flux formula against direct counting (passes within 1 km per year)")
    per_band = results["close_approaches"]["per_satellite"]
    with ProcessPoolExecutor(max_workers=P.PROCESSES) as pool:
        today_jobs, fleet_jobs = {}, []
        for band_name, band in P.SUN_SYNCHRONOUS_BANDS.items():
            data = per_band[band_name]
            # one arrangement of planes scatters by several percent, so average many
            today_jobs[band_name] = [pool.submit(today, band, 20 + k) for k in range(24)]
            for view, left_out in close_approaches.VIEWPOINTS.items():
                for choice, local_times in fleets.ORBIT_CHOICES.items():
                    job = pool.submit(proposed, band, local_times, left_out,
                                      20_000 if left_out else 3_000,
                                      240 if left_out else 60)
                    fleet_jobs.append((f"{band_name}, {view}, {choice}",
                                       data["added_by_fleets"][view][choice]["approaches"], job))
        for band_name, jobs in today_jobs.items():
            values = np.array([job.result()[0] for job in jobs])
            error = values.std(ddof=1) / np.sqrt(len(values)) / values.mean()
            report.close(f"{band_name}, today", float(values.mean()),
                         per_band[band_name]["today"]["approaches"], 3 * error + 0.02)
        for name, formula_value, job in fleet_jobs:
            value, passes = job.result()
            report.close(name, value, formula_value, 3 / np.sqrt(passes) + 0.03)
