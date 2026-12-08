"""Every input of the analysis (paper table "Parameters of the analysis").

Tags: [FILING] FCC filing or order, [LITERATURE] published study or guide,
[PRESS] trade press, [ASSUMED] our own modelling choice.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
RESULTS_FILE = ROOT / "results" / "results.json"

# ---- physical constants ---------------------------------------------------
EARTH_GM = 398600.4418              # km^3/s^2
EARTH_RADIUS_KM = 6378.137
EARTH_J2 = 1.08263e-3
STEFAN_BOLTZMANN = 5.670e-8         # W/m^2/K^4
SECONDS_PER_YEAR = 3.15576e7
ANALYSIS_EPOCH = (2026, 12, 1, 18, 0, 0)          # UTC

# ---- proposed constellations ----------------------------------------------
# [FILING] SpaceX representative layout (response of March 2026, Table 1):
# name, lowest and highest altitude (km), lowest and highest inclination (deg),
# shells, planes per shell, satellites per plane
SPACEX_LAYOUT = [
    ("30deg-low", 686, 718, 29.32, 30.50, 25, 30, 333),
    ("SSO-low", 707, 744, 97.13, 98.22, 22, 1, 11131),
    ("30deg-high", 946, 978, 29.36, 30.50, 25, 30, 333),
    ("SSO-high", 967, 1002, 99.36, 99.45, 22, 1, 11539),
]

# [FILING] authorized altitude bands (grant of November 25, 2026):
# name, lowest and highest altitude (km), inclination (deg)
AUTHORIZED_BANDS = [
    ("550-568 km, 30deg", 550, 568, 29.0),
    ("565-585 km, SSO", 565, 585, 97.7),
    ("686-718 km, 30deg", 686, 718, 30.0),
    ("707-744 km, SSO", 707, 744, 97.2),
    ("946-978 km, 30deg", 946, 978, 30.0),
    ("967-1002 km, SSO", 967, 1002, 99.4),
]

# [FILING] pending applications: satellites, lowest and highest altitude (km).
# [ASSUMED] spread uniformly over the stated range, in Sun-synchronous orbit.
PENDING_APPLICANTS = {
    "Starcloud": (88_000, 600, 850),
    "Blue Origin": (51_600, 500, 1800),
    "Cowboy Space": (20_000, 700, 1000),
    "Orbital Compute": (100_000, 500, 850),
}

# the two Sun-synchronous bands of the SpaceX layout (km)
SUN_SYNCHRONOUS_BANDS = {"707-744 km": (707.0, 744.0), "967-1002 km": (967.0, 1002.0)}
MAIN_BAND = "707-744 km"

# ---- satellite design -----------------------------------------------------
COMPUTE_POWER_KW = 100.0            # [FILING] SpaceX: 100 kW per tonne

# [LITERATURE] Turyshev (2026), arXiv:2604.27197, base case of Eqs. 27, 91, 93
SIZING_INPUTS = dict(
    power_overhead=1.25,            # total power / computing power
    power_management_efficiency=0.92,
    array_output_w_per_m2=300.0,
    sunlit_fraction=0.95,
    battery_efficiency=0.90,
    end_of_life_power_ratio=0.85,
    radiator_temperature_k=350.0,
    radiator_emissivity=0.90,
    radiator_view_factor=0.85,
    absorbed_heat_w_per_m2=150.0,
)
# his Table X, array and radiator area (m^2) of a 1 MW node, used as a check
PUBLISHED_AREAS_1MW = dict(base=(5640.0, 2500.0), floor=(4400.0, 1920.0))

LIGHT_MASS_KG = 1000.0              # [FILING] SpaceX illustration
HEAVY_MASS_KG = 3400.0              # [LITERATURE] Turyshev, 34 kg per kW
COMMS_MASS_KG = 800.0               # [PRESS] Starlink V2 Mini
COMMS_PANEL_AREA_M2 = 116.0         # [PRESS] Starlink V2 Mini

# ---- decay of a failed satellite ------------------------------------------
DRAG_COEFFICIENT = 2.2              # [LITERATURE] NASA DAS user's guide
SOLAR_FLUX_MEAN = 135.0             # [ASSUMED] F10.7 over a sinusoidal cycle
SOLAR_FLUX_SWING = 65.0             # [ASSUMED]
GEOMAGNETIC_AP = 10.0               # [ASSUMED]
REENTRY_ALTITUDE_KM = 180.0         # [ASSUMED]

# ---- encounters -----------------------------------------------------------
SEARCH_RADIUS_KM = 10.0             # [ASSUMED] D in the flux formula
APPROACH_DISTANCE_KM = 1.0          # definition of a close approach
TARGETS_PER_SNAPSHOT = 10_000
SNAPSHOTS = 3000
FAILED_FLUX_ALTITUDES_KM = list(range(300, 1051, 25))
DEFAULT_RADAR_AREA_M2 = 0.1         # [ASSUMED] catalog entry without radar size
MAX_RADAR_AREA_M2 = 100.0
LOCAL_TIME_HALF_SPREAD_H = 0.25     # [ASSUMED] about 06:00 or 18:00

# ---- avoidance maneuvers --------------------------------------------------
MANEUVER_THRESHOLD = 3e-7           # [PRESS] reported Starlink threshold
THRESHOLDS_TESTED = (3e-7, 1e-5, 1e-4)
POSITION_UNCERTAINTY_KM = 0.2       # [ASSUMED] main case
UNCERTAINTIES_TESTED_KM = (0.1, 0.2, 0.5)

# ---- failures and budgets -------------------------------------------------
DESIGN_LIFE_YEARS = 5.0             # [FILING] SpaceX Schedule S
LICENSE_YEARS = 15.0                # [FILING] grant of November 25, 2026
FAILURE_SHARES = [0.0001, 0.001, 0.01]            # 1% from SpaceX's 99% figure
PER_SATELLITE_RISK_LIMIT = 0.001    # [FILING] 47 CFR 25.114(d)(14)
GEN2_OBJECT_YEAR_LIMIT = 100.0      # [FILING] Starlink Gen2 condition
GEN2_LIMIT_FLEET_SIZE = 7500        # [FILING] fleet it was first set for

RANDOM_SEED = 42
PROCESSES = 8
