# Orbital data center constellations and space sustainability

Analysis code for the paper.

    pip install -r requirements.txt
    python run_all.py     # computes the results  -> results/results.json
    python verify.py      # checks the equations and the sampling

## Methodology: `odc/`

| Paper subsection | Module | What it does |
|---|---|---|
| Parameters of the analysis | `parameters.py` | Every input, with its source |
| Sources and Data | `catalog.py` | Tracked objects from the CelesTrak catalog |
| Satellite Designs | `satellite_design.py` | Power, solar array, radiator, cross-section |
| Orbits and Object Populations | `orbits.py`, `fleets.py` | Orbit geometry and the proposed constellations |
| Close Approaches, Collisions, and Maneuvers | `encounters.py` | Flux formula, probability of collision, trigger distance |
| Decay and Failed Satellites | `atmosphere.py`, `failed_satellites.py` | Air density, lifetime, collision risk |
| Fleet Totals and Budgets | `fleet_budgets.py` | Expected collisions, object-years, budgets |

## Data and Analysis: `analysis/`

| Paper subsection | Module | Key in `results.json` |
|---|---|---|
| What Has Been Disclosed | `satellite_size.py` | `satellite_size` |
| Congestion | `congestion.py` | `congestion` |
| Close Approaches | `close_approaches.py` | `close_approaches` |
| Decay and Collision Risk of a Failed Satellite | `failure_risk.py` | `failure_risk` |
| Satellite Size Versus Mass | `size_versus_mass.py` | `size_versus_mass` |
| Fleet Totals and Budgets | `fleet_totals.py` | `fleet_totals` |

## Checks: `checks/`

| Module | What it tests |
|---|---|
| `formulas.py` | Equations against exact or independent calculations |
| `direct_count.py` | The flux formula against counting passes over time |
| `convergence.py` | Sensitivity to sampling choices |
| `external.py` | Comparison with published values |

## Data: `data/`

| File | Content |
|---|---|
| `satcat.csv` | https://celestrak.org/pub/satcat.csv, downloaded early December 2026 |
| `active.json`, `*-debris.json` | CelesTrak element sets, used only by `checks/external.py` |
| `msis_density.npz` | Cached NRLMSIS air densities; delete to rebuild |
| `disclosure.csv` | Physical information found in the application documents |

## Limits

* Only tracked objects are counted, so small debris is missing.
* One position uncertainty is used for every pair, and no coordination between operators.
* Failed-satellite risk leaves out other failed satellites and missed avoidance.
* The pending fleets are assumed Sun-synchronous and spread uniformly in altitude.
* The SpaceX layout is a representative one, not a final design.
