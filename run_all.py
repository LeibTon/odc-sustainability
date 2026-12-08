"""Compute every result of the paper and save it to results/results.json.

    python run_all.py      (about 10 minutes)

Each module in analysis/ matches one subsection of "Data and Analysis".
"""
import json

from analysis import (close_approaches, congestion, failure_risk, fleet_totals,
                      satellite_size, size_versus_mass)
from odc import failed_satellites
from odc import parameters as P


def main():
    results = {}
    print("satellite size")
    results["satellite_size"] = satellite_size.run()
    print("congestion")
    results["congestion"] = congestion.run()
    print("close approaches and maneuvers")
    results["close_approaches"] = close_approaches.run()
    print("collision flux for failed satellites")
    profiles = failed_satellites.flux_profiles()
    print("decay and collision risk")
    results["failure_risk"] = failure_risk.run(profiles)
    print("size versus mass")
    results["size_versus_mass"] = size_versus_mass.run(profiles, results["close_approaches"])
    print("fleet totals and budgets")
    results["fleet_totals"] = fleet_totals.run(profiles)

    P.RESULTS_FILE.parent.mkdir(parents=True, exist_ok=True)
    with open(P.RESULTS_FILE, "w", encoding="utf-8") as handle:
        json.dump(results, handle, indent=1, default=float)
    print("saved results/results.json")


if __name__ == "__main__":
    main()
