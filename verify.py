"""Check the analysis. Run after run_all.py.

    python verify.py              all checks
    python verify.py formulas     only one group (formulas, direct,
                                  convergence or external)
"""
import json
import sys

from checks import convergence, direct_count, external, formulas
from checks.report import Report
from odc import parameters as P

CHECK_GROUPS = dict(formulas=formulas, direct=direct_count, convergence=convergence,
                    external=external)


def main(names):
    with open(P.RESULTS_FILE, encoding="utf-8") as handle:
        results = json.load(handle)
    report = Report()
    for name in names or CHECK_GROUPS:
        CHECK_GROUPS[name].run(report, results)
    print(f"\n{report.passed} passed, {report.failed} failed")
    return 1 if report.failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
