"""Prints each check and counts passes and failures."""


class Report:
    def __init__(self):
        self.passed = 0
        self.failed = 0

    def section(self, title):
        print(f"\n## {title}", flush=True)

    def close(self, name, got, expected, tolerance):
        """Pass if the relative difference is within the tolerance."""
        difference = abs(got / expected - 1) if expected else abs(got - expected)
        ok = difference <= tolerance
        self.passed += ok
        self.failed += not ok
        print(f"{'PASS' if ok else 'FAIL'}  {name}: {got:.6g} vs {expected:.6g} "
              f"(difference {difference:.2e}, limit {tolerance:.2g})", flush=True)

    def compare(self, name, got, published):
        """Comparison with a published value: shown, not judged."""
        print(f"      {name}: {got:.4g} vs published {published:.4g} "
              f"({got / published - 1:+.0%})", flush=True)
