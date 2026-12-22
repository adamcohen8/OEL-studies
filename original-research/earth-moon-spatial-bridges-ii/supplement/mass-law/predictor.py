"""Estimate the near-L2 K=q+1 local transition from a secondary mass fraction.

Run python3 predictor.py 0.01215058560962404 0.01 0.025
Keep knots.json next to this file. Only the Python standard library is needed.
"""

import argparse
import bisect
import json
import math
from pathlib import Path

TABLE = json.loads(Path(__file__).with_name("knots.json").read_text())
GUARD = 0.02


def predict(mu):
    """Interpolate q* sqrt(mu) in log(mu), using the stored spline segments."""
    if not 1e-6 <= mu <= 0.499:
        raise ValueError("Use a secondary fraction from 1e-6 to 0.499.")
    x = math.log(mu)
    segment = bisect.bisect_right(TABLE["x"], x) - 1
    i = max(0, min(len(TABLE["c"]) - 1, segment))
    h = x - TABLE["x"][i]
    a, b, c, d = TABLE["c"][i]
    q = (((a * h + b) * h + c) * h + d) / math.sqrt(mu)
    close = abs(q - round(q)) < GUARD
    return {
        "mu": mu,
        "crossover": q,
        "first_spatial_estimate": None if close else math.floor(q) + 1,
        "near_integer": close,
        "scope": "Local near-L2 K=q+1 prediction. Resolve near-integer cases with direct orbit calculations.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fractions", nargs="+", type=float, help="Secondary fraction of total mass. Enter 0.01 for 1%%.")
    for fraction in parser.parse_args().fractions:
        try:
            print(json.dumps(predict(fraction)))
        except ValueError as exc:
            parser.error(str(exc))
