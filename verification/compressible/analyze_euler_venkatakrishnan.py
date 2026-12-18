#!/usr/bin/env python3
"""Verify the sampled scalar curve with exact-rational arithmetic."""

import argparse
import csv
from fractions import Fraction
from math import ulp


def exact_raw(a, signed_b, epsilon):
    """Use the ratio-space deviation from one, evaluated exactly."""
    magnitude = abs(signed_b)
    if magnitude == 0:
        return Fraction(1)
    y, e = a / magnitude, epsilon / magnitude
    return 1 + (y - 2) / ((y + 1) * y + 2 + e**2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scalar_csv")
    args = parser.parse_args()
    count = amplifying = 0
    worst = 0.
    with open(args.scalar_csv, encoding="utf-8", newline="") as stream:
        for record in csv.reader(stream):
            kind, a, b, epsilon, raw, capped, _ = record
            if kind != "scalar":
                raise ValueError(f"Unexpected record {kind}")
            exact = exact_raw(Fraction(a), Fraction(b), Fraction(epsilon))
            for actual, expected in ((float(raw), float(exact)), (float(capped), float(min(1, exact)))):
                error = abs(actual - expected) / ulp(expected)
                if error > 2:
                    raise ValueError(f"Coefficient {float(actual)} differs from oracle {float(expected)} by {error} ulps")
                worst = max(worst, error)
            count += 1
            amplifying += exact > 1
    if count < 700 or amplifying == 0:
        raise ValueError("Missing wide-range or super-unit samples")
    print(f"{count} exact-rational comparisons for each kernel, {amplifying} amplifying inputs, {worst:g} max ulps")


if __name__ == "__main__":
    main()
