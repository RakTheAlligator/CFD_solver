#!/usr/bin/env python3
"""Compare Nishikawa R3 to archived unlimited Euler fields and assemble frozen diagnostics."""

import argparse
from collections import defaultdict
from contextlib import ExitStack
import csv
from itertools import groupby
import math
from pathlib import Path

from analyze_axisymmetric_euler_diagnostics import COMPONENTS
from analyze_axisymmetric_euler_spatial import cells, reduce_level
from analyze_axisymmetric_euler_topologies import NORMS, rate, read_evolved, regions


def quantile(values, fraction):
    return values[round(fraction * (len(values) - 1))]


def write_samples(rows, case, writer):
    grouped = defaultdict(list)
    domain, topology = case
    inner = 0 if domain == "axis" else .25
    for _, n, mode, cell, *row in rows:
        n, cell = int(n), int(cell)
        x, r, rho, p, *data = map(float, row)
        factors, face, source, excess = data[:4], data[4:8], data[8:12], data[12:]
        if not (rho > 0 and p > 0 and all(0 <= f <= 1 for f in factors)):
            raise ValueError(f"{case}: invalid thermodynamic sample or coefficient at N={n}, cell {cell}")
        parent = int((r - inner) * n) * n + int(x * n)
        for region in regions(parent, n, inner, topology):
            grouped[n, mode, region].append((x, r, rho, p, factors, face, source, excess))
    for (n, mode, region), samples in sorted(grouped.items()):
        any_active = sum(min(row[4]) < 1 - 64 * math.ulp(1.) for row in samples)
        for k, equation in enumerate(COMPONENTS):
            distribution = sorted(row[4][k] for row in samples)
            peak = min(samples, key=lambda row: row[4][k])
            writer.writerow((*case, n, mode, region, equation, len(samples), any_active / len(samples),
                             sum(value < .99 for value in distribution) / len(samples),
                             *(quantile(distribution, f) for f in (0, .05, .5, .95, 1)),
                             peak[0], peak[1], max(row[5][k] for row in samples),
                             max(row[6][k] for row in samples),
                             max((row[7][k] for row in samples if row[7]), default=""),
                             min(row[2] for row in samples), min(row[3] for row in samples)))


def frozen(directory):
    with ExitStack() as stack:
        norms = csv.writer(stack.enter_context((directory / "frozen-norms.csv").open("w")))
        maxima = csv.writer(stack.enter_context((directory / "frozen-maxima.csv").open("w")))
        samples = csv.writer(stack.enter_context((directory / "limiter-samples.csv").open("w")))
        norms.writerow(
            ("domain topology N mode region term component fraction_cancelled "
             "cell_L1 cell_L2 cell_Linf cell_integrated_L1 cell_integrated_max "
             "parent_L1 parent_L2 parent_Linf parent_integrated_L1 parent_integrated_max "
             "cell_order_1 cell_order_2 cell_order_inf parent_order_1 parent_order_2 parent_order_inf").split()
        )
        maxima.writerow("domain topology N mode region component location index x r signed_defect".split())
        samples.writerow(("domain topology N mode region component cells active_any below_0.99 min p05 p50 p95 max "
                          "min_x min_r face_error_max source_error_max envelope_excess_max min_density min_pressure")
                         .split())
        for path in sorted(directory.glob("frozen-*.csv")):
            if path.name in ("frozen-norms.csv", "frozen-maxima.csv"):
                continue
            with path.open() as stream:
                reader = csv.reader(stream)
                domain, topology = next(reader)[1], next(reader)[1]
                raw = list(reader)
                history = {}
                for (n, mode), block in groupby(cells(raw), key=lambda row: row[0]):
                    reduce_level(n, mode, block, (domain, topology), history, norms, maxima)
                write_samples((row for row in raw if row[0] == "limiter_cell"), (domain, topology), samples)


def evolved(directory, archives):
    current = read_evolved(sorted(directory.glob("evolved-*.csv")))
    reference = read_evolved(archives)["error"]
    with (directory / "evolved-comparison.csv").open("w") as stream:
        writer = csv.writer(stream)
        writer.writerow("domain topology N region component norm R3 unlimited order raw_time_ratio richardson_ratio".split())
        for key, values in sorted(current["error"].items()):
            domain, topology, n, region, equation = key
            coarse = current["error"].get((domain, topology, n // 2, region, equation))
            for k, norm in enumerate(NORMS):
                error = float(values[k])
                baseline = reference.get(key, ("",) * 3)[k]
                writer.writerow((*key, norm, error, baseline, rate(float(coarse[k]), error) if coarse else "",
                                 current["time_ratio"][key][k], current["richardson_ratio"][key][k]))

    with (directory / "evolved-maxima.csv").open("w") as stream:
        writer = csv.writer(stream)
        writer.writerow("domain topology N region component signed_error x r".split())
        for key, values in sorted(current["regional_maximum"].items()):
            writer.writerow((*key, *values))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--archives", nargs="+", required=True, type=Path)
    args = parser.parse_args()
    frozen(args.directory)
    evolved(args.directory, args.archives)


if __name__ == "__main__":
    main()
