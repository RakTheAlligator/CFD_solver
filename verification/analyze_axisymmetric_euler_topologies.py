#!/usr/bin/env python3
"""Reduce frozen stencil diagnostics and evolved axisymmetric Euler MMS series."""

import argparse
from collections import defaultdict
import csv
from itertools import groupby
import math
from pathlib import Path

from analyze_axisymmetric_euler_diagnostics import metrics, parent_regions


TERMS = (
    "rho", "rhou", "rhov", "rhoE", "pressure_source", "source_fit", "source_quadrature",
    "pressure_fit", "pressure_quadrature", "advection_fit", "advection_quadrature",
    "rusanov", "boundary_flux", "inner_face", "outer_face", "pressure_divergence",
    "point", "gradient", "radial_point", "diagonal", "numerical_quadrature",
)
NORMS = ("L1", "L2", "Linf")
POINT_TERMS = tuple(TERMS.index(term) for term in ("point", "gradient", "radial_point"))
DIAGONAL = TERMS.index("diagonal")
SOL_ROWS = (
    "error", "time_ratio", "richardson_ratio", "mms_time_order", "run", "balance",
    "rk_cost", "regional_maximum", "region_count",
)


def rate(old, current):
    return math.log2(old / current) if min(old, current) > 64 * math.ulp(1.) else ""


def regions(parent, n, inner, topology):
    yield from parent_regions(parent, n, inner)
    j, i = divmod(parent, n)
    if inner == 0 and j in (1, 2):
        yield ("axis_second", "axis_third")[j - 1]
    if topology.startswith("hybrid"):
        yield "tri" if i < n // 2 else "quad"
        if n // 2 - 1 <= i < n // 2 + 1:
            yield "interface_layer"
        if n // 2 - n // 8 <= i < n // 2 + n // 8:
            yield "interface_strip"


def frozen_block(rows, case, norms, stencils, history):
    domain, topology, n, mode = case
    inner = 0 if domain == "axis" else .25
    parents = defaultdict(list)
    stencil_regions = defaultdict(list)
    grouped = defaultdict(list)
    counts = defaultdict(int)
    for row in rows:
        if row[0] == "stencil":
            x, r = map(float, row[4:6])
            parent = int((r - inner) * n) * n + int(x * n)
            stencil = tuple(map(float, row[6:]))
            for name in regions(parent, n, inner, topology):
                stencil_regions[name].append(stencil)
            continue
        x, r, volume, *values = map(float, row[5:])
        parent = int((r - inner) * n) * n + int(x * n)
        for i in POINT_TERMS:  # Weighted only for the cell-level norms.
            values[i] *= volume
        parents[parent].append((volume, values))
    expected_parents = n * (n if domain == "axis" else 3 * n // 4)
    if len(parents) != expected_parents or len(stencil_regions["all"]) != sum(map(len, parents.values())):
        raise ValueError(f"{case}: incomplete frozen output")
    for parent, items in parents.items():
        is_triangle_parent = topology.startswith("tri") or (topology.startswith("hybrid") and parent % n < n // 2)
        expected = 2 if is_triangle_parent else 1
        if len(items) != expected:
            raise ValueError(f"{case}: invalid subdivision of parent {parent}")
        values = tuple(math.fsum(column) for column in zip(*(item[1] for item in items), strict=True))
        if values[DIAGONAL] != 0:
            raise ValueError(f"{case}: parent {parent} does not cancel its diagonal")
        pv = math.fsum(item[0] for item in items)
        for name in regions(parent, n, inner, topology):
            grouped[name].append((pv, values, items))
            counts[name] += len(items)
    for name, items in grouped.items():
        columns = list(zip(*(v for _, v, _ in items), strict=True))
        leaves = [item for _, _, group in items for item in group]
        cell_columns = list(zip(*(v for _, v in leaves), strict=True))
        volumes = [v for v, _, _ in items]
        cell_volumes = [v for v, _ in leaves]
        for k, term in enumerate(TERMS):
            before = metrics(list(zip(cell_volumes, cell_columns[k], strict=True)))
            parent = metrics(list(zip(volumes, columns[k], strict=True))) if k not in POINT_TERMS else ("",) * 5
            cancellation = 1 - parent[3] / before[3] if before[3] and parent[3] != "" else ""
            key = domain, topology, mode, name, term
            values = (*before[:3], *parent[:3])
            slopes = [rate(a, b) if b != "" else "" for a, b in zip(history[key], values, strict=True)] \
                if key in history else [""] * 6
            history[key] = values
            norms.writerow((*case, name, term, counts[name], len(items), *before, *parent, cancellation, *slopes))
    for name, rows in stencil_regions.items():
        for k, family in ((0, "linear" if mode.startswith("linear") else "even"), (5, "odd")):
            if not rows[0][k + 1]:
                continue
            columns = list(zip(*(row[k:k + 5] for row in rows), strict=True))
            first, final, condition1, condition, coeff = columns
            stencils.writerow((*case, name, family, len(rows), int(min(first)), int(max(first)), int(min(final)),
                               int(max(final)), sum(a < b for a, b in zip(first, final, strict=True)),
                               min(condition1), min(condition), max(coeff)))


def reduce_frozen(directory):
    with (directory / "frozen-norms.csv").open("w") as norms_file, \
            (directory / "stencils.csv").open("w") as stencils_file:
        norms, stencils = csv.writer(norms_file), csv.writer(stencils_file)
        case_keys = ("domain", "topology", "N", "mode", "region")
        measures = (*NORMS, "integrated_L1", "integrated_Linf")
        norms.writerow((*case_keys, "term", "cells", "parents", *(f"cell_{m}" for m in measures),
                        *(f"parent_{m}" for m in measures), "cancellation",
                        *(f"{p}_{m}_order" for p in ("cell", "parent") for m in NORMS)))
        stencils.writerow((*case_keys, "basis", "cells", "min_first_neighbours", "max_first_neighbours",
                           "min_final_neighbours", "max_final_neighbours", "expanded_cells",
                           "min_first_rcond", "min_final_rcond", "max_h_coefficient_l1"))
        for path in sorted(directory.glob("frozen-*.csv")):
            if path.name == "frozen-norms.csv":
                continue
            with path.open() as stream:
                reader = csv.reader(stream)
                topology, domain = next(reader)[1], next(reader)[1]
                history = {}
                groups = groupby(
                    (row for row in reader if row[0] in ("cell", "stencil")),
                    key=lambda row: (int(row[1]), row[3 if row[0] == "cell" else 2]),
                )
                for (n, mode), block in groups:
                    frozen_block(block, (domain, topology, n, mode), norms, stencils, history)


def read_evolved(paths):
    data = defaultdict(dict)
    for path in paths:
        with path.open() as stream:
            reader = csv.reader(stream)
            domain, topology = next(reader)[1], next(reader)[1]
            for kind, n, *row in (row for row in reader if row and row[0] in SOL_ROWS):
                keys = 1 if kind in ("run", "rk_cost", "region_count") else 2
                key = (domain, topology, int(n), *row[:keys])
                if key in data[kind]:
                    raise ValueError(f"Duplicate {kind} row {key}")
                data[kind][key] = row[keys:]
    return data


def reduce_evolved(directory, first_order, quad_paths):
    evolved = read_evolved(sorted(directory.glob("evolved-*.csv")))
    quad = read_evolved(quad_paths)["error"]
    first = {}
    with first_order.open() as stream:
        for row in csv.DictReader(stream):
            key = row["domain"], row["topology"], int(row["N"]), row["region"], row["component"]
            first[key] = [row[norm] for norm in NORMS]
    keys = "domain", "topology", "N", "region", "equation"
    with (directory / "evolution.csv").open("w") as stream:
        writer = csv.writer(stream)
        writer.writerow((*keys, "norm", "error", "order", "first_order_error", "quad_rk2_error",
                         "raw_time_ratio", "time_order", "richardson_ratio"))
        errors = evolved["error"]
        missing = ("",) * 3
        for key, values in sorted(errors.items()):
            domain, topology, n, region, equation = key
            old = errors.get((domain, topology, n // 2, region, equation))
            reference = quad.get((domain, "quad", n, region, equation), missing)
            for k, norm in enumerate(NORMS):
                error = float(values[k])
                writer.writerow((*key, norm, error, rate(float(old[k]), error) if old else "",
                                 first.get(key, missing)[k], reference[k], evolved["time_ratio"][key][k],
                                 evolved["mms_time_order"][key][k], evolved["richardson_ratio"][key][k]))
    with (directory / "maxima.csv").open("w") as stream:
        writer = csv.writer(stream)
        writer.writerow((*keys, "error", "x", "r"))
        for key, row in sorted(evolved["regional_maximum"].items()):
            writer.writerow((*key, *row))
    with (directory / "runs.csv").open("w") as stream:
        writer = csv.writer(stream)
        writer.writerow(("domain", "topology", "N", "steps", "dt", "advance_s", "post_s", "min_density",
                         "min_pressure", "setup_s", "t", "rejects", "assembly_s", "reconstruction_s",
                         "boundary_flux_s", "time_update_s"))
        for key, row in sorted(evolved["run"].items(), key=lambda item: (*item[0][:3], int(item[0][3]))):
            if float(row[-2]) != .125 or int(row[-1]) != 0 or int(key[3]) not in (4 * key[2], 8 * key[2], 16 * key[2]):
                raise ValueError(f"Incomplete or rejected integration: {key}")
            writer.writerow((*key, *row, *evolved["rk_cost"][key]))
    with (directory / "balances.csv").open("w") as stream:
        writer = csv.writer(stream)
        writer.writerow(("domain", "topology", "N", "steps", "equation", "max_step_defect", "final_defect",
                         "change", "boundary_integral", "geometric_integral", "mms_integral"))
        for key, row in sorted(evolved["balance"].items()):
            writer.writerow((*key, *row))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--historical-first-order", type=Path)
    parser.add_argument("--historical-quad", type=Path, nargs="*", default=[])
    parser.add_argument("--skip-frozen", action="store_true")
    args = parser.parse_args()
    if not args.skip_frozen:
        reduce_frozen(args.directory)
    if args.historical_first_order:
        reduce_evolved(args.directory, args.historical_first_order, args.historical_quad)


if __name__ == "__main__":
    main()
