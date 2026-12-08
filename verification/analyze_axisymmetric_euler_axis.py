"""Reduce frozen axis defects and compare tube evolution with stored references."""

import argparse
import csv
from itertools import groupby
import math
from pathlib import Path

from analyze_axisymmetric_euler_diagnostics import COMPONENTS, metrics


TERMS = (*COMPONENTS, "coupled_pressure", "source_fit", "source_quadrature",
         "pressure_fit", "pressure_quadrature", "advection_fit", "advection_quadrature",
         "rusanov", "boundary", "inner_face", "outer_face", "exact_pressure_rate",
         "point_error", "gradient_error")
POINT_TERMS = {"point_error", "gradient_error"}
NORMS = ("L1", "L2", "Linf")


def regions(n, x, r, hybrid):
    yield "all"
    if r < 3 / n:
        ring = int(r * n) + 1
        yield f"ring{ring}"
        if .125 <= x <= .875:
            yield f"ring{ring}_core"
    if r < .125:
        yield "axis_strip"
    if .125 <= x <= .875 and .125 <= r <= .875:
        yield "fixed_interior"
    if x < 1 / n or x > 1 - 1 / n or r > 1 - 1 / n:
        yield "boundary"
    if hybrid and abs(x - .5) < 1 / n:
        yield "interface"
        if r < 3 / n:
            yield "axis_interface"


def read_cells(stream):
    for row in stream:
        if row[0] == "cell":
            _, n, field, mode, cell, *numbers = row
            x, r, volume, *values = map(float, numbers)
            if len(values) != len(TERMS) or volume <= 0 or not all(map(math.isfinite, values)):
                raise ValueError(f"Bad axis record at N={n}, {field}, {mode}, cell {cell}")
            yield (int(n), field, mode), x, r, volume, values


def reduce_frozen(folder):
    destination = folder / "frozen-norms.csv"
    paths = sorted(path for path in folder.glob("frozen-*.csv") if path != destination)
    if not paths:
        raise ValueError("No frozen axis series")
    with destination.open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow("topology n field mode region term L1 L2 Linf integrated_L1 integrated_max "
                        "signed_integral x_max r_max order_L1 order_L2 order_Linf".split())
        for path in paths:
            with path.open() as stream:
                reader = csv.reader(stream)
                _, topology = next(reader)
                history = {}
                for (n, field, mode), rows in groupby(read_cells(reader), key=lambda row: row[0]):
                    groups = {}
                    for _, x, r, volume, values in rows:
                        for region in regions(n, x, r, topology == "hybrid"):
                            groups.setdefault(region, []).append((x, r, volume, values))
                    for region, selected in groups.items():
                        for k, term in enumerate(TERMS):
                            point = term in POINT_TERMS
                            values = [(v, data[k] * v if point else data[k]) for _, _, v, data in selected]
                            stats = metrics(values)
                            i = max(range(len(values)), key=lambda j: abs(values[j][1]) / values[j][0])
                            old = history.get((n // 2, field, mode, region, term))
                            order = [math.log2(a / b) if a > 2e-12 and b > 2e-12 else ""
                                     for a, b in zip(old, stats[:3], strict=True)] if old else [""] * 3
                            history[n, field, mode, region, term] = stats[:3]
                            writer.writerow((topology, n, field, mode, region, term, *stats,
                                             math.fsum(q for _, q in values), *selected[i][:2], *order))


def historical_tube():
    doc = Path("docs/AxisymmetricEulerManufactured.md").read_text()
    table = doc.split("### Tube avec axe", 1)[1].split("Ordres globaux", 1)[0]
    for line in table.splitlines():
        cells = line.strip("|").split("|")
        if len(cells) == 1 or not cells[0].strip().isdigit():
            continue
        n, *errors = cells
        for eq, values in zip(COMPONENTS, errors, strict=True):
            yield (int(n), "all", eq), tuple(map(float, values.split("/")))


def error_records(paths):
    for path in paths:
        with path.open() as stream:
            for row in csv.reader(stream):
                if row[0] in ("error", "time_ratio", "richardson_ratio"):
                    tag, n, region, eq, *values = row
                    yield (int(n), region, eq), tag, values


def reduce_evolution(folder):
    results = {}
    destination = folder / "tube-orders.csv"
    for key, tag, values in error_records(sorted(path for path in folder.glob("tube-*.csv") if path != destination)):
        results.setdefault(key, {})[tag] = values
    if not results:
        raise ValueError("No completed tube trajectories")
    annulus = {key: tuple(map(float, values)) for key, tag, values in error_records(
        Path("output/verification/euler-ssprk2.ICy0vlzt").glob("mms-*.csv")) if tag == "error"}
    tube = dict(historical_tube())
    with destination.open("w", newline="") as output:
        writer = csv.writer(output)
        groups = ("error", "order", "time_ratio", "richardson_ratio", "legacy_tube_gain", "annulus_relative_error")
        writer.writerow(("n", "region", "equation", *(group + "_" + norm for group in groups for norm in NORMS)))
        for key, data in sorted(results.items()):
            n, region, eq = key
            error = tuple(map(float, data["error"]))
            old = results.get((n // 2, region, eq))
            order = [math.log2(float(a) / b) for a, b in zip(old["error"], error, strict=True)] if old else [""] * 3
            legacy = [a / b for a, b in zip(tube[key], error, strict=True)] if key in tube else [""] * 3
            relative = [a / b for a, b in zip(error, annulus[key], strict=True)] if key in annulus else [""] * 3
            writer.writerow((*key, *error, *order, *data["time_ratio"], *data["richardson_ratio"], *legacy, *relative))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--evolution", action="store_true")
    args = parser.parse_args()
    if args.evolution:
        reduce_evolution(args.directory)
    else:
        reduce_frozen(args.directory)


if __name__ == "__main__":
    main()
