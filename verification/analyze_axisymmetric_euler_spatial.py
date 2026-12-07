"""Reduce frozen Euler assembly defects by component, region and parent cell."""

import argparse
from collections import defaultdict
from contextlib import ExitStack
import csv
from itertools import groupby
import math
from pathlib import Path

from analyze_axisymmetric_euler_diagnostics import COMPONENTS, TOLERANCE, metrics, parent_regions


TERMS = ("total", "diagonal", "internal", "boundary", "face_quadrature", "centered_fit",
         "rusanov", "boundary_trace", "boundary_model", "analytical_remainder")
CHANNELS = tuple((term, component) for term in TERMS for component in COMPONENTS) + (
    ("source_fit", "rhov"), ("source_quadrature", "rhov"),
)


def cells(stream):
    for row in stream:
        if row[0] == "spatial_cell":
            _, n, mode, cell, parent, x, r, volume, *terms = row
            yield (int(n), mode), int(cell), int(parent), float(x), float(r), (float(volume), *map(float, terms))


def regions(parent, n, inner, hybrid):
    yield from parent_regions(parent, n, inner)
    if hybrid:
        axial = parent % n
        if axial in (n // 2 - 1, n // 2):
            yield "interface"
        if n // 2 - n // 8 <= axial < n // 2 + n // 8:
            yield "interface_strip"


def rates(current, old):
    return tuple(math.log2(a / b) if a > TOLERANCE and b > TOLERANCE else "" for a, b in zip(old, current, strict=True))


def reduce_level(n, mode, rows, case, history, norms, maxima):
    domain, topology = case
    inner = 0 if domain == "axis" else .25
    hybrid = topology.startswith("hybrid")
    parents = defaultdict(list)
    for _, cell, parent, x, r, values in rows:
        if len(values) != len(CHANNELS) + 1 or not all(map(math.isfinite, values)) or values[0] <= 0:
            raise ValueError(f"Invalid spatial record at {case}, N={n}, cell {cell}")
        parents[parent].append((cell, x, r, values))
    expected_parents = n * (n if inner == 0 else 3 * n // 4)
    if len(parents) != expected_parents or min(parents) != 0 or max(parents) != expected_parents - 1:
        raise ValueError(f"Incomplete parent coverage at {case}, N={n}")

    leaf_by_region = defaultdict(list)
    parent_by_region = defaultdict(list)
    for parent, items in parents.items():
        expected = 2 if topology.startswith("tri") or (hybrid and parent % n < n // 2) else 1
        if len(items) != expected:
            raise ValueError(f"Invalid sibling count at {case}, N={n}, parent {parent}")
        if len(items) == 1:
            aggregated = items[0][-1]
        else:
            aggregated = tuple(map(math.fsum, zip(*(item[-1] for item in items), strict=True)))
        for region in regions(parent, n, inner, hybrid):
            leaf_by_region[region].extend(items)
            parent_by_region[region].append((parent, aggregated))

    for region, leaf in leaf_by_region.items():
        for k, (term, component) in enumerate(CHANNELS, 1):
            before = metrics([(values[0], values[k]) for _, _, _, values in leaf])
            parent = metrics([(values[0], values[k]) for _, values in parent_by_region[region]])
            key = mode, region, term, component
            current = (*before[:3], *parent[:3])
            old = history.get(key, ("",) * 6)
            order = rates(current, old) if key in history else old
            history[key] = current
            fraction = 1 - parent[3] / before[3] if before[3] > 0 else ""
            norms.writerow((*case, n, mode, region, term, component, fraction, *before, *parent, *order))
            if term == "total":
                cell, x, r, value = max(leaf, key=lambda row: abs(row[-1][k]) / row[-1][0])
                maxima.writerow((*case, n, mode, region, component, "cell", cell, x, r, value[k] / value[0]))
                index, value = max(parent_by_region[region], key=lambda row: abs(row[-1][k]) / row[-1][0])
                j, i = divmod(index, n)
                maxima.writerow((*case, n, mode, region, component, "parent", index, (i + .5) / n,
                                 inner + (j + .5) / n, value[k] / value[0]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    folder = parser.parse_args().directory
    files = sorted(folder.glob("spatial-*.csv"))
    if not files:
        raise ValueError("No frozen spatial-*.csv series found")
    with ExitStack() as stack:
        norms = csv.writer(stack.enter_context((folder / "norms.csv").open("w", newline="")))
        maxima = csv.writer(stack.enter_context((folder / "maxima.csv").open("w", newline="")))
        norms.writerow(
            ("domain topology N mode region term component fraction_cancelled "
             "cell_L1 cell_L2 cell_Linf cell_integrated_L1 cell_integrated_max "
             "parent_L1 parent_L2 parent_Linf parent_integrated_L1 parent_integrated_max "
             "cell_order_1 cell_order_2 cell_order_inf parent_order_1 parent_order_2 parent_order_inf").split()
        )
        maxima.writerow("domain topology N mode region component location index x r signed_defect".split())
        for path in files:
            history = {}
            with path.open() as stream:
                reader = csv.reader(stream)
                _, domain = next(reader)
                _, topology = next(reader)
                seen = defaultdict(list)
                for (n, mode), rows in groupby(cells(reader), key=lambda row: row[0]):
                    reduce_level(n, mode, rows, (domain, topology), history, norms, maxima)
                    seen[mode].append(n)
                expected_modes = {"constant", "linear"}
                if domain == "axis":
                    expected_modes.add("regular")
                if domain == "annulus" and topology == "quad":
                    expected_modes.add("center")
                if set(seen) != expected_modes or any(levels != [8, 16, 32, 64] for levels in seen.values()):
                    raise ValueError(f"Incomplete frozen series in {path}")
    print(f"Reduced {len(files)} frozen spatial series into cell and conservative parent norms.")


if __name__ == "__main__":
    main()
