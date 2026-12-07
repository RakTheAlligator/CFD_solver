"""Check MMS geometric oracles and reduce frozen triangle and boundary diagnostics."""

import argparse
from collections import defaultdict
from contextlib import ExitStack
import csv
from functools import cache
from itertools import product
import math
from pathlib import Path


COMPONENTS = ("rho", "rhou", "rhov", "rhoE")
TERMS = ("total", "diagonal", "internal", "boundary", "geometric", "manufactured")
POWERS = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2))
TOLERANCE = 2e-13


@cache
def meridional_moment(vertices, px, pr):
    """Integral of local x**px * r**pr, with vertices in a unit parent."""
    if len(vertices) == 4:
        return 1 / ((px + 1) * (pr + 1))
    degree = px + pr
    total = 0.0
    for indices in product(range(3), repeat=degree):
        coefficient = math.prod(vertices[i][0] for i in indices[:px])
        coefficient *= math.prod(vertices[i][1] for i in indices[px:])
        total += coefficient * math.prod(math.factorial(indices.count(i)) for i in range(3))
    # Each right triangle has |det J| = 1. This is the barycentric monomial integral.
    return total / math.factorial(degree + 2)


def normalized_error(actual, reference):
    return abs(actual - reference) / abs(reference) if reference else abs(actual)


def check_moments(row, inner):
    _, n, cell, parent, count, *values = row
    n, cell, parent, count = map(int, (n, cell, parent, count))
    a, v, v_mesh, g_mesh, cx, cr, *values = map(float, values)
    vertices = tuple(zip(values[:2 * count:2], values[1:2 * count:2], strict=True))
    if (count not in (3, 4) or len(set(vertices)) != count or
            any(value not in (0, 1) for vertex in vertices for value in vertex)):
        raise ValueError(f"Unexpected polygon on N={n}, cell {cell}")
    h = 1 / n
    ri = inner + (parent // n) * h
    moments = [meridional_moment(vertices, px, pr) for px, pr in POWERS]
    radial = [ri * m + h * meridional_moment(vertices, px, pr + 1)
              for m, (px, pr) in zip(moments, POWERS, strict=True)]
    planar = [m / moments[0] for m in moments]
    volumic = [m / radial[0] for m in radial]
    expected_area = h * h * moments[0]
    expected_volume = 2 * math.pi * h * h * radial[0]
    planar_error = max(abs(a - b) for a, b in zip(values[2 * count:2 * count + 6], planar, strict=True))
    volume_error = max(abs(a - b) for a, b in zip(values[2 * count + 6:], volumic, strict=True))
    geometry_error = max(normalized_error(value, expected) for value, expected in (
        (a, expected_area), (v, expected_volume), (v_mesh, expected_volume),
        (g_mesh, 2 * math.pi * expected_area),
    ))
    centroid_error = max(abs(cx - planar[1]), abs(cr - planar[2]))
    if max(planar_error, volume_error, geometry_error, centroid_error) > TOLERANCE:
        raise ValueError(f"Cell moment oracle disagrees at N={n}, cell {cell}")
    x = (parent % n + cx) * h
    r = ri + cr * h
    bias_x = (volumic[1] - planar[1]) * h
    bias_r = (volumic[2] - planar[2]) * h
    bias_r2 = 2 * ri * bias_r + (volumic[5] - planar[2] ** 2) * h * h
    return n, cell, (x, r, bias_x, bias_r, bias_r2,
                     planar_error, volume_error, geometry_error, centroid_error)


def check_face_moments(row):
    _, n, _, *values = row
    ra, rb, length, area, *actual = map(float, values)
    expected = [2 * math.pi * length * (ra / (k + 1) + (rb - ra) / (k + 2)) for k in range(3)]
    error = max(normalized_error(a, b) for a, b in zip((area, *actual), (expected[0], *expected), strict=True))
    if error > TOLERANCE:
        raise ValueError(f"Face moment oracle disagrees at N={n}, area {area}")
    return int(n), error


def metrics(values):
    """Rate norms per volume followed by L1 and L-infinity of the integrated rate."""
    volume = math.fsum(v for v, _ in values)
    absolute = math.fsum(abs(q) for _, q in values)
    return (absolute / volume, math.sqrt(math.fsum(q * q / v for v, q in values) / volume),
            max(abs(q) / v for v, q in values), absolute, max(abs(q) for _, q in values))


def parent_regions(parent, n, inner):
    j, i = divmod(parent, n)
    nr = n if inner == 0 else 3 * n // 4
    width = n // 8
    yield "all"
    if width <= i < n - width and width <= j < nr - width:
        yield "interior"
    if i in (0, n - 1) or j == nr - 1 or (j == 0 and inner != 0):
        yield "boundary"
    if i >= n - width and j >= nr - width:
        yield "corner_patch"
    if i == n - 1 and j == nr - 1:
        yield "corner_cell"
    if inner == 0 and j < width:
        yield "axis_strip"
        if j == 0:
            yield "axis_row"


def arrays(values):
    numbers = tuple(map(float, values))
    return dict(zip(TERMS, (numbers[i:i + 4] for i in range(0, len(numbers), 4)), strict=True))


def accumulate(domain, topology, n, cells, moments, external, tables, history):
    inner = 0 if domain == "axis" else .25
    case = (domain, topology, n)
    regions = defaultdict(list)
    for parent, items in cells.items():
        expected = 2 if topology.startswith("tri") or (topology == "hybrid" and parent % n < n // 2) else 1
        if len(items) != expected:
            raise ValueError(f"Invalid subdivision at {case}, parent {parent}")
        for region in parent_regions(parent, n, inner):
            regions[region].append(items)
    for region, groups in regions.items():
        leaves = [entry for group in groups for entry in group]
        for k, equation in enumerate(COMPONENTS):
            for term in TERMS:
                before = metrics([(v, terms[term][k]) for _, v, terms in leaves])
                parent = metrics([
                    (math.fsum(v for _, v, _ in group), math.fsum(terms[term][k] for _, _, terms in group))
                    for group in groups
                ])
                ratio = 1 - parent[3] / before[3] if before[3] else ""
                key = (domain, topology, region, equation, term)
                old = history.get(key)
                slope = lambda a, b: math.log2(a / b) if a > TOLERANCE and b > TOLERANCE else ""
                rates = [slope(a, b) for a, b in zip(old, (*before[:3], *parent[:3]), strict=True)] if old else [""] * 6
                history[key] = (*before[:3], *parent[:3])
                tables["compensation"].writerow((*case, region, equation, term, ratio, *before, *parent, *rates))
            if topology != "quad" or inner == 0 or region not in ("all", "interior", "boundary", "corner_patch", "corner_cell"):
                continue
            native = metrics([(v, t["total"][k]) for _, v, t in leaves])
            exact = metrics([(v, t["total"][k] - t["boundary"][k]) for _, v, t in leaves])
            boundary = metrics([(v, t["boundary"][k]) for _, v, t in leaves])
            internal = metrics([(v, t["internal"][k]) for _, v, t in leaves])
            sum_flux = math.fsum(abs(t["internal"][k] + t["boundary"][k]) for _, _, t in leaves)
            ratio = 1 - sum_flux / (boundary[3] + internal[3]) if boundary[3] + internal[3] else ""
            cell, v, t = max(leaves, key=lambda x: abs(x[2]["total"][k]) / x[1])
            tables["boundary_comparison"].writerow((*case, region, equation, *native[:3], *exact[:3],
                                                   boundary[1], internal[1], ratio, *moments[cell][:2],
                                                   t["total"][k] / v, (t["total"][k] - t["boundary"][k]) / v))
    for side, entries in external.items():
        for k, equation in enumerate(COMPONENTS):
            errors = [(area, numerical[k] - analytic[k]) for area, numerical, analytic in entries]
            global_flux = (math.fsum(x[k] for _, x, _ in entries), math.fsum(x[k] for _, _, x in entries))
            tables["boundary_sides"].writerow((*case, side, equation, *global_flux, *metrics(errors)[:3]))


HEADERS = {
    "compensation": ("domain topology N region component term fraction_cancelled "
                     "cell_L1 cell_L2 cell_Linf cell_integrated_L1 cell_integrated_max "
                     "parent_L1 parent_L2 parent_Linf parent_integrated_L1 parent_integrated_max "
                     "cell_order_1 cell_order_2 cell_order_inf parent_order_1 parent_order_2 parent_order_inf"),
    "boundary_comparison": ("domain topology N region component native_L1 native_L2 native_Linf "
                            "exact_L1 exact_L2 exact_Linf boundary_L2 internal_L2 fraction_cancelled "
                            "x_native_peak r_native_peak signed_native_peak exact_at_native_peak"),
    "boundary_sides": "domain topology N side component numerical_flux analytic_flux L1 L2 Linf",
    "moments_check": ("domain topology N region max_dx_affine max_dr_affine max_error_r2 "
                      "max_planar_moment_error max_volume_moment_error max_geometry_error max_centroid_error "
                      "max_face_moment_error"),
}


def read_case(path, tables):
    cells = defaultdict(lambda: defaultdict(list))
    moments = defaultdict(dict)
    exterior = defaultdict(lambda: defaultdict(list))
    face_errors = defaultdict(float)
    with path.open() as stream:
        lines = csv.reader(stream)
        _, domain = next(lines)
        _, topology = next(lines)
        inner = 0 if domain == "axis" else .25
        for row in lines:
            if row[0] == "moments":
                n, cell, values = check_moments(row, inner)
                moments[n][cell] = values
            elif row[0] == "face_moments":
                n, error = check_face_moments(row)
                face_errors[n] = max(face_errors[n], error)
            elif row[0] == "cell_defect":
                _, n, cell, parent, volume, *values = row
                cells[int(n)][int(parent)].append((int(cell), float(volume), arrays(values)))
            elif row[0] == "external":
                _, n, _, side, area, *flux = row
                exterior[int(n)][side].append((float(area), tuple(map(float, flux[:4])), tuple(map(float, flux[4:]))))
    if sorted(cells) != [8, 16, 32, 64]:
        raise ValueError(f"Incomplete frozen series in {path}")
    history = {}
    for n, items in sorted(cells.items()):
        accumulate(domain, topology, n, items, moments[n], exterior[n], tables, history)
        for region in ("all", "interior", "axis_row") if inner == 0 else ("all", "interior"):
            records = [moments[n][cell][2:] for parent, group in items.items()
                       if region in parent_regions(parent, n, inner) for cell, _, _ in group]
            maxima = [max(abs(value) for value in column) for column in zip(*records, strict=True)]
            tables["moments_check"].writerow((domain, topology, n, region, *maxima, face_errors[n]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    folder = parser.parse_args().directory
    paths = sorted(folder.glob("frozen-*.csv"))
    if not paths:
        raise ValueError("No frozen MMS diagnostic files found")
    with ExitStack() as stack:
        tables = {name: csv.writer(stack.enter_context((folder / (name + ".csv")).open("w", newline="")))
                  for name in HEADERS}
        for name, header in HEADERS.items():
            tables[name].writerow(header.split())
        for path in paths:
            read_case(path, tables)
    print(f"Checked geometric oracles and reduced {len(paths)} frozen series.")


if __name__ == "__main__":
    main()
