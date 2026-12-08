#!/usr/bin/env python3
"""Independent affine and refinement oracles, and diagnostics of R3 ratios."""

import argparse
from collections import defaultdict
import csv
from functools import cache
import math
from pathlib import Path

from analyze_axisymmetric_euler_diagnostics import COMPONENTS
from analyze_axisymmetric_euler_topologies import regions


def published_r3(y):
    return (y ** 3 + 4 * y) / (y ** 3 + y ** 2 + 4) if y < 2 else 1.


def mean_square(x, r, h, field):
    if field == "cartesian":
        return x + r
    if field == "linear":
        return x + r + h * h / (12 * r)
    if field == "even":
        return x + r * r + h * h / 4
    return x + (r ** 4 + r * r * h * h / 2 + h ** 4 / 80) / (r * r + h * h / 12)


def affine_square(n, field, where, bounds):
    h = 1 / n
    i, j = {"interior": (n // 2, n // 2), "axis": (n // 2, 0), "axis_inlet": (0, 0)}[where]
    x, r = (i + .5) * h, (j + .5) * h
    center = mean_square(x, r, h, field)
    stencil = [center]
    for dx in (-1, 0, 1):
        for dr in (-1, 0, 1):
            if (dx or dr) and 0 <= i + dx < n and 0 <= j + dr < n and (bounds == "vertex" or dx * dr == 0):
                stencil.append(mean_square(x + dx * h, r + dr * h, h, field))
    points = {"face": [], "source": []}
    g = .5 / math.sqrt(3)
    for s in (-g, g):
        points["face"].extend(((-.5, s), (.5, s), (s, .5)))
        if j != 0 or field == "cartesian":
            points["face"].append((s, -.5))
    vertices = ((-.5, -.5), (.5, -.5), (.5, .5), (-.5, .5))
    for ids in ((0, 1, 2), (0, 2, 3)):
        for vertex in ids:
            points["source"].append(tuple(sum(vertices[q][k] * (2/3 if q == vertex else 1/6) for q in ids)
                                          for k in (0, 1)))
    for family, samples in points.items():
        minimum = (1., math.inf, 0., 0.)
        for dx, dr in samples:
            radius = r + h * dr
            q = x + h * dx + (radius if field in ("cartesian", "linear") else radius ** 2)
            delta = q - center
            if delta:
                y = (max(stencil) - center if delta > 0 else center - min(stencil)) / abs(delta)
                minimum = min(minimum, (published_r3(y), y, dx, dr))
        yield family, minimum


def analytical(directory):
    with (directory / "affine-oracle.csv").open("w") as stream:
        writer = csv.writer(stream)
        writer.writerow("N field location bounds family phi y dx_over_h dr_over_h".split())
        for n in (8, 16, 32, 64, 128):
            for field in ("cartesian", "linear", "even", "odd"):
                for location in ("interior", "axis", "axis_inlet"):
                    for bounds in ("face", "vertex"):
                        for family, point in affine_square(n, field, location, bounds):
                            writer.writerow((n, field, location, bounds, family, *point))
    with (directory / "regularization-oracle.csv").open("w") as stream:
        writer = csv.writer(stream)
        writer.writerow("N profile allowance increment epsilon_cube phi trace_change".split())
        for n in (8, 16, 32, 64, 128, 256, 512):
            h = 1 / n
            epsilon = (.5 * 2 * h / math.sqrt(math.pi)) ** 4
            # The largest increment of a face Gauss sample for x+r with
            # Cartesian means, the positive increment of an off-centre
            # quadratic extremum, and a wrong-sign increment next to a jump.
            for profile, a, b in (
                ("affine", h, (.5 + .5 / math.sqrt(3)) * h),
                ("smooth_extremum", 0., .25 * h * h),
                ("step", 0., .25),
            ):
                top = a ** 3 + 4 * a * b ** 2 + epsilon
                phi = top / (top + b * (2 * b - a) ** 2) if a < 2 * b else 1.
                writer.writerow((n, profile, a, b, epsilon, phi, (1 - phi) * b))


@cache
def masks(parent, n, domain, topology):
    inner = 0 if domain == "axis" else .25
    names = list(regions(parent, n, inner, topology))
    j, i = divmod(parent, n)
    if i == 0:
        names.append("left")
    if i == n - 1:
        names.append("right")
    if j == (n if domain == "axis" else 3 * n // 4) - 1:
        names.append("outer")
    if j == 0:
        if domain == "annulus":
            names.append("inner")
        elif i == 0:
            names.append("axis_left_corner")
        elif i == n - 1:
            names.append("axis_right_corner")
    return names


def scan(path, writer):
    grouped = defaultdict(lambda: [[0, 0, 0, 0], (math.inf,)])
    with path.open() as stream:
        reader = csv.reader(stream)
        domain, topology = next(reader)[1], next(reader)[1]
        parameter = next(reader)
        if parameter[0] != "limiter":
            raise ValueError(f"{path}: missing limiter configuration")
        k_regularize, policy = parameter[2], parameter[-1]
        inner = 0 if domain == "axis" else .25
        for row in reader:
            if row[0] != "limiter_ratio":
                continue
            _, n, mode, cell, x, r, family, component, *data = row
            n, x, r = int(n), float(x), float(r)
            counts = tuple(map(int, data[:4]))
            theta, ratio = map(float, data[4:6])
            parent = int((r - inner) * n) * n + int(x * n)
            equation = COMPONENTS[int(component)]
            for region in masks(parent, n, domain, topology):
                slot = grouped[n, mode, region, family, equation]
                for i, count in enumerate(counts):
                    slot[0][i] += count
                if sum(counts[:3]) and theta < slot[1][0]:
                    slot[1] = (theta, ratio, x, r, cell, data[-1])
    if not grouped:
        raise ValueError(f"{path}: missing limiter ratios")
    for key, (counts, minimum) in sorted(grouped.items()):
        valid = sum(counts[:3])
        writer.writerow((domain, topology, policy, k_regularize, *key, *counts,
                         *(c / valid if valid else "" for c in counts[:3]),
                         *(minimum if valid else ("",) * 6)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    files = sorted(args.directory.glob("frozen-*.csv"))
    if not files:
        parser.error("directory contains no frozen-*.csv files")
    analytical(args.directory)
    with (args.directory / "ratios.csv").open("w") as stream:
        writer = csv.writer(stream)
        writer.writerow(("domain topology bounds K N mode region family component lt1 from1_lt2 ge2 zero "
                         "share_lt1 share_from1_lt2 share_ge2 min_phi at_y x r cell point").split())
        for path in files:
            scan(path, writer)


if __name__ == "__main__":
    main()
