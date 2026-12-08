#!/usr/bin/env python3
"""Extract rightmost Ritz values of the full Euler operator from corner probes."""

import argparse
from collections import defaultdict
import csv
import math
from pathlib import Path

import numpy as np

from analyze_axisymmetric_euler_topologies import NORMS, read_evolved


def read_probe(path):
    matrices = defaultdict(list)
    projections = defaultdict(lambda: defaultdict(dict))
    positions = {}
    with path.open() as stream:
        for kind, *row in csv.reader(stream):
            if kind == "krylov":
                n, side, j, *values = row
                columns = matrices[n, side]
                if int(j) != len(columns):
                    raise ValueError(f"{path}: missing Arnoldi column")
                columns.append(np.asarray(values, dtype=float))
            elif kind == "project":
                n, side, j, cell, *values = row
                projections[n, side][cell][int(j)] = np.asarray(values, dtype=float)
            elif kind == "cell":
                n, cell, x, r, *rest = row
                positions[n, cell] = (float(x), float(r))
    return matrices, projections, positions


def project_mode(values, projections, positions, n):
    corner_energy = 0.0
    patch_energy = 0.0
    components = np.zeros(4)
    for cell, samples in projections.items():
        local = sum((values[j] * sample for j, sample in samples.items() if j < len(values)),
                    start=np.zeros(4, dtype=complex))
        energy = abs(local) ** 2
        patch_energy += energy.sum()
        x, r = positions[n, cell]
        if r < 1 / int(n) and min(x, 1 - x) < 1 / int(n):
            corner_energy += energy.sum()
            components += energy
    return (patch_energy, corner_energy, *components)


def ritz(path, writer):
    matrices, projections, positions = read_probe(path)
    if not matrices:
        raise ValueError(f"{path}: no Arnoldi data")
    for (n, side), columns in sorted(matrices.items()):
        for dim in sorted({len(columns) // 2, len(columns)}):
            h = np.zeros((dim + 1, dim))
            for j, column in enumerate(columns[:dim]):
                h[:len(column), j] = column
            roots, vectors = np.linalg.eig(h[:dim, :])
            for i in np.argsort(roots.real)[-6:][::-1]:
                vector = vectors[:, i]
                root = roots[i]
                residual = abs(h[-1, -1] * vector[-1])
                row = project_mode(vector, projections[n, side], positions, n)
                writer.writerow((path.stem, n, side, dim, root.real, root.imag, residual, *row))


def compare(directory, historical):
    corrected = read_evolved(sorted(directory.glob("*-corrected-mms.csv")))
    with historical.open() as stream:
        legacy = {(r["domain"], r["topology"], int(r["N"]), r["region"], r["equation"], r["norm"]): r
                  for r in csv.DictReader(stream)}
    with (directory / "comparison.csv").open("w") as stream:
        writer = csv.writer(stream)
        writer.writerow(("domain", "mesh", "N", "region", "component", "norm", "legacy", "corrected",
                         "legacy_order", "corrected_order", "raw_time_ratio", "richardson_ratio"))
        for key, norms in sorted(corrected["error"].items()):
            domain, topology, n, region, equation = key
            coarse = corrected["error"].get((domain, topology, n // 2, region, equation))
            for i, norm in enumerate(NORMS):
                ref = legacy.get((*key, norm), {})
                order = math.log2(float(coarse[i]) / float(norms[i])) if coarse and float(norms[i]) else ""
                writer.writerow((*key, norm, ref.get("error", ""), norms[i], ref.get("order", ""), order,
                                 corrected["time_ratio"][key][i], corrected["richardson_ratio"][key][i]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--historical", type=Path, help="Previous norm table for the evolution comparison")
    args = parser.parse_args()
    with (args.directory / "ritz.csv").open("w") as stream:
        writer = csv.writer(stream)
        writer.writerow(("case", "N", "seed_right", "dimension", "h_lambda_real", "h_lambda_imag",
                         "ritz_residual", "patch_energy", "corner_energy", "corner_rho", "corner_rhou",
                         "corner_rhov", "corner_rhoE"))
        for path in sorted(args.directory.glob("*-corner-*.csv")):
            if "-history-" not in path.name:
                ritz(path, writer)
    if args.historical:
        compare(args.directory, args.historical)


if __name__ == "__main__":
    main()
