#!/usr/bin/env python3
"""Measure radial defects and paired shock perturbations on common snapshots."""

import argparse
import csv
from contextlib import ExitStack
from pathlib import Path

import numpy as np

from analyze_axisymmetric_euler_discontinuities import GAMMA, Reference, error_norms, load_reference, observable, projected, read_run


def table(stack, directory, name, columns):
    writer = csv.writer(stack.enter_context((directory / f"{name}.csv").open("w")))
    writer.writerow(columns.split())
    return writer


def diagnostics(tables, key, data):
    if "run" not in data:
        raise ValueError(f"{key}: study did not complete")
    tables["steps"].writerow((*key, *data["run"], *data["repair"], *data.get("hllc_fallback", [0] * 4)))
    for field, defects in zip(("rho", "mx", "mr", "E"), data["balance"], strict=True):
        tables["balances"].writerow((*key, field, *defects))


def summarize(tables, key, snapshot, truth, speed_scale):
    current = observable(snapshot.states)
    exact = observable(truth)
    rho, mx, mr, energy, ux, pressure = (current - exact).T
    # Delta u_r is relative to each trajectory's own density.
    ur = snapshot.states[:, 2] / snapshot.states[:, 0] - truth[:, 2] / truth[:, 0]
    x, radius = snapshot.centers.T
    for name, signed in (("rho", rho), ("mx", mx), ("mr", mr), ("E", energy), ("ux", ux),
                         ("p", pressure), ("ur", ur), ("ur_scaled", ur / speed_scale),
                         ("mr_scaled", mr / speed_scale)):
        error = abs(signed)
        winner = np.argmax(error)
        tables["history"].writerow((*key, snapshot.time, name, *error_norms(error, snapshot.volumes),
                                    winner, x[winner], radius[winner], signed[winner]))
    if snapshot.traces:
        traces = np.array([snapshot.traces[i] for i in range(len(x))])
        nx, nr = int(key[3]), int(key[4])
        masks = {"all": np.full(len(x), True), "axis": radius < 1 / nr,
                 "seam": abs(x - .5) <= 1 / nx, "wall": radius > 1 - 1 / nr}
        for zone, mask in masks.items():
            if mask.any():
                values = traces[mask]
                tables["activation"].writerow((*key, snapshot.time, zone, len(values),
                                               np.sum(np.any(values[:, :4] < 1 - 1e-12, axis=1)),
                                               *np.min(values[:, :4], axis=0), *np.sum(values[:, 4:6], axis=0)))


def double(tables, flux, path, reference, archive):
    data, snapshots = read_run(path)
    name, method, nx, nr, mesh, divisor = data["case"][:6]
    key = ("archive" if archive else "matched", flux, method, nx, nr, mesh, divisor, name)
    diagnostics(tables, key, data)
    if not archive and [s.time for s in snapshots] != [0., .0125, .025, .05]:
        raise ValueError(f"{path}: expected exactly matched physical times")
    for snapshot in snapshots:
        truth = (projected(reference, snapshot) if snapshot.time > 0 else
                 np.where((snapshot.centers[:, :1] < .5), reference.states[0], reference.states[-1]))
        summarize(tables, key, snapshot, truth, np.sqrt(.4 * GAMMA))


def paired_snapshots(ref, perturbed):
    for base, trial in zip(ref, perturbed, strict=True):
        if (base.time != trial.time or not np.array_equal(base.centers, trial.centers)
                or not np.array_equal(base.volumes, trial.volumes)):
            raise ValueError("Unmatched perturbed and unperturbed trajectories")
        yield base, trial


def double_pair(tables, directory, flux):
    path = directory / "double-seeded-D-64-hybrid-1.csv"
    if not path.exists():
        return
    _, ref = read_run(directory / "double-D-64-hybrid-1.csv")
    data, perturbed = read_run(path)
    _, method, nx, nr, mesh, divisor = data["case"][:6]
    key = ("double-pair", flux, method, nx, nr, mesh, divisor, "delta")
    diagnostics(tables, key, data)
    speed = np.sqrt(.4 * GAMMA)
    seed = max(abs(perturbed[0].states[:, 2] / perturbed[0].states[:, 0])) / speed
    if not 0 < seed <= 1.01e-6:
        raise ValueError("Unexpected double-rarefaction velocity seed")
    for base, trial in paired_snapshots(ref, perturbed):
        summarize(tables, key, trial, base.states, speed)
        amplitude = max(abs(trial.states[:, 2] / trial.states[:, 0] - base.states[:, 2] / base.states[:, 0])) / speed
        tables["double-pairs"].writerow((flux, base.time, seed, amplitude, amplitude / seed))


def shock_states():
    """Independent stationary Rankine–Hugoniot states at Mach six."""
    mach = 6.
    left_pressure = 1 / (GAMMA * mach**2)
    compression = (GAMMA + 1) * mach**2 / ((GAMMA - 1) * mach**2 + 2)
    right_pressure = left_pressure + 1 - 1 / compression
    v = np.array([1., 1 / compression])
    p = np.array([left_pressure, right_pressure])
    rho = np.array([1., compression])
    energy = p / (GAMMA - 1) + rho * v**2 / 2
    physical_flux = np.column_stack((rho * v, rho * v**2 + p, (energy + p) * v))
    if not np.allclose(physical_flux[0], physical_flux[1], rtol=0, atol=1e-14):
        raise ValueError("Stationary Rankine–Hugoniot mismatch")
    state = np.column_stack((rho, rho * v, rho * 0, energy))
    return state, p


def shock_marker(snapshot, midpoint):
    x, r = snapshot.centers.T
    pressure = observable(snapshot.states)[:, -1]
    result = []
    # The input mesh is a rectangular product grid.
    for ring in np.unique(r.round(12)):
        idx = np.flatnonzero(abs(r - ring) < 1e-11)
        idx = idx[np.argsort(x[idx])]
        a = pressure[idx] - midpoint
        crossings = np.flatnonzero((a[:-1] <= 0) & (a[1:] > 0))
        if not len(crossings):
            raise ValueError("Missing pressure crossing for a shock ring")
        k = crossings[np.argmin(abs(x[idx[crossings]] - .5))]
        x0, x1 = x[idx[k:k + 2]]
        result.append(x0 + (x1 - x0) * -a[k] / (a[k + 1] - a[k]))
    return np.array(result)


def shock(tables, directory, flux, method):
    baseline, ref = read_run(directory / f"{flux}-standing-shock-{method}.csv")
    seeded, perturbed = read_run(directory / f"{flux}-standing-shock-seeded-{method}.csv")
    nx, nr, mesh, divisor = baseline["case"][2:6]
    base_key = ("shock", flux, method, nx, nr, mesh, divisor, "unseeded")
    seed_key = ("shock", flux, method, nx, nr, mesh, divisor, "seeded")
    diagnostics(tables, base_key, baseline)
    diagnostics(tables, seed_key, seeded)
    if [r.time for r in ref] != [0., .06, .12, .24]:
        raise ValueError("Unexpected standing-shock snapshot times")
    states, pressure = shock_states()
    truth = np.where(ref[0].centers[:, :1] < .5, states[0], states[1])
    if not np.allclose(truth, ref[0].states, rtol=1e-14, atol=1e-14):
        raise ValueError("Initial standing-shock means disagree with the Rankine–Hugoniot reference")
    seed_scale = np.max(abs(observable(perturbed[0].states)[:, -1] - observable(ref[0].states)[:, -1])) / pressure[1]
    if not 0 < seed_scale <= 1.01e-6:
        raise ValueError("Unexpected initial perturbation")
    for base, trial in paired_snapshots(ref, perturbed):
        summarize(tables, base_key, base, truth, 1.)
        summarize(tables, seed_key, trial, base.states, 1.)
        marker = shock_marker(base, np.mean(pressure))
        perturbed_marker = shock_marker(trial, np.mean(pressure))
        signal = trial.states - base.states
        amplitude = max(abs(trial.states[:, 2] / trial.states[:, 0] - base.states[:, 2] / base.states[:, 0]))
        tables["shock-pairs"].writerow((flux, method, base.time, seed_scale, amplitude, amplitude / seed_scale,
                                        max(abs(signal[:, 0])), np.mean(marker) - .5, np.ptp(marker),
                                        np.ptp(perturbed_marker), max(abs(perturbed_marker - marker)), len(marker)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--rusanov-archive", required=True, type=Path)
    parser.add_argument("--hllc-archive", required=True, type=Path)
    args = parser.parse_args()
    output = args.directory
    reference = Reference.create(load_reference(args.rusanov_archive / "clawpack_euler.py.txt"), "double")
    key = "study flux method nx nr mesh cap_divisor fixture"
    with ExitStack() as stack:
        tables = {
            "history": table(stack, output, "history", key + " t field L1 L2 Linf cell x r signed_max"),
            "activation": table(stack, output, "activation", key + " t region cells active phi_rho phi_mx phi_mr phi_E "
                                "bad_faces bad_sources"),
            "balances": table(stack, output, "balances", key + " field max_step final"),
            "steps": table(stack, output, "steps", key + " t steps rejects dt_min dt_max below_cap rho_min p_min solve_s "
                           "repairs invalid_faces invalid_sources roots min_theta wave_fan star_pressure star_state "
                           "representation"),
            "shock-pairs": table(stack, output, "shock-pairs", "flux method t relative_seed delta_ur_inf "
                                 "delta_ur_over_seed delta_rho_inf mean_shock_shift baseline_shock_span "
                                 "seeded_shock_span max_pair_marker_shift rings"),
            "double-pairs": table(stack, output, "double-pairs", "flux t seed_ur_scaled delta_ur_scaled ratio_to_seed"),
        }
        for flux, archive in (("rusanov", args.rusanov_archive), ("hllc", args.hllc_archive / "fallback")):
            for path in sorted(archive.glob("double-D-*.csv")):
                double(tables, flux, path, reference, archive=True)
            for path in sorted((output / flux).glob("double-D-*.csv")):
                double(tables, flux, path, reference, archive=False)
            double_pair(tables, output / flux, flux)
            for method in ("A", "C", "D"):
                if (output / "shock" / f"{flux}-standing-shock-{method}.csv").exists():
                    shock(tables, output / "shock", flux, method)


if __name__ == "__main__":
    main()
