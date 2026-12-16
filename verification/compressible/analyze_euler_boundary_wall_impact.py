#!/usr/bin/env python3
"""Independent radial finite-volume reference for the cylindrical wall impact."""

import argparse
import csv
from math import sqrt
import sys
from pathlib import Path

import numpy as np


GAMMA = 1.4
END = 0.0625
SAMPLES = 256
NATIVE_RINGS = 16


def primitives(state):
    density, momentum, energy = state
    velocity = momentum / density
    pressure = (GAMMA - 1) * (energy - velocity * momentum / 2)
    if np.min(density) <= 0 or np.min(pressure) <= 0 or not np.isfinite(pressure).all():
        raise ValueError("Reference state is inadmissible")
    return density, velocity, pressure


def euler_flux(state):
    density, velocity, pressure = primitives(state)
    sound = np.sqrt(GAMMA * pressure / density)
    flux = np.array([state[1], state[1] * velocity + pressure, (state[2] + pressure) * velocity])
    return flux, velocity, sound, pressure


def wall_traction(density, velocity, pressure):
    """Pressure on the zero-velocity branch of the exact normal Riemann problem."""
    if velocity <= 0:
        sound = sqrt(GAMMA * pressure / density)
        base = 1 + (GAMMA - 1) * velocity / (2 * sound)
        if base <= 0:
            return 0.0  # Vacuum on the exact rarefaction branch.
        return pressure * base**(2 * GAMMA / (GAMMA - 1))
    a = 2 / ((GAMMA + 1) * density)
    b = pressure * (GAMMA - 1) / (GAMMA + 1)
    lo, hi = pressure, 2 * pressure
    while (hi - pressure) * sqrt(a / (hi + b)) < velocity:
        hi *= 2
    for _ in range(52):
        middle = (lo + hi) / 2
        if (middle - pressure) * sqrt(a / (middle + b)) < velocity:
            lo = middle
        else:
            hi = middle
    return (lo + hi) / 2


def rates(state, faces, volumes):
    """Radial annular Euler with a paired face flux and integral p dr source."""
    extended = np.pad(state, ((0, 0), (1, 1)), mode="edge")
    extended[1, 0] *= -1
    extended[1, -1] *= -1
    flux, velocity, sound, pressure = euler_flux(extended)
    left = np.minimum(np.minimum((velocity - sound)[:-1], (velocity - sound)[1:]), 0)
    right = np.maximum(np.maximum((velocity + sound)[:-1], (velocity + sound)[1:]), 0)
    flux = (
        right * flux[:, :-1] - left * flux[:, 1:]
        + (left * right) * (extended[:, 1:] - extended[:, :-1])
    ) / (right - left)
    flux[:, -1] = (0, wall_traction(state[0, -1], velocity[-2], pressure[-2]), 0)
    integrated = flux * faces
    delta = integrated[:, :-1] - integrated[:, 1:]
    delta[1] += pressure[1:-1] * np.diff(faces)
    return delta / volumes, flux[1, -1], flux[:, -1]


def project(state, volumes, rings):
    count = state.shape[1] // rings
    radial_weights = volumes.reshape(rings, count)
    return ((state * volumes).reshape(3, rings, count).sum(axis=2)
            / radial_weights.sum(axis=1))


def reference(n, cfl):
    faces = np.linspace(0.0, 1.0, n + 1)
    volumes = np.diff(faces**2) / 2
    velocity = np.where((faces[1:] + faces[:-1]) / 2 > 0.75, 0.6, 0.0)
    state = np.array([np.ones(n), velocity, 1 / (GAMMA - 1) + velocity**2 / 2])
    initial = state @ volumes
    exchanges = np.zeros(3)
    wall, profiles, radial_profiles = [], [], []
    minimum_density = minimum_pressure = 1.0
    elapsed = 0.0
    steps = 0
    for sample in range(SAMPLES + 1):
        target = END * sample / SAMPLES
        while elapsed < target:
            rho, u, p = primitives(state)
            stable = cfl * np.diff(faces).min() / np.max(np.abs(u) + np.sqrt(GAMMA * p / rho))
            remaining = target - elapsed
            dt = min(stable, remaining)
            r1, _, f1 = rates(state, faces, volumes)
            first = state + dt * r1
            r2, _, f2 = rates(first, faces, volumes)
            # Mass and energy have only the wall flux. The radial component
            # of the net integrated derivative also includes the pressure source.
            exchanges += dt * np.array([-(f1[0] + f2[0]), (r1[1] + r2[1]) @ volumes,
                                         -(f1[2] + f2[2])]) / 2
            state = (state + first + dt * r2) / 2
            elapsed = target if dt == remaining else elapsed + dt
            rho, _, p = primitives(state)
            minimum_density = min(minimum_density, rho.min())
            minimum_pressure = min(minimum_pressure, p.min())
            steps += 1
        _, pw, _ = rates(state, faces, volumes)
        wall.append(pw)
        if sample % 16 == 0:
            profiles.append(project(state, volumes, NATIVE_RINGS))
            radial_profiles.append(state.copy())
    defect = state @ volumes - initial - exchanges
    if np.max(np.abs(defect)) > 2e-12:
        raise ValueError("Independent source and boundary exchange do not close")
    return {
        "profiles": np.array(profiles), "wall": np.array(wall), "final": state,
        "faces": faces, "radial_profiles": np.array(radial_profiles), "steps": steps, "minimum_density": minimum_density,
        "minimum_pressure": minimum_pressure, "defect": defect,
    }


def native(path):
    wall, profiles = {}, {}
    with path.open() as stream:
        for row in csv.reader(stream):
            policy = int(row[1])
            if row[0] == "wall":
                wall.setdefault(policy, []).append(float(row[3]))
            if row[0] == "ring":
                state = list(map(float, row[4:]))
                profiles.setdefault(policy, {}).setdefault(float(row[2]), []).append(
                    [state[0], state[2], state[3]]
                )
    return {i: {"wall": np.array(wall[i]), "profiles": np.array(list(profiles[i].values())).transpose(0, 2, 1)}
            for i in wall}


def ring_errors(a, b):
    volume = np.diff(np.linspace(0, 1, NATIVE_RINGS + 1)**2)
    diff = np.abs(np.asarray(primitives(a)) - np.asarray(primitives(b)))
    return np.average(diff, weights=volume, axis=1), np.sqrt(np.average(diff**2, weights=volume, axis=1)), diff.max(axis=1)


def crossing(x, y, threshold, band):
    """Linear crossing nearest the middle of the declared front band."""
    indices = np.flatnonzero(((y[:-1] - threshold) * (y[1:] - threshold) <= 0)
                             & (y[:-1] != y[1:]) & (x[:-1] >= band[0]) & (x[1:] <= band[1]))
    if not len(indices):
        return np.nan
    i = indices[np.argmin(np.abs(x[indices] - np.mean(band)))]
    return x[i] + (x[i + 1] - x[i]) * (threshold - y[i]) / (y[i + 1] - y[i])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", type=Path)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    numerical = native(args.native)
    all_references = {}
    writer = csv.writer(sys.stdout)
    ring_centres = (np.arange(NATIVE_RINGS) + .5) / NATIVE_RINGS
    front_band = (.82, .99)
    front_level = 1.5
    writer.writerow(["initial-planar-traction", wall_traction(1., .6, 1.)])
    for n, cfl in ((128, .35), (256, .35), (512, .35), (1024, .35), (1024, .175)):
        key = f"radial-{n}-{cfl}"
        data = reference(n, cfl)
        all_references[key] = data
        radii = (data["faces"][:-1] + data["faces"][1:]) / 2
        np.savez(args.archive / f"{key}.npz", **data)
        writer.writerow(["reference", key, data["steps"], data["minimum_density"], data["minimum_pressure"],
                         data["wall"].max(), data["wall"].argmax() * END / SAMPLES,
                         crossing(radii, primitives(data["final"])[2], front_level, front_band), *data["defect"]])
    finest = all_references["radial-1024-0.175"]
    for key, series in all_references.items():
        writer.writerow(["uncertainty", key, np.sqrt(np.mean((series["wall"] - finest["wall"])**2)),
                         np.max(np.abs(series["wall"] - finest["wall"])),
                         *ring_errors(series["profiles"][-1], finest["profiles"][-1])[1]])
        for t, (a, b) in enumerate(zip(series["profiles"], finest["profiles"], strict=True)):
            _, pressure_velocity, linf = ring_errors(a, b)
            writer.writerow(["reference-profile", key, t * END / 16, *pressure_velocity, *linf])
    for key, data in numerical.items():
        wall = data["wall"]
        _, uq, pq = primitives(data["profiles"][-1])
        _, ur, pr = primitives(finest["profiles"][-1])
        writer.writerow(["native", key, wall.max(), wall.argmax() * END / SAMPLES,
                         np.sqrt(np.mean((wall - finest["wall"])**2)), np.max(np.abs(wall - finest["wall"])),
                         crossing(ring_centres, pq, front_level, front_band),
                         min(pq) - min(pr), max(pq) - max(pr), min(uq) - min(ur), max(uq) - max(ur)])
        for i, t in enumerate(np.linspace(0, END, 17)):
            norms = ring_errors(data["profiles"][i], finest["profiles"][i])
            native_pressure = primitives(data["profiles"][i])[2]
            projected_pressure = primitives(finest["profiles"][i])[2]
            fine_pressure = primitives(finest["radial_profiles"][i])[2]
            fine_centres = (finest["faces"][:-1] + finest["faces"][1:]) / 2
            writer.writerow(["front", key, t,
                             crossing(ring_centres, native_pressure, front_level, front_band),
                             crossing(ring_centres, projected_pressure, front_level, front_band),
                             crossing(fine_centres, fine_pressure, front_level, front_band)])
            writer.writerow(["errors", key, t, *np.asarray(norms).ravel()])
            for ring, (got, expect) in enumerate(
                zip(np.asarray(primitives(data["profiles"][i])).T, np.asarray(primitives(finest["profiles"][i])).T,
                    strict=True)
            ):
                writer.writerow(["profile", key, t, ring, *got, *expect])


if __name__ == "__main__":
    main()
