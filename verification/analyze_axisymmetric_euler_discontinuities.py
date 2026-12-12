#!/usr/bin/env python3
"""Project independent Riemann solutions and measure Euler discontinuity runs."""

import argparse
import ast
from contextlib import ExitStack
import csv
from dataclasses import dataclass
from hashlib import sha1
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import numpy as np


GAMMA = 1.4
FIELDS = ("rho", "mx", "mr", "E", "ux", "p")
FIXTURES = {
    "sod": ((1, 0, 1), (.125, 0, .1), .05),
    "lax": ((.445, .698, 3.528), (.5, 0, .571), .05),
    "double": ((1, -2.5, .4), (1, 2.5, .4), .05),
    "double-near-vacuum": ((1, -3.70, .4), (1, 3.70, .4), .05),
    "double-asymmetric": ((1, -2.5, .4), (.7, 1.9, .3), .05),
    "transonic": ((1, .75, 1), (.125, 0, .1), .05),
    "contact": ((1, .5, 1), (.125, .5, 1), .05),
    "pressure": ((1, 0, 1000), (1, 0, .01), .004),
}
CLAWPACK_BLOB = "b3b065d4eda626060da6927869ab3eb55ff2b689"
NODES, WEIGHTS = np.polynomial.legendre.leggauss(5)


def bracket_intersection(function, guess, **_):
    """Scalar root adapter for the Riemann Book's velocity-curve intersection."""
    low, high = 0., max(1., float(guess))
    for _ in range(64):
        if function(high) <= 0:
            break
        high *= 2
    else:
        raise ValueError("The reference pressure root is not bracketed above")
    if function(low) <= 0:
        raise ValueError("The reference is vacuum or its root is not bracketed below")
    while low < (mid := low + (high - low) / 2) < high:
        if function(mid) > 0:
            low = mid
        else:
            high = mid
    if abs(function(high)) > 2e-12:
        raise ValueError("The reference pressure curves do not intersect to working precision")
    return high, {}, 1, ""


def load_reference(path):
    """Run only the upstream numerical functions, without notebook imports."""
    data = path.read_bytes()
    if sha1(f"blob {len(data)}\0".encode() + data).hexdigest() != CLAWPACK_BLOB:
        raise ValueError("The Clawpack source does not match the recorded code blob")
    expressions = ast.parse(data)
    needed = {"pospart", "primitive_to_conservative", "conservative_to_primitive", "sound_speed", "beta",
              "integral_curve_1", "integral_curve_3", "hugoniot_locus_1", "hugoniot_locus_3",
              "exact_riemann_solution"}
    expressions.body = [node for node in expressions.body
                        if isinstance(node, ast.FunctionDef) and node.name in needed]
    namespace = {"np": np, "fsolve": bracket_intersection}
    exec(compile(expressions, str(path), "exec"), namespace)
    return namespace


def observable(state):
    rho, mx, mr, energy = state.T
    ux, ur = mx / rho, mr / rho
    internal = energy - (mx * ux + mr * ur) / 2
    return np.column_stack((state, ux, (GAMMA - 1) * internal))


@dataclass
class Reference:
    states: np.ndarray
    speeds: list
    types: list
    sample: object

    @classmethod
    def create(cls, namespace, name):
        left, right, end = FIXTURES[name]
        conservative = namespace["primitive_to_conservative"]
        states, speeds, sample, types = namespace["exact_riemann_solution"](conservative(*left), conservative(*right))
        physical = np.insert(states.T, 2, 0., axis=1)
        q = observable(physical)
        if np.min(q[:, (0, 5)]) <= 0:
            raise ValueError(f"{name}: nonpositive state in the reference")
        for i, kind in enumerate(types):
            if kind not in ("shock", "contact"):
                continue
            u = physical[i:i + 2]
            v, p = q[i:i + 2, 4], q[i:i + 2, 5]
            flux = v[:, None] * u
            flux[:, 1] += p
            flux[:, 3] += v * p
            if not np.allclose(flux[1] - flux[0], speeds[i] * (u[1] - u[0]), atol=2e-11):
                raise ValueError(f"{name}: Rankine–Hugoniot check failed")
        reference = cls(physical, speeds, types, sample)
        if min(reference.positions(end)) <= 0 or max(reference.positions(end)) >= 1:
            raise ValueError(f"{name}: wave has reached the numerical boundary")
        return reference

    def positions(self, time):
        return sorted({.5 + time * value for waves in self.speeds for value in np.atleast_1d(waves)})

    def points(self, x, time):
        return np.insert(np.asarray(self.sample((x - .5) / time)).T, 2, 0., axis=1)


@dataclass
class Snapshot:
    time: float
    centers: np.ndarray
    volumes: np.ndarray
    states: np.ndarray
    vertices: list
    traces: dict

    @classmethod
    def from_rows(cls, time, rows, traces):
        if [int(v[2]) for v in rows] != list(range(len(rows))):
            raise ValueError("Snapshot cells must have consecutive mesh order IDs")
        values = np.asarray([list(map(float, r[3:10])) for r in rows])
        points = [np.asarray(r[10:], dtype=float).reshape(-1, 2) for r in rows]
        return cls(time, values[:, :2], values[:, 2], values[:, 3:], points, traces)


def read_run(path):
    data = {}
    rows, trace = {}, {}
    with path.open() as stream:
        for row in csv.reader(stream):
            kind = row[0]
            if kind == "cell":
                rows.setdefault(float(row[1]), []).append(row)
            elif kind == "trace":
                trace.setdefault(float(row[1]), {})[int(row[2])] = list(map(float, row[3:]))
            elif kind in {"case", "run", "cost", "repair", "failed", "flux", "hllc_fallback"}:
                data[kind] = row[1:]
            elif kind == "fallback_point":
                counts = data.setdefault("fallback_point_counts", [0] * 4)
                counts[int(row[5]) - 1] += 1
                used = row[8] if len(row) == 9 else "rusanov"
                if data.get("flux") != ["hllc", used]:
                    raise ValueError(f"{path}: fallback location reports a flux different from the selected policy")
            elif kind == "balance":
                data.setdefault(kind, []).append(row[2:])
            elif kind == "mass_viscosity":
                data.setdefault(kind, []).append(list(map(float, row[1:])))
    snapshots = [Snapshot.from_rows(t, vals, trace.get(t, {})) for t, vals in rows.items()]
    if "run" in data and len(snapshots[-1].states) != int(data["case"][6]):
        raise ValueError(f"{path}: incomplete final snapshot")
    if "hllc_fallback" in data and data["flux"][1] in {"rusanov", "hlle"}:
        if list(map(int, data["hllc_fallback"])) != data.get("fallback_point_counts", [0] * 4):
            raise ValueError(f"{path}: HLLC fallback counts disagree with accepted-stage locations")
    return data, snapshots


def read_sod_archive(root, method):
    previous = {"A": "constant", "C": "unlimited-final", "D": "r3-positive"}[method]
    tree = ET.parse(root / f"sod-{previous}" / "N100" / "sod_1.vtu")
    points = np.fromstring(tree.findtext(".//Points/DataArray"), sep=" ").reshape(-1, 3)[:, :2]
    connectivity = np.fromstring(tree.findtext('.//Cells/DataArray[@Name="connectivity"]'), sep=" ", dtype=int)
    vertices = [points[ids] for ids in connectivity.reshape(-1, 4)]
    centers = np.asarray([v.mean(axis=0) for v in vertices])
    values = {a.attrib["Name"]: np.fromstring(a.text, sep=" ") for a in tree.findall(".//CellData/DataArray")}
    rho = values["rho"]
    state = np.column_stack((rho, rho * values["ux"], rho * values["ur"], values["rhoE"]))
    volumes = np.asarray([np.pi * np.ptp(v[:, 0]) * (v[:, 1].max() ** 2 - v[:, 1].min() ** 2) for v in vertices])
    details = (root / f"sod-{previous}.txt").read_text()
    steps = re.search(r"steps=(\d+) rejected=(\d+)", details).groups()
    minima = re.search(r"minimum over accepted states: rho=(\S+) p=(\S+)", details).groups()
    budget = re.search(r"cell-stage corrections=(\d+).*?traces=(\d+)/(\d+) searches=(\d+) minimum theta=(\S+)", details)
    meta = ["sod", method, "100", "4", "quad", "1", "400", "904", ".05", ".2", ".0001", ""]
    data = {"case": meta, "run": [".05", *steps, "", ".0001", "", *minima, ""],
            "repair": budget.groups() if budget else ["0", "0", "0", "0", "1"]}
    return data, [Snapshot(.05, centers, volumes, state, vertices, {})]


def projected(reference, snapshot):
    """Integrate across each wave separately using the exact radial cross section."""
    time = snapshot.time
    edges = reference.positions(time)
    points, weights, volumes = [], [], []
    for vertices, volume in zip(snapshot.vertices, snapshot.volumes, strict=True):
        left, right = vertices[:, 0].min(), vertices[:, 0].max()
        xl = vertices[vertices[:, 0] == left, 1]
        xr = vertices[vertices[:, 0] == right, 1]
        breaks = np.clip([left, *edges, right], left, right)
        lengths = np.diff(breaks) / 2
        x = breaks[:-1, None] + lengths[:, None] * (1 + NODES)
        f = (x - left) / (right - left)
        rmin = xl.min() + f * (xr.min() - xl.min())
        rmax = xl.max() + f * (xr.max() - xl.max())
        w = (np.pi * (rmax - rmin) * (rmax + rmin)) * (lengths[:, None] * WEIGHTS)
        points.append(x.ravel())
        weights.append(w.ravel())
        volumes.append(w.sum())
        if abs(w.sum() / volume - 1) > 2e-11:
            raise ValueError("Independent projected quadrature and physical volumes disagree")
    weighted = reference.points(np.concatenate(points), time).reshape(len(points), -1, 4)
    return np.sum(weighted * np.asarray(weights)[:, :, None], axis=1) / np.asarray(volumes)[:, None]


def radial_exact(snapshot):
    lower = np.asarray([v[:, 1].min() for v in snapshot.vertices])
    upper = np.asarray([v[:, 1].max() for v in snapshot.vertices])
    h, g = (upper - lower) / 2, (upper + lower) / 2
    scale = 1 + snapshot.time
    rho = np.full(lower.shape, scale ** -2)
    mr = rho * (g + h * h / (3 * g)) / scale
    energy = scale ** (-2 * GAMMA) / (GAMMA - 1) + .5 * rho * (g * g + h * h) / (scale * scale)
    return np.column_stack((rho, np.zeros_like(rho), mr, energy))


def masks(reference, time, x, r, nx, nr):
    selected = {"all": np.ones_like(x, dtype=bool), "axis": r < 1 / nr,
                "interface": abs(x - .5) < 1 / nx, "smooth": np.ones_like(x, dtype=bool)}
    if reference is None:
        return selected
    h = 2 / nx
    for i, (kind, speeds) in enumerate(zip(reference.types, reference.speeds, strict=True)):
        if kind == "contact" and abs(reference.states[i + 1, 0] - reference.states[i, 0]) < 1e-13:
            continue
        lo, hi = np.asarray([min(np.atleast_1d(speeds)), max(np.atleast_1d(speeds))]) * time + .5
        zone = (x >= lo - h) & (x <= hi + h)
        selected[f"{kind}{i + 1}"] = zone
        selected["smooth"] &= (abs(x - lo) > h) & (abs(x - hi) > h)
    return selected


def error_norms(error, volume):
    return np.average(error, axis=0, weights=volume), np.sqrt(np.average(error ** 2, axis=0, weights=volume)), error.max(axis=0)


def axial_profile(snapshot, exact, nx):
    parent = np.minimum((snapshot.centers[:, 0] * nx).astype(int), nx - 1)
    weights = np.bincount(parent, snapshot.volumes, minlength=nx)
    states = np.column_stack([np.bincount(parent, snapshot.volumes * v, minlength=nx) / weights
                              for v in np.column_stack((snapshot.states, exact)).T])
    return (np.arange(nx) + .5) / nx, observable(states[:, :4]), observable(states[:, 4:])


def crossing(x, y, level, target):
    roots = []
    for left, right, a, b in zip(x[:-1], x[1:], y[:-1], y[1:], strict=True):
        if a <= level < b:
            roots.append(left + (right - left) * (level - a) / (b - a))
    return min(roots, key=lambda a: abs(a - target)) if roots else np.nan


def wave_measurements(reference, time, x, sample, exact):
    physical = observable(reference.states)
    positions = reference.positions(time)
    for i, (kind, speeds) in enumerate(zip(reference.types, reference.speeds, strict=True)):
        variable = 5 if kind == "shock" else 0 if kind == "contact" else 4
        a, b = physical[i:i + 2, variable]
        if abs(b - a) < 1e-13:
            continue
        lo, hi = np.asarray([min(np.atleast_1d(speeds)), max(np.atleast_1d(speeds))]) * time + .5
        left = max([v for v in positions if v < lo] or [0.])
        right = min([v for v in positions if v > hi] or [1.])
        w = (x >= max((left + lo) / 2, lo - .08)) & (x <= min((right + hi) / 2, hi + .08))
        if not w.any():
            continue
        normalized = (sample[w, variable] - a) / (b - a)
        exact_norm = (exact[w, variable] - a) / (b - a)
        oracle_mark = lo if kind != "raref" else crossing(x[w], exact_norm, .5, (lo + hi) / 2)
        mid = crossing(x[w], normalized, .5, (lo + hi) / 2)
        first = crossing(x[w], normalized, .1, lo)
        last = crossing(x[w], normalized, .9, hi)
        width = last - first if kind != "raref" and first <= mid <= last else np.nan
        core_left = crossing(x[w], normalized, .25, lo)
        core_right = crossing(x[w], normalized, .75, hi)
        core = core_right - core_left if kind != "raref" and core_left <= mid <= core_right else np.nan
        excess = max(0., normalized.max() - max(1., exact_norm.max()))
        deficit = max(0., min(0., exact_norm.min()) - normalized.min())
        yield i + 1, kind, FIELDS[variable], oracle_mark, mid, mid - oracle_mark, width, deficit, excess, core
        if kind == "raref" and lo < .5 < hi:
            local = sample[w]
            acoustic_speed = np.sqrt(GAMMA * local[:, 5] / local[:, 0])
            speed = local[:, 4] + (-1 if i == 0 else 1) * acoustic_speed
            sonic = crossing(x[w], speed, 0., .5)
            yield i + 1, "sonic", "characteristic_speed", .5, sonic, sonic - .5, np.nan, np.nan, np.nan, np.nan


def measure(data, snapshots, references, tables, name):
    fixture, method, nx, nr, mesh, divisor = data["case"][:6]
    nx, nr = int(nx), int(nr)
    ref = references.get(fixture)
    key = fixture, method, nx, nr, mesh, divisor
    if "run" not in data:
        tables["failed"].writerow((*key, *data.get("failed", [])))
        return
    last = snapshots[-1]
    exact = radial_exact(last) if ref is None else projected(ref, last)
    obs, truth = observable(last.states), observable(exact)
    internal = obs[:, 5] / (GAMMA - 1)
    max_radial = np.max(abs(last.states[:, 2] / last.states[:, 0])) if ref else np.nan
    if np.min(obs[:, (0, 5)]) <= 0:
        raise ValueError(f"{name}: nonpositive accepted means")
    for area, selected in masks(ref, last.time, *last.centers.T, nx, nr).items():
        if selected.any():
            err = abs(obs[selected] - truth[selected])
            for field, norms in zip(FIELDS, zip(*error_norms(err, last.volumes[selected]), strict=True), strict=True):
                tables["norms"].writerow((*key, area, field, *norms))
            if ref:
                tables["transverse"].writerow((*key, area,
                                                np.max(abs(last.states[selected, 2] / last.states[selected, 0]))))
    minimum_internal = float(data["run"][7]) / (GAMMA - 1)
    tables["runs"].writerow((*key, *data["case"][6:], *data["run"], minimum_internal, min(internal), max_radial))
    tables["repairs"].writerow((*key, *data["repair"]))
    if "hllc_fallback" in data:
        tables["fallback"].writerow((*key, *data["flux"], *data["hllc_fallback"]))
    if "cost" in data:
        tables["costs"].writerow((*key, *data["cost"]))
        for component, balance in enumerate(data["balance"]):
            tables["balances"].writerow((*key, FIELDS[component], *balance))
    if ref:
        x, sample, exact_x = axial_profile(last, exact, nx)
        for wave in wave_measurements(ref, last.time, x, sample, exact_x):
            tables["waves"].writerow((*key, *wave, wave[6] * nx, wave[9] * nx))
        for j, field in enumerate(FIELDS):
            tables["extrema"].writerow((*key, field, obs[:, j].min(), obs[:, j].max(), truth[:, j].min(), truth[:, j].max()))
        for at, row, analytical in zip(x, sample, exact_x, strict=True):
            tables["profiles"].writerow((*key, at, *row, *analytical))
        if "mass_viscosity" in data:
            time, xf, area, actual, constant = np.asarray(data["mass_viscosity"]).T
            for tag, selected in masks(ref, last.time, xf, np.zeros_like(xf), nx, nr).items():
                selected &= time == last.time
                if selected.any():
                    tables["viscosity"].writerow((*key, tag, np.dot(area[selected], abs(actual[selected])),
                                                   np.dot(area[selected], abs(constant[selected]))))
    for snap in snapshots:
        if not snap.traces:
            continue
        diag = np.asarray([snap.traces[i] for i in range(len(snap.states))])
        for area, regions in masks(ref, snap.time, *snap.centers.T, nx, nr).items():
            if not regions.any():
                continue
            values = diag[regions]
            theta = np.min(values[:, :4], axis=1)
            active = theta < 1 - 1e-12
            tables["activation"].writerow((*key, snap.time, area, len(values), sum(active),
                                           np.min(theta), *values[:, :4].min(axis=0),
                                           *np.sum(values[:, :4] < 1 - 1e-12, axis=0),
                                           *np.sum(values[:, 4:6], axis=0), sum(values[:, 6] == 1), sum(values[:, 6] == 2)))


def plot_profiles(folder, baseline):
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    with (folder / "analysis-profiles.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    with (folder / "analysis-fallback.csv").open() as stream:
        fluxes = {(r["fixture"], r["method"], r["nx"], r["mesh"], r["cap_divisor"]): r
                  for r in csv.DictReader(stream)}
    historical = []
    if baseline:
        with (baseline / "analysis-profiles.csv").open() as stream:
            historical = list(csv.DictReader(stream))
    with PdfPages(folder / "profiles.pdf") as book:
        for fixture in FIXTURES:
            selected = [r for r in rows if (r["fixture"], r["nx"], r["mesh"], r["cap_divisor"]) ==
                        (fixture, "100", "quad", "1")]
            if not selected:
                continue
            previous = [r for r in historical if (r["fixture"], r["nx"], r["mesh"], r["cap_divisor"], r["method"]) ==
                        (fixture, "100", "quad", "1", "D")]
            figure, axes = plt.subplots(2, 2, layout="constrained", figsize=(10, 7))
            for axis, field in zip(axes.flat, ("rho", "ux", "p", "E"), strict=True):
                exact = [r for r in selected if r["method"] == selected[0]["method"]]
                axis.step([float(r["x"]) for r in exact], [float(r[f"{field}_exact"]) for r in exact],
                          where="mid", color="black", linewidth=1.5, label="Exact projected")
                if previous:
                    axis.step([float(r["x"]) for r in previous], [float(r[field]) for r in previous], where="mid",
                              linewidth=1, color="#CB7236", label="Rusanov D (archive)")
                for method, color in zip("ABCD", ("#4169A1", "#877493", "#CB7236", "#308059"), strict=True):
                    r = [r for r in selected if r["method"] == method]
                    if r:
                        flux = fluxes.get((fixture, method, "100", "quad", "1"))
                        label = method
                        if flux:
                            label = f"HLLC {method}" + (" + fallback" if flux["policy"] == "rusanov" else "")
                        elif baseline:
                            label = f"Rusanov {method}"
                        axis.step([float(a["x"]) for a in r], [float(a[field]) for a in r], where="mid",
                                  linewidth=1, color=color, label=label)
                axis.set(xlabel="Axial coordinate", ylabel=field, xlim=(.22, .76))
                axis.grid(alpha=.22)
            axes.flat[0].legend(loc="best", ncols=2, fontsize=8)
            figure.suptitle(f"{fixture} at t = {FIXTURES[fixture][2]:g}, 100 × 4 QUAD")
            book.savefig(figure)
            plt.close(figure)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--sod-archive", type=Path)
    parser.add_argument("--baseline", type=Path, help="directory with the historical Rusanov analysis tables")
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    folder = args.directory
    namespace = load_reference(folder / "clawpack_euler.py.txt")
    references = {name: Reference.create(namespace, name) for name in FIXTURES}
    with (folder / "exact-waves.csv").open("w") as wave_stream, (folder / "exact-states.csv").open("w") as state_stream:
        wave_writer, state_writer = csv.writer(wave_stream), csv.writer(state_stream)
        wave_writer.writerow(("fixture", "family", "type", "speed_left", "speed_right", "final_x_left", "final_x_right"))
        state_writer.writerow(("fixture", "state", *FIELDS))
        for case, ref in references.items():
            end = FIXTURES[case][2]
            for family, (kind, speeds) in enumerate(zip(ref.types, ref.speeds, strict=True), start=1):
                low, high = min(np.atleast_1d(speeds)), max(np.atleast_1d(speeds))
                wave_writer.writerow((case, family, kind, low, high, .5 + end * low, .5 + end * high))
            for state, values in zip(("left", "left_star", "right_star", "right"), observable(ref.states), strict=True):
                state_writer.writerow((case, state, *values))
    headers = {
        "runs": ("cells faces target cfl cap setup_s t steps rejects dt_min dt_max below_cap rho_min p_min solve_s "
                 "I_min final_I_min final_ur_max"),
        "norms": "region field L1 L2 Linf",
        "transverse": "region max_ur",
        "repairs": "cells faces sources roots theta",
        "fallback": "flux policy wave_fan star_pressure star_state representation",
        "balances": "field max_step final",
        "costs": "assembly reconstruction r3 positivity boundary time_update",
        "waves": ("number type field exact_x x numerical_minus_exact width undershoot overshoot core_width "
                  "width_cells core_width_cells"),
        "extrema": "field min max exact_min exact_max",
        "viscosity": "region reconstructed_mass_diffusion constant_on_same_means",
        "profiles": "x " + " ".join(FIELDS) + " " + " ".join(f"{f}_exact" for f in FIELDS),
        "activation": ("time region count active min_phi min_rho min_mx min_mr min_E active_rho active_mx active_mr active_E "
                       "bad_faces bad_sources basic_reference redistributed_reference"),
        "failed": "t accepted rejected",
    }
    with ExitStack() as stack:
        tables = {}
        for name, header in headers.items():
            tables[name] = csv.writer(stack.enter_context((folder / f"analysis-{name}.csv").open("w")))
            tables[name].writerow(("fixture method nx nr mesh cap_divisor " + header).split())
        for path in sorted(folder.glob("*-[ABCD]-*-*.csv")):
            data, snapshots = read_run(path)
            replay = folder / "final-viscosity" / path.name
            if replay.exists():
                diagnostic, sampled = read_run(replay)
                if len(snapshots) != len(sampled) or any(t.time != s.time or not np.array_equal(t.states, s.states)
                                                         for t, s in zip(snapshots, sampled, strict=True)):
                    raise ValueError(f"{path}: diffusion replay differs from the original trajectory")
                data["mass_viscosity"] = diagnostic["mass_viscosity"]
            measure(data, snapshots, references, tables, path.name)
        if args.sod_archive:
            for method in "ACD":
                measure(*read_sod_archive(args.sod_archive, method), references, tables, "archived Sod")
    if args.plot:
        plot_profiles(folder, args.baseline)


if __name__ == "__main__":
    main()
