"""Consolidate and query the compact five-flux evidence without simulator dependencies."""

import argparse
from collections import defaultdict
import csv
from math import isfinite, sqrt
from pathlib import Path
import statistics

AUSM = "euler-ausm-plus-up.j4uEjOxV"
STEADY = "euler-steady-ausm.Z0CwYuej"
HLLE = "euler-hlle.doEFAbeA"
WALL = "euler-slau2-boundaries.uIgHcpBJ"
ROBUST = "euler-flux-robustness.Qjt3Bauw"
SLAU_STEADY = "euler-slau2-steady.HcL2yVt4"
TOPOLOGIES = "euler-tri-hybrid-rk2.3asBYEEG"
CORNER = "euler-axis-corner.nwt4eE0E"
FLUXES = ("rusanov", "hllc", "hlle", "slau2", "ausm-plus-up")
RUN_COLUMNS = (
    "id", "level", "family", "benchmark", "origin", "revision", "flux", "fallback", "reference_mach",
    "formulation_tag", "kp", "ku", "configuration", "reference", "status", "comparability", "limitations",
)
METRIC_COLUMNS = ("id", "metric", "region", "component", "value", "unit", "source_id")
FIELD_UNITS = {"rho": "kg/m3", "mx": "kg/(m2 s)", "mr": "kg/(m2 s)", "rhou": "kg/(m2 s)", "rhov": "kg/(m2 s)",
               "E": "J/m3", "rhoE": "J/m3", "ux": "m/s", "ur": "m/s", "p": "Pa"}


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def csv_records(path):
    with path.open(newline="") as stream:
        yield from csv.reader(stream)


def write_csv(path, columns, records):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


class Dataset:
    def __init__(self, archives):
        self.archives = archives
        self.runs = []
        self.metrics = []
        self.sources = {}

    def add_run(self, level, family, benchmark, flux, revision, config, reference, status, comparability,
                limits="", mach="", fallback="Reject", origin="archive"):
        identifier = f"{family}/{benchmark}/{flux}/{fallback}"
        ausm = flux == "ausm-plus-up"
        if ausm != (mach != ""):
            raise ValueError(f"Missing or stray Mach selection in {identifier}")
        self.runs.append(dict(id=identifier, level=level, family=family, benchmark=benchmark, origin=origin,
                              revision=revision, flux=flux, fallback=fallback, reference_mach=mach,
                              formulation_tag="AUSMPlusUp-Liou-1" if ausm else "", kp=.25 if ausm else "",
                              ku=.75 if ausm else "", configuration=config, reference=reference, status=status,
                              comparability=comparability, limitations=limits))
        return identifier

    def add(self, identifier, metric, value, unit, source, region="all", component=""):
        if value in ("", None) or not isfinite(float(value)):
            return
        path = source.relative_to(self.archives).as_posix()
        source_id = self.sources.setdefault(path, len(self.sources) + 1)
        self.metrics.append(dict(id=identifier, metric=metric, region=region, component=component,
                                 value=format(float(value), ".16g"), unit=unit,
                                 source_id=source_id))

    def columns(self, identifier, record, source, mapping, region="all"):
        for column, unit in mapping.items():
            self.add(identifier, column, record.get(column), unit, source, region)

    def write(self, directory):
        directory.mkdir(parents=True, exist_ok=True)
        write_csv(directory / "runs.csv", RUN_COLUMNS, self.runs)
        write_csv(directory / "metrics.csv", METRIC_COLUMNS, self.metrics)
        write_csv(directory / "sources.csv", ("source_id", "path"),
                  (dict(source_id=identifier, path=path) for path, identifier in self.sources.items()))


def local(data):
    archive = data.archives / AUSM
    path = archive / "local-final/points.csv"
    for label, flux, *record in csv_records(path):
        case, policy = label.split(":")
        if policy != "baseline":
            continue
        rejected = record[0] == "rejected"
        identifier = data.add_run(1, "local-pairs", case, flux, "daaa412", "same archived left/right states and normal",
                                  "analytic Euler invariants and independent Riemann or formulation checks",
                                  "model rejection" if rejected else "evaluated", "A",
                                  record[1] if rejected else "Archived point input is authoritative",
                                  1 if flux == "ausm-plus-up" else "")
        if rejected:
            data.add(identifier, "rejected", 1, "count", path)
            continue
        mass, axial, radial, energy, wave = record[:5]
        for component, value, unit in (("mass", mass, "kg/(m2 s)"), ("axial", axial, "Pa"),
                                       ("radial", radial, "Pa"), ("energy", energy, "W/m2"), ("wave", wave, "m/s")):
            data.add(identifier, "point-value", value, unit, path, component=component)
    path = archive / "local-final/asymptotic.csv"
    for row in rows(path):
        flux = row["flux"]
        if row["family"] not in ("compression", "shear") or float(row["mach"]) > .1:
            continue
        mach = .1 if row["regime"] == "fixed" else float(row["mach"])
        if row["regime"] == "below-local":
            # Other parameter sweeps are kept in the source archive, with their full input records.
            continue
        config = f'{row["family"]} pairs, physical scale M={row["mach"]}, {row["regime"]} cutoff, gamma=1.4'
        identifier = data.add_run(1, "local-asymptotic", f'{row["family"]}/{row["mach"]}/{row["regime"]}',
                                  flux, "daaa412", config, "arithmetic mean of the two physical normal fluxes",
                                  "evaluated", "A", "Local signed differences on this family only",
                                  mach if flux == "ausm-plus-up" else "")
        data.columns(identifier, row, path, {key: "1" for key in row if key.startswith("delta_") or key == "fa"})
    paths = sorted(archive.glob("cost-new-*.csv"))
    samples = defaultdict(list)
    for path in paths:
        for row in rows(path):
            samples[row["case"], row["kernel"]].append(row)
    for (case, name), group in sorted(samples.items()):
        flux = {"AUSMPlusUp": "ausm-plus-up", "AUSM+-up": "ausm-plus-up"}.get(name, name.lower())
        if flux not in FLUXES:
            continue
        identifier = data.add_run(1, "kernel-cost", case, flux, "daaa412",
                                  "same state pair bank, GCC 15.2 Release, Lenovo i7-13650HX CPU 4",
                                  "monotonic timed bound calls", "evaluated", "A",
                                  "Historical measurement, compiler and fixture dependent",
                                  (.001 if case == "mach1e-3" else 1) if flux == "ausm-plus-up" else "")
        values = [float(row["ns_per_call"]) for row in group]
        for metric, value, unit in (
            ("median", statistics.median(values), "ns/call"), ("minimum", min(values), "ns/call"),
            ("maximum", max(values), "ns/call"), ("samples", len(values), "count"),
            ("allocation_calls", sum(int(row["operator_new_calls"]) for row in group), "count"),
        ):
            data.add(identifier, metric, value, unit, paths[0])


def frozen(data):
    directory = data.archives / AUSM / "frozen"
    for path in sorted(directory.glob("decomposition-*.csv")):
        identifiers = {}
        fixed = path.stem.endswith("-fixed")
        for record in csv_records(path):
            if record[0] != "norm":
                continue
            _, fixture, mesh, mach, n, flux, mode, region, _, term, field, l1, l2, maximum = record
            if fixed and flux != "ausm-plus-up":
                continue
            all_terms = ("total", "interior", "boundary", "left-wall", "right-wall", "wall-response", "geometric")
            if not ((region == "all" and term == "total") or
                    (field == "axial" and region in ("all", "axis", "interior", "axial-wall") and term in all_terms)):
                continue
            key = flux, mode
            if key not in identifiers:
                config = f"{mesh} {n}x{n}, M={float(mach):g}, {mode} unlimited, gamma=1.4, exact means"
                identifiers[key] = data.add_run(
                    2, "frozen-low-mach", f"{path.stem.removeprefix('decomposition-')}/{mode}", flux, "daaa412",
                    config, "continuous fixture, integrated exact flux and forcing", "frozen", "A",
                    "Rate normalized by volume and all-Mach scales, shared boundary terms",
                    (.1 if fixed else float(mach)) if flux == "ausm-plus-up" else "")
            for name, value in (("L1", l1), ("L2", l2), ("Linf", maximum)):
                if (region, term) != ("all", "total") and name != "L2":
                    continue
                data.add(identifiers[key], name, value, "normalized rate", path, f"{region}/{term}", field)
    path = data.archives / WALL / "norms.csv"
    identifier = data.add_run(2, "wall-reference", "closed-.001/parity/N16", "slau2", "c2fe871",
                              "QUAD 16x16, M=.001, AxisParity, exact means, historical walls",
                              "continuous closed-end MMS", "frozen", "C",
                              "Trace pressure is a diagnostic replacement; this is a distinct mesh from N=12")
    for row in rows(path):
        if (row["fixture"] == "closed" and row["grid"] == "quad" and float(row["mach"]) == .001 and
            row["n"] == "16" and row["flux"] == "slau2" and row["mode"] == "parity" and
            row["region"] == "all" and row["field"] == "axial"):
            data.add(identifier, "L2", row["L2"], "normalized rate", path, row["term"], "axial")


TUBE_KEYS = ("fixture", "method", "nx", "nr", "mesh", "cap_divisor")


def tube_key(row):
    return tuple(row[k] for k in TUBE_KEYS)


def tubes(data, folder, family, flux, revision, fallback="Reject", selection=None):
    run_path = folder / "analysis-runs.csv"
    failed_path = folder / "analysis-failed.csv"
    completed = {tube_key(row): row for row in rows(run_path)}
    stopped = {tube_key(row): row for row in rows(failed_path)}
    identifiers = {}
    for key, row in sorted((completed | stopped).items()):
        if selection and not selection(key):
            continue
        case, mode, nx, nr, mesh, divisor = key
        spatial = {"A": "Constant ForwardEuler", "B": "Constant SSP-RK2",
                   "C": "AxisParity contraction SSP-RK2", "D": "AxisParity R3 Vertex contraction SSP-RK2"}[mode]
        identifier = data.add_run(
            3, family, "/".join(key), flux, revision,
            f"{nx}x{nr} {mesh}, {spatial}, cap divisor {divisor}, CFL .2, gamma=1.4 R=1, axial datum",
            "independent exact Riemann solution projected to revolved cell averages",
            "completed" if key in completed else "stopped",
            "C" if family == "fallback-control" else "A",
            "Quantitative errors only at matched target; timing includes spatial instrumentation",
            1 if flux == "ausm-plus-up" else "", fallback, "new" if family == "matched-controls" else "archive")
        identifiers[key] = identifier
        source = run_path if key in completed else failed_path
        data.columns(identifier, row, source, {"t": "s", "target": "s", "steps": "count", "accepted": "count",
                                               "rejects": "count", "rejected": "count", "below_cap": "count",
                                               "dt_min": "s", "dt_max": "s", "rho_min": "kg/m3", "p_min": "Pa",
                                               "cfl": "1", "cap": "s", "setup_s": "s", "final_ur_max": "m/s",
                                               "solve_s": "s", "cells": "count", "faces": "count",
                                               "I_min": "J/m3", "final_I_min": "J/m3"})
    filters = {
        "norms": {name: "" for name in ("L1", "L2", "Linf")},
        "extrema": {name: "" for name in ("min", "max", "exact_min", "exact_max")},
        "waves": {"core_width_cells": "cells", "width_cells": "cells", "numerical_minus_exact": "m",
                  "overshoot": "jump fraction", "undershoot": "jump fraction"},
        "balances": {"max_step": "integrated equation units", "final": "integrated equation units"},
        "costs": {name: "s" for name in ("assembly", "reconstruction", "r3", "positivity", "boundary", "time_update")},
        "fallback": {name: "count" for name in ("star_pressure", "star_state", "wave_fan", "representation")},
        "transverse": {"max_ur": "m/s"},
    }
    for kind, columns in filters.items():
        path = folder / f"analysis-{kind}.csv"
        for row in rows(path):
            key = tube_key(row)
            if key not in identifiers:
                continue
            region, component = row.get("region", "all"), row.get("field", "")
            if kind == "waves":
                region = f'{row["type"]}/{row["number"]}'
            if kind == "norms":
                if region != "all" and (component != "mr" or region not in ("axis", "interface")):
                    continue
            for metric, unit in columns.items():
                data.add(identifiers[key], f"{kind}/{metric}", row.get(metric), unit or FIELD_UNITS[component],
                         path, region, component)
    raw = defaultdict(list)
    for path in sorted(folder.glob("*.csv")):
        if path.name.startswith(("analysis-", "exact-")):
            continue
        case, activity, cells = None, None, []
        for line in csv_records(path):
            if line[0] == "case":
                case = tuple(line[1:7])
            elif line[0] == "repair":
                activity = line[1:]
            elif line[0] == "cell" and case in identifiers and case in completed:
                if float(line[1]) == float(completed[case]["target"]):
                    x, r, volume, rho, _, radial = map(float, line[3:9])
                    cells.append((x, r, volume, abs(radial / rho)))
        if case in identifiers and activity:
            for column, value in zip(("corrected", "faces", "sources", "roots", "minimum_theta"), activity):
                data.add(identifiers[case], "contraction/" + column, value,
                         "1" if column == "minimum_theta" else "count", path)
            raw[case].append(path)
        if cells:
            for region, selected in (
                ("all", cells),
                ("axis", [c for c in cells if c[1] < 1 / int(case[3])]),
                ("interface", [c for c in cells if abs(c[0] - .5) < 1 / int(case[2])]),
            ):
                if not selected:
                    continue
                volume = sum(c[2] for c in selected)
                peak = max(selected, key=lambda cell: cell[3])
                for metric, value, unit in (
                    ("norms/L1", sum(v * u for _, _, v, u in selected) / volume, "m/s"),
                    ("norms/L2", sqrt(sum(v * u * u for _, _, v, u in selected) / volume), "m/s"),
                    ("norms/Linf", peak[3], "m/s"),
                    ("peak_x", peak[0], "m"),
                    ("peak_r", peak[1], "m"),
                ):
                    data.add(identifiers[case], metric, value, unit, path, region, "ur")
    if any(len(sources) != 1 for sources in raw.values()):
        raise ValueError(f"Ambiguous trajectory sources in {folder}")


def smooth(data):
    archive = data.archives
    configurations = (
        (archive / "euler-axis-parity.J8Kbe77N/tube-orders.csv", "quad-tube", "pre-corner-support",
         lambda r: ("axis", "quad", r["n"]), "error_"),
        (archive / TOPOLOGIES / "evolution.csv", "tri-hybrid-annulus", "pre-corner-support",
         lambda r: (r["domain"], r["topology"], r["N"]), ""),
        (archive / CORNER / "comparison.csv", "corrected-corner", "axis-corner-qualified",
         lambda r: (r["domain"], r["mesh"], r["N"]), ""),
    )
    for path, group, revision, identity, prefix in configurations:
        identifiers = {}
        for row in rows(path):
            domain, mesh, n = identity(row)
            if group == "tri-hybrid-annulus" and domain != "annulus":
                continue
            region = row["region"]
            if region not in ("all", "interior", "axis-layer-1", "axis-first", "interface", "fixed-interior"):
                continue
            key = "/".join((group, domain, mesh, n))
            if key not in identifiers:
                basis = "Linear" if domain == "annulus" else "AxisParity"
                identifiers[key] = data.add_run(
                    3, "smooth-mms", key, "rusanov", revision,
                    f"{domain} {mesh} parent N={n}, {basis} unlimited SSP-RK2, exact means and forcing",
                    "historical analytic axisymmetric MMS, volume means", "completed", "C",
                    "Reconstruction qualification across grids, not a five-flux trajectory comparison")
            component = row.get("equation", row.get("component"))
            names = ("L1", "L2", "Linf") if prefix else (row["norm"],)
            for name in names:
                error = row[prefix + name] if prefix else row.get("corrected", row.get("error"))
                order = row["order_" + name] if prefix else row.get("corrected_order", row.get("order"))
                data.add(identifiers[key], name, error, "normalized field", path, region, component)
                data.add(identifiers[key], f"order/{name}", order, "1", path, region, component)
                if group == "tri-hybrid-annulus" and mesh == "hybrid":
                    data.add(identifiers[key], f"quad-reference/{name}", row["quad_rk2_error"],
                             "normalized field", path, region, component)


def stationary(data):
    archive = data.archives / STEADY
    path = archive / "mms-summary.csv"
    for row in rows(path):
        name = row["case"]
        flux = next((f for f in FLUXES if name.startswith(f"mms-{f}-")), "ausm-plus-up")
        identifier = data.add_run(
            3, "steady-mms", name, flux, "281820c",
            f'QUAD 8x8, AxisParity unlimited contraction, {row["method"]}, CFL={row["cfl"]}, tol=2e-6',
            "axisymmetric manufactured exact volume means and integrated forcing", row["status"],
            "A" if row["method"] == "forward-euler" else "C",
            "Single spatial level; scalar direction uses frozen first-order Rusanov",
            .4 if flux == "ausm-plus-up" else "")
        data.columns(identifier, row, path, {"steps": "count", "assemblies": "count", "solver_s": "s",
                                             "peak": "normalized residual", "rejected": "count",
                                             "corrected_cells": "count", "assembly_s": "s",
                                             "reconstruction_s": "s", "boundary_s": "s", "implicit_build_s": "s",
                                             "implicit_sweep_s": "s", "balance_excess": "equation units",
                                             "balance_closure": "equation units"})
        for name in ("rho", "rhou", "rhov", "rhoE", "ux_L1", "ur_L1", "p_L1"):
            component = name.removesuffix("_L1")
            data.add(identifier, "L1", row[name], FIELD_UNITS[component], path, component=component)
        for name in ("rho", "rhou", "rhov", "rhoE"):
            data.add(identifier, "difference-to-explicit/L1", row.get(f"L1_difference_to_ausm_explicit_{name}"),
                     FIELD_UNITS[name], path, component=name)
    path = archive / "cdv-summary.csv"
    identifiers = {}
    for row in rows(path):
        name = row["case"]
        flux = next((f for f in FLUXES if f in name.lower()), "ausm-plus-up")
        status = row["status"]
        primary = name.startswith("cdv89-constant-E1-") and "ref1" not in name
        config = (f'QUAD {row["nx"]}x{row["nr"]}, {row["scheme"]}, {row["initialization"]}, '
                  f'{row["outlet_type"]} outlet, CFL={float(row["cfl"]):g}, tol=2e-6')
        mach = 1 if row["regime"] != "89" or name.endswith("ref1") else .805
        identifier = data.add_run(
            3, "cdv", name, flux, "281820c" if name.endswith("ausm") or "ausm-" in name or primary
            else "historical solver; see archived source row", config, "NASA nozzle quasi-1D relation",
            status, "B" if primary else "C", "Ratio against quasi-1D; compare times only at common settings and convergence",
            mach if flux == "ausm-plus-up" else "")
        identifiers[name] = identifier
        data.add(identifier, "outlet_deficit", -100 * float(row["mass_error"]), "%", path)
        data.columns(identifier, row, path, {
            "seconds": "s", "steps": "count", "assemblies": "count", "rejects": "count", "corrected_cells": "count",
            "residual": "normalized residual", "mass_out": "kg/s", "throat_mass": "kg/s", "area_mean_throat_M": "1",
            "peak_M": "1", "p_out_sample": "Pa", "total_pressure_recovery": "1", "relative_energy_defect": "1",
            "mass_reference": "kg/s", "mass_in": "kg/s", "energy_in": "W", "energy_out": "W", "net_energy": "W",
            "net_mass": "kg/s", "ledger_defect": "equation units", "shock_first_m": "m", "shock_last_m": "m",
            "axis_sonic_m": "m", "mean_sonic_m": "m", "maximum_radial_velocity": "m/s",
            "shock_local_width_m": "m", "raw_assembly_s": "s", "interior_kernel_s": "s", "boundary_s": "s",
            "reconstruction_s": "s", "implicit_prepare_s": "s", "implicit_sweep_s": "s",
        })
    path = archive / "cdv-profiles.csv"
    for row in rows(path):
        name = row["case"]
        if not (name.startswith("cdv89-constant-E1-") or name.startswith("cdv16-parity-S2-") or
                name.startswith("cdv75-parity-S05-")):
            continue
        data.columns(identifiers[name], row, path, {"area_mean_mach": "1", "area_mean_pressure": "Pa",
                                                    "area_mean_p0": "Pa"}, f'x={row["x"]}')
    path = archive / "shock-summary.csv"
    for row in rows(path):
        name = row["case"]
        flux = name.split("-")[-1]
        flux = "ausm-plus-up" if flux == "ausm" else flux
        identifier = data.add_run(
            3, "steady-shock", name, flux, "281820c" if flux == "ausm-plus-up" else "see archived source row",
            f'QUAD 36x6 aligned jump, {name}, constant or AxisParity R3 Vertex contraction',
            "calorically perfect gas Rankine–Hugoniot states", row["status"], "C",
            "Mixed historical campaign dates; compare converged profiles within matching update/CFL",
            float(name[1]) if flux == "ausm-plus-up" else "")
        data.columns(identifier, row, path, {
            "width_cells": "cells", "density_l1_aligned": "kg/m3", "density_l1_fixed": "kg/m3",
            "ur_max": "m/s", "pressure_overshoot": "jump fraction", "pressure_undershoot": "jump fraction",
            "density_overshoot": "jump fraction", "ux_overshoot": "jump fraction", "min_p": "Pa", "min_density": "kg/m3",
            "step": "count", "seconds": "s", "assemblies": "count", "rejected": "count", "corrected_cells": "count",
            "residual": "normalized residual", "closure": "equation units",
        })


def auxiliary(data):
    path = data.archives / STEADY / "validation/weak-mach-final.csv"
    blocks = []
    for record in csv_records(path):
        match record[0]:
            case "case":
                blocks.append([record[1:], "", "", []])
            case "steady_flux":
                blocks[-1][1] = record[1]
            case "steady_ausm_plus_up":
                blocks[-1][2] = float(record[1])
            case "observation":
                blocks[-1][3].append(record[1:])
    for (mach, direction, cfl), flux, reference, history in blocks:
        benchmark = f"closed/M{float(mach):g}/{direction}/CFL{float(cfl):g}/ref{reference}"
        identifier = data.add_run(
            3, "weak-mach-update", benchmark, flux, "281820c",
            "QUAD 8x8, AxisParity and contraction, prescribed closed MMS field and historical slip walls",
            "exact conservative means of the weak Mach fixture", history[-1][1], "C",
            "Fixed iteration windows; normalized pressure is a solution error, not a rate", reference)
        for step, _, residual, axial, pressure, ux, ur, rejects, corrected, assemblies in history:
            region = f"iteration-{step}"
            for name, value, unit in (
                ("peak", residual, "normalized monitored residual"), ("axial_rate", axial, "normalized rate"),
                ("pressure_rms", pressure, "1 (by rho_ref U_ref^2)"),
                ("ux_rms", ux, "1 (by U_ref)"), ("ur_rms", ur, "1 (by U_ref)"),
                ("rejected", rejects, "count"), ("corrected", corrected, "count"), ("assemblies", assemblies, "count"),
            ):
                if history[-1][1] == "NUMERICAL_FAILURE" and step == history[-1][0] and name == "peak":
                    continue
                data.add(identifier, name, value, unit, path, region)

    for directory, revision in ((ROBUST, "pre-SLAU2 robustness"), (SLAU_STEADY, "348eda8-era"), (STEADY, "281820c")):
        path = data.archives / directory / "shock-pairs.csv"
        identifiers = {}
        for row in rows(path):
            flux = "ausm-plus-up" if row["flux"] == "ausm" else row["flux"]
            mode = row.get("method", row.get("scheme"))
            if mode != "D":
                continue
            if flux not in identifiers:
                identifiers[flux] = data.add_run(
                    3, "transverse-shock", f"Mach6/{directory}/D", flux, revision,
                    "QUAD 48x16, transverse pressure seed, AxisParity R3 Vertex contraction SSP-RK2",
                    "difference between seeded and unseeded physical-time trajectories", "completed", "C",
                    "Matched finite window, mixed historical code states, no universal shock stability inference",
                    6 if flux == "ausm-plus-up" else "")
            timestamp = float(row.get("time", row.get("t")))
            data.columns(identifiers[flux], row, path, {"delta_ur_inf": "m/s", "delta_rho_inf": "kg/m3",
                                                       "relative_seed": "1"}, f"t={timestamp:g}")


def collect(archives, campaign, directory):
    archives, campaign = archives.resolve(), campaign.resolve()
    data = Dataset(archives)
    local(data)
    frozen(data)
    for flux in FLUXES:
        tubes(data, archives / AUSM / "transient-final" / flux, "transient-archive", flux, "daaa412")
        tubes(data, campaign / flux, "matched-controls", flux, "bc407fd")
    for label, flux, policy in (("hllc-reject", "hllc", "Reject"), ("hllc-rusanov", "hllc", "Rusanov"),
                                ("hllc-hlle", "hllc", "HLLE"), ("hlle-reject", "hlle", "Reject")):
        tubes(data, archives / HLLE / label, "fallback-control", flux, "HLLE qualification", policy,
              lambda key: key[0].startswith("double"))
    smooth(data)
    stationary(data)
    auxiliary(data)
    data.write(directory)


def validated(directory):
    runs = rows(directory / "runs.csv")
    metrics = rows(directory / "metrics.csv")
    sources = {row["source_id"]: Path(row["path"]) for row in rows(directory / "sources.csv")}
    by_id = {row["id"]: row for row in runs}
    assert len(by_id) == len(runs), "Duplicate run"
    keys = set()
    for row in metrics:
        key = tuple(row[name] for name in ("id", "metric", "region", "component"))
        assert row["id"] in by_id and row["unit"] and isfinite(float(row["value"])), row
        assert row["source_id"] in sources and not sources[row["source_id"]].is_absolute(), row
        assert key not in keys, f"Duplicate metric {key}"
        keys.add(key)
    assert set(by_id) == {row["id"] for row in metrics}, "Run without metrics"
    for row in runs:
        assert row["flux"] in FLUXES and row["comparability"] in ("A", "B", "C"), row
        assert row["revision"] and row["reference"] and row["configuration"], row
        if row["flux"] == "ausm-plus-up":
            assert float(row["reference_mach"]) > 0 and row["formulation_tag"] and row["fallback"] == "Reject", row
        if row["origin"] == "new":
            assert row["revision"] == "bc407fd", row
    return runs, metrics


def table(directory, family, benchmark, metrics_wanted):
    runs, metrics = validated(directory)
    selected = [r for r in runs if r["family"] == family and benchmark in r["benchmark"]]
    if not selected:
        raise ValueError("No matching runs")
    values = {(r["id"], r["metric"], r["region"], r["component"]): r["value"] for r in metrics}
    keys = [tuple((item + "||").split("|")[:3]) for item in metrics_wanted]
    print("| Case | Flux | Status | Class | " + " | ".join(metrics_wanted) + " |")
    print("|" + " --- |" * (4 + len(keys)))
    for run in selected:
        cells = [run["benchmark"], run["flux"], run["status"], run["comparability"]]
        for metric, region, component in keys:
            value = values.get((run["id"], metric, region or "all", component))
            cells.append(f"{float(value):.5g}" if value is not None else "—")
        print("| " + " | ".join(cells) + " |")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    rebuild = commands.add_parser("collect")
    rebuild.add_argument("archives", type=Path)
    rebuild.add_argument("campaign", type=Path)
    rebuild.add_argument("destination", type=Path)
    check = commands.add_parser("validate")
    check.add_argument("directory", type=Path)
    display = commands.add_parser("table")
    display.add_argument("directory", type=Path)
    display.add_argument("family")
    display.add_argument("benchmark", help="Case substring")
    display.add_argument("metrics", nargs="+", help="metric[|region[|component]]")
    args = parser.parse_args()
    if args.command == "collect":
        collect(args.archives, args.campaign, args.destination)
        validated(args.destination)
    elif args.command == "validate":
        runs, metrics = validated(args.directory)
        print(f"{len(runs)} runs, {len(metrics)} unique numeric records")
    else:
        table(args.directory, args.family, args.benchmark, args.metrics)


if __name__ == "__main__":
    main()
