"""Reproduce the NASA CDV source comparison and reduce steady verification records."""

import argparse
from collections import defaultdict
import csv
from itertools import product
import math
from pathlib import Path
import subprocess
from urllib.request import urlopen


INCH = 0.0254
LENGTH = 10 * INCH
P0 = 6894.757293168
T0 = 100 * 5 / 9
QUANTITIES = ("mach", "pressure", "temperature", "density", "p0", "t0", "ux", "ur")
REGIMES = ("89", "16", "75")


def records(stream):
    result = defaultdict(list)
    for row in csv.reader(stream):
        if row:
            result[row[0]].append(row[1:])
    return result


def read(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return records(stream)


def write(path, rows):
    if rows:
        with path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)


def nasa_table(payload):
    lines = [line.strip() for line in payload.decode("ascii").splitlines() if line.strip()]
    if len(lines) < 6 or lines[4] != "Analytic Solution" or len(lines) != 6 + int(lines[5]):
        raise ValueError("Unexpected NASA CDV table.")
    return [(float(x) * INCH, float(y)) for x, y in (line.split() for line in lines[6:])]


def nasa_datasets(directory, pilot, fetch):
    directory.mkdir(exist_ok=True)
    stats, sources, comparisons = [], [], []
    for quantity, regime in product(("Pex", "Mex"), REGIMES):
        name = f"axial.{quantity}.p{regime}.gen"
        path = directory / name
        url = f"https://www.grc.nasa.gov/www/wind/valid/cdv/{name}"
        if not path.exists():
            if not fetch:
                raise FileNotFoundError(f"{path} is missing, use --fetch to retrieve it.")
            with urlopen(url, timeout=7) as source:
                payload = source.read()
            nasa_table(payload)
            with path.open("xb") as stream:
                stream.write(payload)
        nasa = nasa_table(path.read_bytes())
        sources.append(f"{name} {url}\n")
        response = subprocess.run(
            [str(pilot), "reference", regime, *(format(x, ".17g") for x, _ in nasa)],
            check=True, text=True, capture_output=True,
        )
        result = records(response.stdout.splitlines())
        local = [list(map(float, row)) for row in result["reference"]]
        shock = list(map(float, result["shock"][0])) if result["shock"] else []
        k, scale = (2, P0) if quantity == "Pex" else (1, 1)
        ordinary, shock_errors = [], []
        for (x, target), reference in zip(nasa, local, strict=True):
            actual = reference[k] / scale
            compare_x = x
            side = ""
            # NASA's two extra points bracket its shock. Align the one-sided
            # states and report the axial offset separately.
            if shock and abs(x / INCH - 7.56228) < 3e-5:
                upstream = x / INCH < 7.56228
                index = (3 if upstream else 4) if quantity == "Pex" else (1 if upstream else 2)
                actual = shock[index] / scale
                compare_x = shock[0]
                side = "upstream" if upstream else "downstream"
                shock_errors.append(actual - target)
            else:
                ordinary.append(actual - target)
            comparisons.append(dict(file=name, nasa_x_m=x, reference_x_m=compare_x, shock_side=side,
                                    nasa=target, reference=actual, error=actual - target))
        stats.append(dict(file=name, ordinary_points=len(ordinary), maximum=max(map(abs, ordinary)),
                          rms=math.sqrt(sum(v * v for v in ordinary) / len(ordinary)),
                          shock_maximum=max(map(abs, shock_errors), default=math.nan),
                          shock_x_difference_m=shock[0] - 7.562283 * INCH if shock else math.nan))
    source_file = directory / "SOURCES"
    if not source_file.exists():
        source_file.write_text("".join(sources), encoding="utf-8")
    return stats, comparisons


def crossings(xs, values, threshold, increasing):
    found = []
    for x, xx, a, b in zip(xs[:-1], xs[1:], values[:-1], values[1:], strict=True):
        if (increasing and a < threshold <= b) or (not increasing and b <= threshold < a):
            found.append(x + (xx - x) * (threshold - a) / (b - a))
    return found


def closest(points, anchor):
    return min(points, key=lambda x: abs(x - anchor), default=math.nan)


def shock_markers(cells, reference):
    if not reference:
        return math.nan, math.nan, math.nan, math.nan, 0
    xref, _, _, p_up, p_down, _ = reference
    rings = defaultdict(list)
    for cell in cells:
        rings[int(cell[2])].append(cell)
    positions, widths, local_widths = [], [], []
    for ring in rings.values():
        cols = sorted(ring, key=lambda row: row[1])
        xs = [row[3] for row in cols]
        point = closest([x for x in crossings(xs, [row[10] for row in cols], 1, False) if x > LENGTH / 2], xref)
        if math.isfinite(point):
            positions.append(point)
            pressure = [row[11] for row in cols]
            def measure_width(low, high):
                lo, hi = (closest(crossings(xs, pressure, low + f * (high - low), True), point)
                          for f in (0.1, 0.9))
                return hi - lo if lo <= hi else math.nan

            width = measure_width(p_up, p_down)
            if math.isfinite(width):
                widths.append(width)
            h = LENGTH / len(xs)
            left = [p for x, p in zip(xs, pressure, strict=True) if point - 2.5 * h <= x <= point]
            right = [p for x, p in zip(xs, pressure, strict=True) if point <= x <= point + 2.5 * h]
            if left and right and min(left) < max(right):
                local = measure_width(min(left), max(right))
                if math.isfinite(local):
                    local_widths.append(local)
    return (min(positions, default=math.nan), max(positions, default=math.nan),
            sum(widths) / len(widths) if widths else math.nan,
            sum(local_widths) / len(local_widths) if local_widths else math.nan, len(positions))


def summarize(tag, data, reference):
    regime, nx, nr, method, cfl, init, outlet, mdot = data["case"][0]
    rows = data["history"]
    result = data["result"][-1]
    profile = [list(map(float, row)) for row in data["profile"]]
    cells = [list(map(float, row)) for row in data["cell"]]
    sections = [list(map(float, row)) for row in data["section"]]
    balances = list(map(float, data["balance"][0]))
    shock = list(map(float, reference["shock"][0])) if reference["shock"] else []
    positions = shock_markers(cells, shock)
    xs = [row[0] for row in profile]
    n = len(QUANTITIES)
    axis_sonic = closest(crossings(xs, [row[1] for row in profile], 1, True), LENGTH / 2)
    mean_sonic = closest(crossings(xs, [row[1 + n] for row in profile], 1, True), LENGTH / 2)
    last = rows[-1]
    seconds = float(result[2])
    peak, start = max(map(float, last[2:6])), max(map(float, rows[0][2:6]))
    minimum, maximum = profile[0][5 + n], profile[-1][5 + n]
    return dict(
        case=tag, regime=regime, scheme=method, cfl=cfl, initialization=init, outlet_type=outlet, nx=nx, nr=nr,
        status=result[0], steps=int(result[1]), seconds=seconds, assemblies=int(result[3]),
        residual=peak, decades_per_second=math.log10(start / peak) / seconds,
        microseconds_per_step=1e6 * seconds / max(1, int(result[1])),
        rejects=int(result[4]), implicit_failures=int(result[5]), alpha=float(result[6]),
        minimum_density=float(result[7]), minimum_pressure=float(result[8]),
        corrected_cells=int(result[9]), minimum_contraction=float(result[10]),
        max_residual_per_equation=" ".join(last[2:6]),
        mass_reference=float(mdot), mass_in=sections[0][2], mass_out=sections[-1][2],
        mass_error=sections[-1][2] / float(mdot) - 1,
        mass_spread=(max(x[2] for x in sections) - min(x[2] for x in sections)) / float(mdot),
        energy_in=sections[0][5], energy_out=sections[-1][5],
        axial_in=sections[0][3], axial_out=sections[-1][3], wall_axial=balances[0],
        net_mass=balances[7], net_axial=balances[9], net_radial=balances[11], net_energy=balances[13],
        ledger_defect=max(abs(balances[i]) for i in (8, 10, 12, 14)),
        axis_sonic_m=axis_sonic, mean_sonic_m=mean_sonic, shock_first_m=positions[0],
        shock_last_m=positions[1], shock_rh_width_m=positions[2], shock_local_width_m=positions[3], shock_rings=positions[4],
        wall_p_min=min(float(row[1]) for row in data["wall"]), wall_p_max=max(float(row[1]) for row in data["wall"]),
        inlet_mean_total_pressure=minimum, exit_mean_total_pressure=maximum, total_pressure_recovery=maximum / minimum,
        max_total_temperature_deviation=max(abs(row[6 + n] / T0 - 1) for row in profile),
        maximum_radial_velocity=max(abs(row[17]) for row in cells),
        outlet_supersonic_points=int(data["outlet"][0][1]), outlet_points=int(data["outlet"][0][0]),
        raw_assembly_s=float(result[13]), implicit_prepare_s=float(result[14]), implicit_factor_s=float(result[15]),
        implicit_sweep_s=float(result[16]) + float(result[17]), failure=result[18],
    )


def compare_cases(cases):
    pairs = []
    for left, (a, data_a) in cases.items():
        if a["scheme"] not in ("A", "C") or a["status"] != "CONVERGED":
            continue
        counterpart = {"A": "B", "C": "D"}[a["scheme"]]
        for right, (b, data_b) in cases.items():
            shared = ("regime", "initialization", "outlet_type", "nx", "nr")
            if b["scheme"] != counterpart or b["status"] != "CONVERGED" or any(a[k] != b[k] for k in shared):
                continue
            if data_a["initial"] != data_b["initial"]:
                raise ValueError(f"{left} and {right} use different conservative initial states.")
            cells_a = [list(map(float, row)) for row in data_a["cell"]]
            cells_b = [list(map(float, row)) for row in data_b["cell"]]
            if any(x[:6] != y[:6] for x, y in zip(cells_a, cells_b, strict=True)):
                raise ValueError(f"{left} and {right} use different cells.")
            changes = [max(abs(x[i] - y[i]) for x, y in zip(cells_a, cells_b, strict=True)) for i in (6, 8, 10, 11)]
            pairs.append(dict(explicit=left, implicit=right, time_ratio=a["seconds"] / b["seconds"],
                              relative_mdot_difference=(b["mass_out"] - a["mass_out"]) / a["mass_reference"],
                              maximum_density_difference=changes[0], maximum_radial_momentum_difference=changes[1],
                              maximum_mach_difference=changes[2], maximum_pressure_difference_pa=changes[3]))
    return pairs


def figure(out, references, cases):
    from matplotlib import pyplot as plt
    from matplotlib import rcParams

    rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "NASA CDV"})
    fig, axes = plt.subplots(3, 3, figsize=(12, 9), layout="constrained")
    selected = {
        "89": ("r89-uniform-A-2", "r89-uniform-B-4", "r89-quasi1d-D-1"),
        "16": ("r16-quasi1d-A-2", "r16-quasi1d-B-4", "r16-quasi1d-D-2"),
        "75": ("r75-quasi1d-A-0.5", "r75-quasi1d-B-0.5", "r75-quasi1d-D-2"),
    }
    for i, regime in enumerate(REGIMES):
        ref = [list(map(float, row)) for row in references[regime]["reference"]]
        for j, (column, factor, label) in enumerate(((2, P0, "Static pressure / plenum pressure"), (1, 1, "Mach"))):
            ax = axes[i, j]
            ax.plot([row[0] / LENGTH for row in ref], [row[column] / factor for row in ref], "k:", lw=1, label="Quasi-1D")
            for key in selected[regime]:
                if key not in cases:
                    continue
                stats, data = cases[key]
                profile = [list(map(float, row)) for row in data["profile"]]
                color = f"C{'ABCD'.index(stats['scheme'])}"
                regime_label = f"{stats['scheme']} CFL {float(stats['cfl']):g}"
                if stats["status"] != "CONVERGED":
                    regime_label += " (unfinished)"
                ax.plot([row[0] / LENGTH for row in profile], [row[column] / factor for row in profile],
                        color=color, label=regime_label)
                ax.plot([row[0] / LENGTH for row in profile], [row[column + len(QUANTITIES)] / factor for row in profile],
                        color=color, alpha=0.65, linestyle="--")
            ax.set_xlabel("x/L · axis solid · area mean dashed")
            ax.set_ylabel(label)
            ax.set_title(f"Exit ratio 0.{regime}")
            ax.grid(alpha=0.25)
            if j == 0:
                ax.legend(fontsize=7)

        ax = axes[i, 2]
        for key in selected[regime]:
            if key not in cases:
                continue
            stats, data = cases[key]
            history = [list(map(float, row)) for row in data["history"]]
            ax.semilogy([row[1] for row in history], [max(row[2:6]) for row in history],
                        label=f"{stats['scheme']} CFL {float(stats['cfl']):g}", color=f"C{'ABCD'.index(stats['scheme'])}")
        ax.axhline(2e-6, color="0.5", linewidth=0.8)
        ax.set_xlabel("Solver wall time (s)")
        ax.set_ylabel("Max. scaled raw residual")
        ax.legend(fontsize=7)
        ax.grid(alpha=0.25)
    fig.savefig(out / "cdv-profiles-and-residuals.svg", metadata={"Date": None})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--pilot", type=Path, default=Path(".quality-tools/build/gcc-release/cfd_axisymmetric_euler_cdv"))
    parser.add_argument("--fetch", action="store_true", help="Download missing NASA tables without overwriting existing bytes.")
    parser.add_argument("--plots", action="store_true")
    args = parser.parse_args()
    args.archive.mkdir(exist_ok=True, parents=True)
    nasa, details = nasa_datasets(args.archive / "nasa", args.pilot, args.fetch)
    write(args.archive / "nasa-errors.csv", nasa)
    write(args.archive / "nasa-comparison.csv", details)
    references = {}
    for regime in REGIMES:
        content = subprocess.check_output([str(args.pilot), "reference", regime], text=True)
        path = args.archive / f"quasi1d-{regime}.csv"
        path.write_text(content, encoding="utf-8")
        references[regime] = records(content.splitlines())
    cases, failures = {}, []
    for path in sorted((args.archive / "cases").glob("*.csv")):
        data = read(path)
        if data["initial_boundary_failure"]:
            failures.append(dict(case=path.stem, reason=",".join(data["initial_boundary_failure"][0])))
        if data["result"] and data["profile"]:
            cases[path.stem] = summarize(path.stem, data, references[data["case"][0][0]]), data
    write(args.archive / "results.csv", [summary for summary, _ in cases.values()])
    write(args.archive / "initial-boundary-failures.csv", failures)
    write(args.archive / "pairs.csv", compare_cases(cases))
    if args.plots and cases:
        figure(args.archive, references, cases)


if __name__ == "__main__":
    main()
