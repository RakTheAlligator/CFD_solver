"""Independent Decimal oracle for Kitamura and Shima's arithmetic-sound-speed SLAU2."""

import argparse
import csv
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
import io
from pathlib import Path
import subprocess
import sys


ONE = D(1)
HALF = D("0.5")
TOLERANCE = D("8e-15")
FIELDS = ("mass", "normal", "tangent", "energy", "cfl", "sound", "mach_l", "mach_r",
          "rms_speed", "chi", "expansion", "beta_l", "beta_r", "mass_wide", "pressure")


@dataclass(frozen=True)
class Case:
    name: str
    left: tuple[float, ...]
    right: tuple[float, ...]
    gamma: float = 1.4
    normal: tuple[float, float] = (1., 0.)
    family: str = ""
    mach: D = D(0)

    def conservative(self, primitive: tuple[float, ...]) -> tuple[float, ...]:
        rho, u, v, p = map(D.from_float, primitive)
        gamma = D.from_float(self.gamma)
        return tuple(map(float, (rho, rho * u, rho * v, p / (gamma - ONE) + HALF * rho * (u*u + v*v))))

    def input_line(self) -> str:
        fields = (self.gamma, *self.normal, *self.conservative(self.left), *self.conservative(self.right))
        return f"{self.name} " + " ".join(map(repr, fields))


def thermodynamics(state: tuple[float, ...], gamma: D, normal: tuple[D, ...]) -> tuple[D, ...]:
    rho, mx, mr, energy = map(D.from_float, state)
    u, v = mx / rho, mr / rho
    p = (gamma - ONE) * (energy - (mx*u + mr*v) / 2)
    a = (gamma * p / rho).sqrt()
    un = u*normal[0] + v*normal[1]
    return rho, u, v, p, a, un, energy


def physical(side: tuple[D, ...], normal: tuple[D, ...]) -> tuple[D, ...]:
    rho, u, v, p, _, un, energy = side
    return rho*un, rho*u*un + p*normal[0], rho*v*un + p*normal[1], (energy+p)*un


def split(mach: D, sign: int) -> D:
    if abs(mach) >= ONE:
        return D(int(sign * mach > 0))
    return (2 - sign*mach) * (ONE + sign*mach)**2 / 4


def reference(case: Case) -> tuple[tuple[D, ...], tuple[D, ...], tuple[D, ...], D]:
    """Literal form of A.1/A.3 and 3.5, retaining both split mass contributions."""
    gamma = D.from_float(case.gamma)
    normal = tuple(map(D.from_float, case.normal))
    rl, ul, vl, pl, al, unl, el = left = thermodynamics(case.conservative(case.left), gamma, normal)
    rr, ur, vr, pr, ar, unr, er = right = thermodynamics(case.conservative(case.right), gamma, normal)
    sound = (al + ar) / 2
    ml, mr = unl / sound, unr / sound
    rms = ((ul**2 + vl**2 + ur**2 + vr**2) / 2).sqrt()
    chi = (ONE - min(ONE, rms / sound))**2
    g = -max(D(-1), min(ml, D(0))) * min(ONE, max(mr, D(0)))
    speed = (rl*abs(unl) + rr*abs(unr)) / (rl + rr)
    mass = (rl*(unl + (ONE-g)*speed + g*abs(unl)) +
            rr*(unr - (ONE-g)*speed - g*abs(unr)) - chi*(pr-pl)/sound) / 2
    bl, br = split(ml, +1), split(mr, -1)
    pressure = ((pl+pr) + (bl-br)*(pl-pr) + rms*(bl+br-ONE)*sound*(rl+rr)) / 2
    mp, mm = (mass+abs(mass))/2, (mass-abs(mass))/2
    momentum_x = mp*ul + mm*ur + pressure*normal[0]
    momentum_r = mp*vl + mm*vr + pressure*normal[1]
    energy = mp*(el+pl)/rl + mm*(er+pr)/rr
    bound = max(abs(unl)+al, abs(unr)+ar)
    central = tuple((a+b)/2 for a, b in zip(physical(left, normal), physical(right, normal), strict=True))
    rho_scale, p_scale = max(rl, rr), max(pl, pr)
    thermal_scale = max(el+pl, er+pr)
    scales = (rho_scale*bound, max(p_scale, rho_scale*bound**2), max(p_scale, rho_scale*bound**2),
              thermal_scale*bound, bound, sound, max(ONE, abs(ml)), max(ONE, abs(mr)), bound,
              ONE, ONE, ONE, ONE, rho_scale*bound, max(p_scale, rho_scale*bound**2))
    return (mass, momentum_x, momentum_r, energy, bound, sound, ml, mr, rms, chi, g, bl, br, mass, pressure
            ), scales, central, (pl+pr)/2


def fixtures() -> list[Case]:
    base = [
        Case("uniform", (1., .42, -.35, 1.2), (1., .42, -.35, 1.2), normal=(.6, .8)),
        Case("pressure-rest", (1., 0., 0., .5), (1., 0., 0., 2.), gamma=2.),
        Case("contact-rest", (1., 0., 0., .5), (4., 0., 0., .5), gamma=2.),
        Case("tangential", (1., 0., 3., .5), (2., 0., -4., .5), gamma=2.),
        Case("subsonic", (1.2, .4, -.1, .9), (.7, -.1, .25, .6), normal=(-.6, .8)),
        Case("supersonic", (1., 2., .5, .5), (3., 4., -.5, .5), gamma=2.),
        Case("left-only-supersonic", (1., 2., .5, .5), (3., .4, -.5, .5), gamma=2.),
        Case("compression", (1., 2., -.5, .5), (.7, -1.6, .25, .3)),
        Case("expansion", (1., -2.5, 0., .4), (.7, 1.9, 0., .3)),
        Case("near-sonic-expansion", (1., -1.+2.**-32, 0., .5), (1., 1.-2.**-31, 0., .5), gamma=2.),
        Case("near-vacuum", (1e-80, -.02, .04, 1e-82), (2e-80, .02, -.03, 2e-82)),
        Case("pressure-ratio", (1., .03, -.2, 1e-16), (.05, -.01, .1, 1000.)),
        Case("density-ratio", (1e-50, 2., 0., .5e-50), (1e50, 3., 0., .5e50), gamma=2.),
    ]
    for sign in (-1, 1):
        for i, speed in enumerate((1-1e-7, 1., 1+1e-7)):
            base.append(Case(f"sonic-{sign}-{i}", (1., sign*speed, 0., .5), (1., .2, 0., .5), gamma=2.))

    for mach_text in (".3", ".1", ".03", ".01", ".003", ".001", ".0001"):
        mach = D(mach_text)
        m = float(mach)
        p0 = 1. / 1.4
        for name, l, r in (
            ("smooth", (1+.2*m*m, .8*m, -.5*m, p0+.3*m*m), (1-.1*m*m, .3*m, .2*m, p0-.2*m*m)),
            ("compression", (1+.3*m*m, .7*m, .4*m, p0+.2*m*m), (1-.2*m*m, -.5*m, .1*m, p0-.1*m*m)),
            ("entropy", (1., .6*m, -.4*m, p0+.2*m*m), (.6, .6*m, .2*m, p0-.1*m*m)),
            ("shear", (1., 0., .5*m, p0), (1., 0., -.2*m, p0)),
        ):
            base.append(Case(f"{name}-{mach_text}", l, r, family=name, mach=mach))
    return base


def run(probe: Path, output: Path | None) -> None:
    cases = {case.name: case for case in fixtures()}
    requests = "\n".join(case.input_line() for case in cases.values()) + "\n"
    child = subprocess.run([str(probe.resolve())], input=requests, text=True, capture_output=True, check=True,
                           timeout=12)
    if output:
        output.mkdir(parents=True, exist_ok=True)
        (output/"points.in").write_text(requests)
        (output/"points.csv").write_text(child.stdout)
    maxima = dict.fromkeys(FIELDS, D(0))
    asymptotic = io.StringIO()
    table = csv.writer(asymptotic)
    table.writerow(("family", "mach", "flux", "delta_mass_over_U", "delta_normal_over_U2", "delta_tangent_over_U2",
                    "delta_energy_over_H0U", "delta_dynamic_energy_over_U3", "delta_pressure_over_U2"))
    verified = set()
    for label, method, *payload in csv.reader(child.stdout.splitlines()):
        case = cases[label]
        expected, scales, central, p_mid = reference(case)
        if payload[0] == "rejected":
            if case.family or method == "slau2":
                raise ValueError(f"{label} {method}: {payload[1]}")
            continue
        actual = tuple(map(D, payload))
        if not all(value.is_finite() for value in actual):
            raise ValueError(f"{label} {method}: nonfinite flux")
        if method == "slau2":
            verified.add(label)
            for name, value, target, scale in zip(FIELDS, actual, expected, scales, strict=True):
                normalized = abs(value-target)/scale
                if normalized > TOLERANCE:
                    raise ValueError(f"{label} {name}: {value} vs {target}, scaled error={normalized}")
                maxima[name] = max(maxima[name], normalized)
        if case.family:
            dm, dn, dt, de = (a-b for a, b in zip(actual[:4], central, strict=True))
            m = case.mach
            h0 = ONE / (D.from_float(case.gamma)-ONE)
            dp = (actual[-1]-p_mid)/m**2 if method == "slau2" else ""
            table.writerow((case.family, m, method, dm/m, dn/m**2, dt/m**2, de/(h0*m), (de-h0*dm)/m**3, dp))
    if verified != cases.keys():
        raise ValueError("Missing SLAU2 probe records")
    if output:
        (output/"asymptotic.csv").write_text(asymptotic.getvalue())
    print(f"{len(verified)} SLAU2 pairs matched a 70-digit Decimal reference ({len(FIELDS)} entries per pair).")
    for name, error in maxima.items():
        print(f"{name},{error:.4E}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("probe", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 70
        try:
            run(args.probe, args.output)
        except subprocess.CalledProcessError as error:
            print(error.stderr, file=sys.stderr)
            raise
