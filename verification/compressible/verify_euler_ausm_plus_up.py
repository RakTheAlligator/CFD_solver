"""Independent Decimal oracle for Liou (2006), directional sound speed."""

import argparse
import csv
from dataclasses import dataclass, replace
from decimal import Decimal as D, localcontext
import io
from pathlib import Path
import subprocess

from verify_euler_slau2 import Case, fixtures, physical, thermodynamics


@dataclass(frozen=True)
class Request:
    case: Case
    regime: str
    mr: float
    kp: float = .25
    ku: float = .75

    @property
    def label(self):
        return f"{self.case.name}:{self.regime}"

    def line(self):
        _, fields = self.case.input_line().split(" ", 1)
        return f"{self.label} {fields} {self.mr!r} {self.kp!r} {self.ku!r}"


FIELDS = (
    "mass", "axial", "radial", "energy", "cfl", "sound", "ml", "mr",
    "mean_squared", "mo", "fa", "m4_l", "m4_r", "p5_l", "p5_r", "mp",
    "pu", "face_mach", "mass_wide", "pressure", "p5_l_bias", "p5_r_bias",
)
METHODS = {"rusanov", "hllc", "hlle", "slau2", "ausm-plus-up"}


def splits(m, sign, alpha):
    """Eqs. (6) and (7), in terms of the signed M1 and M2 polynomials."""
    if abs(m) >= 1:
        m1 = (m + sign * abs(m)) / 2
        return m1, m1 / m
    m2 = sign * (m + sign)**2 / 4
    other = -sign * (m - sign)**2 / 4
    return m2 * (1 - 2*sign*other), m2 * ((2*sign - m) - 16*sign*alpha*m*other)


def reference(request):
    case = request.case
    gamma = D.from_float(case.gamma)
    normal = tuple(map(D.from_float, case.normal))
    rl, ul, vl, pl, al, unl, el = left = thermodynamics(case.conservative(case.left), gamma, normal)
    rr, ur, vr, pr, ar, unr, er = right = thermodynamics(case.conservative(case.right), gamma, normal)
    hl, hr = (el+pl)/rl, (er+pr)/rr
    critical_l = (2 * (gamma-1)/(gamma+1) * hl).sqrt()
    critical_r = (2 * (gamma-1)/(gamma+1) * hr).sqrt()
    sound = min(critical_l**2/max(critical_l, unl), critical_r**2/max(critical_r, -unr))
    ml, mr = unl/sound, unr/sound
    mean_squared = (ml**2 + mr**2)/2
    mo = min(D(1), max(mean_squared.sqrt(), D.from_float(request.mr)))
    fa = mo*(2-mo)
    alpha = 3*(-4+5*fa**2)/16
    m4_l, p5_l = splits(ml, 1, alpha)
    m4_r, p5_r = splits(mr, -1, alpha)
    mp = -D.from_float(request.kp)/fa * max(1-mean_squared, D(0)) * (pr-pl) / ((rl+rr)/2 * sound**2)
    pu = -D.from_float(request.ku)*p5_l*p5_r * (rl+rr) * fa * sound * (unr-unl)
    m = m4_l + m4_r + mp
    mass = sound*m*(rl if m >= 0 else rr)
    pressure = p5_l*pl+p5_r*pr+pu
    mp_mass, mm_mass = (mass+abs(mass))/2, (mass-abs(mass))/2
    bound = max(abs(unl)+al, abs(unr)+ar)
    central = tuple((a+b)/2 for a, b in zip(physical(left, normal), physical(right, normal), strict=True))
    values = (mass, mp_mass*ul+mm_mass*ur+pressure*normal[0], mp_mass*vl+mm_mass*vr+pressure*normal[1],
              mp_mass*hl+mm_mass*hr, bound, sound, ml, mr, mean_squared, mo, fa, m4_l, m4_r, p5_l, p5_r,
              mp, pu, m, mass, pressure, p5_l-D("0.5"), p5_r-D("0.5"))
    rho, p = max(rl, rr), max(pl, pr)
    velocity_jump_roundoff = D(3) * D(2)**-53 * (
        abs(normal[0])*(abs(ul)+abs(ur)) + abs(normal[1])*(abs(vl)+abs(vr)))
    allowed_pu = D.from_float(request.ku) * p5_l*p5_r * (rl+rr) * fa * sound * velocity_jump_roundoff
    return values, central, (pl+pr)/2, rho, p, hl, hr, allowed_pu


def requests():
    for case in fixtures():
        if case.family:
            yield Request(case, "scaled", float(case.mach))
            yield Request(case, "fixed", .1)
            yield Request(case, "below-local", float(case.mach) / 8)
        else:
            yield Request(case, "baseline", 1.)
    for case in (case for case in fixtures() if case.name in {"pressure-rest", "smooth-.01", "compression-.01",
                                                             "entropy-.01", "shear-.01"}):
        for tag, reference_mach, kp, ku in (("mach-low", .01, .25, .75), ("mach-high", .5, .25, .75),
                                             ("kp-zero", .1, 0., .75), ("kp-one", .1, 1., .75),
                                             ("ku-zero", .1, .25, 0.), ("ku-one", .1, .25, 1.)):
            yield Request(case, tag, reference_mach, kp, ku)
    for case in fixtures():
        if case.name in {"near-sonic-expansion", "supersonic", "density-ratio", "subsonic"}:
            n = tuple(-x for x in case.normal)
            yield Request(replace(case, name=f"{case.name}-reversed", left=case.right, right=case.left, normal=n),
                          "baseline", 1.)
    yield Request(Case("resolved-tiny-mach", (1., 1e-20, 0., .5), (1., 3e-20, 0., .5), gamma=2.),
                  "tiny", 1e-20, kp=0.)
    for ref, tag in ((1., "one"), (2., "above-one")):
        yield Request(Case("mref-saturation", (1., 0., 0., 1.), (1., 0., 0., .5), gamma=2.), tag, ref)


def compare(request, actual, expected, rho, p, hl, hr, allowed_pu, maxima):
    a, fa = (expected[FIELDS.index(key)] for key in ("sound", "fa"))
    # Flux-level absolute roundoff, especially in the background normal pressure.
    cfl = expected[4]
    scales = dict(zip(FIELDS[:6], (rho*cfl, max(p, rho*cfl**2), max(p, rho*cfl**2),
                                   rho*cfl*max(hl, hr), cfl, a), strict=True))
    # Dynamic quantities are also compared on their own scale. One pressure ulp
    # propagated through dMp/d(delta p) is accounted for independently.
    eps_p = D(3) * D(2)**-53 * p
    allowed_mp = eps_p * D.from_float(request.kp) / (fa * rho * a**2)
    rho_mass_roundoff = allowed_mp * rho * a if expected[8] < 1 else D(0)
    for name, value, target in zip(FIELDS, actual, expected, strict=True):
        if not value.is_finite():
            raise ValueError(f"{request.label} {name}: nonfinite")
        scale = scales.get(name, max(D(1), abs(target)))
        absolute = D("8e-15") * scale
        if name == "mass":
            absolute += rho_mass_roundoff
        if name == "energy":
            absolute += rho_mass_roundoff * max(hl, hr)
        if name in {"mp", "pu", "p5_l_bias", "p5_r_bias", "face_mach", "mass_wide"}:
            absolute = (D("5e-12") * abs(target) + D("1e-68"))
            if name in {"mp", "face_mach", "mass_wide"} and expected[8] < 1:
                absolute += allowed_mp * (rho*a if name == "mass_wide" else 1)
            if name == "pu":
                absolute += allowed_pu
        if request.case.name.startswith("near-sonic-expansion") and name in {
            "face_mach", "mass_wide", "m4_l", "m4_r", "p5_l", "p5_r", "pu"
        }:
            # Tiny differences from the computed sonic branch amplify rounding
            # in acoustic speed. Retain a relative test even for vanishing flux.
            absolute = D("2e-6") * abs(target)
        ratio = abs(value-target) / absolute
        if ratio > 1:
            raise ValueError(f"{request.label} {name}: {value} vs {target}; error/tolerance {ratio:.4E}")
        maxima[name] = max(maxima.get(name, D(0)), ratio)
    if request.case.family and request.case.mach >= D("1e-4"):
        m = request.case.mach
        errors = [(0, m, allowed_mp*rho*a), (1, m*m, D(0)), (2, m*m, allowed_mp*rho*a*m),
                  (3, m, allowed_mp*rho*a*max(hl, hr)), (19, m*m, D(0))]
        for i, scale, pressure_roundoff in errors:
            error = abs(actual[i]-expected[i])
            if error > D("1e-7")*scale + pressure_roundoff:
                raise ValueError(f"{request.label} {FIELDS[i]} exceeds the dynamic-scale tolerance.")


def run(probe, output):
    cases = {req.label: req for req in requests()}
    inputs = "\n".join(req.line() for req in cases.values()) + "\n"
    child = subprocess.run([probe.resolve(), "ausm-plus-up"], input=inputs, text=True, capture_output=True,
                           timeout=12, check=True)
    if output is not None:
        output.mkdir(parents=True, exist_ok=True)
        (output / "points.in").write_text(inputs)
        (output / "points.csv").write_text(child.stdout)
    maxima = {}
    seen = set()
    seen_ausm = set()
    with ((output / "asymptotic.csv").open("w") if output is not None else io.StringIO()) as stream:
        writer = csv.writer(stream)
        writer.writerow(("family", "mach", "regime", "flux", "delta_mass_over_M", "delta_axial_over_M2",
                         "delta_radial_over_M2", "delta_energy_over_H0M", "delta_dynamic_energy_over_M3",
                         "pressure_delta_over_M2", "mp", "pu", "fa", "local_mach", "pressure_split_bias"))
        for label, method, *payload in csv.reader(child.stdout.splitlines()):
            request = cases[label]
            if method not in METHODS or (label, method) in seen:
                raise ValueError(f"Unexpected or duplicate record: {label} {method}")
            seen.add((label, method))
            if payload[0] == "rejected":
                if request.case.family or method == "ausm-plus-up":
                    raise ValueError(f"{label} {method}: {payload[1]}")
                continue
            actual = tuple(map(D, payload))
            expected, central, p_mid, rho, p, hl, hr, allowed_pu = reference(request)
            if method == "ausm-plus-up":
                compare(request, actual, expected, rho, p, hl, hr, allowed_pu, maxima)
                seen_ausm.add(label)
            if request.case.family and (method == "ausm-plus-up" or request.regime == "scaled"):
                m = request.case.mach
                dm, dx, dr, de = (a-b for a, b in zip(actual[:4], central, strict=True))
                h0 = 1/(D.from_float(request.case.gamma)-1)
                extras = ("",) * 6
                if method == "ausm-plus-up":
                    # Normalize pressure relative to the background, and retain
                    # individual correction and split terms before cancellation.
                    extras = ((actual[19]-p_mid)/m**2, actual[15], actual[16], actual[10],
                              actual[8].sqrt(), actual[20]+actual[21])
                elif method == "slau2":
                    extras = ((actual[-1]-p_mid)/m**2, "", "", "", "", "")
                writer.writerow((request.case.family, m, request.regime, method, dm/m, dx/m**2, dr/m**2, de/(h0*m),
                                 (de-h0*dm)/m**3, *extras))
    if seen_ausm != cases.keys() or seen != {(label, method) for label in cases for method in METHODS}:
        raise ValueError("Incomplete five-flux comparison.")
    print(f"{len(seen_ausm)} AUSM+-up pairs matched a {len(FIELDS)}-entry, 80-digit Decimal oracle.")
    for name, ratio in maxima.items():
        print(f"{name},{ratio:.4E}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("probe", type=Path)
    parser.add_argument("output", nargs="?", type=Path)
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 80
        run(args.probe, args.output)
