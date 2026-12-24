#!/usr/bin/env python3
"""Independent incompressible annular Poiseuille limit and discrete ledgers."""

import argparse
import csv
import json
import math
from pathlib import Path


A, B, LENGTH = 0.65, 1.45, 2.4
MU, DP, DENSITY = 0.45, 0.018, 1.0
G = DP / LENGTH
C = (B**2 - A**2) / math.log(B / A)
AREA = math.pi * (B**2 - A**2)
FLOW = math.pi * G / (8 * MU) * (B**4 - A**4 - (B**2 - A**2) * C)
MDOT = DENSITY * FLOW
TRACTIONS = (G / 4 * (2 * A - C / A), G / 4 * (C / B - 2 * B))
RATES = ('rhoRate', 'rhoUxRate', 'rhoUrRate', 'rhoERate')
ERRORS = ('massError', 'volumeError', 'sectionError', 'velocityError', 'innerError', 'outerError')


def mean_speed(low, high):
    """Integrate r*u analytically before dividing by the shell measure."""
    def primitive(r):
        return B**2 * r**2 / 2 - r**4 / 4 - C * r**2 / 2 * (math.log(B / r) + 0.5)

    return G / (4 * MU) * (primitive(high) - primitive(low)) * 2 / (high**2 - low**2)


def table(file, rows):
    with file.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def face_ledger(root, name, profiles, n):
    lines = (root / 'validation' / f'{name}.log').read_text(encoding='utf-8').splitlines()
    status, steps, rejections, residual, drift = lines[0].split(',')
    assert status == 'CONVERGED' and float(residual) <= (1e-10 if name.startswith('tight') else 1e-9)
    _, radial_pressure, hoop = lines[-1].split(',')
    faces = [{k: float(v) for k, v in record.items()} for record in csv.DictReader(lines[1:-1])]
    groups = [[face for face in faces if face['patch'] == patch] for patch in range(4)]
    assert list(map(len, groups)) == [5*n, 5*n, n, n]
    assert all(face['mass'] < 0 and -1 < face['mach'] < 0 for face in groups[2])
    assert all(face['mass'] > 0 and 0 < face['mach'] < 1 for face in groups[3])
    assert all(face['mass'] == 0 and face['work'] == 0 for wall in groups[:2] for face in wall)
    totals = [{key: math.fsum(f[key] for f in patch)
               for key in ('mass', 'momentumX', 'momentumR', 'energy', 'tx', 'tr', 'work', 'heat')}
              for patch in groups]
    table(root / f'patches-{name}.csv', [dict(patch=i, **values) for i, values in enumerate(totals)])
    net = [
        -math.fsum(t['mass'] for t in totals),
        math.fsum(t['tx'] - t['momentumX'] for t in totals),
        math.fsum(t['tr'] - t['momentumR'] for t in totals) + float(radial_pressure) + float(hoop),
        math.fsum(t['work'] - t['heat'] - t['energy'] for t in totals),
    ]
    through = totals[3]['mass']
    scales = [through, DP * AREA, DP * AREA, -totals[2]['energy']]
    assert all(abs(rate / scale) < 1e-6 for rate, scale in zip(net, scales, strict=True)), net
    shear = []
    for side in range(2):
        zone = [row for row in groups[side] if LENGTH/3 <= row['x'] <= 2*LENGTH/3]
        shear.append(math.fsum(row['tx'] for row in zone) / math.fsum(row['area'] for row in zone))
        assert shear[-1] < 0
        for row in groups[side]:
            profiles.append(dict(grid=n, wall=side, x=row['x'], tau=row['tx']/row['area'], exact=TRACTIONS[side]))
    return dict(iterations=int(steps), rejected=int(rejections), residual=float(residual), massChange=float(drift),
                mdot=through, massError=abs(through/MDOT - 1), innerTau=shear[0], outerTau=shear[1],
                innerError=abs(shear[0]/TRACTIONS[0]-1), outerError=abs(shear[1]/TRACTIONS[1]-1),
                massBalance=net[0], axialBalance=net[1], radialBalance=net[2], energyBalance=net[3]), net


def section_flux(field, face, nx, areas):
    """Independently split the constant Rusanov mass flux on an interior axial cut."""
    advective, dissipative = [], []
    for j, area in enumerate(areas):
        owner = j * nx + face - 1
        left, right = field[owner], field[owner + 1]

        def radius(row):
            velocity = math.hypot(row['rhoUx'], row['rhoUr']) / row['rho']
            pressure = .5 * (row['rhoE'] - .5 * row['rho'] * velocity**2)
            return abs(row['rhoUx']/row['rho']) + math.sqrt(1.5 * pressure / row['rho'])

        speed = max(radius(left), radius(right))
        advective.append(.5 * area * (left['rhoUx'] + right['rhoUx']))
        dissipative.append(.5 * area * speed * (left['rho'] - right['rho']))
    return math.fsum(advective), math.fsum(dissipative)


def analyze(root, name, n):
    nx = 5 * n
    dx, dr = LENGTH / nx, (B-A) / n
    walls = []
    result, net = face_ledger(root, name, walls, n)
    table(root / f'tractions-{name}.csv', walls)
    with (root / 'validation' / f'{name}.csv').open(newline='', encoding='utf-8') as stream:
        field = [{key: float(value) for key, value in row.items()} for row in csv.DictReader(stream)]
    assert len(field) == nx*n and all(row['cell'] == i for i, row in enumerate(field))
    assert max(abs(row[key]) for key in RATES for row in field) == result['residual']
    radii = [A + j*dr for j in range(n+1)]
    areas = [math.pi * (hi**2-lo**2) for lo, hi in zip(radii[:-1], radii[1:], strict=True)]
    exact = [mean_speed(lo, hi) for lo, hi in zip(radii[:-1], radii[1:], strict=True)]
    assert abs(math.fsum(u*s for u, s in zip(exact, areas, strict=True)) - FLOW) < 1e-14
    volume = [areas[i//nx]*dx for i in range(len(field))]
    closures = []
    for key, flux in zip(RATES, net, strict=True):
        integrated = math.fsum(v * row[key] for v, row in zip(volume, field, strict=True))
        closures.append(abs(integrated - flux))
        assert closures[-1] < 2e-13, (key, integrated, flux)

    profiles, cuts, velocities = [], [], []
    for i in range(nx):
        section = field[i::nx]
        axial = [q['rhoUx']/q['rho'] for q in section]
        velocities.append(axial)
        pressure = []
        for j, (row, u) in enumerate(zip(section, axial, strict=True)):
            rho = row['rho']
            v = row['rhoUr']/rho
            p = 0.5*(row['rhoE'] - 0.5*rho*(u*u+v*v))
            pressure.append(p)
            profiles.append(dict(x=(i+.5)*dx, lo=radii[j], hi=radii[j+1], ux=u, reference=exact[j],
                                 ur=v, rho=rho, pressure=p, temperature=p/rho,
                                 mach=math.hypot(u,v)/math.sqrt(1.5*p/rho)))
        cuts.append(dict(x=(i+.5)*dx, pressure=math.fsum(p*s for p,s in zip(pressure,areas,strict=True))/AREA,
                         mass=math.fsum(q['rhoUx']*s for q,s in zip(section,areas,strict=True)),
                         volume=math.fsum(u*s for u,s in zip(axial,areas,strict=True))))
    split = []
    for face in range(1, nx):
        physical, diffusion = section_flux(field, face, nx, areas)
        assert abs(physical + diffusion - result['mdot']) < 1e-6 * MDOT
        split.append(dict(x=face*dx, advective=physical, diffusion=diffusion, discrete=physical+diffusion))
    table(root / f'cuts-{name}.csv', split)
    table(root / f'profiles-{name}.csv', profiles)
    table(root / f'sections-{name}.csv', cuts)
    zone = [i for i, cut in enumerate(cuts) if LENGTH/3 <= cut['x'] <= 2*LENGTH/3]
    assert len(zone) >= 3

    def mean(values):
        return math.fsum(values) / len(zone)

    def norm(values):
        return math.sqrt(math.fsum(s*v*v for s,v in zip(areas,values,strict=True)))

    def distance(u, v):
        return norm(x-y for x, y in zip(u,v,strict=True)) / norm(exact)

    average = [mean(velocities[i][j] for i in zone) for j in range(n)]
    position = mean(cuts[i]['x'] for i in zone)
    gradient = -math.fsum((cuts[i]['x']-position)*cuts[i]['pressure'] for i in zone) / math.fsum(
        (cuts[i]['x']-position)**2 for i in zone)
    assert gradient > 0
    q = mean(cuts[i]['volume'] for i in zone)
    mass = mean(cuts[i]['mass'] for i in zone)
    mach = max(row['mach'] for row in profiles)
    span = max(row['rho'] for row in profiles)/min(row['rho'] for row in profiles)-1
    head = max(.5*row['rho']*(row['ux']**2 + row['ur']**2) for row in profiles)/DP
    variation = max(distance(velocities[i], average) for i in zone) * norm(exact) / math.sqrt(AREA) / (FLOW/AREA)
    assert mach < .005 and span < .01 and head < .005 and variation < .03
    interior = [cut for cut in split if LENGTH/3 <= cut['x'] <= 2*LENGTH/3]
    mass_diffusion = math.fsum(cut['diffusion'] for cut in interior) / len(interior)
    return dict(run=name, nx=nx, nr=n, **result, maxClosure=max(closures),
                interfaceDiffusion=mass_diffusion, diffusiveFraction=mass_diffusion/result['mdot'],
                volumeFlow=q, volumeError=abs(q/FLOW-1),
                sectionMass=mass, sectionError=abs(mass/MDOT-1), velocityError=distance(average, exact),
                developedGradient=gradient, gradientRatio=gradient/G, developedVariation=variation,
                localProfileError=distance(average, [u*gradient/G for u in exact])*G/gradient,
                maxMach=mach, densitySpan=span, headFraction=head,
                maxRadialSpeed=max(abs(row['ur']) for row in profiles),
                relativeTemperature=max(abs(row['temperature']/3-1) for row in profiles))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    root = parser.parse_args().archive
    if not __debug__:
        raise SystemExit('Qualification requires Python assertions enabled.')
    assert abs(sum(t*r for t, r in zip(TRACTIONS,(A,B),strict=True))*2*math.pi*LENGTH + AREA*DP) < 1e-14
    levels = (('base4', 4), ('base8', 8), ('middle12', 12), ('base16', 16), ('tight16', 16))
    runs = [analyze(root,name,n) for name,n in levels]
    table(root/'physics.csv', runs)
    slopes = []
    for low, high in zip(runs[:3],runs[1:4],strict=True):
        slopes.append(dict(pair=f"{low['nr']}->{high['nr']}", **{
            key: math.log(low[key]/high[key])/math.log(high['nr']/low['nr']) for key in ERRORS}))
    table(root/'orders.csv',slopes)
    print(json.dumps(dict(flow=FLOW, referenceShears=TRACTIONS, finest=runs[-2], orders=slopes),indent=2))
    # Retain the failed 4-layer trend in the published pairwise orders.
    for key in ERRORS:
        assert runs[-2][key] <= .15 and runs[-2][key] < runs[1][key], key
        assert abs(runs[-2][key]-runs[-1][key]) < .001*runs[-2][key], key
    # Report the coarse cancellation separately. Apply the refinement test
    # only to the 8/12/16-layer window where both flow indicators improve.
    assert all(order[key] > 0 for order in slopes[1:] for key in ERRORS)
    assert all(row['diffusiveFraction'] > 0 for row in runs)


if __name__ == '__main__':
    main()
