#!/usr/bin/env python3
"""Pressure annulus through the application with exact accepted-state pilot replay."""

import csv
import json
import math
import shutil
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

from SteadyViscousCaseTests import compare_accepted, edit, execute, rows


def compare_fluxes(root, pilot, layers):
    names = ('innerWall', 'outerWall', 'left', 'right')
    columns = ('mass', 'momentumX', 'momentumR', 'energy', 'tx', 'tr', 'work', 'heat')
    lines = pilot.stderr.splitlines()
    expected = list(csv.DictReader(lines[1:-1]))
    actual = rows(root / 'boundary-fluxes.csv')
    assert len(expected) == len(actual) == 12*layers
    for exported, sample in zip(actual, expected, strict=True):
        assert exported['patch'] == names[int(sample['patch'])] and exported['cell'] == sample['cell']
        assert all(float(exported[k]) == float(sample[k]) for k in columns)
    mdot = math.fsum(float(face['mass']) for face in actual if face['patch'] == 'right')
    assert 0.0040 < mdot < .0055 and abs(math.fsum(float(face['mass']) for face in actual)) < 5e-9
    for name in names[:2]:
        load = math.fsum(float(face['tx']) for face in actual if face['patch'] == name)
        assert load < 0
    # Integrate each conservative component again with exact shell volumes.
    # This includes the reported meridional source ledger in the radial row.
    ledger = rows(root / 'balances.csv')
    rates = rows(root / 'final-residual.csv')
    assert [entry['quantity'] for entry in ledger] == ['mass', 'axialMomentum', 'radialMomentum', 'energy']
    for entry, name in zip(ledger, ('rhoRate', 'rhoUxRate', 'rhoUrRate', 'rhoERate'), strict=True):
        def integrated(row):
            layer = int(row['cell']) // (5*layers)
            low = .65 + .8 * layer/layers
            high = .65 + .8 * (layer+1)/layers
            return float(row[name]) * math.pi * (high**2-low**2) * 2.4/(5*layers)

        measured = math.fsum(map(integrated, rates))
        assert abs(float(entry['integratedRate']) - measured) < 2e-13, entry
        assert abs(float(entry['boundaryAndSourceRate']) - measured) < 2e-13, entry
    return mdot


def replay(app, pilot, source, output, layers, archived=None):
    if archived:
        reference = SimpleNamespace(stdout=archived.with_suffix('.csv').read_text(encoding='utf-8'),
                                    stderr=archived.with_suffix('.log').read_text(encoding='utf-8'))
    else:
        reference = execute(pilot, 'pressure-annulus', str(layers), 'base', timeout=30)
    execute(app, '--case', source, '--output', output, timeout=30)
    accepted = (output / 'latest').resolve(strict=True)
    _, monitors, _ = compare_accepted(accepted, reference, 5*layers*layers, 'CONVERGED')
    assert 'relativeMassDrift' not in monitors[-1]
    change = float(monitors[-1]['relativeMassChange'])
    assert change == float(reference.stderr.splitlines()[0].split(',')[-1]) and change > 2e-13
    flow = compare_fluxes(accepted / 'convergence', reference, layers)
    print(f'{5*layers}x{layers}: exact status, field, full residual and boundary ledger, mdot={flow:.16g}')


def refusals(app, source, root):
    boundaries = 'constant/boundaryConditions'
    invalid = (
        ('orientation', boundaries, 'directionR 0;', 'directionR 0.1;', 'axial total inlet'),
        ('outlet', boundaries, 'type PressureOutlet; pressure 3;', 'type SupersonicOutlet;', 'stationary annulus'),
        ('mechanics', boundaries, 'mechanical Inlet;', 'mechanical Outlet;', 'incompatible'),
        ('reversed', boundaries, 'directionX 1;', 'directionX -1;', 'axial total inlet'),
        ('unpaired', boundaries, 'type PressureOutlet; pressure 3;', 'type SlipWall;', 'stationary annulus'),
        ('pressure', boundaries, 'pressure 3;', 'pressure 3.02;', 'static outlet'),
        ('wall', boundaries, 'thermal Isothermal; temperature 3; } }\n    outerWall', 'thermal Isothermal; temperature 4; } }\n    outerWall', 'radial walls'),
        ('seed', '0/initialConditions', 'velocityX 0.0009;', 'velocityX 0;', 'subsonic'),
        ('gradient', 'system/fvSchemes', 'ProjectedOwner', 'PolynomialMoments', 'stationary annulus'),
        ('resolution', 'system/meshDict', 'radialCells 8;', 'radialCells 4;', 'qualified'),
        ('import', 'system/controlDict', 'type Uniform;', 'type Restart; file old.chk;', 'initialization/type'),
        ('initialize', 'system/controlDict', 'type Uniform;', 'type InitializeFrom; file old.chk;', 'initialization/type'),
        ('checkpoint', 'system/controlDict', 'writeFields true;', 'writeFields true; finalCheckpoint true;',
         'output/finalCheckpoint'),
    )
    for name, file, old, new, diagnostic in invalid:
        bad = shutil.copytree(source, root / name)
        edit(bad, file, old, new)
        refused = root / ('refused-' + name)
        error = execute(app, '--case', bad, '--output', refused, status=1).stderr
        assert diagnostic in error and not refused.exists(), error
        print(name, error.strip())


def run(app, pilot, source, directory, evidence=None):
    prepared = json.loads(execute(app, '--case', source, '--prepare', '--json').stdout)
    choices = {item['key']: item['value'] for item in prepared['parameters']}
    assert choices['viscous/wallNormalGradient'] == 'ProjectedOwner'
    assert choices['boundaries/left/type'] == 'TotalConditionsInlet'
    assert choices['boundaries/right/type'] == 'PressureOutlet'
    assert choices['checkpoint/format'] == 'None'
    assert choices['boundaries/left/totalPressure'] == 3.018 and choices['boundaries/right/pressure'] == 3
    assert prepared['mesh']['cells'] == 320 and 'initialAssembly' not in prepared
    refusals(app, source, directory)
    if evidence is None:
        replay(app, pilot, source, directory/'results', 8)
        return
    for n, label in ((8,'base8'), (12,'middle12'), (16,'base16'), (16,'tight16')):
        case = shutil.copytree(source, directory / f'case-{label}')
        edit(case, 'system/meshDict', 'axialCells 40; radialCells 8;', f'axialCells {5*n}; radialCells {n};')
        if label == 'tight16':
            edit(case, 'system/fvSolution', 'residualTolerance 1e-9;', 'residualTolerance 1e-10;')
        replay(app, pilot, case, directory / label, n, evidence / 'validation' / label)


def main():
    app, pilot, source = map(Path, sys.argv[1:4])
    if len(sys.argv) == 6:
        destination, evidence = map(Path, sys.argv[4:])
        destination.mkdir()
        run(app, pilot, source, destination, evidence)
    else:
        with tempfile.TemporaryDirectory() as root:
            run(app, pilot, source, Path(root))


if __name__ == '__main__':
    main()
