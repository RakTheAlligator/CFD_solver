#!/usr/bin/env python3
"""Verify the bounded, source-free stationary annulus through the public entry point."""

import csv
import json
import math
import shutil
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path


FIELDS = ('rho', 'rhoUx', 'rhoUr', 'rhoE')
RATES = ('rhoRate', 'rhoUxRate', 'rhoUrRate', 'rhoERate')


def execute(exe, *args, status=0, timeout=8):
    result = subprocess.run([exe, *args], text=True, capture_output=True, timeout=timeout, check=False)
    assert result.returncode == status, (result.args, result.returncode, result.stdout, result.stderr)
    return result


def rows(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream))


def json_file(path):
    return json.loads(path.read_text(encoding='utf-8'))


def edit(case, relative, old, new):
    path = case / relative
    content = path.read_text(encoding='utf-8')
    assert content.count(old) == 1, (relative, old)
    path.write_text(content.replace(old, new), encoding='utf-8')


def compare_accepted(directory, reference, cells, status):
    """Match the accepted transaction, including all four rates in every cell."""
    expected_status, iterations, rejections, residual = reference.stderr.splitlines()[0].split(',')[:4]
    metadata = json_file(directory / 'metadata.json')
    assert metadata['status'] == status == expected_status, metadata
    assert metadata['accepted'] == int(iterations) and metadata['rejected'] == int(rejections)
    assert metadata['physicalTime'] is None and metadata['progressAxis'] == 'AcceptedStationaryIteration'
    assert metadata['pseudoTimeMethod'] == 'SteadyImplicitSparse' and metadata['checkpointFormat'] == 'None'
    assert not (directory / 'checkpoints').exists() and not (directory / 'solution.pvd').exists()

    convergence = directory / 'convergence'
    observations = rows(convergence / 'residuals.csv')
    assert observations[0]['iteration'] == '0' and float(observations[0]['maxVolumeRate']) > 1e-10
    assert observations[-1]['iteration'] == iterations
    assert float(observations[-1]['maxVolumeRate']) == float(residual)

    mesh = ET.parse(directory / 'fields/final.vtu')
    coordinates = [float(x) for x in mesh.find('.//Points/DataArray').text.split()]
    fields = {v.attrib['Name']: list(map(float, v.text.split())) for v in mesh.findall('.//CellData/DataArray')}
    rates = rows(convergence / 'final-residual.csv')
    expected = list(csv.DictReader(reference.stdout.splitlines()))
    assert len(rates) == len(expected) == cells
    for cell, (actual, row) in enumerate(zip(rates, expected, strict=True)):
        assert actual['iteration'] == iterations and int(actual['cell']) == int(row['cell']) == cell
        assert all(fields[name][cell] == float(row[name]) for name in FIELDS), cell
        assert all(float(actual[q]) == float(row[q]) for q in RATES), cell
    assert all(abs(float(s['closureError'])) < 2e-13 for s in rows(convergence / 'balances.csv'))
    assert max(abs(float(s[q])) for s in rates for q in RATES) == float(residual)
    return fields, observations, coordinates


def verify_run(directory, pilot, cap, status):
    reference = execute(pilot, 'physical-annulus', str(cap))
    fields, observations, coordinates = compare_accepted(directory, reference, 64, status)
    assert min(coordinates[1::3]) == .65 and max(coordinates[1::3]) == 1.45
    assert float(observations[-1]['relativeMassDrift']) < 2e-13
    convergence = directory / 'convergence'
    assert not (convergence / 'boundary-fluxes.csv').exists()
    return fields, {row['patch']: float(row['outwardHeatRate']) for row in rows(convergence / 'wall-heat.csv')}


def logarithmic_temperature(j, partitions):
    """Decode the exact conservative means at constant pressure via the harmonic mean of T."""
    lo, hi = (.65 + (1.45 - .65) * m / 8 for m in (j, j + 1))
    volume_weight = (hi * hi - lo * lo) / 2
    samples = []
    for k in range(partitions + 1):
        radius = lo + (hi - lo) * k / partitions
        temperature = 3 + .06 * math.log(radius / .65) / math.log(1.45 / .65)
        weight = 1 if k in (0, partitions) else (4 if k % 2 else 2)
        samples.append(weight * radius / temperature)
    integral = math.fsum(samples) * (hi - lo) / (3 * partitions)
    return volume_weight / integral, volume_weight


def physics(fields, heat):
    table = [logarithmic_temperature(j, 64) for j in range(8)]
    assert all(abs(ref[0] - logarithmic_temperature(j, 128)[0]) < 1e-12 for j, ref in enumerate(table))
    errors = [(val - table[i // 8][0]) ** 2 * table[i // 8][1] for i, val in enumerate(fields['T'])]
    rms_over_delta = math.sqrt(math.fsum(errors) / (8 * math.fsum(w for _, w in table))) / .06
    analytical_heat = 2 * math.pi * 1.2 * 5 * .06 / math.log(1.45 / .65)
    mach = max(math.hypot(x, y) / math.sqrt(1.5 * t)
               for x, y, t in zip(fields['Ux'], fields['Ur'], fields['T'], strict=True))
    assert rms_over_delta <= .08 and mach <= .002, (rms_over_delta, mach)
    assert heat['left'] == heat['right'] == 0
    assert heat['innerWall'] > 0 and heat['outerWall'] < 0
    assert all(abs(heat[patch] / analytical_heat - sign) <= .1
               for patch, sign in (('innerWall', 1), ('outerWall', -1)))
    assert abs(math.fsum(heat.values())) < 1e-8 * analytical_heat, heat
    print(json.dumps({'relativeTemperatureRms': rms_over_delta, 'maximumMach': mach,
                      'referenceWallHeatRate': analytical_heat, 'outwardWallHeatRates': heat}))


def run(app, pilot, source, root):
    prepared = json.loads(execute(app, '--case', source, '--prepare', '--json').stdout)
    settings = {entry['key']: entry['value'] for entry in prepared['parameters']}
    assert prepared['mesh']['cells'] == 64 and 'initialAssembly' not in prepared
    assert settings['solver/regime'] == 'SteadyImplicitSparse'
    assert settings['solver/stepSelection'] == 'GlobalImplicitPseudoTime'
    assert settings['viscous/physicalGradients'] == 'Affine'

    output = root / 'results'
    execute(app, '--case', source, '--output', output)
    accepted = (output / 'latest').resolve(strict=True)
    fields, heat = verify_run(accepted, pilot, 80, 'CONVERGED')
    physics(fields, heat)

    limited = shutil.copytree(source, root / 'limited')
    edit(limited, 'system/controlDict', 'writeFields true;', 'writeFields true; stopAfter 2;')
    execute(app, '--case', limited, '--output', output, status=2)
    unfinished, = (p for p in (output / 'runs').iterdir() if p != accepted)
    verify_run(unfinished, pilot, 2, 'ITERATION_LIMIT')
    assert (output / 'latest').resolve() == accepted

    invalid = (
        ('axis', 'system/meshDict', 'innerRadius 0.65', 'innerRadius 0', 'geometry/innerRadius'),
        ('no-opt-in', 'system/fvSolution', 'solver { regime SteadyImplicitSparse; }\n'
         'stationary { residualTolerance 1e-10; maximumIterations 80; }',
         'solver { regime Transient; }\ntimeIntegration { scheme SSP-RK2; finalTime 0.01; }', 'geometry/type'),
        ('restart', 'system/controlDict', 'type Uniform;', 'type Restart; file old.chk;', 'initialization/type'),
        ('field-import', 'system/controlDict', 'type Uniform;', 'type InitializeFrom; file old.chk;',
         'initialization/type'),
        ('checkpoint', 'system/controlDict', 'writeFields true;', 'writeFields true; finalCheckpoint true;',
         'output/finalCheckpoint'),
        ('nonzero-flow', '0/initialConditions', 'velocityX 0;', 'velocityX 0.01;', 'initialConditions'),
        ('adiabatic-radial', 'constant/boundaryConditions', 'thermal Isothermal; temperature 3;',
         'thermal Adiabatic;', 'stationary annulus'),
    )
    for label, relative, old, new, diagnostic in invalid:
        case = shutil.copytree(source, root / label)
        edit(case, relative, old, new)
        refused = root / f'refused-{label}'
        stderr = execute(app, '--case', case, '--output', refused, status=1).stderr
        assert diagnostic in stderr and not refused.exists(), stderr
        print(f'{label} rejected before results: {stderr.strip()}')


def main():
    app, pilot, source = map(Path, sys.argv[1:4])
    if len(sys.argv) > 4:
        archive = Path(sys.argv[4])
        archive.mkdir()
        run(app, pilot, source, archive)
    else:
        with tempfile.TemporaryDirectory() as directory:
            run(app, pilot, source, Path(directory))


if __name__ == '__main__':
    main()
