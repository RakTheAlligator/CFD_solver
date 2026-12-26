#!/usr/bin/env python3
"""Compare archived application runs with the projected annular conduction equilibrium."""

import argparse
import csv
import json
import math
import xml.etree.ElementTree as ET
from pathlib import Path


LEVELS = (8, 16, 32)
RATES = ('rhoRate', 'rhoUxRate', 'rhoUrRate', 'rhoERate')
RADIAL_WALLS = ('innerWall', 'outerWall')
INNER, OUTER, LENGTH = 0.65, 1.45, 1.2
GAMMA, CONDUCTIVITY, TEMPERATURE_JUMP = 1.5, 5, 0.06
HEAT = 2 * math.pi * LENGTH * CONDUCTIVITY * TEMPERATURE_JUMP / math.log(OUTER / INNER)


def csv_rows(file):
    with file.open(newline='', encoding='utf-8') as stream:
        return list(csv.DictReader(stream))


def maximum_rate(rows, component):
    return max(abs(float(row[component])) for row in rows)


def rest_diagnostics(root, side, profile):
    stem = root / 'validation' / f'rest-{side}-{profile}'
    cells = csv_rows(stem.with_suffix('.csv'))
    wall, = csv_rows(stem.with_suffix('.log'))
    assert [int(cell['cell']) for cell in cells] == list(range(side**2))
    maxima = {component: maximum_rate(cells, component) for component in RATES}
    euler = {component: maximum_rate(cells, 'euler' + component[0].upper() + component[1:]) for component in RATES}
    heat = {patch: float(wall[patch]) for patch in RADIAL_WALLS}
    assert float(wall['left']) == float(wall['right']) == 0
    assert float(wall['closure']) < 2e-13

    if profile == 'uniform':
        assert max(maxima.values()) < 1e-11 and max(euler.values()) < 1e-11
        assert max(map(abs, heat.values())) < 1e-10
    else:
        # Independently integrate the dissipative mass flux through each
        # internal radial face. The axial contributions vanish at rest.
        h = (OUTER - INNER) / side
        area_x = 2 * math.pi * LENGTH / side
        cuts = [0.0]
        for j in range(1, side):
            left, right = cells[(j - 1) * side], cells[j * side]
            wavespeed = math.sqrt(GAMMA * max(float(left['referenceT']), float(right['referenceT'])))
            density_jump = float(right['rho']) - float(left['rho'])
            cuts.append(-0.5 * wavespeed * density_jump * area_x * (INNER + j * h))
        cuts.append(0.0)
        for i, cell in enumerate(cells):
            j = i // side
            predicted = (cuts[j] - cuts[j + 1]) / float(cell['volume'])
            assert math.isclose(predicted, float(cell['rhoRate']), rel_tol=0, abs_tol=1e-11)
        assert euler['rhoUrRate'] < 1e-11 and euler['rhoERate'] < 1e-11

    return cells, {
        'profile': profile,
        'side': side,
        'referencePressure': float(wall['pressure']),
        **maxima,
        **{'euler' + key[0].upper() + key[1:]: value for key, value in euler.items()},
        'innerHeatW': heat['innerWall'],
        'outerHeatW': heat['outerWall'],
    }


def accepted_diagnostics(root, level, reference, status):
    directory, = (root / f'result-{level}' / 'runs').iterdir()
    metadata = json.loads((directory / 'metadata.json').read_text(encoding='utf-8'))
    assert metadata['status'] == status and metadata['physicalTime'] is None, metadata
    assert metadata['progressAxis'] == 'AcceptedStationaryIteration'
    convergence = directory / 'convergence'
    observations = csv_rows(convergence / 'residuals.csv')
    last = observations[-1]
    assert int(last['iteration']) == metadata['accepted']
    assert float(last['relativeMassDrift']) < 2e-13
    assert max(abs(float(row['closureError'])) for row in csv_rows(convergence / 'balances.csv')) < 2e-13
    rates = csv_rows(convergence / 'final-residual.csv')
    max_rate = float(last['maxVolumeRate'])
    assert max(maximum_rate(rates, name) for name in RATES) == max_rate

    fields = {
        array.attrib['Name']: [float(value) for value in array.text.split()]
        for array in ET.parse(directory / 'fields/final.vtu').findall('.//CellData/DataArray')
    }
    weights = [float(cell['volume']) for cell in reference]
    squared = [
        volume * (temperature - float(cell['referenceT']))**2
        for temperature, cell, volume in zip(fields['T'], reference, weights, strict=True)
    ]
    rms = math.sqrt(math.fsum(squared) / math.fsum(weights))
    mach = max(
        math.hypot(u, v) / math.sqrt(GAMMA * t)
        for u, v, t in zip(fields['Ux'], fields['Ur'], fields['T'], strict=True)
    )
    heat = {row['patch']: float(row['outwardHeatRate']) for row in csv_rows(convergence / 'wall-heat.csv')}
    net = math.fsum(heat.values())
    assert heat['left'] == heat['right'] == 0 and abs(net) < 1e-8
    assert heat['innerWall'] > 0 and heat['outerWall'] < 0

    return {
        'level': level,
        'cells': len(weights),
        'status': status,
        'accepted': metadata['accepted'],
        'rejected': metadata['rejected'],
        'maximumVolumeRate': max_rate,
        'temperatureRmsK': rms,
        'relativeTemperatureRms': rms / TEMPERATURE_JUMP,
        'innerHeatW': heat['innerWall'],
        'outerHeatW': heat['outerWall'],
        'innerHeatRelativeError': abs(heat['innerWall'] / HEAT - 1),
        'outerHeatRelativeError': abs(heat['outerWall'] / HEAT + 1),
        'netHeatW': net,
        'maximumMach': mach,
    }


def write_table(destination, rows):
    with destination.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    root = parser.parse_args().archive
    equilibria, solutions = [], []
    for side in LEVELS:
        _, uniform = rest_diagnostics(root, side, 'uniform')
        reference, logarithmic = rest_diagnostics(root, side, 'logarithmic')
        equilibria.extend((uniform, logarithmic))
        solution = accepted_diagnostics(root, str(side), reference, 'CONVERGED')
        assert solution['maximumVolumeRate'] <= 1e-10
        solutions.append(solution)

    tight = accepted_diagnostics(root, '32-check', reference, 'CONVERGED')
    failed = accepted_diagnostics(root, '32-tight', reference, 'FAILED')
    fine = solutions[-1]
    assert tight['maximumVolumeRate'] <= 2e-11
    assert 1e-12 < failed['maximumVolumeRate'] < fine['maximumVolumeRate']
    accuracy = ('relativeTemperatureRms', 'innerHeatRelativeError', 'outerHeatRelativeError', 'maximumMach')
    orders = []
    for coarse, refined in zip(solutions[:-1], solutions[1:], strict=True):
        orders.append({
            'pair': coarse['level'] + '->' + refined['level'],
            **{key: math.log2(coarse[key] / refined[key]) for key in accuracy},
        })
    for trial in (tight, failed):
        for key in accuracy:
            assert abs(trial[key] - fine[key]) <= 0.01 * fine[key], (key, trial, fine)

    write_table(root / 'equilibrium.csv', equilibria)
    write_table(root / 'conduction.csv', [*solutions, tight, failed])
    write_table(root / 'orders.csv', orders)
    print(f'Analytical outward heat rate at inner wall = {HEAT:.16g} W')
    for table in (solutions, equilibria, orders):
        print(json.dumps(table, indent=2))


if __name__ == '__main__':
    main()
