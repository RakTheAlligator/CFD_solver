"""Exercise the file-based Euler application with isolated public fixtures."""

import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


EXE, REFERENCE, ROOT = sys.argv[1:]
ROOT = Path(ROOT)


def run(*args, expected=0):
    result = subprocess.run([str(x) for x in args], capture_output=True, text=True, timeout=8, check=False)
    assert result.returncode == expected, (args, result.returncode, result.stdout, result.stderr)
    return result


def options(data):
    return {(r['file'], r['key']): r for r in data['parameters']}


def expect_error(case, filename, transform, *messages):
    path = case / filename
    old = path.read_text(encoding='utf-8')
    try:
        path.write_text(transform(old), encoding='utf-8')
        error = run(EXE, '--case', case, '--dry-run', expected=1).stderr
        assert filename in error and all(message in error for message in messages), error
    finally:
        path.write_text(old, encoding='utf-8')


def read_json(path):
    return json.loads(path.read_text(encoding='utf-8'))


def run_directory(root):
    return next((root / 'runs').iterdir())


def setup(directory):
    transient, steady = directory / 'transient', directory / 'steady'
    for fixture, target in (('eulerTubeTransient', transient), ('eulerTubeSteady', steady)):
        shutil.copytree(ROOT / 'cases' / fixture, target, ignore=shutil.ignore_patterns('results'))
    return transient, steady


def check_config(case, directory):
    catalogue = read_options('--list-options')
    choices = catalogue['system/fvSchemes', 'convection/flux']['choices']
    assert choices == [{'value': 'Rusanov', 'qualification': 'Reference'},
                       {'value': 'HLLC', 'qualification': 'Experimental'}]
    archive = directory / 'validated'
    data = json.loads(run(EXE, '--case', f'{case}/', '--dry-run', '--archive', archive, '--json').stdout)
    assert data == read_json(archive / 'configuration/resolvedConfig.json') and data['mesh'] is None
    assert data['case'] == case.name
    assert not (case / 'results').exists()
    assert (archive / 'configuration/input/system/fvSchemes').read_bytes() == (case / 'system/fvSchemes').read_bytes()
    resolved = options(data)
    assert resolved['system/fvSolution', 'timeIntegration/CFL']['value'] == .4
    assert resolved['system/fvSolution', 'timeIntegration/CFL']['modified']
    assert resolved['system/fvSolution', 'timeIntegration/maximumStepAttempts']['value'] == 20
    assert resolved['system/fvSolution', 'timeIntegration/maximumStepAttempts']['origin'] == 'default'
    assert not resolved['system/fvSolution', 'convergence/residualTolerance']['active']
    text = run(EXE, '--case', case, '--print-config', '--modified').stdout
    assert 'timeIntegration/CFL' in text and '0.4' in text and 'maximumStepAttempts' not in text
    html = directory / 'report.html'
    reporting = ROOT / 'tools/reporting/euler_case.py'
    run(sys.executable, reporting, 'report', archive, html)
    rendered = html.read_text(encoding='utf-8')
    for token in ('0.4', 'HLLC', 'Experimental', 'Inactive', 'input · modified', 'Reproducibility'):
        assert token in rendered, token
    assert '<script' not in rendered
    return archive


def read_options(*flags):
    return options(json.loads(run(EXE, *flags, '--json').stdout))


def check_errors(transient, steady):
    scheme = 'system/fvSchemes'
    solution = 'system/fvSolution'
    expect_error(transient, scheme, lambda s: s.replace('flux HLLC;', 'flux HLLC; flux Rusanov;'),
                 'Duplicate', 'convection/flux')
    expect_error(transient, scheme, lambda s: s.replace('fallback', 'fallbackk'), 'unknown', 'fallbackk')
    expect_error(transient, scheme, lambda s: s.replace('flux HLLC;', 'flux Rusanov;'), 'inactive', 'fallback')
    expect_error(steady, scheme, lambda s: s.replace('flux Rusanov;', 'flux HLLC;'), 'requires the Transient regime')
    expect_error(transient, scheme, lambda s: s.replace('AxisParity', 'Constant'), 'inactive', 'limiter')
    expect_error(steady, scheme, lambda s: s.replace('type None;', 'type None; bounds Vertex;'), 'inactive', 'bounds')
    expect_error(transient, solution, lambda s: s.replace('CFL 0.4;', 'CFL 2;'), 'CFL', "'2'", '(0, 1]')
    expect_error(transient, solution, lambda s: s.replace('CFL 0.4;', 'CFL nan;'), 'finite', 'nan')
    expect_error(transient, solution, lambda s: s.replace('CFL 0.4;', 'CFL 0.4'), "';'", 'CFL')
    expect_error(transient, solution, lambda s: s.replace('CFL 0.4;', 'CFL [0 0 0 0 0 0 0] 0.4;'), 'CFL', 'Expected a value')
    expect_error(transient, solution, lambda s: s.replace('finalTime 0.0002;', ''), 'finalTime', 'missing')
    expect_error(transient, 'constant/boundaryConditions', lambda s: s.replace('wall { type SlipWall; }', ''),
                 'boundaries/wall/type', 'missing')
    expect_error(transient, 'constant/boundaryConditions', lambda s: s.replace('outlet { type Transmissive; }',
                 'outlet { type TotalConditionsInlet; totalTemperature 300; totalPressure 110000; directionX -2; directionR 0; }').replace('directionX -2', 'directionX 0'),
                 'directionX', 'nonzero')
    control = 'system/controlDict'
    expect_error(transient, control, lambda s: s.replace('type Uniform;', 'type Restart; file "missing.chk";'),
                 'initialization/file', 'existing regular file')
    missing = transient / 'constant/boundaryConditions'
    aside = missing.with_name('aside')
    missing.rename(aside)
    try:
        assert 'Unable to open input file' in run(EXE, '--case', transient, '--dry-run', expected=1).stderr
    finally:
        aside.rename(missing)


def set_control(case, path=None, mode='Uniform', pause=False):
    control = case / 'system/controlDict'
    old = control.read_text(encoding='utf-8')
    new = f'type {mode};' if path is None else f'type {mode}; file "{path}";'
    control.write_text(old.replace('type Uniform;', new).replace('finalCheckpoint true;',
                       f'finalCheckpoint true; stopAfter {int(pause)};'), encoding='utf-8')
    return old


def workflow(case, directory, name):
    output = directory / name
    run(EXE, '--case', case, '--output', output)
    completed = run_directory(output)
    completed_checkpoint = completed / 'checkpoints/final.chk'
    run(REFERENCE, name, completed_checkpoint)
    assert (completed / 'fields/final.vtu').is_file()
    assert (completed / 'convergence/balances.csv').is_file()
    assert (output / 'latest').is_symlink() == (name == 'steady')
    complete_status = 'CONVERGED' if name == 'steady' else 'COMPLETED'
    assert read_json(completed / 'metadata.json')['status'] == complete_status
    if name == 'steady':
        check_publication(case, output, completed)
    original = set_control(case, pause=True)
    try:
        paused_output = directory / (name + '_paused')
        run(EXE, '--case', case, '--output', paused_output)
        paused = run_directory(paused_output)
        assert read_json(paused / 'metadata.json')['status'] == 'PAUSED'
        assert not (paused_output / 'latest').exists()
    finally:
        (case / 'system/controlDict').write_text(original, encoding='utf-8')
    original = set_control(case, paused / 'checkpoints/final.chk', 'Restart')
    try:
        continuation = directory / (name + '_resumed')
        run(EXE, '--case', case, '--output', continuation)
        resumed = run_directory(continuation)
        assert (resumed / 'checkpoints/final.chk').read_bytes() == completed_checkpoint.read_bytes()
        assert (resumed / 'fields/final.vtu').read_bytes() == (completed / 'fields/final.vtu').read_bytes()
        solution = case / 'system/fvSolution'
        original_solution = solution.read_text(encoding='utf-8')
        solution.write_text(original_solution.replace('CFL 0.4;', 'CFL 0.35;').replace('CFL 0.5;', 'CFL 0.45;'), encoding='utf-8')
        try:
            assert 'incompatible numerical' in run(EXE, '--case', case, '--prepare', expected=1).stderr
            current = (case / 'system/controlDict').read_text(encoding='utf-8')
            (case / 'system/controlDict').write_text(current.replace('type Restart;', 'type InitializeFrom;'), encoding='utf-8')
            initialized = json.loads(run(EXE, '--case', case, '--prepare', '--json').stdout)
            assert initialized['mesh']['cells'] > 0 and initialized['warnings']
            if name == 'transient':
                initialization = directory / 'initialized'
                run(EXE, '--case', case, '--output', initialization)
                restarted = run_directory(initialization)
                header, first_sample, *_ = (restarted / 'convergence/residuals.csv').read_text(encoding='utf-8').splitlines()
                assert header.startswith('step,time,') and first_sample.startswith('0,0,0,')
                settings = options(read_json(restarted / 'configuration/resolvedConfig.json'))
                assert settings['system/fvSolution', 'timeIntegration/CFL']['value'] == .35
                assert read_json(restarted / 'metadata.json')['status'] == 'COMPLETED'
        finally:
            solution.write_text(original_solution, encoding='utf-8')
    finally:
        (case / 'system/controlDict').write_text(original, encoding='utf-8')
    return completed


def check_publication(case, output, completed):
    solution = case / 'system/fvSolution'
    original = solution.read_text(encoding='utf-8')
    try:
        solution.write_text(original.replace('maximumIterations 20;', 'maximumIterations 1;')
                            .replace('minimumIterations 2;', 'minimumIterations 1;'), encoding='utf-8')
        run(EXE, '--case', case, '--output', output, expected=2)
        incomplete = next(path for path in (output / 'runs').iterdir() if path != completed)
        assert read_json(incomplete / 'metadata.json')['status'] == 'MAX_ITERATIONS'
        assert (output / 'latest').resolve() == completed
        assert read_json(completed / 'metadata.json')['status'] == 'CONVERGED'
    finally:
        solution.write_text(original, encoding='utf-8')


def check_nondefault_limiter(source, directory):
    case = directory / 'nondefault_r3'
    shutil.copytree(source, case)
    schemes = case / 'system/fvSchemes'
    regularization = '0.123456789012345'
    schemes.write_text(schemes.read_text(encoding='utf-8').replace(
        'bounds Vertex;', f'bounds WLS; regularization {regularization};'), encoding='utf-8')
    boundaries = case / 'constant/boundaryConditions'
    boundaries.write_text(boundaries.read_text(encoding='utf-8').replace('pressure 101325;', 'pressure 103500;'),
                          encoding='utf-8')

    output = directory / 'nondefault_output'
    run(EXE, '--case', case, '--output', output)
    completed = run_directory(output)
    run(REFERENCE, 'transient-nondefault-r3', completed / 'checkpoints/final.chk')
    data = read_json(completed / 'configuration/resolvedConfig.json')
    resolved = options(data)
    catalogue = read_options('--list-options')
    for key, row in resolved.items():
        if row['origin'] == 'derived':
            assert key not in catalogue and not row['modified']
        else:
            assert row['default'] == catalogue[key]['default'], key
            assert row['choices'] == catalogue[key]['choices'], key
    fv = 'system/fvSchemes'
    reg = resolved[fv, 'convection/limiter/regularization']
    bounds = resolved[fv, 'convection/limiter/bounds']
    gradient = resolved[fv, 'convection/gradientMethod']
    assert reg['value'] == float(regularization) and reg['default'] == .5 and reg['modified']
    assert bounds['value'] == 'WLS' and bounds['default'] == 'Vertex' and bounds['modified']
    assert gradient['value'] == 'WeightedLeastSquares' and gradient['origin'] == 'derived'
    summary = (completed / 'summary.txt').read_text(encoding='utf-8')
    for row, value in ((reg, regularization), (bounds, 'WLS'), (gradient, 'WeightedLeastSquares')):
        line = next(line for line in summary.splitlines() if line.strip().startswith(row['key'] + ' '))
        assert value in line and row['origin'] in line
    assert f"Minimum quality  {data['mesh']['minimumQuality']}" in summary
    assert 'convergence/residualTolerance          Inactive' in summary
    html = directory / 'nondefault.html'
    reporter = ROOT / 'tools/reporting/euler_case.py'
    run(sys.executable, reporter, 'report', completed, html)
    document = html.read_text(encoding='utf-8')
    for cells in (
        f'convection/limiter/regularization</th><td>{regularization}</td><td>0.5</td><td></td><td>input · modified</td><td>Experimental',
        'convection/limiter/bounds</th><td>WLS</td><td>Vertex</td><td></td><td>input · modified</td><td>Experimental',
        'convection/gradientMethod</th><td>WeightedLeastSquares</td><td>—</td><td></td><td>derived',
        'convergence/residualTolerance</th><td>—</td><td>1e-07</td><td></td><td>none</td><td>Inactive',
        f"minimumQuality</th><td>{data['mesh']['minimumQuality']}</td>",
    ):
        assert cells in document, cells


def main():
    with tempfile.TemporaryDirectory(prefix='cfd-euler-case-') as name:
        directory = Path(name)
        transient, steady = setup(directory)
        archive = check_config(transient, directory)
        check_errors(transient, steady)
        mesh = transient / 'system/meshDict'
        original_mesh = mesh.read_text(encoding='utf-8')
        try:
            mesh.write_text(original_mesh.replace('type rectangle;', 'type backwardFacingStep;')
                            .replace('length 1.0;', 'upstreamLength 0.6; downstreamLength 0.8;')
                            .replace('height 0.5;', 'channelHeight 0.5; stepHeight 0.12;'), encoding='utf-8')
            stepped = json.loads(run(EXE, '--case', transient, '--prepare', '--json').stdout)
            assert stepped['mesh']['cells'] > 0
        finally:
            mesh.write_text(original_mesh, encoding='utf-8')
        completed = workflow(transient, directory, 'transient')
        steady_completed = workflow(steady, directory, 'steady')
        check_nondefault_limiter(transient, directory)
        reporter = ROOT / 'tools/reporting/euler_case.py'
        diff = run(sys.executable, reporter, 'compare', completed, steady_completed, '--all').stdout
        assert 'HLLC\tRusanov\tChanged' in diff
        assert '\tAdded' in diff and '\tRemoved' in diff and '\tIdentical' in diff
        assert 'mesh:cells\t—\t' in run(sys.executable, reporter, 'compare', archive, completed).stdout


if __name__ == '__main__':
    main()
