"""Exercise the file-based Euler application with isolated public fixtures."""

import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


EXE, REFERENCE, ROOT, SUITE = sys.argv[1:]
ROOT = Path(ROOT)
FLUX_CASES = {
    'hlle': ('hlle-forward', 'hlle-sod', 'hllc-hlle', 'hlle-steady'),
    'slau2': ('slau2-forward', 'slau2-sod', 'slau2-double', 'slau2-steady', 'slau2-shock'),
    'ausm_plus_up': ('ausm-forward', 'ausm-sod', 'ausm-steady', 'ausm-shock'),
}


def run(*args, expected=0):
    result = subprocess.run([str(x) for x in args], capture_output=True, text=True, timeout=8, check=False)
    assert result.returncode == expected, (args, result.returncode, result.stdout, result.stderr)
    return result


def options(data):
    return {(r['file'], r['key']): r for r in data['parameters']}


def expect_error(case, filename, transform, *messages, diagnostic_file=None):
    path = case / filename
    old = path.read_text(encoding='utf-8')
    try:
        path.write_text(transform(old), encoding='utf-8')
        error = run(EXE, '--case', case, '--dry-run', expected=1).stderr
        assert (diagnostic_file or filename) in error and all(message in error for message in messages), error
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
                       {'value': 'HLLC', 'qualification': 'Experimental'},
                       {'value': 'HLLE', 'qualification': 'Experimental'},
                       {'value': 'SLAU2', 'qualification': 'Experimental'},
                       {'value': 'AUSMPlusUp', 'qualification': 'Experimental'}]
    fallback = catalogue['system/fvSchemes', 'convection/fallback']
    assert [choice['value'] for choice in fallback['choices']] == ['Reject', 'Rusanov', 'HLLE']
    mach = catalogue['system/fvSchemes', 'convection/referenceMach']
    assert mach['required'] and mach['default'] is None and mach['qualification'] == 'Experimental'
    assert 'AUSMPlusUp flux' in mach['activeWhen']
    listing = run(EXE, '--list-options').stdout
    assert all(token in listing for token in ('SLAU2', 'AUSMPlusUp', 'convection/referenceMach'))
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
    assert not resolved['system/fvSchemes', 'convection/referenceMach']['active']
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
    expect_error(transient, scheme, lambda s: s.replace('AxisParity', 'Constant'), 'inactive', 'limiter')
    expect_error(steady, scheme, lambda s: s.replace('type None;', 'type None; bounds Vertex;'), 'inactive', 'bounds')
    expect_error(transient, solution, lambda s: s.replace('CFL 0.4;', 'CFL 2;'), 'CFL', "'2'", '(0, 1]')
    expect_error(transient, solution, lambda s: s.replace('CFL 0.4;', 'CFL nan;'), 'finite', 'nan')
    expect_error(transient, solution, lambda s: s.replace('CFL 0.4;', 'CFL 0.4'), "';'", 'CFL')
    expect_error(transient, solution, lambda s: s.replace('CFL 0.4;', 'CFL [0 0 0 0 0 0 0] 0.4;'), 'CFL', 'Expected a value')
    expect_error(transient, solution, lambda s: s.replace('finalTime 0.0002;', ''), 'finalTime', 'missing')
    for block, expected in (
            ('type None; coefficient .5;', ('inactive', 'coefficient')),
            ('type ImplicitJacobi;', ('coefficient', 'missing')),
            ('type ImplicitJacobi; coefficient 1.01;', ('coefficient', '[0, 1]')),
            ('type ImplicitJacobi; coefficient nan;', ('coefficient', 'finite')),
            ('type ImplicitJacobi; coefficient .5; sweeps 3;', ('sweeps', '2 or 4'))):
        expect_error(steady, solution, lambda s, entry=block: s + f'\nresidualSmoothing {{ {entry} }}\n', *expected)
    expect_error(transient, solution, lambda s: s + '\nresidualSmoothing { type ImplicitJacobi; coefficient .5; }\n',
                 'inactive', 'Steady regime')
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


def check_irs(source, directory):
    case = directory / 'irs'
    shutil.copytree(source, case)
    file = 'system/fvSolution'
    solution = case / file
    original = solution.read_text(encoding='utf-8').replace('maximumIterations 20;', 'maximumIterations 6;')
    block = '\nresidualSmoothing { type ImplicitJacobi; coefficient 0.17; sweeps 2; }\n'
    solution.write_text(original, encoding='utf-8')
    bc = case / 'constant/boundaryConditions'
    bc.write_text(bc.read_text(encoding='utf-8').replace('pressure 101325;', 'pressure 102000;'), encoding='utf-8')
    default = read_options('--case', case, '--dry-run')
    assert default[file, 'residualSmoothing/type']['value'] == 'None'
    assert not default[file, 'residualSmoothing/coefficient']['active']
    out_off = directory / 'irs_off'
    run(EXE, '--case', case, '--output', out_off, expected=2)
    solution.write_text(original + block, encoding='utf-8')
    prepared = json.loads(run(EXE, '--case', case, '--prepare', '--json').stdout)
    assert prepared['mesh']['cells'] > 0 and options(prepared)[file, 'residualSmoothing/coefficient']['value'] == .17
    assert any('ImplicitJacobi is experimental' in warning for warning in prepared['warnings'])
    control = case / 'system/controlDict'
    control.write_text(control.read_text(encoding='utf-8') + '\nmonitoring { timings true; }\n', encoding='utf-8')
    out_on = directory / 'irs_on'
    run(EXE, '--case', case, '--output', out_on, expected=2)
    full = run_directory(out_on)
    assert (full / 'fields/final.vtu').read_bytes() != (run_directory(out_off) / 'fields/final.vtu').read_bytes()
    rows = options(read_json(full / 'configuration/resolvedConfig.json'))
    catalogue = read_options('--list-options')
    assert {'value': 'ImplicitJacobi', 'qualification': 'Experimental'} in catalogue[file, 'residualSmoothing/type']['choices']
    for key, value in (('type', 'ImplicitJacobi'), ('coefficient', .17), ('sweeps', 2)):
        row = rows[file, f'residualSmoothing/{key}']
        assert row['value'] == value and row['origin'] == 'input' and row['qualification'] == 'Experimental'
    header, values = (full / 'performance/timings.csv').read_text(encoding='utf-8').splitlines()
    timings = dict(zip(header.split(','), values.split(','), strict=True))
    assert float(timings['residual_smoothing_seconds']) > 0
    summary = (full / 'summary.txt').read_text(encoding='utf-8')
    html = directory / 'irs.html'
    reporter = ROOT / 'tools/reporting/euler_case.py'
    run(sys.executable, reporter, 'report', full, html)
    for document in (summary, html.read_text(encoding='utf-8')):
        assert all(text in document for text in ('ImplicitJacobi', '0.17', 'Experimental', 'Stability and acceleration'))
    difference = run(sys.executable, reporter, 'compare', run_directory(out_off), full).stdout
    assert 'None\tImplicitJacobi\tChanged' in difference

    base_control = set_control(case, pause=True)
    partial = directory / 'irs_paused'
    run(EXE, '--case', case, '--output', partial)
    control.write_text(base_control, encoding='utf-8')
    set_control(case, run_directory(partial) / 'checkpoints/final.chk', 'Restart')
    resumed = directory / 'irs_resumed'
    run(EXE, '--case', case, '--output', resumed, expected=2)
    assert (run_directory(resumed) / 'checkpoints/final.chk').read_bytes() == (full / 'checkpoints/final.chk').read_bytes()


def check_scalar_lusgs(source, directory):
    case = directory / 'scalar'
    shutil.copytree(source, case)
    file = 'system/fvSolution'
    solution = case / file
    original = solution.read_text(encoding='utf-8')
    default = read_options('--case', case, '--dry-run')
    assert default[file, 'pseudoTime/method']['value'] == 'ForwardEulerLocal'
    expect_error(case, file, lambda s: s.replace('CFL 0.5;', 'CFL 2;'), 'pseudoTime/CFL', '(0, 1]')
    solution.write_text(original.replace('CFL 0.5;', 'method ScalarLUSGS; CFL 2;'), encoding='utf-8')
    expect_error(case, file, lambda s: s.replace('CFL 2;', 'CFL 65;'), 'pseudoTime/CFL', '(0, 64]')
    expect_error(case, file, lambda s: s + '\nresidualSmoothing { type ImplicitJacobi; coefficient 0; }',
                 'residualSmoothing/type', 'ScalarLUSGS requires None')
    catalogue = read_options('--list-options')
    assert {'value': 'ScalarLUSGS', 'qualification': 'Experimental'} in catalogue[file, 'pseudoTime/method']['choices']
    control = case / 'system/controlDict'
    control.write_text(control.read_text(encoding='utf-8') + '\nmonitoring { timings true; }\n', encoding='utf-8')
    paused_control = set_control(case, pause=True)
    partial = directory / 'scalar_partial'
    console = run(EXE, '--case', case, '--output', partial).stdout
    prior = run_directory(partial)
    rows = options(read_json(prior / 'configuration/resolvedConfig.json'))
    assert rows[file, 'pseudoTime/CFL']['value'] == 2
    assert rows[file, 'pseudoTime/method']['value'] == 'ScalarLUSGS'
    assert rows[file, 'pseudoTime/method']['qualification'] == 'Experimental'
    assert rows[file, 'solver/stepSelection']['value'] == 'ImplicitLocalPseudoTime'
    metadata = read_json(prior / 'metadata.json')
    assert metadata['status'] == 'PAUSED' and metadata['accepted'] == 1
    assert metadata['pseudoTimeMethod'] == 'ScalarLUSGS' and metadata['pseudoTimeQualification'] == 'Experimental'
    assert metadata['spatialAssemblies'] == 2 and metadata['failedDirections'] == 0
    assert 'lusgs_forward_seconds' in (prior / 'performance/timings.csv').read_text(encoding='utf-8')
    html = directory / 'scalar.html'
    run(sys.executable, ROOT / 'tools/reporting/euler_case.py', 'report', prior, html)
    for document in (console, (prior / 'summary.txt').read_text(encoding='utf-8'), html.read_text(encoding='utf-8')):
        assert 'ScalarLUSGS is experimental' in document and 'ImplicitLocalPseudoTime' in document

    checkpoint = prior / 'checkpoints/final.chk'
    control.write_text(paused_control, encoding='utf-8')
    full = directory / 'scalar_full'
    run(EXE, '--case', case, '--output', full)
    set_control(case, checkpoint, 'Restart')
    resumed = directory / 'scalar_resumed'
    run(EXE, '--case', case, '--output', resumed)
    assert (run_directory(resumed) / 'checkpoints/final.chk').read_bytes() == (
        run_directory(full) / 'checkpoints/final.chk').read_bytes()
    solution.write_text(original, encoding='utf-8')
    assert 'incompatible solver kind' in run(EXE, '--case', case, '--prepare', expected=1).stderr
    control.write_text(paused_control, encoding='utf-8')
    set_control(case, checkpoint, 'InitializeFrom')
    run(EXE, '--case', case, '--prepare')



def check_steady_hllc(source, directory, rusanov):
    case = directory / 'hllc_steady'
    shutil.copytree(source, case)
    file = 'system/fvSchemes'
    scheme = case / file
    solution = case / 'system/fvSolution'
    scheme_text = scheme.read_text(encoding='utf-8')
    solution_text = solution.read_text(encoding='utf-8')

    def use_hllc(text):
        return text.replace('flux Rusanov;', 'flux HLLC;')

    try:
        solution.write_text(solution_text.replace('CFL 0.5;', 'method ScalarLUSGS; CFL 0.5;'), encoding='utf-8')
        expect_error(case, file, use_hllc, 'stationary HLLC requires ForwardEulerLocal')
        solution.write_text(solution_text + '\nresidualSmoothing { type ImplicitJacobi; coefficient 0.1; }',
                            encoding='utf-8')
        expect_error(case, file, use_hllc, 'stationary HLLC requires residualSmoothing/type None')
    finally:
        solution.write_text(solution_text, encoding='utf-8')

    scheme.write_text(use_hllc(scheme_text), encoding='utf-8')
    strict = directory / 'hllc_strict'
    console = run(EXE, '--case', case, '--output', strict).stdout
    strict_run = run_directory(strict)
    resolved = options(read_json(strict_run / 'configuration/resolvedConfig.json'))
    assert resolved[file, 'convection/flux']['value'] == 'HLLC'
    assert resolved[file, 'convection/flux']['qualification'] == 'Experimental'
    assert resolved[file, 'convection/fallback']['value'] == 'Reject'
    assert resolved[file, 'convection/fallback']['origin'] == 'default'
    scheme.write_text(use_hllc(scheme_text).replace('flux HLLC;', 'flux HLLC; fallback Rusanov;'), encoding='utf-8')
    fallback = directory / 'hllc_fallback'
    run(EXE, '--case', case, '--output', fallback)
    fallback_run = run_directory(fallback)
    resolved = options(read_json(fallback_run / 'configuration/resolvedConfig.json'))
    assert resolved[file, 'convection/fallback']['value'] == 'Rusanov'
    assert resolved[file, 'convection/fallback']['origin'] == 'input'
    assert (strict_run / 'fields/final.vtu').read_bytes() == (fallback_run / 'fields/final.vtu').read_bytes()
    assert (strict_run / 'convergence/residuals.csv').read_bytes() == (
        fallback_run / 'convergence/residuals.csv').read_bytes()
    for path, policy in ((strict_run, 'Reject'), (fallback_run, 'Rusanov')):
        metadata = read_json(path / 'metadata.json')
        assert metadata['status'] == 'CONVERGED' and metadata['fluxQualification'] == 'Experimental'
        assert metadata['flux'] == 'HLLC' and metadata['hllcFallbackPolicy'] == policy
        assert metadata['hllcEvaluations'] == metadata['hllcSuccessful'] > 0
        assert metadata['hllcFallbacks'] == metadata['hllcModelRejections'] == metadata['rejected'] == 0
        assert metadata['spatialAssemblies'] == metadata['accepted'] + 1
    html = directory / 'hllc_steady.html'
    run(sys.executable, ROOT / 'tools/reporting/euler_case.py', 'report', fallback_run, html)
    for document in (console, (fallback_run / 'summary.txt').read_text(encoding='utf-8'),
                     html.read_text(encoding='utf-8')):
        assert 'Stationary HLLC is experimental' in document and 'ForwardEulerLocal' in document
    assert 'hllcFallbackPolicy</th><td>Rusanov</td>' in html.read_text(encoding='utf-8')

    control = case / 'system/controlDict'
    base_control = set_control(case, pause=True)
    split = directory / 'hllc_split'
    run(EXE, '--case', case, '--output', split)
    partial = run_directory(split)
    assert read_json(partial / 'metadata.json')['status'] == 'PAUSED'
    checkpoint = partial / 'checkpoints/final.chk'
    control.write_text(base_control, encoding='utf-8')
    set_control(case, checkpoint, 'Restart')
    resumed = directory / 'hllc_resumed'
    run(EXE, '--case', case, '--output', resumed)
    assert (run_directory(resumed) / 'checkpoints/final.chk').read_bytes() == (
        fallback_run / 'checkpoints/final.chk').read_bytes()

    for settings in (use_hllc(scheme_text), scheme_text):
        scheme.write_text(settings, encoding='utf-8')
        assert 'incompatible numerical' in run(EXE, '--case', case, '--prepare', expected=1).stderr
    control.write_text(base_control, encoding='utf-8')
    set_control(case, checkpoint, 'InitializeFrom')
    run(EXE, '--case', case, '--prepare')
    scheme.write_text(use_hllc(scheme_text), encoding='utf-8')
    control.write_text(base_control, encoding='utf-8')
    set_control(case, rusanov / 'checkpoints/final.chk', 'InitializeFrom')
    run(EXE, '--case', case, '--prepare')


def check_flux_rejections(transient, steady):
    schemes = 'system/fvSchemes'
    solution = steady / 'system/fvSolution'
    original = solution.read_text(encoding='utf-8')
    for flux in ('HLLE', 'SLAU2', 'AUSMPlusUp'):
        for fallback in ('Rusanov', 'HLLE'):
            expect_error(transient, schemes, lambda s: s.replace('flux HLLC;', f'flux {flux};')
                         .replace('fallback Rusanov;', f'fallback {fallback};'), f'primary {flux} requires Reject')
    for primary_flux, fallback in (('SLAU2', 'HLLC'), ('HLLC', 'SLAU2'), ('SLAU2', 'SLAU2'),
                                   ('HLLC', 'AUSMPlusUp'), ('AUSMPlusUp', 'AUSMPlusUp')):
        expect_error(transient, schemes, lambda s: s.replace('flux HLLC;', f'flux {primary_flux};')
                     .replace('fallback Rusanov;', f'fallback {fallback};'), 'convection/fallback', fallback)
    expect_error(steady, schemes, lambda s: s.replace('flux Rusanov;', 'flux HLLC; fallback HLLE;'),
                 'HLLE fallback requires the Transient regime')
    try:
        for flux in ('HLLE', 'SLAU2', 'AUSMPlusUp'):
            def primary(s):
                return s.replace('flux Rusanov;', f'flux {flux}; fallback Reject;')
            solution.write_text(original.replace('CFL 0.5;', 'method ScalarLUSGS; CFL 0.5;'), encoding='utf-8')
            expect_error(steady, schemes, primary, f'stationary {flux} requires ForwardEulerLocal')
            solution.write_text(original + '\nresidualSmoothing { type ImplicitJacobi; coefficient 0.1; }',
                                encoding='utf-8')
            expect_error(steady, schemes, primary, f'stationary {flux} requires residualSmoothing/type None')
    finally:
        solution.write_text(original, encoding='utf-8')
    for value, expected in (('', 'missing'), ('0', 'strictly positive'), ('-0.1', 'strictly positive'),
                            ('nan', 'finite'), ('inf', 'finite'), ('abc', 'finite number'),
                            ('0.1; referenceMach 0.2', 'Duplicate'), ('1e309', 'Scalar values must be finite'),
                            ('1e+', 'Malformed scalar exponent')):
        entry = f' referenceMach {value};' if value else ''
        location = () if value in ('1e309', '1e+') else ('convection/referenceMach',)
        expect_error(transient, schemes, lambda s: s.replace('flux HLLC;', f'flux AUSMPlusUp;{entry}')
                     .replace('fallback Rusanov;', 'fallback Reject;'), *location, expected)
    for flux in ('Rusanov', 'HLLC', 'HLLE', 'SLAU2'):
        expect_error(transient, schemes, lambda s: s.replace('flux HLLC;', f'flux {flux}; referenceMach .1;')
                     .replace('fallback Rusanov;', ''), 'convection/referenceMach', 'inactive')
    expect_error(transient, schemes, lambda s: s.replace('flux HLLC;', 'flux AUSMPlusUp; referenceMach .1; Kp .3;')
                 .replace('fallback Rusanov;', 'fallback Reject;'), 'Kp', 'unknown')
    for case, original_flux in ((transient, 'HLLC'), (steady, 'Rusanov')):
        expect_error(case, schemes, lambda s: s.replace(f'flux {original_flux};', 'flux AUSMPlusUp; referenceMach .1;')
                     .replace('fallback Rusanov;', 'fallback Reject;').replace('AxisParity', 'Linear'),
                     'convection/reconstruction', 'requires Constant or AxisParity')


def check_flux_workflow(source, directory, mode):
    case = directory / mode
    shutil.copytree(source, case)
    schemes = case / 'system/fvSchemes'
    selection = schemes.read_text(encoding='utf-8')
    primary = mode != 'hllc-hlle'
    ausm = mode.startswith('ausm-')
    flux = 'AUSMPlusUp' if ausm else 'SLAU2' if mode.startswith('slau2-') else 'HLLE'
    shock = mode.endswith('-shock')
    reference_mach = 2 if shock else .4 if mode.endswith('-steady') else .1
    if primary:
        selection = selection.replace('flux HLLC;', f'flux {flux};').replace('fallback Rusanov;', 'fallback Reject;')
        selection = selection.replace('flux Rusanov;', f'flux {flux}; fallback Reject;')
    else:
        selection = selection.replace('fallback Rusanov;', 'fallback HLLE;')
    if ausm:
        selection = selection.replace('flux AUSMPlusUp;', f'flux AUSMPlusUp; referenceMach {reference_mach};')
    if shock:
        selection = selection.replace('reconstruction AxisParity;', 'reconstruction Constant;')
        selection = selection.replace('    limiter { type None; }\n', '')
    schemes.write_text(selection, encoding='utf-8')
    solution = case / 'system/fvSolution'
    if mode.endswith('-forward'):
        solution.write_text(solution.read_text(encoding='utf-8').replace('SSP-RK2', 'ForwardEuler'), encoding='utf-8')

    seed = None
    if mode.endswith('-sod') or shock or mode in ('hllc-hlle', 'slau2-double'):
        boundaries = case / 'constant/boundaryConditions'
        original = boundaries.read_text(encoding='utf-8')
        if shock:
            inlet = ('inlet { type SupersonicInlet; state { density 1; velocityX 1; velocityR 0; '
                     f'pressure {5/28:.17g}; }} }}')
            outlet = f'outlet {{ type PressureOutlet; pressure {45/56:.17g}; }}'
            settings = solution.read_text(encoding='utf-8').replace('CFL 0.5;', 'CFL 0.25;')
            kind = 'shock'
        else:
            inlet, outlet = 'inlet { type Transmissive; }', 'outlet { type Transmissive; }'
            final_time = '0.05' if mode == 'slau2-double' else '0.02'
            settings = solution.read_text(encoding='utf-8').replace('finalTime 0.0002;', f'finalTime {final_time};')
            kind = 'double' if mode == 'slau2-double' else 'sod' if primary else 'asymmetric'
        boundaries.write_text(original[:original.index('    inlet\n')] + f'    {inlet}\n    {outlet}\n}}\n',
                              encoding='utf-8')
        solution.write_text(settings, encoding='utf-8')
        seed = directory / f'{mode}-seed.chk'
        run(REFERENCE, f'{kind}-seed', seed)

    control = case / 'system/controlDict'
    base = control.read_text(encoding='utf-8')
    if not primary:
        base += '\nmonitoring { checkpointFallbackPoints true; }\n'

    def initialize(path, method, pause=False):
        control.write_text(base, encoding='utf-8')
        set_control(case, path, method, pause)

    def launch(segment, expected=0):
        output = directory / f'{mode}-{segment}'
        terminal = run(EXE, '--case', case, '--output', output, expected=expected).stdout
        return run_directory(output), terminal

    initialize(seed, 'InitializeFrom' if seed else 'Uniform')
    full, terminal = launch('full', expected=2 if shock else 0)
    final = full / 'checkpoints/final.chk'
    run(REFERENCE, mode, final)
    data = read_json(full / 'configuration/resolvedConfig.json')
    params = options(data)
    requested = ('convection/flux', flux) if primary else ('convection/fallback', 'HLLE')
    selected = params['system/fvSchemes', requested[0]]
    assert selected['value'] == requested[1] and selected['qualification'] == 'Experimental'
    metadata = read_json(full / 'metadata.json')
    assert metadata['flux'] == (flux if primary else 'HLLC')
    assert metadata['fluxQualification'] == 'Experimental'
    if not primary:
        assert metadata['hllcFallbackPolicy'] == 'HLLE' and metadata['hllcFallbackQualification'] == 'Experimental'
        assert 0 < metadata['hllcFallbackStarPressure'] <= metadata['hllcFallbacks'] < metadata['hllcEvaluations']
        assert metadata['hllcSuccessful'] + metadata['hllcFallbacks'] == metadata['hllcEvaluations']
        assert metadata['hllcFallbackWaveFan'] == metadata['hllcFallbackRepresentation'] == 0
    if flux == 'SLAU2' or ausm:
        assert metadata['fluxFallbackPolicy'] == 'Reject'
        assert not any(key.startswith('hllc') for key in metadata)
        for action in ('--dry-run', '--prepare'):
            effective = read_options('--case', case, action)
            assert effective['system/fvSchemes', 'convection/flux']['value'] == flux
            assert effective['system/fvSchemes', 'convection/fallback']['value'] == 'Reject'
            if ausm:
                mach = effective['system/fvSchemes', 'convection/referenceMach']
                assert mach['value'] == reference_mach and mach['origin'] == 'input' and mach['default'] is None
        if ausm:
            assert metadata['fluxReferenceMach'] == reference_mach
    if mode in ('hlle-steady', 'hllc-hlle', 'slau2-steady', 'slau2-sod', 'ausm-sod'):
        html = directory / f'{mode}.html'
        run(sys.executable, ROOT / 'tools/reporting/euler_case.py', 'report', full, html)
        warning = f'{flux} is experimental' if primary else 'HLLC with HLLE fallback is experimental'
        if ausm:
            warning = 'AUSM+-up is experimental'
            for document in (terminal, html.read_text(encoding='utf-8')):
                assert 'convection/referenceMach' in document and str(reference_mach) in document
        for document in (terminal, html.read_text(encoding='utf-8'), ' '.join(data['warnings'])):
            assert warning in document
    initialize(seed, 'InitializeFrom' if seed else 'Uniform', pause=True)
    partial, _ = launch('partial')
    partial_metadata = read_json(partial / 'metadata.json')
    assert partial_metadata['status'] == 'PAUSED'
    split = partial / 'checkpoints/final.chk'
    if not primary:
        assert partial_metadata['hllcFallbacks'] > 0
    if mode == 'ausm-sod':
        assert 0 < partial_metadata['rejected'] < metadata['rejected']
    if ausm:
        equivalent = selection.replace(f'referenceMach {reference_mach};', f'referenceMach {reference_mach:.8e};')
        schemes.write_text(equivalent, encoding='utf-8')
    initialize(split, 'Restart')
    resumed, _ = launch('resumed', expected=2 if shock else 0)
    for relative in ('checkpoints/final.chk', 'fields/final.vtu', 'convergence/balances.csv'):
        assert (full / relative).read_bytes() == (resumed / relative).read_bytes(), (mode, relative)
    assert metadata == read_json(resumed / 'metadata.json')
    if flux == 'SLAU2' or ausm:
        residual = Path('convergence/residuals.csv')
        whole = (full / residual).read_bytes().splitlines()
        start = (partial / residual).read_bytes().splitlines()
        end = (resumed / residual).read_bytes().splitlines()
        if mode.endswith('-steady') or shock:
            assert whole == start + end[1:], 'Steady resume must not introduce an observation'
        else:
            assert start[-1] == end[1] and whole == start + end[2:]

    if mode == 'ausm-sod':
        changed = selection.replace('referenceMach 0.1;', 'referenceMach 0.7;')
        schemes.write_text(changed, encoding='utf-8')
        initialize(split, 'Restart')
        assert 'incompatible numerical' in run(EXE, '--case', case, '--prepare', expected=1).stderr
        initialize(split, 'InitializeFrom', pause=True)
        switched, _ = launch('changed-mach')
        switched_info = read_json(switched / 'metadata.json')
        assert switched_info['accepted'] == 1 and switched_info['fluxReferenceMach'] == .7
        high = directory / 'ausm-sod-high'
        shutil.copytree(case, high)
        schemes.write_text(selection, encoding='utf-8')
        run(REFERENCE, 'ausm-context', case, high)
        initialize(split, 'Restart')
        solution.write_text(solution.read_text(encoding='utf-8').replace('CFL 0.4;', 'CFL 0.3;'), encoding='utf-8')
        assert 'incompatible numerical' in run(EXE, '--case', case, '--prepare', expected=1).stderr

    if mode in ('hlle-steady', 'hllc-hlle'):
        alternatives = (('flux Rusanov;', 'flux HLLC;') if primary else ('flux HLLC; fallback Rusanov;',))
        for i, entries in enumerate(alternatives):
            without = selection.replace('flux HLLE; fallback Reject;', entries)
            if not primary:
                without = selection.replace('flux HLLC;', '').replace('fallback HLLE;', entries)
            schemes.write_text(without, encoding='utf-8')
            initialize(split, 'Restart')
            assert 'incompatible numerical' in run(EXE, '--case', case, '--prepare', expected=1).stderr
            initialize(split, 'InitializeFrom', pause=True)
            switched, _ = launch(f'changed-{i}')
            fresh = switched / 'checkpoints/final.chk'
            assert read_json(switched / 'metadata.json')['accepted'] == 1
            schemes.write_text(selection, encoding='utf-8')
            initialize(fresh, 'Restart')
            assert 'incompatible numerical' in run(EXE, '--case', case, '--prepare', expected=1).stderr
            initialize(fresh, 'InitializeFrom')
            run(EXE, '--case', case, '--prepare')


def check_core(transient, steady, directory):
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
    check_irs(steady, directory)
    check_scalar_lusgs(steady, directory)
    check_steady_hllc(steady, directory, steady_completed)
    check_flux_rejections(transient, steady)
    reporter = ROOT / 'tools/reporting/euler_case.py'
    diff = run(sys.executable, reporter, 'compare', completed, steady_completed, '--all').stdout
    assert 'HLLC\tRusanov\tChanged' in diff
    assert '\tAdded' in diff and '\tRemoved' in diff and '\tIdentical' in diff
    assert 'mesh:cells\t—\t' in run(sys.executable, reporter, 'compare', archive, completed).stdout


def check_wall_reconstruction(case, steady, directory):
    schemes = case / 'system/fvSchemes'
    solution = case / 'system/fvSolution'
    mesh = case / 'system/meshDict'
    control = case / 'system/controlDict'
    boundaries = case / 'constant/boundaryConditions'
    wall = 'boundaryReconstruction/type'
    patch_key = 'boundaryReconstruction/patches'
    dictionary = 'system/fvSchemes'
    catalogue = read_options('--list-options')
    assert catalogue[dictionary, wall]['choices'] == [
        {'value': 'None', 'qualification': 'Reference'},
        {'value': 'MeanVariance', 'qualification': 'Experimental'},
    ]
    listing = run(EXE, '--list-options').stdout
    assert 'boundaryReconstruction/patches' in listing and 'Inclined walls' in listing
    listed = json.loads(run(EXE, '--list-options', '--json').stdout)
    assert any('Weak-Mach amplification persists' in warning for warning in listed['warnings'])
    absent = read_options('--case', case, '--dry-run')
    assert absent[dictionary, wall]['value'] == 'None' and absent[dictionary, wall]['origin'] == 'default'
    assert not absent[dictionary, patch_key]['active']

    smooth = ('convection { flux Rusanov; reconstruction AxisParity; limiter { type None; } '
              'positivity Contraction; }\n')
    header = schemes.read_text(encoding='utf-8').split('convection')[0]
    selected = 'boundaryReconstruction { type MeanVariance; patches "inlet outlet wall"; }\n'
    schemes.write_text(header + smooth + selected, encoding='utf-8')
    original_mesh = mesh.read_text(encoding='utf-8')
    assert options(json.loads(run(EXE, '--case', case, '--dry-run', '--json').stdout))[dictionary, wall]['value'] == 'MeanVariance'
    expect_error(case, dictionary, lambda s: s.replace('patches "inlet outlet wall";', ''), patch_key, 'missing')
    expect_error(case, dictionary, lambda s: s.replace('outlet wall', 'inlet wall'), patch_key, 'duplicate')
    expect_error(case, dictionary, lambda s: s.replace('patches', 'patch wall; patches'), 'unknown', 'patch')
    expect_error(case, dictionary, lambda s: s.replace('type MeanVariance;', 'type MeanVariance; type None;'),
                 'Duplicate', wall)
    expect_error(case, dictionary, lambda s: s.replace('type MeanVariance;', 'type None;'), 'inactive', patch_key)
    expect_error(case, dictionary, lambda s: s.replace('AxisParity', 'Linear'), 'AxisParity', 'SSP-RK2')
    expect_error(case, dictionary, lambda s: s.replace('positivity Contraction', 'positivity None'), 'Contraction')
    expect_error(case, dictionary, lambda s: s.replace('flux Rusanov;', 'flux HLLE;'), 'Rusanov or SLAU2')
    expect_error(case, 'system/fvSolution', lambda s: s.replace('SSP-RK2', 'ForwardEuler'), 'SSP-RK2',
                 diagnostic_file=dictionary)
    expect_error(case, dictionary, lambda s: s.replace('type None;', 'type NishikawaR3; bounds WLS;'), 'Vertex')
    expect_error(steady, dictionary, lambda s: header + smooth + selected, 'Transient regime')
    boundaries.write_text(boundaries.read_text(encoding='utf-8').split('boundaries')[0] +
                          'boundaries { axis { type Axis; } wall { type SlipWall; } '
                          'inlet { type SlipWall; } outlet { type SlipWall; } }\n', encoding='utf-8')
    assert 'uniform tensor-product' in run(EXE, '--case', case, '--prepare', expected=1).stderr
    mesh.write_text(original_mesh.replace('size 0.12;', 'size 0.12; uniformTensor true;'), encoding='utf-8')
    for patch in ('axis', 'unknown'):
        schemes.write_text(header + smooth + selected.replace('inlet outlet wall', patch), encoding='utf-8')
        error = run(EXE, '--case', case, '--prepare', expected=1).stderr
        assert f"patch '{patch}'" in error and 'SlipWall' in error
    schemes.write_text(header + smooth + selected, encoding='utf-8')
    archive = directory / 'wall-prepared'
    data = json.loads(run(EXE, '--case', case, '--prepare', '--archive', archive, '--json').stdout)
    resolved = options(data)
    assert data['mesh']['quadrilaterals'] == 45 and data['mesh']['triangles'] == 0
    assert resolved[dictionary, wall]['qualification'] == 'Experimental'
    assert resolved[dictionary, patch_key]['value'] == 'inlet outlet wall'
    assert resolved[dictionary, 'boundaryReconstruction/formulation']['value'] == 'WallMeanVariance-1'
    assert any('Inclined walls' in warning for warning in data['warnings'])
    html = directory / 'wall.html'
    run(sys.executable, ROOT / 'tools/reporting/euler_case.py', 'report', archive, html)
    assert all(x in html.read_text(encoding='utf-8') for x in ('MeanVariance', 'inlet outlet wall', 'Inclined walls'))
    solution.write_text(solution.read_text(encoding='utf-8').replace('0.0002', '0.0012'), encoding='utf-8')
    seed = directory / 'wall-seed.chk'
    run(REFERENCE, 'wall-seed', seed)
    control_text = control.read_text(encoding='utf-8')

    def start(method, path, pause=False):
        control.write_text(control_text.replace('type Uniform;', f'type {method}; file "{path}";')
                           .replace('finalCheckpoint true;', f'finalCheckpoint true; stopAfter {int(pause)};'),
                           encoding='utf-8')

    def execute(label):
        dest = directory / label
        run(EXE, '--case', case, '--output', dest)
        return run_directory(dest)

    for flux in ('Rusanov', 'SLAU2'):
        convection = smooth if flux == 'Rusanov' else smooth.replace('flux Rusanov;', 'flux SLAU2; fallback Reject;')
        schemes.write_text(header + convection + selected, encoding='utf-8')
        start('InitializeFrom', seed)
        full = execute(f'wall-full-{flux}')
        assert read_json(full / 'metadata.json')['boundaryReconstruction'] == {
            'type': 'MeanVariance', 'formulation': 'WallMeanVariance-1', 'qualification': 'Experimental',
            'patches': ['inlet', 'outlet', 'wall'],
        }
        start('InitializeFrom', seed, pause=True)
        paused = execute(f'wall-paused-{flux}')
        assert read_json(paused / 'metadata.json')['status'] == 'PAUSED'
        checkpoint = paused / 'checkpoints/final.chk'
        start('Restart', checkpoint)
        # Reordering the same set keeps the exact continuation identity.
        schemes.write_text(header + convection + selected.replace('inlet outlet wall', 'wall inlet outlet'),
                           encoding='utf-8')
        resumed = execute(f'wall-resumed-{flux}')
        for path in ('checkpoints/final.chk', 'fields/final.vtu', 'convergence/balances.csv', 'metadata.json'):
            assert (full / path).read_bytes() == (resumed / path).read_bytes(), path
        full_samples = (full / 'convergence/residuals.csv').read_bytes().splitlines()
        continued_samples = (resumed / 'convergence/residuals.csv').read_bytes().splitlines()[1:]
        assert len(continued_samples) > 1 and full_samples[-len(continued_samples):] == continued_samples
        for incompatible in ('', selected.replace('inlet outlet wall', 'wall')):
            schemes.write_text(header + convection + incompatible, encoding='utf-8')
            assert 'incompatible numerical' in run(EXE, '--case', case, '--prepare', expected=1).stderr
        start('InitializeFrom', checkpoint)
        assert json.loads(run(EXE, '--case', case, '--prepare', '--json').stdout)['mesh']['cells'] == 45
        schemes.write_text(header + convection, encoding='utf-8')
        start('InitializeFrom', seed)
        old = execute(f'wall-historical-{flux}')
        assert 'boundaryReconstruction' not in read_json(old / 'metadata.json')
        assert (old / 'fields/final.vtu').read_bytes() != (full / 'fields/final.vtu').read_bytes()
        assert b'WallMeanVariance-1' not in (old / 'checkpoints/final.chk').read_bytes()

    r3 = smooth.replace('type None;', 'type NishikawaR3; bounds Vertex;')
    schemes.write_text(header + r3 + selected.replace('inlet outlet wall', 'wall'), encoding='utf-8')
    control.write_text(control_text, encoding='utf-8')
    assert 'Transmissive axial ends' in run(EXE, '--case', case, '--prepare', expected=1).stderr
    boundaries.write_text(boundaries.read_text(encoding='utf-8')
                          .replace('inlet { type SlipWall; }', 'inlet { type Transmissive; }')
                          .replace('outlet { type SlipWall; }', 'outlet { type Transmissive; }'), encoding='utf-8')
    r3_settings = read_options('--case', case, '--prepare')
    assert r3_settings[dictionary, 'convection/limiter/bounds']['value'] == 'Vertex'
    assert r3_settings[dictionary, patch_key]['value'] == 'wall'


def main():
    with tempfile.TemporaryDirectory(prefix='cfd-euler-case-') as name:
        directory = Path(name)
        transient, steady = setup(directory)
        if SUITE == 'wall_reconstruction':
            check_wall_reconstruction(transient, steady, directory)
            return
        if SUITE == 'core':
            check_core(transient, steady, directory)
            return
        for mode in FLUX_CASES[SUITE]:
            check_flux_workflow(steady if mode.endswith(('-steady', '-shock')) else transient,
                                directory, mode)


if __name__ == '__main__':
    main()
