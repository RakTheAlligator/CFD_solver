"""Independent, bounded workflows for the common compressible application."""

import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET


COMMON, EULER, REFERENCE, REPO = (Path(arg).resolve() for arg in sys.argv[1:5])
REPORT = REPO / 'tools/reporting/euler_case.py'
TUBE = REPO / 'cases/navierStokesTubeTransient'
HEAT = REPO / 'cases/navierStokesTubeConduction'
OPEN = REPO / 'tests/app/fixtures/compressible/open'
CONTROL = 'system/controlDict'
SOLUTION = 'system/fvSolution'
SCHEMES = 'system/fvSchemes'
MESH = 'system/meshDict'
BOUNDARIES = 'constant/boundaryConditions'
THERMO = 'constant/thermophysicalProperties'
INITIAL = '0/initialConditions'


def run(*args, expected=0):
    result = subprocess.run([str(x) for x in args], capture_output=True, text=True, timeout=8, check=False)
    assert result.returncode == expected, (args, result.returncode, result.stdout, result.stderr)
    return result


def clone(parent, source=TUBE, name='case'):
    case = parent / name
    shutil.copytree(source, case)
    return case


def edit(case, file, before, after):
    path = case / file
    text = path.read_text(encoding='utf-8')
    assert before in text, (file, before)
    path.write_text(text.replace(before, after, 1), encoding='utf-8')


def configure_start(case, mode, checkpoint, source=None, boundaries=None):
    line = f'type {mode}; file "{checkpoint}";'
    if source is not None:
        line += f' sourceModel {source};'
    if boundaries is not None:
        line += f' sourceBoundaryConditions "{boundaries}";'
    edit(case, CONTROL, 'type Uniform;', line)


def json_file(path):
    return json.loads(path.read_text(encoding='utf-8'))


def metadata(path):
    return json_file(path / 'metadata.json')


def settings(data):
    return {entry['key']: entry for entry in data['parameters']}


def prepare(case, exe=COMMON):
    return json.loads(run(exe, '--case', case, '--prepare', '--json').stdout)


def solve(case, output, exe=COMMON, expected=0):
    previous = set((output / 'runs').glob('run-*'))
    run(exe, '--case', case, '--output', output, expected=expected)
    new = set((output / 'runs').glob('run-*')) - previous
    assert len(new) == 1, new
    return new.pop()


def csv_rows(path, name):
    with (path / 'convergence' / name).open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))


def field_names(file):
    return {entry.get('Name') for entry in ET.parse(file).findall('.//CellData/DataArray')}


def conservative(file):
    names = {'rho', 'rhoUx', 'rhoUr', 'rhoE'}
    return {entry.get('Name'): entry.text.split() for entry in ET.parse(file).findall('.//CellData/DataArray')
            if entry.get('Name') in names}


def compare_fields(left, right):
    assert conservative(left) == conservative(right)


def final_checkpoint(path):
    return path / 'checkpoints/final.chk'


def reject(case, fragment, action='--prepare'):
    result = run(COMMON, '--case', case, action, expected=1)
    assert fragment in result.stderr, result.stderr


def check_pvd(path):
    nodes = ET.parse(path / 'solution.pvd').findall('.//DataSet')
    time_fields = [(float(n.attrib['timestep']), path / n.attrib['file']) for n in nodes]
    times = [time for time, _ in time_fields]
    assert times == sorted(set(times)) and time_fields[-1][1].name == 'final.vtu'
    rows = {r['step']: float(r['time']) for r in csv_rows(path, 'residuals.csv')}
    for time, file in time_fields:
        assert file.is_file()
        if file.stem.isdecimal():
            assert time == rows[file.stem]
    assert times[-1] == metadata(path)['physicalTime']
    assert {'rho', 'rhoUx', 'rhoUr', 'rhoE', 'Ux', 'Ur', 'p', 'T'} <= field_names(time_fields[-1][1])


def config(root):
    assert 'cfd_compressible_case' in run(COMMON, '--help').stdout
    assert 'NavierStokesLaminar (experimental)' in run(COMMON, '--list-options').stdout
    model_catalogue = json.loads(run(COMMON, '--list-options', '--json').stdout)
    assert model_catalogue['defaultModel'] == 'Euler'
    euler = model_catalogue['models']['Euler']
    assert euler == json.loads(run(EULER, '--list-options', '--json').stdout)
    ns = settings(model_catalogue['models']['NavierStokesLaminar'])
    assert {v['value']: v['qualification'] for v in ns['convection/flux']['choices']} == {
        'Rusanov': 'Reference', 'HLLC': 'Unsupported', 'HLLE': 'Unsupported',
        'SLAU2': 'Unsupported', 'AUSMPlusUp': 'Unsupported',
    }
    assert ns['transport/mu']['required'] and ns['transport/k']['required']
    data = json.loads(run(COMMON, '--case', TUBE, '--dry-run', '--json').stdout)
    assert data['mesh'] is None and 'initialAssembly' not in data
    assert settings(data)['transport/k']['value'] == .05
    case = clone(root)
    edit(case, SCHEMES, 'flux Rusanov', 'flux HLLC')
    reject(case, 'convection/flux', '--dry-run')
    old = clone(root, REPO / 'cases/eulerTubeTransient', 'euler')
    edit(old, THERMO, 'equations Euler;', '')
    historic = solve(old, root / 'historic', EULER)
    common = solve(old, root / 'common')
    for file in ('fields/final.vtu', 'checkpoints/final.chk', 'metadata.json',
                 'convergence/balances.csv', 'convergence/residuals.csv'):
        assert (historic / file).read_bytes() == (common / file).read_bytes(), file


def preparation(root):
    case = clone(root)
    output = root / 'prepared'
    run(COMMON, '--case', case, '--prepare', '--archive', output)
    data = json_file(output / 'configuration/resolvedConfig.json')
    assert data['mesh']['cells'] == 32
    initial = data['initialAssembly']
    assert initial['accepted'] == initial['rejected'] == initial['physicalTime'] == 0
    assert initial['diffusiveStep'] > 0 and initial['combinedStep'] < initial['convectiveStep']
    assert metadata(output)['status'] == 'PREPARED'
    assert not (output / 'fields').exists() and not (case / 'results').exists()
    assert 'Prepared state' in (output / 'summary.txt').read_text(encoding='utf-8')
    tmp = clone(root, TUBE, 'out-of-scope')
    edit(tmp, MESH, 'type rectangle', 'type backwardFacingStep')
    reject(tmp, 'geometry/type')
    tmp = clone(root, TUBE, 'wall-error')
    edit(tmp, BOUNDARIES, 'mechanical Axis;', 'mechanical NoSlip; thermal Adiabatic;')
    reject(tmp, 'incompatible')
    tmp = clone(root, TUBE, 'bad-state')
    edit(tmp, INITIAL, 'pressure 101325', 'pressure 0')
    reject(tmp, 'uniform/pressure')
    tmp = clone(root, TUBE, 'thin')
    edit(tmp, MESH, 'height 0.5', 'height 0.25')
    reject(tmp, 'Insufficient tensor cells')


def execution(root):
    shared = root / 'shared'
    steady = solve(REPO / 'cases/eulerTubeSteady', shared, EULER)
    assert (shared / 'latest').resolve() == steady
    tube = solve(TUBE, shared)
    assert metadata(tube)['status'] == 'COMPLETED'
    assert (shared / 'latest').resolve() == steady
    assert solve(TUBE, shared) != tube
    check_pvd(tube)
    assert len(ET.parse(tube / 'solution.pvd').findall('.//DataSet')) > 2
    for row in csv_rows(tube, 'balances.csv'):
        scale = sum(abs(float(row[key])) for key in ('initial', 'final', 'integrated_outflow', 'integrated_source'))
        assert abs(float(row['closure_error'])) <= 5e-13 * scale
    direct = root / 'direct.chk'
    print('Direct NS preparation, stepping, save seconds', run(REFERENCE, 'direct', TUBE, direct).stdout.strip())
    assert direct.read_bytes() == final_checkpoint(tube).read_bytes()
    heat = solve(HEAT, root / 'heat')
    check_pvd(heat)
    final = ET.parse(heat / 'fields/final.vtu')
    temp = next(node for node in final.findall('.//CellData/DataArray') if node.get('Name') == 'T')
    assert max(abs(float(value) - 300) for value in temp.text.split()) < 2e-11
    assert all(abs(float(row['heat_out'])) < 1e-10 for row in csv_rows(heat, 'residuals.csv'))
    warm = clone(root, HEAT, 'warm')
    edit(warm, BOUNDARIES, 'temperature 300', 'temperature 320')
    reject(warm, 'Different isothermal wall temperatures')
    edit(warm, BOUNDARIES, 'temperature 300', 'temperature 320')
    changed = solve(warm, root / 'nonzero-heat')
    assert float(csv_rows(changed, 'residuals.csv')[-1]['heat_out']) < 0
    open_case = clone(root, TUBE, 'open')
    for name in ('boundaryConditions', 'fvSchemes'):
        destination = open_case / (BOUNDARIES if name == 'boundaryConditions' else SCHEMES)
        shutil.copyfile(OPEN / name, destination)
    open_run = solve(open_case, root / 'open-run')
    assert metadata(open_run)['status'] == 'COMPLETED'
    html = tube / 'report.html'
    run(sys.executable, REPORT, 'report', tube, html)
    report = html.read_text(encoding='utf-8')
    for marker in ('Laminar Navier–Stokes', 'Prepared state and step estimates', 'Conservation balances',
                   'href="solution.pvd"', 'checkpointFormat', 'Final checkpoint'):
        assert marker in report, marker


def cold_case(case):
    edit(case, MESH, 'height 0.5', 'height 1')
    edit(case, MESH, 'size 0.125', 'size 0.25')
    edit(case, THERMO, 'gamma 1.33; gasConstant 290;', 'gamma 1.5; gasConstant 1;')
    edit(case, THERMO, 'mu 0.002; k 0.05;', 'mu 1e-8; k 1e-8;')
    edit(case, SCHEMES, 'PolynomialMoments', 'ProjectedOwner')
    edit(case, INITIAL, 'density 1.2; velocityX 0.8; velocityR 0; pressure 101325;',
         'density 1; velocityX 0.5; velocityR 0; pressure 0.001;')
    edit(case, SOLUTION, 'CFL 0.2; finalTime 0.00045;', 'CFL 1; finalTime 0.1;')


def continuation(root):
    case = clone(root)
    full = solve(case, root / 'continuous')
    paused_case = clone(root, TUBE, 'pause')
    edit(paused_case, CONTROL, 'finalCheckpoint true;', 'finalCheckpoint true; stopAfter 2; checkpointEvery 1;')
    paused = solve(paused_case, root / 'paused')
    assert metadata(paused)['status'] == 'PAUSED' and metadata(paused)['accepted'] == 2
    assert final_checkpoint(paused).is_file() and (paused / 'checkpoints/1.chk').is_file()
    before = final_checkpoint(paused).read_bytes()
    configure_start(case, 'Restart', final_checkpoint(paused))
    edit(case, CONTROL, 'fieldEvery 2;', 'fieldEvery 3;')
    assert prepare(case)['initialAssembly']['accepted'] == 2
    resumed = solve(case, root / 'resumed')
    for file in ('checkpoints/final.chk', 'fields/final.vtu', 'convergence/balances.csv'):
        assert (full / file).read_bytes() == (resumed / file).read_bytes(), file
    assert final_checkpoint(paused).read_bytes() == before
    assert metadata(full)['accepted'] == metadata(resumed)['accepted']
    edit(case, SOLUTION, 'finalTime 0.00045', 'finalTime 0.0005')
    reject(case, 'physical stop schedule')
    cold = clone(root, TUBE, 'cold')
    cold_case(cold)
    edit(cold, CONTROL, 'finalCheckpoint true;', 'finalCheckpoint true; stopAfter 2;')
    twice = solve(cold, root / 'cold-twice')
    assert int(csv_rows(twice, 'residuals.csv')[1]['temperature_rejections']) > 0
    edit(cold, CONTROL, 'stopAfter 2;', 'stopAfter 1;')
    once = solve(cold, root / 'cold-once')
    assert metadata(once)['rejected'] > 0
    configure_start(cold, 'Restart', final_checkpoint(once))
    again = solve(cold, root / 'cold-again')
    assert final_checkpoint(twice).read_bytes() == final_checkpoint(again).read_bytes()
    assert metadata(again)['rejected'] >= metadata(once)['rejected']
    limited = clone(root, TUBE, 'limited')
    edit(limited, SOLUTION, 'finalTime 0.00045;', 'finalTime 0.00045; maximumSteps 1;')
    assert metadata(solve(limited, root / 'step-limit', expected=2))['status'] == 'STEP_LIMIT'
    guarded = clone(root, TUBE, 'guarded')
    cold_case(guarded)
    edit(guarded, SOLUTION, 'CFL 1;', 'CFL 1; maximumRejectedSteps 1;')
    assert metadata(solve(guarded, root / 'reject-limit', expected=2))['status'] == 'REJECTION_LIMIT'
    edit(guarded, SOLUTION, 'maximumRejectedSteps 1;', 'maximumStepAttempts 1;')
    failed = solve(guarded, root / 'rejected-step', expected=2)
    assert metadata(failed)['status'] == 'STEP_REJECTED' and metadata(failed)['accepted'] == 0


def euler_source(root, name='euler'):
    case = clone(root, TUBE, name)
    edit(case, THERMO, 'equations NavierStokesLaminar', 'equations Euler')
    edit(case, THERMO, 'transport { model Constant; mu 0.002; k 0.05; }', '')
    edit(case, SCHEMES, 'viscous { wallNormalGradient PolynomialMoments; }', '')
    edit(case, BOUNDARIES, ' viscous { mechanical Axis; }', '')
    path = case / BOUNDARIES
    path.write_text(path.read_text(encoding='utf-8').replace(' viscous { mechanical NoSlip; thermal Adiabatic; }', ''),
                    encoding='utf-8')
    return case


def initialization(root):
    euler = euler_source(root)
    run_v2 = solve(euler, root / 'euler-v2', EULER)
    assert metadata(run_v2)['accepted'] > 0
    legacy = root / 'legacy.chk'
    edit(euler, SOLUTION, 'scheme SSP-RK2', 'scheme ForwardEuler')
    run(REFERENCE, 'legacy', euler, legacy)
    for version, checkpoint in [('v1', legacy), ('v2', final_checkpoint(run_v2))]:
        case = clone(root, TUBE, version)
        configure_start(case, 'InitializeFrom', checkpoint, 'Euler', euler / BOUNDARIES)
        p = prepare(case)['initialAssembly']
        assert p['physicalTime'] == p['accepted'] == p['rejected'] == 0
        imported = solve(case, root / f'import-{version}')
        assert metadata(imported)['sourceModel'] == 'Euler'
        assert (imported / 'configuration/input/continuation/sourceBoundaryConditions').is_file()
        assert csv_rows(imported, 'residuals.csv')[0]['step'] == '0'
        if version == 'v2':
            compare_fields(imported / 'fields/initial.vtu', run_v2 / 'fields/final.vtu')
    ns = solve(TUBE, root / 'ns-source')
    rebased = clone(root, TUBE, 'ns-seed')
    configure_start(rebased, 'InitializeFrom', final_checkpoint(ns), 'NavierStokesLaminar')
    edit(rebased, SOLUTION, 'scheme SSP-RK2', 'scheme ForwardEuler')
    fresh = solve(rebased, root / 'ns-initialized')
    compare_fields(ns / 'fields/final.vtu', fresh / 'fields/initial.vtu')
    assert prepare(rebased)['initialAssembly']['physicalTime'] == 0
    edit(rebased, MESH, 'size 0.125', 'size 0.1')
    reject(rebased, 'ordered mesh')
    edit(rebased, MESH, 'size 0.1', 'size 0.125')
    edit(rebased, THERMO, 'gamma 1.33', 'gamma 1.4')
    reject(rebased, 'gas gamma')

def thermal_seed(root, target):
    source = euler_source(root, 'temperature-source')
    for case in (source, target):
        edit(case, MESH, 'length 1; height 0.5;', 'length 1; height 0.3333333333333333;')
        edit(case, MESH, 'size 0.125', 'size 0.08333333333333333')
        edit(case, THERMO, 'gamma 1.33; gasConstant 290;', 'gamma 1.177; gasConstant 414.2;')
    edit(target, SCHEMES, 'PolynomialMoments', 'ProjectedOwner')
    bad = root / 'thermal.chk'
    run(REFERENCE, 'hot-cold', source, bad)
    configure_start(target, 'InitializeFrom', bad, 'Euler', source / BOUNDARIES)
    return bad


def set_temperature_evaluation(case, policy):
    edit(case, SCHEMES, 'viscous {', f'viscous {{ temperatureEvaluation {policy};')


def thermal_policy(root):
    key = 'viscous/temperatureEvaluation'
    catalogue = json.loads(run(COMMON, '--list-options', '--json').stdout)
    option = settings(catalogue['models']['NavierStokesLaminar'])[key]
    assert {v['value']: v['qualification'] for v in option['choices']} == {
        'PositiveTrace': 'Reference', 'ConstantTransport': 'Experimental',
    }
    assert key not in settings(catalogue['models']['Euler'])
    catalogue_text = run(COMMON, '--list-options').stdout
    assert key in catalogue_text and 'ConstantTransport' in catalogue_text

    def report_policy(case, policy, origin, version):
        data = json.loads(run(COMMON, '--case', case, '--dry-run', '--json').stdout)
        resolved = settings(data)
        assert resolved[key]['value'] == policy and resolved[key]['origin'] == origin
        assert resolved['checkpoint/format']['value'] == f'NavierStokes-v{version}'
        if version == 2:
            assert resolved[key]['qualification'] == 'Experimental'
            assert any('monotonicity' in warning for warning in data['warnings'])

    report_policy(TUBE, 'PositiveTrace', 'default', 1)
    historic = solve(TUBE, root / 'implicit')
    explicit = clone(root, TUBE, 'explicit')
    set_temperature_evaluation(explicit, 'PositiveTrace')
    report_policy(explicit, 'PositiveTrace', 'input', 1)
    assert final_checkpoint(solve(explicit, root / 'explicit-run')).read_bytes() == final_checkpoint(historic).read_bytes()
    edit(explicit, SCHEMES, 'temperatureEvaluation PositiveTrace', 'temperatureEvaluation Unknown')
    reject(explicit, key, '--dry-run')
    euler = euler_source(root)
    with (euler / SCHEMES).open('a', encoding='utf-8') as stream:
        stream.write('\nviscous { temperatureEvaluation ConstantTransport; }\n')
    reject(euler, 'unknown parameter or block', '--dry-run')

    hot = clone(root, TUBE, 'hot-cold')
    donor = thermal_seed(root, hot)
    donor_before = donor.read_bytes()
    reject(hot, 'temperature')
    set_temperature_evaluation(hot, 'ConstantTransport')
    report_policy(hot, 'ConstantTransport', 'input', 2)
    edit(hot, SCHEMES, 'flux Rusanov', 'flux HLLC')
    reject(hot, 'convection/flux', '--dry-run')
    edit(hot, SCHEMES, 'flux HLLC', 'flux Rusanov')
    edit(hot, THERMO, 'mu 0.002; k 0.05;', 'mu 0.00010637; k 0.3888;')
    edit(hot, SOLUTION, 'finalTime 0.00045', 'finalTime 0.0005')
    initial = prepare(hot)['initialAssembly']
    assert initial['physicalTime'] == initial['accepted'] == initial['rejected'] == 0
    full = solve(hot, root / 'full')
    edit(hot, CONTROL, 'finalCheckpoint true;', 'finalCheckpoint true; stopAfter 2;')
    paused = solve(hot, root / 'paused')
    paused_bytes = final_checkpoint(paused).read_bytes()
    edit(hot, CONTROL, f'type InitializeFrom; file "{donor}"; sourceModel Euler; '
         f'sourceBoundaryConditions "{root / "temperature-source" / BOUNDARIES}";',
         f'type Restart; file "{final_checkpoint(paused)}";')
    edit(hot, CONTROL, ' stopAfter 2;', '')
    assert prepare(hot)['initialAssembly']['accepted'] == 2
    resumed = solve(hot, root / 'resumed')
    for file in ('checkpoints/final.chk', 'fields/final.vtu', 'convergence/balances.csv'):
        assert (full / file).read_bytes() == (resumed / file).read_bytes(), file
    edit(hot, SCHEMES, 'temperatureEvaluation ConstantTransport', 'temperatureEvaluation PositiveTrace')
    reject(hot, 'incompatible thermal evaluation')
    for run_path in (full, resumed):
        m = metadata(run_path)
        assert m['thermalEvaluation'] == 'ConstantTransport' and m['checkpointFormat'] == 'NavierStokes-v2'
        assert m['status'] == 'COMPLETED' and m['physicalTime'] == .0005
    assert donor.read_bytes() == donor_before and final_checkpoint(paused).read_bytes() == paused_bytes
    assert 'ConstantTransport' in (full / 'summary.txt').read_text(encoding='utf-8')
    html = root / 'thermal.html'
    run(sys.executable, REPORT, 'report', full, html)
    for marker in ('ConstantTransport', 'NavierStokes-v2', 'monotonicity'):
        assert marker in html.read_text(encoding='utf-8'), marker

    heat = clone(root, HEAT, 'heat')
    set_temperature_evaluation(heat, 'ConstantTransport')
    assert metadata(solve(heat, root / 'heat-run'))['thermalEvaluation'] == 'ConstantTransport'
    edit(heat, BOUNDARIES, 'temperature 300', 'temperature 0')
    reject(heat, 'positive')
    bad_mean = clone(root, TUBE, 'bad-mean')
    set_temperature_evaluation(bad_mean, 'ConstantTransport')
    edit(bad_mean, INITIAL, 'density 1.2', 'density 0')
    reject(bad_mean, 'uniform/density')
    historic_restart = clone(root, TUBE, 'historic-restart')
    configure_start(historic_restart, 'Restart', final_checkpoint(historic))
    set_temperature_evaluation(historic_restart, 'ConstantTransport')
    reject(historic_restart, 'incompatible thermal evaluation')


SUITES = {'configuration': config, 'preparation': preparation, 'execution': execution,
          'continuation': continuation, 'initialization': initialization, 'thermal_policy': thermal_policy}

if __name__ == '__main__':
    test = SUITES[sys.argv[5]]
    if len(sys.argv) > 6:
        directory = Path(sys.argv[6]).resolve()
        directory.mkdir()
        test(directory)
    else:
        with tempfile.TemporaryDirectory(prefix='cfd-compressible-case-') as name:
            test(Path(name))
