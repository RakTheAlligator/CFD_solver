#!/usr/bin/env python3
"""Render or compare archived compressible case configuration JSON."""

import argparse
import csv
import html
import json
import os
from pathlib import Path
from urllib.parse import quote


SECTIONS = {
    'constant/thermophysicalProperties': 'Physical models',
    'system/meshDict': 'Mesh settings',
    'constant/boundaryConditions': 'Boundary conditions',
    'system/fvSchemes': 'Numerical methods',
    'system/fvSolution': 'Solver and convergence',
    '0/initialConditions': 'Initial conditions',
    'system/controlDict': 'Initialization, output and checkpoints',
}


def load(path):
    path = Path(path)
    if path.is_dir():
        path = path / 'configuration' / 'resolvedConfig.json'
    data = json.loads(path.read_text(encoding='utf-8'))
    if data.get('schemaVersion') != 1 or data.get('kind') != 'resolved':
        raise ValueError(f'{path}: expected a resolved Euler case with schemaVersion 1')
    metadata_path = path.parent.parent / 'metadata.json'
    metadata = json.loads(metadata_path.read_text(encoding='utf-8')) if metadata_path.is_file() else {}
    return data, metadata


def format_value(value):
    if value is None:
        return '—'
    if isinstance(value, bool):
        return str(value).lower()
    return str(value)


def table(headers, rows, css=''):
    columns = ''.join(f'<th scope="col">{html.escape(key)}</th>' for key in headers)
    body = []
    for lead, values in rows:
        parts = ''.join(f'<td>{html.escape(format_value(value))}</td>' for value in values)
        body.append(f'<tr><th scope="row">{html.escape(lead)}</th>{parts}</tr>')
    return f'<div class="scroll"><table class="{css}"><thead><tr>{columns}</tr></thead><tbody>{"".join(body)}</tbody></table></div>'


def render(data, metadata, links=(), balances=()):
    def key_values(values):
        return table(('Property', 'Value'), ((key, (value,)) for key, value in values.items()))

    parameters = data['parameters']
    sections = []
    warnings = ''.join(f'<p class="warning">{html.escape(text)}</p>' for text in data.get('warnings', []))
    overview = dict(metadata)
    overview.setdefault('status', 'Configuration only')
    overview['schemaVersion'] = data['schemaVersion']
    sections.append(('Overview', warnings + key_values(overview)))
    if data['mesh'] is not None:
        sections.append(('Prepared mesh', key_values(data['mesh'])))
    if 'initialAssembly' in data:
        sections.append(('Prepared state and step estimates', key_values(data['initialAssembly'])))
    for file, label in SECTIONS.items():
        rows = [p for p in parameters if p['file'] == file]
        if not rows:
            continue
        content = table(('Parameter', 'Value', 'Default', 'Units', 'Provenance', 'Qualification'),
                        ((p['key'], (p['value'], p['default'], p['units'],
                                     p['origin'] + (' · modified' if p['modified'] else ''),
                                     p['qualification'] if p['active'] else 'Inactive')) for p in rows))
        sections.append((label, content))
    experimental = [p for p in parameters if p['active'] and p['qualification'] == 'Experimental']
    if experimental:
        sections.append(('Experimental features', table(('Parameter', 'Value'),
                                                        ((p['key'], (p['value'],)) for p in experimental))))
    if balances:
        sections.append(('Conservation balances', table(tuple(balances[0].keys()),
                         ((row['quantity'], tuple(row.values())[1:]) for row in balances))))
    if links:
        entries = ''.join(f'<li><a href="{html.escape(url, quote=True)}">{html.escape(label)}</a></li>'
                          for label, url in links)
        sections.append(('Run files', f'<ul>{entries}</ul>'))
    sections.append(('Reproducibility', key_values(data['build'])))
    nav = ''.join(f'<a href="#section-{i}">{html.escape(label)}</a>' for i, (label, _) in enumerate(sections))
    content = ''.join(f'<section id="section-{i}"><h2>{html.escape(label)}</h2>{body}</section>'
                      for i, (label, body) in enumerate(sections))
    model = 'Laminar Navier–Stokes' if metadata.get('physicalModel') == 'NavierStokesLaminar' else 'Euler'
    if model == 'Euler' and any(p['key'] == 'physics/equations' and p['value'] == 'NavierStokesLaminar'
                                for p in parameters):
        model = 'Laminar Navier–Stokes'
    return f'''<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>CFD Solver | {html.escape(data['case'])}</title>
<style>
:root {{color-scheme:light; --ink:#192630; --rule:#d8e0e5; --accent:#145d67}}
body {{font: 16px/1.5 system-ui,sans-serif; color:var(--ink); margin:0; background:#f3f6f7}}
header {{background:#152c3a;color:#fff;padding:1.55rem max(1.25rem,calc((100vw - 1200px)/2))}}
h1 {{font-size:clamp(1.65rem,4vw,2.4rem);margin:.1em 0;overflow-wrap:anywhere}}
.layout {{display:grid;grid-template-columns:14rem minmax(0,1fr);gap:1.3rem;max-width:1200px;margin:auto;padding:1.25rem}}
nav {{display:flex;flex-direction:column;align-self:start;position:sticky;top:.7rem;gap:.45rem}}
nav a {{color:var(--accent);text-decoration:none;padding:.3rem .6rem;border-left:2px solid var(--rule)}}
nav a:hover,nav a:focus-visible {{text-decoration:underline}}
section {{background:#fff;border:1px solid var(--rule);padding:1rem;margin:0 0 1rem;border-radius:.45rem;scroll-margin:.8rem}}
h2 {{font-size:1.21rem;margin:.1em 0 .7em}} .scroll {{overflow:auto}}
table {{border-collapse:collapse;width:100%;text-align:left;font-size:.88rem}}
th,td {{padding:.45rem .55rem;border-bottom:1px solid var(--rule);overflow-wrap:anywhere}}
thead th {{background:#edf4f5;white-space:nowrap}} tbody th {{font-weight:550}}
.warning {{border-left:3px solid #a76e14;padding:.5rem .7rem;background:#fff6e3}}
@media (max-width:800px) {{.layout {{display:block}} nav {{position:static;flex-flow:row wrap;margin-bottom:1rem}}}}
</style></head><body><header><div>CFD Solver · {model} simulation summary</div><h1>{html.escape(data['case'])}</h1></header>
<div class="layout"><nav aria-label="Report sections">{nav}</nav><main>{content}</main></div></body></html>'''


def comparison(a, b):
    def values(data):
        result = {f"{p['file']}:{p['key']}": p['value'] for p in data['parameters'] if p['active']}
        result.update({f'mesh:{key}': value for key, value in (data['mesh'] or {}).items()})
        return result

    left, right = values(a), values(b)
    missing = object()
    rows = []
    for key in sorted(left.keys() | right.keys()):
        before, after = left.get(key, missing), right.get(key, missing)
        if before is missing:
            state = 'Added'
        elif after is missing:
            state = 'Removed'
        else:
            state = 'Identical' if before == after else 'Changed'
        rows.append((key, '—' if before is missing else format_value(before),
                     '—' if after is missing else format_value(after), state))
    return rows


def run_files(config, output, metadata):
    if metadata.get('physicalModel') != 'NavierStokesLaminar':
        return (), ()
    source = Path(config)
    run = source if source.is_dir() else source.parent.parent
    expected = (
        ('ParaView time series', 'solution.pvd'), ('Final field', 'fields/final.vtu'),
        ('Final checkpoint', 'checkpoints/final.chk'), ('Physical time diagnostics', 'convergence/residuals.csv'),
        ('Conservation balances', 'convergence/balances.csv'), ('Resolved input', 'configuration/resolvedConfig.json'),
    )
    links = [(label, quote(os.path.relpath(run / name, output.parent))) for label, name in expected
             if (run / name).is_file()]
    path = run / 'convergence/balances.csv'
    if path.is_file():
        with path.open(encoding='utf-8', newline='') as stream:
            return links, list(csv.DictReader(stream))
    return links, ()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    report = sub.add_parser('report')
    report.add_argument('config')
    report.add_argument('output', type=Path)
    diff = sub.add_parser('compare')
    diff.add_argument('first')
    diff.add_argument('second')
    diff.add_argument('--all', action='store_true', help='include identical parameters')
    args = parser.parse_args()
    try:
        if args.command == 'report':
            data, metadata = load(args.config)
            page = render(data, metadata, *run_files(args.config, args.output, metadata))
            with args.output.open('x', encoding='utf-8') as stream:
                stream.write(page)
        else:
            print('Parameter\tA\tB\tComparison')
            for row in comparison(load(args.first)[0], load(args.second)[0]):
                if args.all or row[-1] != 'Identical':
                    print(*row, sep='\t')
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f'{error}\n')


if __name__ == '__main__':
    main()
