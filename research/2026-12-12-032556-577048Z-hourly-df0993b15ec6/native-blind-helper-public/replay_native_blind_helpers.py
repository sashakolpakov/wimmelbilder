#!/usr/bin/env python3
"""Replay the frozen experiments in a NEW directory, preserving all source records.

Requires Python 3.8+ and PARI/GP on PATH. This wrapper changes only each
archived engine's literal /tmp output directory to its own script directory.
It does not change random seeds, arithmetic, caps, inputs, or selection rules.
"""
from pathlib import Path
import argparse
import hashlib
import json
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def portable_engine(source, destination):
    text = source.read_text()
    old = "ROOT=Path('/tmp')"
    assert text.count(old) == 1
    destination.write_text(text.replace(old, "ROOT=Path(__file__).resolve().parent"))


def selected_rows(data, kind):
    """Compare arithmetic, including every miss, without timings/path metadata."""
    rows = []
    for row in data['rows']:
        out = {k: row[k] for k in ('index', 'N', 'public_square')}
        if 'generator' in row:
            out['generator'] = row['generator']
        if 'regular_seed' in row:
            out['regular_seed'] = row['regular_seed']
        if kind == 'initial':
            out['signed_error'] = row['signed_seed'].get('error')
        elif 'signed_seed' in row:
            out['signed_seed'] = row['signed_seed']
        rows.append(out)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-dir', required=True,
                        help='must not already exist; original files are untouched')
    args = parser.parse_args()
    target = Path(args.run_dir).resolve()
    target.mkdir(parents=True, exist_ok=False)
    names = (
        'native-blind-tagged-helper-protocol-20261212.json',
        'native-blind-tagfree-helper-protocol-20261212.json',
        'native-blind-tagged-helper-signed-verification-20261212.py',
        'native-blind-tagfree-helper-experiment-20261212.py',
    )
    for name in names:
        shutil.copyfile(HERE / name, target / name)
    engine = target / 'native-blind-tagged-helper-experiment-20261212.py'
    portable_engine(HERE / 'native-blind-tagged-helper-experiment-initial-20261212.py', engine)
    checks = []

    def run(script, output, kind):
        subprocess.run([sys.executable, str(target / script)], cwd=target,
                       check=True, timeout=240)
        actual = json.loads((target / output).read_text())
        expected = json.loads((HERE / output).read_text())
        match = selected_rows(actual, kind) == selected_rows(expected, kind)
        check = {'stage': kind, 'arithmetic_matches_original': match,
                 'original_sha256': digest(HERE / output),
                 'replay_sha256': digest(target / output),
                 'summary': actual['summary']}
        checks.append(check)
        assert match, (kind, 'arithmetic output changed; retain the complete replay')

    run(engine.name, 'native-blind-tagged-helper-results-20261212.json', 'initial')
    portable_engine(HERE / 'native-blind-tagged-helper-experiment-20261212.py', engine)
    # Prevent reuse of a bytecode cache for the replaced, same-named module.
    shutil.rmtree(target / '__pycache__', ignore_errors=True)
    run('native-blind-tagged-helper-signed-verification-20261212.py',
        'native-blind-tagged-helper-signed-verification-20261212.json', 'signed-replay')
    run('native-blind-tagfree-helper-experiment-20261212.py',
        'native-blind-tagfree-helper-results-20261212.json', 'tag-free')
    report = {'all_arithmetic_matches': all(c['arithmetic_matches_original'] for c in checks),
              'checks': checks,
              'note': 'Timings, script hashes and traceback paths legitimately differ; '
                      'all helpers, raw/primitive points, failures and gcds are compared.'}
    (target / 'replay-verification.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
