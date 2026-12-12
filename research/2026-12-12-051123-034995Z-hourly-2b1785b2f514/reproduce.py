"""Replay the frozen primary and both arithmetic audits into a new directory."""
import hashlib
import json
import subprocess
import sys
from pathlib import Path

SOURCE = Path(__file__).resolve().parent


def fingerprint(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    output = Path(sys.argv[1]).resolve()
    for filename, expected in json.loads((SOURCE / 'freeze.json').read_text()).items():
        if fingerprint(SOURCE / filename) != expected:
            raise ValueError(f'Frozen source differs: {filename}')
    subprocess.run([sys.executable, '-B', SOURCE / 'run.py', output], check=True)
    reference = json.loads((SOURCE / 'primary' / 'status.json').read_text())
    replay = json.loads((output / 'status.json').read_text())
    if len(replay) != len(reference):
        raise ValueError('Replay returned a different number of jobs')
    for before, after in zip(reference, replay, strict=True):
        for field in ('index', 'N', 'arm', 'sha256', 'state'):
            if before[field] != after[field]:
                raise ValueError(f'Replay differs at {before["index"]}-{before["arm"]} in {field}')
        if after['state'] != 'complete':
            raise ValueError(f'Job incomplete: {after}')
    for script, expected in [('independent.py', 'verified.json'), ('structural.py', 'structural.json')]:
        replayed = subprocess.check_output([sys.executable, '-B', SOURCE / script, output])
        if replayed != (SOURCE / expected).read_bytes():
            raise ValueError(f'{script} returned different evidence')
    print('All 16 primary payloads and both arithmetic audits matched.')


if __name__ == '__main__':
    main()
