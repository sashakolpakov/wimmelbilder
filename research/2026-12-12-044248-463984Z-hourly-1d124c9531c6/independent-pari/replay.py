"""Post-outcome all-orientation replay of four fresh divisor-window searches.

Python 3.10+ and PARI/GP on PATH. Run from any directory. No factor key or
primary search module is used. The adjacent arithmetic engine is unchanged
from the independent two-input divisor-window replay.
"""
import hashlib
import json
from pathlib import Path
import sys

from pari_window_replay import check


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def replay(folder):
    engine = Path(__file__).with_name('pari_window_replay.py')
    engine_hash = digest(engine)
    assert engine_hash == '1e193e5336d4cb2f29974b756e2a1d76c9ab0bb5c1d90ad6cb6b2e1aebcbdc9b'
    source_names = ('protocol.txt', 'environment-amendment.txt', 'moduli.json',
                    'search-closure-before-key.json')
    hashes = {name: digest(folder / name) for name in source_names}
    fixtures = json.loads((folder / 'moduli.json').read_text())
    assert [(f['index'], f['bits']) for f in fixtures] == [(0,40),(1,40),(2,48),(3,48)]
    report = []
    for fixture in fixtures:
        panel = folder / f"panel-{fixture['index']}"
        for name in ('public-rectangles.json', 'acquisition.json', 'windows.json',
                     'acquisition-status.json', 'windows-status.json'):
            hashes[str((panel / name).relative_to(folder))] = digest(panel / name)
        for phase in ('acquisition', 'windows'):
            status = json.loads((panel / f'{phase}-status.json').read_text())
            assert status['status'] == 'complete' and status['exit_code'] == 0
            assert digest(panel / f'{phase}.json') == status['output_sha256']
        actual, = json.loads((panel / 'acquisition.json').read_text())['panels']
        rectangle_rows = [
            {'lower': lower['lower_primes'], 'upper': upper['upper_primes'], 'v': upper['v']}
            for lower in actual['lowers'] for upper in lower['upper']
        ]
        projected = {'N': actual['N'], 'rectangles': rectangle_rows}
        saved, = json.loads((panel / 'public-rectangles.json').read_text())
        primary, = json.loads((panel / 'windows.json').read_text())
        assert saved == projected and actual['N'] == primary['N'] == fixture['N']
        assert len({(r['lower'][1], r['v']) for r in rectangle_rows}) == len(rectangle_rows)
        decision = check(projected, primary)
        decision['all_primary_multiplier_records'] = sum(len(row['records']) for row in primary['rows'])
        decision['mixed_primary_multiplier_records'] = sum(
            rec['mixed'] for row in primary['rows'] for rec in row['records'])
        report.append(decision)
    return {'scope': 'Post-outcome completeness replay of all four prespecified primary panels. Each sign-pair set has a separate exact integer cardinality check.',
            'engine_sha256': engine_hash, 'input_sha256': hashes, 'panels': report}


if __name__ == '__main__':
    default = Path(__file__).resolve().parent.parent
    print(json.dumps(replay(Path(sys.argv[1]) if len(sys.argv)>1 else default), indent=2))
