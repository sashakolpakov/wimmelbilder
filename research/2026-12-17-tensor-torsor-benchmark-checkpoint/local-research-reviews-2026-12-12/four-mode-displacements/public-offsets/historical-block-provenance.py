"""Read-only frozen-source and assignment audit; no arithmetic workers are run.

Usage: python3 -B historical-block-provenance.py BLOCK_DIRECTORY
The live mirror is read in one SQLite transaction, including its WAL.
"""
import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import runpy
import sqlite3
import zlib

HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def audit(folder):
    folder = Path(folder).resolve()
    frozen_bytes = (folder / 'freeze.json').read_bytes()
    freeze = json.loads(frozen_bytes)
    receipt = json.loads((folder / 'source-archive.json').read_bytes())
    packed = (folder.parent / 'source-archives' / receipt['archive']).read_bytes()
    require(digest(packed) == receipt['archive_sha256'], 'archive digest differs')
    verifier = runpy.run_path(str(HERE / 'historical-cycle-source-archive.py'))
    members = verifier['verify'](packed, frozen_bytes)
    require(digest(members['freeze.json']) == receipt['freeze_sha256'], 'original freeze digest differs')
    require(len(members) == receipt['verified_members'], 'archive member count differs')
    require(freeze['block'] == receipt['block'], 'archive block differs')
    require(freeze['queue_sha256'] == '8a55f381636859d63ab568851f5147eb4af091233100f25f59191fc13923d289',
            'dispatcher mapping requires review for this revision')
    require(freeze['sources']['historical-cycle-sections.py'] ==
            '4145883d7067363c7177bb51cc060d6caddfcb245517d2537a57affd18fe60ac' and
            freeze['sources']['historical-tensor-ten-hour.py'] ==
            '3d8fdb1f8ec12416435aee76d50eac3b10661e8507fb0e0ca3c825196b23ea2d',
            'parameter mapping requires review for this revision')
    config, inputs = freeze['policy'], freeze['inputs']
    require(len({x['name'] for x in inputs}) == len(inputs), 'duplicate input name')
    for item in inputs:
        require(digest(item['n'].encode()) == item['sha256'], 'input digest differs')
    cm_inputs = [x for x in inputs if x['sha256'] in config['cm_models']]
    by_kind = {k: cm_inputs if k == 'cm' else inputs for k in config['workers']}
    counts, input_counts, completed, next_ord, backend = Counter(), Counter(), Counter(), Counter(), Counter()
    commitment, hits = hashlib.sha256(), []
    # Pin the WAL-visible prefix; immutable=1 would ignore a live mirror's WAL.
    with sqlite3.connect((folder / 'trials.sqlite3').as_uri() + '?mode=ro', uri=True) as db:
        db.execute('BEGIN')
        require(db.execute('PRAGMA quick_check').fetchall() == [('ok',)], 'ledger quick check failed')
        for kind, ordinal, label, seed, state, started, ended, blob in db.execute(
                'SELECT kind,ord,label,seed,state,started,ended,payload FROM trials ORDER BY kind,ord'):
            require(kind in by_kind and ordinal == next_ord[kind], 'missing or unknown assignment')
            next_ord[kind] += 1
            trial, index = divmod(ordinal, len(by_kind[kind]))
            item = by_kind[kind][index]
            require(seed == trial and label == item['name'], 'input/seed assignment differs')
            require(state in {'running', 'clear', 'hit', 'interrupted', 'error'}, 'unknown state')
            logical = [kind, ordinal, label, seed, state, started, ended, digest(blob) if blob else None]
            commitment.update(json.dumps(logical, separators=(',', ':')).encode() + b'\n')
            counts[kind + '/' + state] += 1
            input_counts[kind, label, state] += 1
            if state not in {'clear', 'hit'}:
                continue
            row = json.loads(zlib.decompress(blob))
            require(bool(row['hits']) == (state == 'hit'), 'hit state differs from payload')
            require(ended is not None and ended >= started, 'invalid completion timestamp')
            if kind == 'tensor':
                require(row['bound'] == config['tensor_bounds'][trial % len(config['tensor_bounds'])], 'tensor bound differs')
                require(row['cpu_clock']['backend'] == config['cpu_clock'], 'tensor backend differs')
                backend[row['cpu_clock']['backend']] += 1
                require([c for g in row['comparison_groups'] for c in g['columns']] == list(row['tests']),
                        'comparison groups do not partition sections')
            elif kind == 'cm':
                require(row['bound'] == config['cm_bounds'][trial % len(config['cm_bounds'])], 'CM bound differs')
                models = config['cm_models'][item['sha256']]
                require(row['cm_model'] == models[(trial // len(config['cm_bounds'])) % len(models)], 'CM model differs')
            else:
                bounds = [[250000, 30000000], [1000000, 160000000], [3000000, 600000000]][trial % 3]
                sigma = 6 + int.from_bytes(hashlib.sha256(
                    f"historical-continuous-v1/{freeze['block']}/ecm/{item['n']}/{trial}".encode()).digest()[:12], 'big')
                require(row['bounds'] == bounds and row['bound'] == bounds[0], 'ECM bounds differ')
                require(int(row['sigma']) == sigma, 'ECM sigma differs')
            completed[kind] += 1
            if row['hits']:
                for _, factor in row['hits']:
                    require(1 < int(factor) < int(item['n']) and int(item['n']) % int(factor) == 0, 'invalid divisor')
                hits.append(dict(kind=kind, ordinal=ordinal, label=label, seed=seed,
                                 decimal_sha256=item['sha256'], row=row, n=item['n']))
    winner_path = folder / 'winner.json'
    winner_binding = 'no_winner_receipt'
    if winner_path.is_file():
        winner = json.loads(winner_path.read_bytes())
        require(winner['block'] == freeze['block'] and winner['kind'] in by_kind,
                'winner block or method differs from freeze')
        require(type(winner['seed']) is int and winner['seed'] >= 0, 'invalid winner seed')
        matching_inputs = [r for r in by_kind[winner['kind']] if r['name'] == winner['label']]
        require(len(matching_inputs) == 1 and winner['n'] == matching_inputs[0]['n'],
                'winner input differs from freeze')
        require(bool(winner['row']['hits']), 'winner has no hits')
        for _, factor in winner['row']['hits']:
            require(1 < int(factor) < int(winner['n']) and int(winner['n']) % int(factor) == 0,
                    'invalid winner divisor')
        checks = [dict(source=tag, divisor=str(f), cofactor=str(int(winner['n']) // int(f)))
                  for tag, f in winner['row']['hits']]
        require(winner['replay_checks'] == checks, 'winner division records differ')
        candidates = [r for r in hits if all(winner[k] == r[k] for k in ('kind', 'label', 'seed', 'n', 'row'))]
        if not candidates and not hits:
            winner_binding = 'awaiting_discovery_row_in_mirror'
        else:
            require(winner['block'] == freeze['block'] and len(candidates) == 1, 'winner does not bind to unique discovery row')
            winner_binding = 'bound_to_discovery_row; independent replay output requires separate evidence'
    return dict(schema=1, as_of_utc=datetime.now(timezone.utc).isoformat(), block=freeze['block'],
                state='candidate_readback_due' if hits or winner_path.is_file() else 'prefix_verified',
                freeze_sha256=digest(members['freeze.json']), archive_sha256=digest(packed),
                verified_archive_members=len(members), source_sha256=digest(Path(__file__).read_bytes()),
                ledger_snapshot=dict(logical_rows_sha256=commitment.hexdigest(), assigned=dict(next_ord),
                                     counts=dict(counts), input_counts=[[*k, v] for k, v in sorted(input_counts.items())],
                                     completed=dict(completed), tensor_backends=dict(backend)),
                candidate_rows=[{k: v for k, v in r.items() if k not in {'row', 'n'}} for r in hits],
                winner_binding=winner_binding,
                scope='Frozen source and recorded assignment provenance only; prefix counts are not a terminal result.',
                replay_requirement='The frozen dispatcher compares repeat hits and coordinate hash before writing winner.json, '
                    'but does not retain the repeat payload or replay timestamps. A separate replay receipt is required '
                    'to independently inspect that execution; winner replay_checks record exact divisions only.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    print(json.dumps(audit(parser.parse_args().folder), indent=2, sort_keys=True))
