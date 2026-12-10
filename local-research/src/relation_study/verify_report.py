"""Rebuild each recorded toy field and check its saved local certificates."""
import argparse
import hashlib
import json
from pathlib import Path
from .balanced_field import anchors,make_field,rank2,verify_witness


def verify(path):
    report=json.loads(Path(path).read_text())
    n=report['N'];anchor=anchors(n)
    if anchor.get('nodes')!=report['anchor_nodes'] or anchor.get('v')!=report['fixed_anchor_v']:
        raise ValueError('anchor mismatch')
    counts={'fields':0,'factor_exits':0,'irreducibility_attempts':0}
    for row in report['rows']:
        f=make_field(n,anchor,row['seed'],max_attempts=1000)
        if f['exit']!=row['exit'] or f.get('irreducibility_attempts',0)!=row['irreducibility_attempts']:
            raise ValueError('reconstruction or work-count mismatch for seed '+str(row['seed']))
        counts['irreducibility_attempts']+=f.get('irreducibility_attempts',0)
        if f['exit']!='field':
            v=f.get('factor')
            if v is not None:
                if v!=row['factor'] or not (1<v<n and n%v==0):raise ValueError('bad factor')
                counts['factor_exits']+=1
            continue
        coeff=json.dumps(f['F_coefficients'],separators=(',',':')).encode()
        if hashlib.sha256(coeff).hexdigest()!=row['field_sha256']:raise ValueError('field hash mismatch')
        cert=row['independent_witnesses']
        if not all(verify_witness(f,w) for w in cert):raise ValueError('invalid local witness')
        if rank2([tuple(w['row']) for w in cert])!=row['local_witness_rank']:
            raise ValueError('rank mismatch')
        counts['fields']+=1
    if counts['fields']!=report['fields_constructed'] or counts['factor_exits']!=report['verified_factor_exits']:
        raise ValueError('summary counts mismatch')
    if counts['irreducibility_attempts']!=report['irreducibility_attempts_total']:
        raise ValueError('total work mismatch')
    return counts


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',default='var/local-research/results/relations/balanced-fields-100.json')
    args=ap.parse_args()
    print(json.dumps(verify(args.input),indent=2))


if __name__=='__main__':main()
