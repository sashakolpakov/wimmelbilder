"""Grade ordinary one-origin scores and run the independent public root-class screen."""
import csv
import hashlib
import json
import math
import subprocess
import sys
from fractions import Fraction
from pathlib import Path
from time import perf_counter

from flint import arb, ctx

from ordinary_critical_chord_score import public_hypotheses, score_grade

HERE = Path(__file__).resolve().parent


def class_screen(n, D):
    """The factors and all rank/quantizer data are hidden from this routine."""
    started = perf_counter()
    setup_gcd = math.gcd(n,D)
    roots = public_hypotheses(n,D)
    hits = {setup_gcd} if 1 < setup_gcd < n else set()
    residues = set()
    for m,H in roots:
        for a in range(1,m+1,2):
            if m%a == 0:
                r = H*pow(a,-1,D)%D
                residues.update((r, D-r))
    tested = 0
    for r in sorted(residues):
        first = r if r>=2 else r+D
        for x in range(first,math.isqrt(n)+1,D):
            tested += 1
            if n%x == 0:
                assert 1<x<n
                hits.add(x)
    if roots and not hits:
        mmax=max(m for m,H in roots)
        cap=Fraction(D*D,2*n*(D-mmax))
    else:
        cap=None if hits else Fraction(0)
    return dict(tested=tested, classes=len(residues),
                proper_divisors=list(map(str,sorted(hits))),
                clearance_bound=str(cap) if cap is not None else None,
                seconds=perf_counter()-started)


def certified_arm(n):
    gp_input = (f'default(parisizemax,536870912);default(nbthreads,1);\n'
                f'D=precprime({math.isqrt(n)//4});print(D);print(isprime(D));\n')
    run=subprocess.run(['gp','-qf','-s','96M'],input=gp_input,text=True,
                       capture_output=True,check=True)
    lines=run.stdout.strip().splitlines()
    if len(lines)!=2 or lines[-1]!='1':
        raise ArithmeticError('Arm primality verification failed')
    return int(lines[0])


def grade(label,p,q,D,source):
    n=p*q
    check=class_screen(n,D)
    g=score_grade(p,q,D)
    if g['aligned_pairs'] and not check['proper_divisors']:
        raise AssertionError('Every short product must give a public split')
    if check['clearance_bound'] is not None:
        cap=Fraction(check['clearance_bound'])
        for h in g['hypotheses']:
            x=arb(h['gain'])
            if cap==0:
                assert x.is_zero()
            else:
                assert x.abs_upper() < arb(cap.numerator)/cap.denominator
    return dict(label=label,source=source,n=str(n),screen=check,grade=g)


def summary(rows):
    gs=[arb(row['grade']['mean_gain']) for row in rows]
    return dict(ordinary_inputs=len(rows), unique_moduli=len(set(r['n'] for r in rows)),
                positive_gaps=sum(g>0 for g in gs),exact_zero_gaps=sum(g.is_zero() for g in gs),
                mean_gap=(sum(gs,arb(0))/len(gs)).str(12),
                minimum=min(gs,key=float).str(12),maximum=max(gs,key=float).str(12),
                short_product_inputs=sum(r['grade']['aligned_pairs']>0 for r in rows),
                inputs_with_public_divisor=sum(bool(r['screen']['proper_divisors']) for r in rows),
                unique_public_splits=len(set(r['n'] for r in rows if r['screen']['proper_divisors'])),
                trial_divisions=sum(r['screen']['tested'] for r in rows))


def main():
    ctx.prec=192
    ref=json.loads((HERE/'ordinary-critical-resonance-screen.json').read_text())
    rows={}
    summaries={}
    for bits in (8,12,16,24,40):
        cohort=[grade(r['i'],int(r['p']),int(r['q']),int(r['screen']['D']),
                'heldout-SHAKE-primes') for r in ref['generated'] if r['bits_per_prime']==bits]
        rows[str(bits)]=cohort
        summaries[str(bits)]=summary(cohort)
        print(bits,summaries[str(bits)],flush=True)
    pub_keys=json.loads((HERE.parents[1]/'cubic-reproducibility-audit'/'known-rsa'/'grading-key.json').read_text())
    large=[]
    for record in ref['known_controls']:
        n=int(record['n'])
        key=next(k for k in pub_keys if int(k['p'])*int(k['q'])==n)
        large.append(grade(key['challenge'],int(key['p']),int(key['q']),int(record['D']),
                           'known-RSA-population'))
    control=json.loads((HERE/'canonical-live-ordinary-input.json').read_text())
    n=int(control['n'])
    D=certified_arm(n)
    large.append(grade('ordinary-4099',int(control['p']),int(control['q']),D,'ordinary-ECPP-population'))
    hard=[]
    for r in ref['unknown_challenges']:
        n,D=int(r['n']),int(r['D'])
        result=class_screen(n,D)
        hard.append(dict(label=r['label'],bits=n.bit_length(),D=str(D),**result))
        if result['proper_divisors']:
            print('Verified challenge split',r['label'],result['proper_divisors'],flush=True)
    for r in large:print(r['label'],r['grade']['mean_gain'],r['screen']['proper_divisors'],flush=True)
    print('challenge divisor tests',sum(r['tested'] for r in hard),flush=True)
    out=dict(protocol_sha256=hashlib.sha256((HERE/'ordinary-critical-score-grading-protocol.md').read_bytes()).hexdigest(),
             generation_protocol_sha256=ref['protocol_sha256'],summaries=summaries,ordinary=rows,
             large_factor_graded=large,unknown_modulus_only=hard)
    (HERE/'ordinary-critical-score-benchmark.json').write_text(json.dumps(out,indent=2)+'\n')


if __name__=='__main__':
    main()
