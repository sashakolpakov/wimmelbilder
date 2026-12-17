"""Grade the 4,096-coefficient scan and bound the union of its possible bad primes."""

from collections import defaultdict
import json
from math import comb, gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MODULE = run_path(str(HERE/'tensor-adaptive-low-index.py'))
MENU = (5,7,11,13,17,19,23,29,31,37,41,43)


def support(H):
    coefficients = dyadic = all_heights = 0
    for d in MENU:
        g=(d-1)//2
        coefficients += sum(m+g+2*(m//d) for m in range(1,H+1))
        for h in range(1,H//g+1):
            m=h*g-1
            # Upper bound for every nonzero minor, including a largest-rank one.
            bits=g*(m+g+2*(m//d)) + (g*g.bit_length()+1)//2
            all_heights += bits
            if h & (h-1) == 0:
                dyadic += bits
    return dict(coefficient_bits=coefficients, dyadic_determinants_bits=dyadic,
                all_rank_witnesses_bits=all_heights)


def grade():
    records=[json.loads(line) for line in (HERE/'tensor-adaptive-low-index.jsonl').read_text().splitlines()]
    assert len(records)==100
    totals=defaultdict(lambda:dict(rows=0,tests=0,splits=0,cpu=0.0,found_by_det=0,found_by_coeff=0))
    for rec in records:
        n=int(rec['n'])
        assert all(1<int(r['divisor'])<n and n%int(r['divisor'])==0 for r in rec['hits'])
        totals_for_panel=totals[rec['panel']]
        totals_for_panel['rows']+=1
        totals_for_panel['cpu']+=rec['cpu']
        totals_for_panel['tests']+=len(rec['determinant_gcds'])+rec['coefficient_limit']
        totals_for_panel['splits']+=bool(rec['hits'])
        totals_for_panel['found_by_det']+=any(r['kind']=='determinant' for r in rec['hits'])
        totals_for_panel['found_by_coeff']+=any(r['kind']=='coefficient' for r in rec['hits'])
        g=(rec['degree']-1)//2
        # Independent closed formula for the first dyadic matrices.
        local={}
        d=rec['degree']
        for m in range(8*g):
            local[m]=sum(comb(2*j,j)*comb(m+g,d*j+g)*pow(4,-j,n)
                         for j in range(m//d+1))%n
        for h, divisor in rec['determinant_gcds']:
            if h<=8:
                m=MODULE['fmpz_mat'](g,g,[local.get(i*h-j,0) for i in range(1,g+1)
                                           for j in range(1,g+1)])
                assert gcd(int(m.det()),n)==int(divisor)
    output=dict(summary=dict(totals),bit_upper_bounds=support(4096))
    print(json.dumps(output,indent=2))
    Path(__file__).with_suffix('.json').write_text(json.dumps(output,indent=2)+'\n')


if __name__=='__main__':
    grade()
