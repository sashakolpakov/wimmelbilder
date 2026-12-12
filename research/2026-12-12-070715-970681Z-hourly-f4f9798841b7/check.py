"""Run from the evidence directory, printing exhaustive tiny checks as JSON."""
from collections import Counter, defaultdict
from hashlib import sha256
from math import gcd, prod
from random import Random
import json

from projectors import Coset, jacobi


def run(rows):
    base = Coset(rows)
    M = base.period
    observations = {r: tuple(jacobi(h,r) for h in rows) for r in range(1,M,2)}
    counts = Counter()
    fingerprint = sha256()
    rng = Random(20261212377 + sum(rows))
    for g in range(1,M+1):
        if M % g:
            continue
        cosets = defaultdict(list)
        for r in observations:
            cosets[r%g].append(r)
        for a, pts in sorted(cosets.items()):
            cell = Coset(rows,a,g)
            counts['odd_cosets'] += 1
            buckets = defaultdict(list)
            for r in pts:
                flags = frozenset(j for j,(b,m,f,i) in enumerate(cell.blocks) if gcd(r,b)>1)
                buckets[flags].append(r)
            for negative in range(1 << len(rows)):
                all_active,pivot0 = cell.profile(negative,cell.forced)
                # This group is exactly the coset points whose free blocks are units.
                assert frozenset(cell.forced) in buckets
                hard_mass = soft_mass = 0
                counts['coset_sign_menus'] += 1
                for flags,group in buckets.items():
                    active,pivots = cell.profile(negative,flags)
                    vals = [tuple(-v if negative>>i&1 else v for i,v in enumerate(observations[r]))
                            for r in group]
                    observed = [prod(1+v for v in row) for row in vals]
                    good = [all(v != -1 for v in row) for row in vals]
                    assert all(n==(1<<len(active)) * int(ok) for n,ok in zip(observed,good))
                    if pivots is None:
                        assert sum(observed)==0
                    else:
                        assert sum(good)*(1 << len(pivots))==len(group)
                        if pivot0 is not None:
                            assert len(active)-len(pivots)<=len(all_active)-len(pivot0)
                    counts['pointwise_sign_tests'] += len(group)
                    counts['flag_fibers'] += 1
                    soft_mass += sum(observed)
                    hard_mass += sum(all(v==1 for v in row) for row in vals)
                if len(all_active)==len(rows) and pivot0 is not None:
                    assert hard_mass*(1<<len(pivot0))==len(buckets[frozenset(cell.forced)])
                else:
                    assert hard_mass==0
                if pivot0 is None and soft_mass:
                    counts['positive_soft_incompatible_unit'] += 1
                if hard_mass:
                    counts['positive_hard'] += 1
                if soft_mass:
                    counts['positive_soft'] += 1
                fingerprint.update(f'{g} {a} {negative} {hard_mass} {soft_mass}\n'.encode())
                if g in (1,4,7,12) and a in (0,1,3):
                    for soft in (False,True):
                        if (soft and pivot0 is None) or (not soft and not hard_mass):
                            continue
                        for _ in range(4):
                            r = cell.sample(negative,soft,rng)
                            assert r%g==a and r in observations
                            row = [v * (-1 if negative>>i&1 else 1) for i,v in enumerate(observations[r])]
                            assert all(v>=0 if soft else v==1 for v in row)
                            counts['seeded_positive_draws'] += 1
    return {'rows':rows,'period':M,**counts,'integer_masses_sha256':fingerprint.hexdigest()}


if __name__=='__main__':
    print(json.dumps([run(h) for h in [[10,28,55],[15,21,35],[1,9,18,45],[12,20,28]]],indent=2))
