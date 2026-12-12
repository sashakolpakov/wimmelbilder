"""Test the promised-radicand corollary on the same finite challenge cases."""
import argparse
from collections import Counter
from fractions import Fraction
import json
import math
from pathlib import Path
import sys

from sympy import nextprime, sqrt_mod
from check_challenge import class_table


def first_promised_prime(n):
    a = 1
    while True:
        a = int(nextprime(a))
        if a % 24 == 1 and math.gcd(a,n) == 1:
            roots = list(map(int,sqrt_mod(a,n,all_roots=True)))
            if roots:
                return a, roots


def inspect(row):
    from original_verifier import canonical
    from public_zero_masks import root_of_product
    n, primes = row['N'],row['pool']
    a, expected = first_promised_prime(n)
    out = []
    for s in (2,6):
        group = class_table(n,s,primes)
        forms = group['forms']
        jroot = min(sqrt_mod(-s*n,a,all_roots=True))
        conjugate_j = (a,-2*jroot,(jroot*jroot+s*n)//a)
        ji = forms.index(canonical(*conjugate_j))
        assert ji in group['squares']
        for ref in row['records']:
            if ref['s_b'] != s:
                continue
            b,t = ref['b'],ref['t']
            B = group['by_prime'][b][0]
            quotients = Counter()
            ticket_count = 0
            for T in group['by_prime'].get(t,[]):
                target = group['mul'](group['mul'](ji,B),T)
                for C in group['squares'].get(target,[]):
                    assert ref['native_roots']
                    x,y,z = forms[C]
                    k=0
                    while math.gcd(x+y*k+z*k*k,n) != 1:
                        k+=1
                    half = (x+y*k+z*k*k,y+2*k*z,z)
                    protected = root_of_product(half,[conjugate_j,forms[B],forms[T]],group['disc'],n)
                    answer = min(ref['native_roots'])
                    quotient = protected*pow(answer,-1,n) % n
                    quotients[quotient]+=1
                    quotients[n-quotient]+=1
                    ticket_count += 1
            assert (sorted(quotients) == expected if ref['native_roots'] else not quotients)
            assert not quotients or len(set(quotients.values())) == 1
            mass = ticket_count*Fraction(row['orders'][str(s)]['coin'])/(group['denominator']*len(primes))
            assert mass == Fraction(ref['pair_mass'])
            out.append(dict(b=b,t=t,answer=min(ref['native_roots'],default=None),
                            quotients=dict(quotients),pair_mass=str(mass)))
    return dict(N=n,A=a,roots=expected,records=out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('arithmetic',type=Path)
    parser.add_argument('endpoints',type=Path)
    parser.add_argument('directory',type=Path)
    args = parser.parse_args()
    sys.path[:0] = [str(args.arithmetic.resolve()),str(args.endpoints.resolve())]
    cases = json.loads((args.directory/'challenge.json').read_bytes())
    selected = json.loads((args.directory/'two-fields.json').read_bytes())['selected']
    if selected is not None:
        cases.append(selected)
    print(json.dumps([inspect(row) for row in cases],indent=2))
