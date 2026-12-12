"""Finite synchronized-cell replay. Requires python-flint 0.9.0."""
from fractions import Fraction as Q
from math import gcd, isqrt
from pathlib import Path
from random import Random
import json
from flint import fmpz

HERE = Path(__file__).resolve().parent


def ceilq(value):
    return -((-value.numerator) // value.denominator)


def first_prime(n, lo, hi):
    x = max(3, ceilq(lo))
    x += (x % 2 == 0)
    while x < hi:
        if fmpz(x).is_prime() and gcd(3*n, x) == 1:
            return x
        x += 2
    return None


def quarters(S, G, cell):
    length = (Q(1, 48) - Q(1, 64)) / G
    low = Q(1, 64) + cell*length
    for scale in (1, 9):
        for offset in (0, 3):
            a = scale * S * (low + offset*length/4)
            b = scale * S * (low + (offset+1)*length/4)
            yield a, b


def construct(n):
    L = n.bit_length()
    D = 1
    powers = [1]
    while 3*D*L**8 <= n:
        D *= 3
        powers.append(D)
    S = Q(n,D)
    G = 1 << ((L*L).bit_length()-1)
    attempts = []
    r = Random(202612121430)
    while G:
        chosen = r.sample(range(G), min(16, G))
        retained = {}
        misses = 0
        for idx in range(G):
            packet = [first_prime(n, lo, hi) for lo, hi in quarters(S,G,idx)]
            misses += sum(z is None for z in packet)
            if idx in chosen:
                retained[idx] = packet
        attempts.append({'G':G, 'quartile_tests':4*G, 'empty_quartiles':misses})
        if not misses:
            return D, S, powers, attempts, [(i,retained[i]) for i in chosen]
        G //= 2
    raise RuntimeError("no eligible dyadic grid")


def minimum(C, divisors, tag):
    least = None
    active = []
    for e in divisors:
        cost = C//e + tag*e
        if least is None or cost < least:
            least, active = cost, [e]
        elif cost == least:
            active.append(e)
    return least, active


def affine_result(xs, ys):
    slope = Q(ys[1]-ys[0], xs[1]-xs[0])
    return ys[0]-slope*xs[0], slope


def decode(n,D,z,bits):
    den = 1 << bits
    lower, upper = z-Q(1,2*den), z+Q(1,2*den)
    if lower <= 0: return [], 0, 0
    power = 1
    found = set()
    positions = skipped = 0
    while power <= D:
        low = 3*D*D/(upper*power**2)
        high = 3*D*D/(lower*power**2)
        l = isqrt(low.numerator//low.denominator)
        l += l*l < low
        h = min(n-1,isqrt(high.numerator//high.denominator))
        l = max(2,l)
        if h-l+1 > 32:
            skipped += 1
        else:
            for x in range(l,h+1):
                positions += 1
                if n % x == 0:
                    found.add(x)
        power *= 3
    return sorted(found),positions,skipped


def main():
    n = json.loads((HERE/'input.json').read_text())['n']
    D,S,powers,attempts,packets = construct(n)
    # Grading starts after public cell and prime acquisition.
    grade = json.loads((HERE/'grading-input.json').read_text())
    p,q = grade['p'],grade['q']
    assert p*q==n and min(p,q)>100*n.bit_length()**8
    ds = sorted(x*r for x in (1,p,q,n) for r in powers)
    C=n*D
    G=attempts[-1]['G']
    results=[]
    scaled_ends=0
    for i, tags in packets:
        x0 = Q(1,64) + i*(Q(1,48)-Q(1,64))/G
        x1 = Q(1,64) + (i+1)*(Q(1,48)-Q(1,64))/G
        for x in (x0,x1):
            y, ee = minimum(C,ds,S*x)
            y9,ee9 = minimum(C,ds,9*S*x)
            assert y9==3*y and ee==[3*v for v in ee9]
            scaled_ends += 1
        states = [minimum(C,ds,t) for t in tags]
        ys = [s[0] for s in states]
        ee = [s[1] for s in states]
        paired = len(set(tuple(v) for v in ee[:2]))==1 and len(ee[0])==1 and ee[2]==ee[3]==[ee[0][0]//3] and ee[0][0]%3==0
        row={'cell':i,'paired':paired}
        if len(results)==0:
            row.update({'primes':tags,'heights':ys,'minimizer_lists':ee})
        l, m = affine_result(tags[:2],ys[:2]),affine_result(tags[2:],ys[2:])
        if l[1] == m[1]:
            row['parallel']=True
        else:
            z=Q(m[0]-l[0], l[1]-m[1])/S
            if paired:
                assert z==Q(3*D*D, ee[0][0]**2)
            bits=n.bit_length()+8
            zhat=Q((z*(1<<bits)+Q(1,2))//1,1<<bits)
            found,positions,skipped=decode(n,D,zhat,bits)
            row.update({'factors':found, 'scanner_positions':positions, 'skipped_large_windows':skipped})
            if paired:
                assert found and gcd(ee[0][0],n) in found
            if len(results)==0:
                row.update({'exact_crossing':str(z),'rounded_crossing':str(zhat)})
        results.append(row)
    out={'native_bits':n.bit_length(),'D':D,'D_exponent':len(powers)-1,'S':str(S),
         'grid_attempts':attempts,'selected_cells':len(results),'paired_cells':sum(r['paired'] for r in results),
         'endpoint_scale_checks':scaled_ends,'verified_splits':sum(bool(r.get('factors')) for r in results),
         'results':results}
    print(json.dumps(out,indent=2,sort_keys=True))

if __name__=='__main__':
    main()
