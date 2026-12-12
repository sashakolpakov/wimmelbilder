"""Exact finite enumeration. Standard library only."""
from fractions import Fraction
from math import gcd, isqrt
import json


def ceil_div(a, b):
    return -(-a // b)


def is_prime(n):
    return n > 1 and all(n % j for j in range(2, isqrt(n) + 1))


def sample_table(n, x, height, modulus, z, rough):
    slots = 1 + ceil_div(height, modulus)
    table = {}
    for a in range(1, modulus):
        if gcd(a, modulus) > 1:
            continue
        first_u = x + (a-x) % modulus
        us = range(first_u, 2*x, modulus)
        b = n * pow(a, -1, modulus) % modulus
        counts = [0] * 5
        for u in us:
            first_v = ceil_div(n, u)
            first_v += (b-first_v) % modulus
            for j in range(slots):
                v = first_v + modulus*j
                if u*v > n + x*height:
                    continue
                counts[0] += 1
                if not rough[z][u] or not rough[z][v]:
                    continue
                counts[1] += 1
                if gcd(u,v) > 1:
                    continue
                counts[2] += 1
                counts[3] += int(1 < gcd(n,u) < n or 1 < gcd(n,v) < n)
                counts[4] += int(u*v == n)
        tickets = len(us) * slots
        if counts[2]:
            accept = Fraction(counts[2], tickets)
            assert Fraction(1,tickets) / accept == Fraction(1,counts[2])
        table[a] = counts
    return table


def check(n):
    x = isqrt(n)
    heights = sorted({0, 1, min(64,x//8), min(512,x//8)})
    moduli = [m for m in (17,31,35) if gcd(m,n)==1]
    zs = (5,13)
    rough = {z:[all(k % p for p in range(2,z+1) if is_prime(p)) for k in range(3*x+10)]
             for z in zs}
    direct = {}
    for m in moduli:
        for h in heights:
            for z in zs:
                direct[m,h,z] = {a:[0]*5 for a in range(1,m) if gcd(a,m)==1}
    for u in range(x, 2*x):
        lo = (n-1)//u+1
        for v in range(lo, (n+x*heights[-1])//u + 1):
            error = u*v-n
            for m in moduli:
                if error % m:
                    continue
                for h in heights:
                    if error > x*h:
                        continue
                    for z in zs:
                        row = direct[m,h,z][u%m]
                        row[0] += 1
                        if not (rough[z][u] and rough[z][v]):
                            continue
                        row[1] += 1
                        if gcd(u,v) != 1:
                            continue
                        row[2] += 1
                        row[3] += int(any(1 < gcd(n,w) < n for w in (u,v)))
                        row[4] += int(error==0)
    out = []
    for (m,h,z), reference in sorted(direct.items()):
        table = sample_table(n,x,h,m,z,rough)
        assert table == reference
        masses = [r[2] for r in table.values()]
        out.append(dict(n=n, modulus=m, height=h, sieve=z,
                        numbers_of_pairs=dict(zip(('strip','rough','coprime','gcd_hit','exact'),
                                                  map(sum,zip(*table.values())))),
                        feasible=sum(k>0 for k in masses), cells=len(masses),
                        off_target_feasible=sum(r[2]>0 and not r[4] for r in table.values()),
                        min_cell=min(masses),max_cell=max(masses),
                        per_address={a:r for a,r in table.items()}))
    return out


if __name__ == '__main__':
    assert all(map(is_prime,(1009,1427,10007,15013)))
    data = [row for n in (1009*1427,10007*15013,10125) for row in check(n)]
    print(json.dumps(data, sort_keys=True, separators=(',',':')))
