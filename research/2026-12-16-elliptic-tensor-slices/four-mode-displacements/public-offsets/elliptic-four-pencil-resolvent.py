"""Select a two-torsion rank contrast from a moving tensor section or a random quartic."""
import argparse
from hashlib import sha256, shake_256
import json
from math import gcd, isqrt, lcm
from pathlib import Path
import runpy
from time import process_time

from flint import fmpz, fmpz_poly

HERE = Path(__file__).resolve().parent
pencils = runpy.run_path(str(HERE / 'elliptic-four-pencil.py'))
EXPONENT = lcm(*range(1, 257))


def quartics(n, arm):
    if arm == 'hash':
        size = (n.bit_length() + 71) // 8
        for index in range(9):
            coeffs = [int.from_bytes(shake_256(f'quartic-v1:{n}:{index}:{j}'.encode()).digest(size)) % n
                      for j in range(4)]
            yield index, fmpz_poly(coeffs + [1])
        return
    for slot, m in enumerate(pencils['POWERS']):
        a = pencils['tensor_power'](n, isqrt(n), (1, 1, 1, 1), m)
        b = pencils['tensor_power'](n, isqrt(n) + 1, (1, 2, 3, 5), m+3)
        fs = [pencils['pencil'](n, a, b, part) for part in pencils['PARTS']]
        assert all(int(v) % n == 0 for v in (fs[0] - fs[1] + fs[2]).coeffs())
        for j, f in enumerate(fs):
            yield 3*slot+j, f


class Divisor(Exception):
    pass


def check(n, x):
    g = gcd(n, x)
    if 1 < g < n:
        raise Divisor(g)
    return g


def twist_multiply(n, a, b, c):
    d = (8+4*a+2*b+c) % n
    if check(n,d) == n:
        return 'zero-twist', 0
    a2, a4 = a*d % n, b*d*d % n
    base = (2*d % n, d*d % n)
    calls = 0
    def add(P, Q):
        nonlocal calls
        calls += 1
        if P is None or Q is None:
            return Q if P is None else P
        x, y = P
        u, v = Q
        if x == u:
            check(n, y-v)
            if check(n, y+v) == n:
                return None
            assert y == v
            top, bottom = 3*x*x + 2*a2*x + a4, 2*y
        else:
            top, bottom = v-y, u-x
        check(n,bottom)
        slope = top*pow(bottom, -1, n) % n
        z = (slope*slope-a2-x-u) % n
        return z, (slope*(x-z)-y) % n
    P = base
    try:
        for bit in bin(EXPONENT)[3:]:
            P = add(P,P)
            if bit == '1':
                P = add(P,base)
    except Divisor as hit:
        return str(hit.args[0]), calls
    return ('infinity' if P is None else 'regular'), calls


def run(n, arm):
    started = process_time()
    status = 'no-selection'
    row = dict(index=None, curve_additions=0, proper=None)
    try:
        if check(n,210) == n:
            raise ValueError('modulus supported only on the bad small primes')
        for index, f in quartics(n,arm):
            row['tried'] = index+1
            lead = int(f[4])
            if check(n,lead) == n:
                continue
            inv = pow(lead,-1,n)
            e,d,c,b = [int(f[k])*inv % n for k in range(4)]
            monic = fmpz_poly([e,d,c,b,1])
            disc = int(monic.discriminant())
            if check(n,disc) == n or fmpz(disc).jacobi(n) != -1:
                continue
            a2,a4,a6 = -c % n,(b*d-4*e) % n,(4*c*e-b*b*e-d*d) % n
            assert (int(fmpz_poly([a6,a4,a2,1]).discriminant())-disc) % n == 0
            row.update(index=index, resolvent=list(map(str,(a6,a4,a2,1))))
            status, row['curve_additions'] = twist_multiply(n,a2,a4,a6)
            if status.isdigit():
                row['proper'],status=status,'elliptic split'
            break
    except Divisor as hit:
        row['proper'],status=str(hit.args[0]),'setup split'
    if row['proper']:
        g = int(row['proper'])
        assert 1 < g < n and n % g == 0
        row['cofactor'] = str(n//g)
    return dict(status=status, **row, cpu_s=round(process_time()-started,6))


if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('panel',type=Path)
    parser.add_argument('out',type=Path)
    args=parser.parse_args()
    rows=[]
    for line in args.panel.read_text().splitlines():
        name, numeral = line.split()
        rows.append(dict(id=name,n=numeral,**{arm:run(int(numeral),arm) for arm in ('tensor','hash')}))
    with args.out.open('x') as out:
        json.dump(dict(input_sha256=sha256(args.panel.read_bytes()).hexdigest(), rows=rows),out)
        out.write('\n')
