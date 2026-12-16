"""Compare endpoint and interior coefficient ranks of two coupled CM 2-torsion cubics."""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import gcd
from pathlib import Path
import time

from flint import fmpz, fmpz_mat, fmpz_mod_poly_ctx

HERE = Path(__file__).resolve().parent
AUDIT = HERE.parent.parent / 'cubic-reproducibility-audit'
MODEL_DATA = json.loads((AUDIT / 'two-cm-torsion-orbits-dec15/models.json').read_text())
CURVES = [-11, -19, -43, -67, -163]
PAIRS = list(combinations(range(3), 2))


def times_sum(v, first, second, n):
    """Multiply by X+Y in the 1,X,X² by 1,Y,Y² coefficient basis."""
    a, b = first
    c, d = second
    out = [0] * 9
    for i in range(3):
        for j in range(3):
            w = v[3*i+j]
            if i < 2:
                out[3*(i+1)+j] += w
            else:
                out[j] -= b*w
                out[3+j] -= a*w
            if j < 2:
                out[3*i+j+1] += w
            else:
                out[3*i] -= d*w
                out[3*i+1] -= c*w
    return [z % n for z in out]


def coordinate_table(first, second, n):
    identity = [1]+[0]*8
    basis = [identity]
    for _ in range(8):
        basis.append(times_sum(basis[-1], first, second, n))
    columns = [times_sum(e, first, second, n) for e in zip(*[[int(i==j) for j in range(9)] for i in range(9)])]
    polynomial = fmpz_mat(list(map(list,zip(*columns)))).charpoly()
    return basis, [int(k) % n for k in polynomial.coeffs()]


def lift(poly, table, n):
    coeff = list(map(int, poly.coeffs()))
    return [sum(k*v[i] for k,v in zip(coeff, table)) % n for i in range(9)]


def selections(n):
    signed = [(k, int(fmpz(k).jacobi(n))) for k in CURVES]
    return next(((a, b) for a, sa in signed for b, sb in signed if sa < 0 and sb > 0), (CURVES[0],CURVES[1]))


def rational_coefficients(k, n):
    ab = [Fraction(t) for t in MODEL_DATA[str(k)]['coefficients']]
    return tuple(u.numerator*pow(u.denominator,-1,n) % n for u in ab)


class GcdBank:
    def __init__(self, n):
        self.n = n
        self.groups = {}

    def add(self, group, label, value):
        self.groups.setdefault(group, []).append((label, value % self.n))

    def finish(self):
        result = {}
        for group, items in self.groups.items():
            product = 1
            zeros = 0
            for _, value in items:
                if value:
                    product = product*value % self.n
                else:
                    zeros += 1
            common = gcd(product, self.n)
            hits = {}
            if common > 1:
                for label, value in items:
                    d = gcd(value, self.n)
                    if 1 < d < self.n and d not in hits:
                        assert self.n == d*(self.n//d)
                        hits[d] = label
            result[group] = {'tests':len(items), 'global_zeros':zeros, 'batch_gcd':str(common),
                             'witnesses':{str(k):v for k,v in hits.items()}}
        return result


def run_one(name, n):
    tick = time.process_time()
    guard = 6
    for k in CURVES:
        for s in MODEL_DATA[str(k)]['coefficients']:
            guard *= Fraction(s).denominator
        guard *= abs(k)
    guard_gcd = gcd(n,guard)
    if guard_gcd != 1:
        assert guard_gcd < n and n % guard_gcd == 0
        return {'id':name,'n':str(n),'guard':str(guard_gcd),'cpu_s':time.process_time()-tick}

    k1, k2 = selections(n)
    first, second = rational_coefficients(k1,n), rational_coefficients(k2,n)
    table, modulus = coordinate_table(first,second,n)
    ctx = fmpz_mod_poly_ctx(n)
    mods = [ctx(modulus),ctx([first[1],first[0],0,1]),ctx([second[1],second[0],0,1])]
    bank = GcdBank(n)
    bits = bin(n)[2:]
    stops = sorted({len(bits)} | {max(8,(len(bits)*j+63)//64) for j in range(1,64) if len(bits)>=8})
    base = ctx([1,1])
    power = [ctx([1]) for _ in mods]
    last = 0
    for stop in stops:
        chunk = bits[last:stop]
        shift = 1 << len(chunk)
        digit = int(chunk,2)
        for lane, mod in enumerate(mods):
            power[lane] = power[lane].pow_mod(shift,mod) * base.pow_mod(digit,mod) % mod
        last = stop
        v = lift(power[0],table,n)
        phase = 'endpoint' if stop==len(bits) else 'interior'
        tag = f'{stop} bits'
        for lane in (1,2):
            for i in range(3):
                bank.add(phase+' single-curve coefficients',f'{tag} curve {lane} degree {i}',int(power[lane][i]))
        for i, value in enumerate(v):
            bank.add(phase+' tensor coefficients',f'{tag} coefficient {i}',value)
        for rows in PAIRS:
            for cols in PAIRS:
                i,j = rows
                a,b = cols
                minor=v[3*i+a]*v[3*j+b]-v[3*i+b]*v[3*j+a]
                group=' mixed minor' if rows==cols==(1,2) else ' other minors'
                bank.add(phase+group,f'{tag} {rows} x {cols}',minor)
        det = v[0]*(v[4]*v[8]-v[5]*v[7])-v[1]*(v[3]*v[8]-v[5]*v[6])+v[2]*(v[3]*v[7]-v[4]*v[6])
        bank.add(phase+' full determinant',tag,det)
    return {'id':name,'n':str(n),'models':[k1,k2],'prefixes':len(stops),'groups':bank.finish(),
            'cpu_s':round(time.process_time()-tick,6)}


if __name__ == '__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('panel',type=Path)
    ap.add_argument('receipt',type=Path)
    args=ap.parse_args()
    lines=args.panel.read_text().splitlines()
    with args.receipt.open('x') as out:
        for line in lines:
            name, decimal = line.split()
            out.write(json.dumps(run_one(name,int(decimal)))+'\n')
            out.flush()
    print(len(lines),args.receipt,sha256(args.panel.read_bytes()).hexdigest())
