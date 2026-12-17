"""Audit the opposite-parity norm section on two conjugate elliptic points."""
import argparse
import hashlib
import json
import runpy
import time
from math import gcd
from pathlib import Path

from flint import fmpz

HERE = Path(__file__).resolve().parent
BASE = runpy.run_path(str(HERE / 'bielliptic-prescribed-row.py'))


def multiples(n, cfg, limit):
    """Return finite abscissas, with a separate receipt at a failed division."""
    modulus = n if n.bit_length() < 128 else fmpz(n)
    d = cfg['D']
    h, k = (int(cfg[key]) for key in ('h', 'k'))
    a, b, c = map(int, cfg['e2'])

    def pair(x, y=0):
        return (x % modulus, y % modulus)

    def add(x, y):
        return pair(x[0] + y[0], x[1] + y[1])

    def sub(x, y):
        return pair(x[0] - y[0], x[1] - y[1])

    def mul(x, y):
        return pair(x[0]*y[0] + d*x[1]*y[1], x[0]*y[1] + x[1]*y[0])

    zx, zy = pair(-h*d, k*h), pair(0, k*h*h)
    assert mul(zy, zy) == add(mul(add(mul(add(zx, pair(a)), zx), pair(b)), zx), pair(c))
    xs = {1: zx}
    cur = (zx, zy)
    for index in range(2, limit+1):
        if cur is None:
            cur = (zx, zy)
        else:
            x, y = cur
            if x == zx and add(y, zy) == (0, 0):
                cur = None
                continue
            if x == zx and y == zy:
                num = add(mul(x, add(mul(pair(3), x), pair(2*a))), pair(b))
                den = add(y, y)
            else:
                num, den = sub(y, zy), sub(x, zx)
            norm = (den[0]*den[0] - d*den[1]*den[1]) % modulus
            g = gcd(norm, n)
            if g != 1:
                alternatives = [g, gcd(den[0], n), gcd(den[1], n),
                                gcd(num[0], n), gcd(num[1], n)]
                fac = next((v for v in alternatives if 1 < v < n), None)
                return xs, dict(index=index, factor=str(fac) if fac else None,
                                denominator_norm_gcd=str(g))
            inv = pow(norm, -1, modulus)
            slope = mul(num, pair(den[0]*inv, -den[1]*inv))
            u = sub(sub(sub(mul(slope, slope), pair(a)), x), zx)
            cur = u, sub(mul(slope, sub(x, u)), y)
        if cur is not None:
            xs[index] = cur[0]
    return xs, None


def section(n, d, xs, cap, scale):
    modulus = n if n.bit_length() < 128 else fmpz(n)
    tested, global_norms = 0, 0
    right = [(j, xs[scale*j]) for j in range(1, 2*cap, 2) if scale*j in xs]
    for i in range(2, 2*cap+1, 2):
        if scale*i not in xs:
            continue
        a, b = xs[scale*i]
        norms = []
        product = 1
        for j, (u, v) in right:
            delta, imag = a-u, b+v
            value = (delta*delta - d*imag*imag) % modulus
            product = product*value % modulus
            norms.append((j, value))
        tested += len(norms)
        if gcd(product, n) != 1:
            for j, value in norms:
                g = gcd(value, n)
                if 1 < g < n:
                    return dict(tested=tested,global_norms=global_norms,hit=dict(i=i,j=j,factor=str(g)))
                global_norms += g == n
    return dict(tested=tested,global_norms=global_norms,hit=None)


def run(n, cap):
    tic = time.process_time()
    cfg = BASE['setup'](n)
    if 'factor' in cfg:
        return dict(n=str(n),cap=cap,guard=cfg,literal=None,doubled=None)
    xs, guard = multiples(n, cfg, 4*cap)
    row = dict(n=str(n),cap=cap,D=cfg['D'],guard=guard,finite=len(xs),
               setup_and_multiples_cpu=time.process_time()-tic)
    for key, scale in [('literal',1),('doubled',2)]:
        tic = time.process_time()
        row[key] = section(n, cfg['D'], xs, cap, scale)
        row[key]['cpu'] = time.process_time()-tic
    return row


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('panel',choices=['hard','known','matched','holdout'])
    group = parser.parse_args().panel
    rows, inputs_hash = BASE['inputs'](group)
    protocol = HERE/'bielliptic-conjugate-opposite-protocol.md'
    settings_hash = hashlib.sha256(protocol.read_bytes()).hexdigest()
    with (HERE/f'bielliptic-conjugate-opposite-{group}.jsonl').open('w') as out:
        for name,n in rows:
            row=run(n,256 if group=='holdout' else 128)
            row.update(name=name,panel=group,input_sha256=inputs_hash,protocol_sha256=settings_hash)
            print(json.dumps(row,separators=(',',':')),file=out,flush=True)
