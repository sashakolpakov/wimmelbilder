import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
PARENT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, PARENT)
import sampler_full as b
import square_target_core as p
from sympy import Matrix, Rational

def equal_draw(st, rng):
    ell = st['ell']; delta = st['delta']
    choices = [z for z in [1, 3, 5, 7, 9, 11] if z % ell != 0]
    z = rng.choice(choices)
    h = delta * z
    v = ell * h * h
    return z, z, h, h, v, v

def main():
    b.draw_targets = equal_draw
    N = b.RSA100
    for seed in range(20):
        res = b.run_field(N, seed=seed, max_attempts=50)
        if not res or res.get('status') != 'ok':
            print('seed', seed, 'FAIL')
            continue
        g = res['g']; A = res['A']; ell = res['ell']; delta = res['delta']
        z = res['z1']
        (a1, b1), (a2, b2) = res['points']
        z1c = [A * a1, -b1, 0]
        z2c = [A * a2, -b2, 0]
        M2 = p.mult_matrix(z2c, g)
        hvec = M2.inv() * Matrix(z1c)
        hrat = [Rational(int(v)) if v.q == 1 else v for v in hvec]
        integral = all(v.q == 1 for v in hrat)
        norm = int(p.mult_matrix([int(v) for v in hrat], g).det()) if integral else None
        print(f'seed {seed:2d} ell={ell} delta={delta} z={z} '
              f'Jidx={p.ideal_index(res["J1s"])},{p.ideal_index(res["J2s"])} '
              f'eta_integral={integral} norm={norm}')

if __name__ == '__main__':
    main()
