"""Finite upper bounds on exact ratio retention from a specified slope table."""

from fractions import Fraction as F
from math import comb
import json
from pathlib import Path
from random import Random

from flint import arb, ctx
import numpy as np


def compare(ell, menus):
    n = ell-1
    grid = 2**24
    ctx.prec = 150
    pi = arb.pi()
    one_row = [0] + [int(((1-(pi*(2*a+1)/ell).cos())*n/(n+(pi/ell).cos())
                          *grid).upper().ceil().unique_fmpz()) for a in range(1,ell)]
    mass = np.array(one_row, dtype=np.int64)
    sites = np.arange(1,ell)
    results = []
    for name, menu in menus:
        product = np.full((n,n), 2**62, dtype=np.int64)
        crossed_sum = product.copy()
        for q in menu:
            g = mass[q*sites % ell]
            np.minimum(product,g[:,None]*g, out=product)
            np.minimum(crossed_sum,g[:,None]+g, out=crossed_sum)
        assert n*max(one_row)**2 < 2**63
        pair_upper = F(sum(map(int,product.sum(axis=1))), n**2*grid**2)
        cross_upper = F(sum(map(int,crossed_sum.sum(axis=1))), n**2*grid)
        collision = min(F(18,n-1), F(6,n-1)*cross_upper + F(n,comb(n,3)))
        results.append(dict(menu=name, slope_count=len(menu), full_pair_upper=float(pair_upper),
                            cross_score_upper=float(cross_upper), repeat_allowance_upper=float(collision),
                            independent_ratio_upper=str(min(F(1),pair_upper+collision)),
                            ratio_upper_decimal=float(min(F(1),pair_upper+collision))))
    return results


if __name__ == "__main__":
    ell = 257
    n = ell-1
    primitive = 3
    assert len({pow(primitive,i,ell) for i in range(n)}) == n
    menus = []
    for j in (4, 8, 16, 32, 64, 128):
        menus.extend([(f"progression-{j}", list(range(1,j+1))),
                      (f"subgroup-{j}", [pow(primitive,i*n//j,ell) for i in range(j)]),
                      (f"uniform-{j}", sorted(Random(7919+j).sample(range(1,ell),j)))])
    menus.append(("full",list(range(1,ell))))
    data = dict(ell=ell, reference_collision_union_bound=18/(n-1), results=compare(ell,menus))
    Path(__file__).with_suffix(".json").write_text(json.dumps(data,indent=2)+"\n")
    for r in data["results"]:
        print(r["menu"],f'{r["full_pair_upper"]:.8f}',f'{r["cross_score_upper"]:.8f}',
              f'{r["ratio_upper_decimal"]:.8f}')
