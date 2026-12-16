"""Certify numerical-direction reports with two independently completed row kernels."""

from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

from flint import arb, ctx
import numpy as np


def check_arm(ell):
    ctx.prec = 160
    n = ell - 1
    sites = range(1, ell)
    lists = list(combinations(sites, 3))
    count = len(lists)
    index = {row: i for i, row in enumerate(lists)}
    entries = np.array(lists)
    pi = arb.pi()
    probs = [(1 - (pi * (2*a+1)/ell).cos())/(n + (pi/ell).cos()) for a in sites]
    native_grid = 2**80
    lo = [int((x * native_grid).lower().floor().unique_fmpz()) for x in probs]
    hi = [int((x * native_grid).upper().ceil().unique_fmpz()) for x in probs]

    # A positive proposal determines a rational reserve. Only the ensuing
    # integer Hall test and interval bounds on the target masses certify it.
    target = np.array([float(x) for x in probs])
    weights = target.copy()
    for iteration in range(10000):
        terms = weights[entries-1]
        conditional = terms / terms.sum(axis=1, keepdims=True)
        observed = np.bincount((entries-1).ravel(), weights=conditional.ravel())/count
        if np.max(np.abs(observed-target)) < 1e-14:
            break
        weights *= target / observed
        weights /= weights.max()
    else:
        raise ValueError("The proposed single-row fit did not converge")

    grid = 2**20
    reserve = np.floor(0.99 * grid * conditional).astype(np.int64)
    residual_list = (grid - reserve.sum(axis=1)).tolist()
    reserved_native = [0]*n
    contained = [0]*(2**n)
    for i, row in enumerate(lists):
        mask = sum(1 << (a-1) for a in row)
        contained[mask] = residual_list[i]
        for j, a in enumerate(row):
            reserved_native[a-1] += int(reserve[i, j])
    for j in range(n):
        for mask in range(2**n):
            if mask & (1 << j):
                contained[mask] += contained[mask ^ (1 << j)]
    residual = [lo[a]*grid*count-reserved_native[a]*native_grid for a in range(n)]
    subset = [0]*(2**n)
    for mask in range(1, 2**n-1):
        bit = mask & -mask
        subset[mask] = subset[mask-bit]+residual[bit.bit_length()-1]
        assert subset[mask] >= contained[mask]*native_grid

    # Rotate the same completed row kernel for both independently marked rows.
    # A fixed d and lists may admit several actual pairs with that ratio.
    marks = np.empty((count, n, 3), dtype=np.int64)
    for i, row in enumerate(lists):
        for q in sites:
            dilated = tuple(q*a % ell for a in row)
            ordered = tuple(sorted(dilated))
            marks[i,q-1] = [reserve[index[ordered],ordered.index(a)] for a in dilated]

    totals = [0, 0, 0, 0]
    denominators_seen = set()
    for i, row in enumerate(lists):
        if i in denominators_seen:
            continue
        orbit = {index[tuple(sorted(g*a % ell for a in row))] for g in sites}
        denominators_seen.update(orbit)
        for d in sites:
            mass = np.zeros((count,n), dtype=np.int64)
            multiplicity = np.zeros(count, dtype=int)
            for j, a in enumerate(row):
                list_indices, columns = np.nonzero(entries == d*a % ell)
                multiplicity[list_indices] += 1
                mass[list_indices] += marks[i,:,j]*marks[list_indices,:,columns]
            lower = mass.min(axis=1)
            for k in (1,2,3):
                totals[k] += len(orbit)*int(lower[multiplicity == k].sum())
    assert len(denominators_seen) == count
    denom = grid**2*count**2
    rates = [Fraction(t,denom) for t in totals[1:]]
    pair_upper = Fraction(n*sum(min(hi[a-1]*hi[(d*a % ell)-1] for a in sites)
                                for d in sites), native_grid**2)
    return dict(ell=ell, lists=count, proper_nonempty_hall_cuts=2**n-2,
                row_kernel_grid=grid, rate_numerators_by_multiplicity=totals[1:],
                rate_denominator=denom, ratio_rate_lower=float(sum(rates)),
                full_pair_upper=str(pair_upper), pair_upper_decimal=float(pair_upper),
                ratio_over_pair_upper=float(sum(rates)/pair_upper))


if __name__ == "__main__":
    rows = [check_arm(ell) for ell in (7,11,13,17)]
    print(json.dumps(rows, indent=2))
    Path(__file__).with_suffix(".json").write_text(json.dumps(rows, indent=2)+"\n")
