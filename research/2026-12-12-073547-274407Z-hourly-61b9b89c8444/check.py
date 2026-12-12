"""Exhaustively compare a two-prime proposal with the conditioned uniform measure."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil, gcd, prod
import json


def legendre(n, p):
    v = pow(n % p, (p - 1) // 2, p)
    return -1 if v == p - 1 else v


def points(beta, width, start, modulus):
    left = (start - beta) * modulus
    return range(ceil(left), ceil(left + width * modulus))


def in_arc(k, modulus, start, width):
    return (F(k, modulus) - start) % 1 < width


def compare(via_proposal, direct, bin_sizes, count_vectors):
    assert set(via_proposal) == direct
    # A point has uncorrected probability proportional to 1/n, where n
    # is its run length. The thinning probability n/max_n makes it constant.
    counts = Counter(via_proposal.values())
    max_n = max(bin_sizes)
    denominator = sum((F(v, n) for n, v in counts.items()), F(0))
    for n in counts:
        corrected = F(1, n) * F(n, max_n)
        assert corrected == F(1, max_n)
        assert corrected / F(len(direct), max_n) == F(1, len(direct))
    return dict(sign_vectors=count_vectors, accepted=len(direct),
                endpoint_counts=sorted(bin_sizes), accepted_by_run_length=dict(sorted(counts.items())),
                uncorrected_normalized_range=[str(F(1, max(counts)) / denominator),
                                               str(F(1, min(counts)) / denominator)] if direct else [])


def row_case(start, width, target):
    r, p, q = 33, 29, 53
    D, M = p*q, r*p*q
    direct = set()
    for k in range(M):
        if gcd(k, M) == 1 and in_arc(k, M, start, width):
            if prod(legendre(k, l) for l in (3, 11, p, q)) == target:
                direct.add(k)
    output, lengths = {}, set()
    for nu in range(r):
        if gcd(nu, r) != 1:
            continue
        other_sign = legendre(nu, 3) * legendre(nu, 11)
        run = points(F(nu, r), width, start, D)
        lengths.add(len(run))
        for sp, sq in product((-1, 1), repeat=2):
            if other_sign * sp * sq != target:
                continue
            for j in run:
                if (legendre(j * pow(q, -1, p), p), legendre(j * pow(p, -1, q), q)) != (sp, sq):
                    continue
                k = (nu * D + j * r) % M
                assert k not in output
                output[k] = len(run)
    return compare(output, direct, lengths, 2)


def allow(bits, rule):
    a,b,c,d = bits
    if rule == 0:
        return a ^ c == 0
    if rule == 1:
        return (a ^ b ^ d, b ^ c) == (1, 0)
    return bits == (0,1,1,0)


def affine_case(start, width, rule):
    mods = (5,13,17,29)
    a,b,p,q = mods
    M, D = prod(mods), p*q
    direct = set()
    for k in range(M):
        if gcd(k, M) != 1 or not in_arc(k, M, start, width):
            continue
        bits = tuple(int(legendre(k*pow(M//l, -1, l), l)<0) for l in mods)
        if allow(bits, rule):
            direct.add(k)
    vectors = [bits for bits in product((0,1), repeat=4) if allow(bits, rule)]
    output, lengths = {}, set()
    for bits in vectors:
        expected = tuple((-1)**bit for bit in bits)
        for i in range(1,a):
            if legendre(i, a) != expected[0]:
                continue
            for h in range(1,b):
                if legendre(h, b) != expected[1]:
                    continue
                beta = F(i,a) + F(h,b)
                run = points(beta, width, start, D)
                lengths.add(len(run))
                for j in run:
                    if (legendre(j*pow(q,-1,p),p),legendre(j*pow(p,-1,q),q)) != expected[2:]:
                        continue
                    k = (i*(M//a) + h*(M//b) + j*(M//D)) % M
                    assert k not in output
                    output[k] = len(run)
    return compare(output, direct, lengths, len(vectors))


if __name__ == '__main__':
    results = dict(one_row=[], affine=[])
    for start,width in ((F(0),F(1,224)), (F(127,128),F(1,96))):
        for target in (-1,1):
            results["one_row"].append(dict(start=str(start), width=str(width), target=target,
                                          **row_case(start,width,target)))
    for start,width in ((F(0),F(1,23)), (F(35,36),F(1,21))):
        for rule in range(3):
            results["affine"].append(dict(start=str(start), width=str(width), rule=rule,
                                         **affine_case(start,width,rule)))
    print(json.dumps(results, indent=2, sort_keys=True))
