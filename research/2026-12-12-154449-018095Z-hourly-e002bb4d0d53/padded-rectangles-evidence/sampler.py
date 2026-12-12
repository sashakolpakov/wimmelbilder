"""Exact labels of affine rectangles for the prime-padded common-rank pair.

The caller supplies an odd composite n coprime to 6, a known prime m>sqrt(n),
and a valid ordered partition of the residue plane. A label is a nonempty
list of Rectangles. The optional counting backend is needed only to finish
the standalone semiprime law after discovering a divisor.
"""
from dataclasses import dataclass
from fractions import Fraction
from itertools import accumulate
from math import isqrt


@dataclass(frozen=True)
class Rectangle:
    rows: tuple
    offset: tuple
    bounds: tuple  # two half-open (lo, stop) pairs in the canonical domain

    def area(self):
        (x, end_x), (y, end_y) = self.bounds
        return (end_x-x)*(end_y-y)

    def contains(self, d, x, m):
        return all(lo <= (a*d + b*x + t) % m < hi
                   for (a, b), t, (lo, hi) in zip(self.rows, self.offset, self.bounds))


def records(counts, denominator):
    if sum(counts) != denominator:
        raise ValueError("Label weights fail the partition check")
    return list(enumerate(Fraction(k, denominator) for k in accumulate(counts)))


def shear_count(counter, m, p, rect):
    s = (p-1)//2
    matrix = [[1,0,0,0,0], [0,1,0,0,0], [0,0,1,0,0]]
    intervals = [(0,m-1), (0,s-2), (0,s-1)]
    for j, ((a,b), t, (lo,hi)) in enumerate(zip(rect.rows, rect.offset, rect.bounds)):
        matrix.append([a-b*s,b,-b,-m*int(j==0),-m*int(j==1)])
        intervals.append((lo-t, hi-1-t))
    return counter.image_box(matrix, intervals)


def signed_cross(m, H):
    limit = m//2
    for i in range(-min(limit,H), min(limit,H)+1):
        cap = min(limit, H//max(1,abs(i)))
        for j in range(-cap,cap+1):
            if i or j:
                yield i,j


def separated_frame(rows, n, m, H):
    """Fast public range certificate for one family, valid without a factor."""
    (k,b), (a,d) = rows
    top = isqrt(n)
    return (b==1 and a==1 and d==0 and k-top>H
            and (k+top+1)*H<m)


def run(n, m, labels, ticket, counter=None):
    if n < 25 or n%2==0 or n%3==0 or m*m<=n:
        raise ValueError("Expected admissible n and prime m above sqrt(n)")
    boxes = [r for group in labels for r in group]
    frames = tuple(dict.fromkeys(r.rows for r in boxes))
    for rows in frames:
        (a,b),(c,d) = rows
        if (a*d-b*c)%m==0:
            raise ValueError("Singular affine frame")
    for box in boxes:
        if any(not 0<=lo<hi<=m for lo,hi in box.bounds):
            raise ValueError("Invalid canonical interval")
    reference = records([sum(r.area() for r in group) for group in labels],m*m)
    if len(labels)==1:
        return {"branch":"reference","label":0,"tested":0,"height":0}
    bottom,top = ticket.enclosure()
    clearance = min(max(bottom-cut,cut-top,0) for _,cut in reference[:-1])
    guard = 4*len(boxes)*(1+2*m.bit_length())**2
    H = 1
    checked = 0
    while True:
        for rows in frames:
            if separated_frame(rows,n,m,H):
                continue
            (a,b),(c,d) = rows
            for i,j in signed_cross(m,H):
                u,v = (i*a+j*c)%m,(i*b+j*d)%m
                if not v:
                    continue
                candidate = 2*((u*pow(v,-1,m))%m)+1
                checked += 1
                if candidate <= 1 or candidate > isqrt(n) or n%candidate:
                    continue
                answer = {"branch":"divisor","divisor":candidate,"tested":checked,"height":H}
                if counter is not None:
                    # Under the semiprime promise, the discovered divisor is p.
                    s = (candidate-1)//2
                    counts = [sum(shear_count(counter,m,candidate,r) for r in group)
                              for group in labels]
                    answer["label"] = ticket.select(records(counts,m*s*(s-1)))
                return answer
        if H*clearance>guard:
            return {"branch":"reference","label":ticket.select(reference),"tested":checked,"height":H}
        if H>=m*m:
            raise ArithmeticError("True Fourier direction missing at full resolution")
        H *= 2
