"""Replay with the archived shared_gap.py directory and LattE count executable."""
import argparse
from collections import Counter as Histogram
from fractions import Fraction
from functools import lru_cache
from math import lcm
from random import Random
import json
import sys

from sampler import Rectangle, records, run, shear_count


def native(n,p,m):
    M = m*n
    start = M//p
    length1,length3 = M-start,M-3*start
    total = lcm(length1,length3)
    knots = sorted(set(range(0,total+1,total//length1)) |
                   set(range(0,total+1,total//length3)))
    counts = Histogram()
    for a,b in zip(knots,knots[1:]):
        x = start + a*length1//total
        y = 3*start + a*length3//total
        counts[(y-x)%m,x%m] += b-a
    return {key:Fraction(v,total) for key,v in counts.items()}


def shear(p,m):
    s = (p-1)//2
    hist = Histogram((d,(i-b-s*d)%m) for i in range(s-1)
                     for b in range(s) for d in range(m))
    return {key:Fraction(v,m*s*(s-1)) for key,v in hist.items()}


def halves(m,rows,offset):
    intervals = [(0,m//2),(m//2,m)]
    boxes = []
    for x in intervals:
        for y in intervals:
            if len(boxes)%2:
                boxes.append([Rectangle(rows[::-1],offset[::-1],(y,x))])
            else:
                boxes.append([Rectangle(rows,offset,(x,y))])
    return boxes


def direct_cdf(labels,hist,m):
    return records([sum(v for (d,x),v in hist.items() if
                        any(box.contains(d,x,m) for box in group)) for group in labels],1)


def main():
    args = argparse.ArgumentParser()
    args.add_argument("backend_directory")
    args.add_argument("count_executable")
    paths = args.parse_args()
    sys.path.insert(0,paths.backend_directory)
    from shared_gap import Counter, UniformTicket
    class CachedCounter(Counter):
        @lru_cache(None)
        def cached(self,mat,bounds):
            return super().image_box(mat,bounds)

        def image_box(self,mat,bounds):
            return self.cached(tuple(map(tuple,mat)),tuple(bounds))

    counter = CachedCounter(paths.count_executable)
    stats = Histogram()
    for n,p,m in [(25,5,7),(35,5,11),(49,7,11),(77,7,13),(121,11,17)]:
        hist = native(n,p,m)
        assert hist == shear(p,m)
        stats["complete_residue_tables"] += 1
        stats["residue_cells_checked"] += m*m
        for rows in [((1,0),(0,1)), ((2,1),(1,1)), (((p-1)//2,1),(1,0))]:
            labels = halves(m,rows,(2,3))
            reference = direct_cdf(labels,hist,m)
            for seed in range(3):
                bits = 3*m.bit_length()+n.bit_length()+12
                actual = run(n,m,labels,UniformTicket(Random(seed),bits),counter)
                assert actual["label"]==UniformTicket(Random(seed),bits).select(reference)
                stats["small_same_ticket_checks"] += 1
                stats["small_verified_divisor_exits"] += actual["branch"]=="divisor"

    p=664613997892457936451903530140184963
    q=996920996838686904677855295210326351
    n=p*q
    m=(1<<521)-1
    # All sampler inputs in this block depend only on n, the public prime, and seeds.
    # For both row orders the implementation only optimizes the canonical order,
    # so keep a common unpermuted frame in this public large nonresonant example.
    rows=((n,1),(1,0))
    cuts=[(0,m//2),(m//2,m)]
    labels=[[Rectangle(rows,(17,-19),(a,b))] for a in cuts for b in cuts]
    large=[]
    for seed in range(8):
        ticket=UniformTicket(Random(seed),3*m.bit_length()+n.bit_length()+12)
        rep=run(n,m,labels,ticket)
        assert rep["branch"]=="reference" and rep["tested"]==0
        # Independent grading of the realized ticket by the true line.
        # If the centered frame-coordinate i is nonzero and |i|<H, then
        # (n-s)i cannot wrap mod m and lies outside the other coordinate's range.
        h=rep["height"]
        assert h*(n+(p-1)//2+1)<m and n-(p-1)//2>h
        large.append([rep["label"],h])
    m=(1<<127)-1
    labels=halves(m,(((p-1)//2,1),(1,0)),(0,0))
    rep=run(n,m,labels,UniformTicket(Random(43),800))
    assert rep["branch"]=="divisor" and rep["divisor"]==p and rep["height"]==1
    doc={"exact_integer_checks":dict(sorted(stats.items())),"lattice_count_calls":counter.calls,
         "large_input_bits":n.bit_length(),"public_frame_reference_outputs_and_heights":large,
         "reference_auxiliary_prime_bits":521,"known_direction_control_auxiliary_prime_bits":127,
         "known_direction_control_candidates":rep["tested"]}
    print(json.dumps(doc,indent=2,sort_keys=True))


if __name__=="__main__":
    main()
