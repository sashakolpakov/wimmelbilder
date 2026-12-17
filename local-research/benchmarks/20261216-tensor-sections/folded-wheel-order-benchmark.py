"""Folded wheel variant of the archived capped group-order product screen.

All methods share base and smooth exponent. The same-size comparison strips
nothing from the native cofactors. Equal point counts are not equal wall time.
"""

from hashlib import sha256
import json
from math import gcd, lcm
import sys
from time import monotonic, process_time

from flint import fmpz, fmpz_mod_poly_ctx


def lucas(t, e, n):
    a, b = 2, t
    for bit in bin(e)[2:]:
        h = (a*b-t) % n
        if bit == '0':
            a, b = (a*a-2) % n, h
        else:
            a, b = h, (b*b-2) % n
    return a


def progression(previous, first, trace, count, n):
    for _ in range(count):
        yield first
        previous, first = first, (first*trace-previous) % n


def collide(n, points, labels, giants):
    distinct = dict(zip(points, labels))
    ring = fmpz_mod_poly_ctx(n)
    x = ring.gen()
    level = [x-p for p in distinct]
    while len(level) > 1:
        level = [level[i]*level[i+1] for i in range(0, len(level)-1, 2)] + (level[-1:] if len(level)%2 else [])
    values = level[0].multipoint_evaluate(giants)
    for j, value in enumerate(values):
        g = gcd(n, int(value))
        if g > 1:
            for point, exponent in distinct.items():
                p = gcd(n, giants[j]-point)
                if 1 < p < n:
                    return p, j, exponent
    return 0, 0, 0


def screen(n, a, budget, wheel):
    # Wheel 1 is the signed, dense comparator. Both variants use the same
    # scalar-to-trace map, B baby slots, B giant slots and initial group power.
    common = gcd(a, n)
    if 1 < common < n:
        return common, 0, "setup"
    trace = (a + pow(a, -1, n)) % n
    if wheel == 1:
        step = 2*budget
        labels = list(range(1, budget+1))
        points = list(progression(2, trace, trace, budget, n))
    else:
        residues = [r for r in range(1, wheel) if gcd(r,wheel)==1]
        assert budget % len(residues) == 0
        blocks = budget//len(residues)
        step = 2*wheel*blocks
        wheel_trace = lucas(trace, wheel, n)
        labels, points = [], []
        for r in residues:
            labels.extend(r+wheel*k for k in range(blocks))
            points.extend(progression(lucas(trace, wheel-r, n), lucas(trace, r, n), wheel_trace, blocks, n))
    giant_trace = lucas(trace, step, n)
    giants = list(progression(giant_trace, 2, giant_trace, budget, n))
    for i in range(1, len(giants)):
        p = gcd(n, giants[i]-2)
        if 1 < p < n:
            return p, i*step, "giant identity"
    p, i, j = collide(n, points, labels, giants)
    if p:
        for s in (-1,1):
            multiple = abs(i*step+s*j)
            if multiple:
                part = gcd(p,pow(a,multiple,p)-1)
                if part>1:
                    return part,multiple,"folded collision"
        raise ArithmeticError("collision had no valid sign at the reported divisor")
    return 0,0,"cap"


def run_case(label, n, budgets):
    E=(n-1)*lcm(*range(1,257))
    x=pow(3,E,n)
    common=gcd(3,n)
    if common==1:
        common=gcd(n,x-1)
    if common!=1:
        print(json.dumps(dict(label=label, nbits=n.bit_length(), direct_gcd=common)), flush=True)
        return
    for wheel in (1,30):
        for budget in budgets:
            start,cpu=monotonic(),process_time()
            p,multiple,outcome=screen(n,x,budget,wheel)
            if p:
                assert n%p==0 and pow(x,multiple,p)==1
            print(json.dumps(dict(label=label,nbits=n.bit_length(),sha256=sha256(str(n).encode()).hexdigest(),
                                  budget=budget,wheel=wheel,outcome=outcome,factor=str(p),multiple=multiple,
                                  cpu_s=round(process_time()-cpu,3),wall_s=round(monotonic()-start,3))),flush=True)
            if p:
                break


if __name__=="__main__":
    if sys.argv[1:]==["--training"]:
        run_case("Fermat 8",2**256+1,(32768,))
    elif sys.argv[1:]==["--holdout"]:
        # Consecutive published prime indices strictly below the first panel.
        for index in (251,271,277,293,331,353,397):
            run_case("Fibonacci "+str(index),int(fmpz.fib_ui(index)),(128,512,2048,8192))
        for index in (523,727,809,881,971):
            run_case("Mersenne "+str(index),2**index-1,(128,512,2048,8192))
    else:
        raise SystemExit("select --training or --holdout")
