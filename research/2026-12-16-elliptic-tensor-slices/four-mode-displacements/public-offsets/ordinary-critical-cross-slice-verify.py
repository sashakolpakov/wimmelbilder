"""Check the two endpoint receipts by projective multiplication and direct modular roots."""
import json
from math import gcd, isqrt, lcm
from pathlib import Path

from flint import fmpz

HERE = Path(__file__).resolve().parent


def projective_x(start, n):
    x, y = map(fmpz, start)
    a = -1156
    X, Y, Z = 0, 1, 0
    for bit in bin(lcm(*range(1,2049)))[2:]:
        if Z:
            yy, zz = Y**2 % n, Z**2 % n
            m = (3*X**2+a*zz**2) % n
            s = 4*X*yy % n
            xn = (m*m-2*s) % n
            X, Y, Z = xn, (m*(s-xn)-8*yy**2)%n, 2*Y*Z%n
        if bit == '1':
            if not Z:
                X, Y, Z = x%n, y%n, 1
            else:
                zz = Z*Z%n
                h, r = (x*zz-X)%n, (y*Z*zz-Y)%n
                assert h
                hh = h*h%n
                xn = (r*r-h*hh-2*X*hh)%n
                X,Y,Z = xn,(r*(X*hh-xn)-Y*h*hh)%n,Z*h%n
    return int(X*pow(Z,-2,n)%n)


def verify(row):
    n = int(row["n"])
    d = int(row["D"])
    assert fmpz(d).is_prime() and d <= isqrt(n)//4
    assert all(not fmpz(i).is_probable_prime() for i in range(d+2,isqrt(n)//4+1,2))
    xp,xq = [projective_x(point, fmpz(n)) for point in [(-16,120),(-2,48)]]
    assert xp == int(row["x_MP"]) and xq == int(row["x_MQ"])
    a, b = (xp+xq)%n,(xp-xq)%n
    assert [a,b] == [int(row["A"]),int(row["B"])]
    c=a*pow(b,-1,d)%d
    by_slope = []
    counts = []
    for label, slope in [("A_over_B",c),("B_over_A",pow(c,-1,d))]:
        saved=row["slopes"][label]
        assert slope==int(saved["c"])
        roots, divisions, residues = 0, 0, set()
        for m in range(-4096,4097):
            if m==0: continue
            target=fmpz(n*slope*m%d)
            if target.jacobi(d)!=1: continue
            roots+=1
            h=int(target.sqrtmod(d))
            assert h*h % d == target
            for u in range(1,isqrt(abs(m))+1):
                if m%u or gcd(u,abs(m)//u)!=1: continue
                for denom in set((u,abs(m)//u)):
                    k=h*pow(denom,-1,d)%d
                    residues.update((k,(-k)%d))
        factors=set()
        for k in residues:
            for candidate in range(k if k>=2 else k+d,isqrt(n)+1,d):
                divisions+=1
                if n%candidate==0: factors.add(candidate)
        assert factors==set(int(h["factor"]) for h in saved["hits"])
        assert (roots,len(residues),divisions)==tuple(saved[k] for k in ("folded_roots","distinct_classes","divisions"))
        counts.append(dict(slope=label,roots=roots,classes=len(residues),divisions=divisions))
        by_slope.append(residues)
    assert {(x*pow(c,-1,d))%d for x in by_slope[0]}==by_slope[1]
    return {"n":str(n),"counts":counts,"projective_verified":True,
            "reciprocal_class_relation_verified":True,"direct_square_roots":True}

if __name__=="__main__":
    rows=[json.loads(s) for s in (HERE/"ordinary-critical-cross-slice-matched-hard.jsonl").read_text().splitlines()]
    assert len(rows)==28
    print(json.dumps([verify(r) for r in (rows[0],rows[-1])],indent=2))
