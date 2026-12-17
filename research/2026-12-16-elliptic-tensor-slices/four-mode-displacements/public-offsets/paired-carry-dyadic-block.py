"""Compressed signed frequencies from six elliptic curves, evaluated from the decimal N."""
import argparse
import json
import math
from pathlib import Path
from runpy import run_path
import sys
from time import monotonic

from flint import fmpz, fmpz_mat, fmpz_poly

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE / "paired-carry-elliptic-tensor.py"))
FREE = 4


def signed_block(n, intercept, step, bits):
    # (intercept + (2j+1)*step) = 2*step*(C+j) mod n.
    c = (intercept+step)*pow(2*step, -1, n) % n
    radius = 1 << (bits-1)
    threshold = math.isqrt(n)//2
    x = fmpz_poly([0,1])
    f = x+c
    for dim, m in ((3,1),(5,2),(7,3)):
        polynomials = [n**(m-i)*f**i for i in range(m)] + [
            x**i*f**m for i in range(dim-m)]
        powers = [radius**j for j in range(dim)]
        lattice = fmpz_mat([[int(poly[j])*powers[j] for j in range(dim)] for poly in polynomials])
        reduced, transform = lattice.lll(transform=True)
        combination = [int(transform[0,i]) for i in range(dim)]
        poly = sum((p*a for p,a in zip(polynomials,combination)),fmpz_poly([]))
        assert poly and all(int(reduced[0,j])==int(poly[j])*powers[j] for j in range(dim))
        norm = sum(abs(int(reduced[0,j])) for j in range(dim))
        if norm >= threshold**m:
            continue
        roots = sorted(int(r) for r,_ in poly.roots())
        factors = []
        for j in roots:
            if -radius <= j < radius:
                g = math.gcd(c+j,n)
                if 1 < g < n:
                    assert math.gcd(intercept+(2*j+1)*step,n)==g and (n//g)*g==n
                    factors.append(dict(j=str(j),factor=str(g),cofactor=str(n//g)))
        return dict(intercept=str(intercept), normalized_intercept=str(c), dimension=dim,
                    combination=list(map(str,combination)), norm=str(norm),
                    integer_roots=list(map(str,roots)), proper_divisors=factors)
    raise ArithmeticError("no certified row at scheduled radius")


def solve(n, profile):
    started = monotonic()
    out = dict(n=str(n), contracted_x=[], levels=[], proper_divisors=[])
    mod = fmpz(n)
    try:
        for a in range(1, FREE+3):
            _, point = SOURCE["contracted"](a, mod)
            if point is None:
                out["identity_curve"]=a
                return out
            xx, yy=map(int,point)
            assert (yy*yy-xx**3-a*xx-1)%n==0
            out["contracted_x"].append(str(xx))
    except SOURCE["GROUP"]["Guard"] as exc:
        g=math.gcd(int(exc.args[0]),n)
        assert g>1
        if g<n:
            out["proper_divisors"].append(str(g))
        out["setup_gcd"]=str(g)
        return out
    coords=list(map(int,out["contracted_x"]))
    step=coords[-1]
    guard=math.gcd(2*step,n)
    if guard!=1:
        if guard<n:
            out["proper_divisors"].append(str(guard))
        out["step_gcd"]=str(guard)
        return out
    offsets=SOURCE["signed_sums"](coords[0],coords[1:-1],n)
    maxbits=(n.bit_length()-1)//5
    scale_menu=[maxbits]
    if profile:
        scale_menu=sorted(set([50-FREE,100-FREE,160-FREE,maxbits]))
    for bits in scale_menu:
        tic=monotonic()
        rows=[signed_block(n, offset, step, bits) for offset in offsets]
        out["levels"].append(dict(dyadic_cosines=bits,folded_assignment_count=str(1<<(bits+FREE)),
                                  branches=rows,wall_seconds=monotonic()-tic))
        for row in rows:
            out["proper_divisors"].extend(w["factor"] for w in row["proper_divisors"])
    out["proper_divisors"]=sorted(set(out["proper_divisors"]))
    out["wall_seconds"]=monotonic()-started
    return out


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--profile-first",action="store_true")
    args=parser.parse_args()
    for index,line in enumerate(sys.stdin):
        print(json.dumps(solve(int(line),args.profile_first and index==0),
                         separators=(",",":")),flush=True)
