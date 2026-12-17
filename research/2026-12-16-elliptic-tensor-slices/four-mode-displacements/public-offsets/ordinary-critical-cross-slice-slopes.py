"""Two slopes from affine sections. The input to each search is a decimal integer."""
import json
import math
import sys
from pathlib import Path
from runpy import run_path
from time import monotonic, process_time

from flint import fmpz

HERE = Path(__file__).resolve().parent
CORE = run_path(str(HERE / "ordinary-critical-all-harmonics.py"))
CURVES = run_path(str(HERE / "cm-gaussian-square-hard.py"))
BOUND = 4096


def eligible_denominators(bound):
    result = [[] for _ in range(bound + 1)]
    for a in range(1, bound + 1):
        for m in range(a, bound + 1, a):
            if math.gcd(a, m // a) == 1:
                result[m].append(a)
    return result


def scan(n, d, c, denominators, inverses):
    roots = 0
    residues = set()
    for product, h in CORE["signed_harmonics"](n*c % d, d, BOUND):
        roots += 1
        for a in denominators[abs(product)]:
            klass = h*inverses[a] % d
            residues.update((klass, (-klass) % d))
    result = []
    tested = 0
    ceiling = math.isqrt(n)
    for klass in sorted(residues):
        for candidate in range(klass if klass >= 2 else klass + d, ceiling+1, d):
            tested += 1
            if n % candidate == 0:
                assert 1 < candidate < n and (n // candidate)*candidate == n
                result.append({"factor":str(candidate),"cofactor":str(n//candidate),
                               "class":str(klass)})
    return dict(c=str(c), nc_mod_D=str(n*c%d), folded_roots=roots,
                distinct_classes=len(residues), divisions=tested, hits=result)


def solve(n):
    if n <= 1 or n % 2 == 0:
        raise ValueError("expected odd hard input")
    groups = CURVES["GEOMETRY"]
    out = dict(n=str(n), bound=BOUND, stage1_bound=2048, guards={}, slopes={}, proper_divisors=[])
    d = CORE["certified_arm"](n)
    out["D"] = str(d)
    if d <= 2*BOUND:
        raise ValueError("prime arm is too small")
    def guard(label, value):
        g = math.gcd(n, value)
        out["guards"][label] = str(g)
        if 1 < g < n:
            assert n % g == 0
            out["proper_divisors"].append(str(g))
        return g
    if guard("discriminant",2*34) != 1 or guard("D",d) != 1:
        return out
    ring = fmpz(n)
    curve = (fmpz(0), fmpz(-1156), fmpz(0))
    coords = []
    try:
        for x, y in ((-16,120),(-2,48)):
            pt = groups["scale"]((fmpz(x%n),fmpz(y)), CURVES["CLOCK"],curve,ring)
            if pt is None:
                out["identity_at_start"] = x
                return out
            X,Y = map(int,pt)
            assert (Y*Y - X*(X*X-1156)) % n == 0
            coords.append(X%n)
    except groups["Guard"] as exc:
        g=guard("point_denominator",int(exc.args[0]))
        assert 1 < g < n
        return out
    xp,xq=coords
    a,b=(xp+xq)%n,(xp-xq)%n
    out.update(x_MP=str(xp),x_MQ=str(xq),A=str(a),B=str(b))
    guard("A",a)
    guard("B",b)
    denoms=eligible_denominators(BOUND)
    inverses=[0]+[pow(j,-1,d) for j in range(1,BOUND+1)]
    for name, num, den in (("A_over_B",a,b),("B_over_A",b,a)):
        if den%d==0:
            out["slopes"][name]={"undefined_denominator":True}
            continue
        if num%d==0:
            out["slopes"][name]={"c":"0","only_possible_prime_divisor":str(d),"gcd_D_n":str(math.gcd(d,n))}
            continue
        arm=scan(n,d,(num*pow(den,-1,d))%d,denoms,inverses)
        out["slopes"][name]=arm
        out["proper_divisors"].extend(h["factor"] for h in arm["hits"])
    out["proper_divisors"]=sorted(set(out["proper_divisors"]))
    return out


if __name__=="__main__":
    for line in sys.stdin:
        n=int(line)
        start=process_time()
        wall=monotonic()
        r=solve(n)
        r.update(process_cpu_seconds=process_time()-start,wall_seconds=monotonic()-wall)
        print(json.dumps(r,separators=(",",":")),flush=True)
