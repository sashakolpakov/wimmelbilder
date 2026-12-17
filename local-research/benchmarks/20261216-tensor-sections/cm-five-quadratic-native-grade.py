"""Post-seal prime-field and quadratic-field verification of five-isogeny receipts."""

from collections import Counter
from functools import lru_cache
from math import gcd, lcm
from pathlib import Path
import hashlib
import json

from flint import fmpz, fmpz_mod_ctx, fmpz_mod_poly_ctx, fq_default_ctx


HERE = Path(__file__).resolve().parent
READ = lambda p: json.loads((HERE / p).read_text())
COHORTS = ("small", "sanity", "solved", "matched", "hard")
SEAL = "b4e4a347964201eee3195a26b542d44fc864a95d0b1488a5f5872f9396342db7"


@lru_cache
def embeddings(prime, d):
    if pow(-d, (prime-1)//2, prime) == 1:
        root = int(fmpz((-d)%prime).sqrtmod(prime))
        ctx = fmpz_mod_ctx(prime)
        return [(name, lambda values, t=t: ctx(int(values[0])+t*int(values[1])))
                for name,t in (("split_plus", root),("split_minus", -root))]
    modulus = fmpz_mod_poly_ctx(prime)([d,0,1])
    ctx = fq_default_ctx(modulus=modulus,check_prime=False,check_modulus=False)
    w = ctx.gen()
    return [("inert", lambda values: ctx(int(values[0]))+ctx(int(values[1]))*w)]


def plus(P, Q, a):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    t, u = Q
    if x == t:
        if y == -u:
            return None
        slope = (3*x*x+a)/(2*y)
    else:
        slope = (u-y)/(t-x)
    v = slope*slope-x-t
    return v, slope*(x-v)-y


def scalar(P, k, a):
    result = None
    for bit in bin(k)[2:]:
        result = plus(result,result,a)
        if bit == "1":
            result = plus(result,P,a)
    return result


def projected(mark, convert):
    x,z = convert(mark["X"]),convert(mark["Z"])
    if z == 0:
        return "invalid" if x == 0 else "infinity", None
    return "finite", x/z


def psi5(x):
    xx = x*x
    rhs = x*(xx-1)
    return 32*rhs**2*(xx**3-5*xx**2-5*xx+1)-(3*xx**2-6*xx-1)**3


def native_row(rec, raw, k, prime, d, small):
    cells = []
    for kind, convert in embeddings(prime,d):
        x = convert(raw)
        h = x**3-x
        source_type = "inert" if prime%4==3 else "ordinary"
        cell = {"component":kind, "axis":source_type, "prime":str(prime)}
        cells.append(cell)
        if "Q" not in rec:
            cell["status"] = "raw_guard"
            continue
        state, u = projected(rec["Q"],convert)
        cell["status"] = "prepared_"+state
        assert h != 0
        hit = state == "finite" and psi5(u) == 0
        if small or hit:
            # h*(y²=x³−x) at raw x gives a literal point on a local twist.
            # Compute the complete public exponent with signed affine addition.
            Q = scalar((h*x,h*h),k,-h*h)
            if state!="invalid":
                assert (Q is None)==(state=="infinity")
                assert Q is None or Q[0]==h*u
                cell["raw_scalar_verified"] = True
        if state!="finite":
            continue
        if "Q5" in rec:
            s5,v5 = projected(rec["Q5"],convert)
            assert s5=="invalid" or (s5=="infinity")==hit
        if not hit:
            continue
        hh = u**3-u
        Q = hh*u,hh*hh
        a = -hh*hh
        two = plus(Q,Q,a)
        assert two is not None and scalar(Q,5,a) is None
        u2 = two[0]/hh
        assert u2 != u
        if "Q2" in rec:
            assert projected(rec["Q2"],convert)==("finite",u2)
        s,v = u+u2,u*u2
        if "S" in rec:
            assert convert(rec["S"])==s and convert(rec["P"])==v
        assert (5*v*v+2*v+1==0) if s==0 else ((v-2)**2==5 and s*s==6*v-2)
        cell.update(status="order_five",horizontal=(s==0),base_defined=(s**prime==s and v**prime==v))
    return cells


def main():
    assert hashlib.sha256((HERE/"cm-five-quadratic-seal.json").read_bytes()).hexdigest()==SEAL
    historical = READ("bielliptic-horizontal-grading-keys.json")
    generated = READ("six-isogeny-neighbor-generated-keys.json")
    output = {}
    for cohort in COHORTS:
        rows = list(map(json.loads,(HERE/f"cm-five-quadratic-{cohort}.jsonl").read_text().splitlines()))
        if cohort=="hard":
            assert len(rows)==28
            continue
        by_d = {}
        for d in (1,5):
            stats=Counter()
            positive=[]
            for row in rows:
                n = int(row["n"])
                if not row["eligible"]:
                    continue
                if cohort=="solved":
                    factors=list(map(int,historical[row["n"]]))
                elif cohort=="matched":
                    factors=list(map(int,generated[row["label"]]))
                else:
                    factors=[int(r) for r,e in fmpz(n).factor() if e==1]
                assert len(factors)==2 and factors[0]*factors[1]==n
                k=(n**4-1)*lcm(*range(1,257))
                while k%5==0:
                    k//=5
                for trial in row["trials"]:
                    rec=trial[f"minus_{d}"]
                    cells=[c for r in factors for c in native_row(
                        rec,trial["x"],k,r,d,cohort in ("small","sanity"))]
                    stats["written_starts"]+=1
                    stats["field_components"]+=len(cells)
                    for c in cells:
                        stats[c["status"]]+=1
                        stats["raw_scalar_verified"]+=int(c.get("raw_scalar_verified",False))
                    hits=[c for c in cells if c["status"]=="order_five"]
                    if all(c["status"]=="order_five" for c in cells):
                        stats["all_components_order_five"]+=1
                        assert rec["all_order_5"]
                        q=next(r for r in factors if r%4==1)
                        assert int(rec["trace_and_scalar_product_gcd"])==q
                    if hits:
                        positive.append({"label":row["label"],"n":row["n"],"seed":trial["seed"],
                                         "cells":cells,"all":len(hits)==len(cells),
                                         "section_gcd":rec.get("trace_and_scalar_product_gcd")})
            by_d[str(d)]={"summary":dict(stats),"positive_component_rows":positive}
        output[cohort]=by_d
    print(json.dumps(output,indent=2))


if __name__=="__main__":
    main()
