"""Finite decoder controls. Only this fixture/oracle code has native factorizations."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from math import ceil, floor, gcd, isqrt, prod
import random
from decoder import decode


def factor(k):
    p = 2
    out = []
    while p*p <= k:
        if k%p == 0:
            e = 0
            while k%p == 0:
                k //= p
                e += 1
            out.append((p,e))
        p = 3 if p==2 else p+2
    if k>1:
        out.append((k,1))
    return out


def oracle(n_factors,k_factors):
    combined = Counter(dict(n_factors))
    combined.update(dict(k_factors))
    w = prod(p**e for p,e in combined.items())
    divs = [1]
    for p,e in sorted(combined.items()):
        divs = [a*p**j for a in divs for j in range(e+1)]
    return sorted(((d+w//d)//2,d,w//d) for d in divs if d*d<w)


def run():
    rng = random.Random(202612121337)
    totals, modes, scans = Counter(), Counter(), Counter()
    distribution = []
    events = []
    def check_case(n,kfac,t,base,y,E,mode,valid,collect=True):
        result = decode(n,kfac,y,E,t)
        expected = {(d,e,gcd(d,n)) for j,d,e in base
                    if y-E<=j<=y+E and j<=t and 1<gcd(d,n)<n}
        assert expected==result.witnesses,(n,kfac,y,E,t,expected,result)
        if valid:
            assert result.witnesses
        elif mode.startswith("corrupt"):
            assert not result.witnesses
        if mode=="corrupt_inside":
            assert result.cutoff_interval
        modes[mode] += 1
        for key in ("multiplier_intervals","lower_intervals","reflected_intervals","positions_scanned"):
            scans[key] += getattr(result,key)
        if collect:
            rows = sorted(result.witnesses)
            events.append([n,kfac,t,str(y),str(E),mode,result.cutoff_interval,
                           result.operand_interval,rows,result.reflected_intervals,
                           result.positions_scanned])
        return result

    def retained(n,nfac,k,kfac,t,base):
        w = n*k
        J = base[0][0]
        E = isqrt(isqrt(n**3))
        for y,err,mode in ((J-E,E,"negative_boundary"),(J+E,E,"positive_boundary"),
                           (J+Fraction(E-1,3),E,"interior_fraction"),
                           (J,0,"exact"),(Fraction(J)+Fraction(1,4),Fraction(1,4),"quarter")):
            check_case(n,kfac,t,base,y,err,mode,True)
        check_case(n,kfac,t,base,isqrt(w)-E-2,E,"corrupt_outside",False)
        existing = {j for j,_,_ in base if j<=t}
        j = isqrt(w)+1
        while j in existing:
            j += 1
        if j<=t:
            check_case(n,kfac,t,base,j,0,"corrupt_inside",False)
        totals["retained_positives"] += 1
        totals["overlapping_multipliers"] += gcd(n,k)>1
        totals["repeated_factor_multipliers"] += any(e>1 for _,e in kfac)
        totals["squarefree_coprime_law_positives"] += (gcd(n,k)==1 and all(e==1 for _,e in kfac))
        return J

    native_lists = [[61,97],[101,113],[113,127],[31,37,47],[17,17,29],[43,43],
                    [7,11,13,17],[1000003,1000033]]
    for native in native_lists:
        nfac = sorted(Counter(native).items())
        n = prod(native)
        t = n//2
        W, B = 99*t*t//100,t*t//200
        left, right = (W+n-1)//n, (W+B)//n
        odds = range(left if left%2 else left+1,right+1,2)
        sample = rng.sample(odds,min(160,len(odds)))
        record = {"n":n,"attempts":[]}
        kept = 0
        for k in sample:
            kfac = factor(k)
            if isqrt(n*k)**2==n*k:
                record["attempts"].append([k,"square"])
                continue
            base = oracle(nfac,kfac)
            if base[0][0]>t:
                record["attempts"].append([k,"outside"])
                continue
            J = retained(n,nfac,k,kfac,t,base)
            record["attempts"].append([k,J])
            kept += 1
            if kept==(3 if n>10**10 else 6):
                break
        record["retained"] = kept
        distribution.append(record)
    for n,nfac,k,t in ((35,[(5,1),(7,1)],5,17),(105,[(3,1),(5,1),(7,1)],25,52)):
        kfac = factor(k)
        base = oracle(nfac,kfac)
        if base[0][0]<=t:
            retained(n,nfac,k,kfac,t,base)
    small = Counter()
    for n in range(3,100,2):
        nfac = factor(n)
        if sum(e for _,e in nfac)==1:
            continue
        for k in range(1,40,2):
            w = n*k
            if isqrt(w)**2==w:
                continue
            kfac = factor(k)
            t = n//2
            base = oracle(nfac,kfac)
            legal = [(j,d,e) for j,d,e in base if j<=t]
            if not legal or any(gcd(d,n) in (1,n) or gcd(e,n) in (1,n) for j,d,e in legal):
                continue
            small["setups"] += 1
            for j,d,e in legal:
                for err, shift in ((0,0),(Fraction(3,2),Fraction(3,2)),(Fraction(3,2),Fraction(-3,2))):
                    check_case(n,kfac,t,base,j+shift,err,"exhaustive",True,collect=False)
                    small["window_comparisons"] += 1
    assert modes["positive_boundary"] and modes["negative_boundary"] and modes["corrupt_inside"]
    assert scans["lower_intervals"] and scans["reflected_intervals"]
    assert totals["overlapping_multipliers"] and totals["squarefree_coprime_law_positives"]
    assert any(row["retained"] for row in distribution if row["n"]>10**10)
    event_bytes = json.dumps(events,separators=(",",":")).encode("ascii")
    return {"fixture_draws":distribution,"totals":dict(totals),"modes":dict(modes),
            "scanner":dict(scans),"exhaustive":dict(small),"event_rows":len(events),
            "events_sha256":sha256(event_bytes).hexdigest(),
            "largest_native_input":max(r["n"] for r in distribution)}


if __name__=="__main__":
    print(json.dumps(run(),indent=2,sort_keys=True))
