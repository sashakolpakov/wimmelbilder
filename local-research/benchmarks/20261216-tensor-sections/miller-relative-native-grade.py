"""Grade sealed, powered two-isogeny lanes at disclosed primes; performs no blind search."""

from collections import Counter
from hashlib import sha256
from math import gcd, lcm
from pathlib import Path
from time import perf_counter, process_time
import json

from flint import fmpz


HERE = Path(__file__).resolve().parent
SOURCES = ("curves", "torus")
LIMIT = 100000


def mul(x, y, d, r):
    a, b = x
    c, e = y
    return (a*c+d*b*e)%r, (a*e+b*c)%r


def power(x, k, d, r):
    val = (1,0)
    while k:
        if k&1:
            val = mul(val,x,d,r)
        k >>= 1
        if k:
            x = mul(x,x,d,r)
    return val


def half(slots, d, r):
    # At each half's first position the sign is +. The index's low bit
    # selects + at slot 1, its next bit selects + at slot 2, and so on.
    val = slots[0]
    doubles = []
    for a,b in slots[1:]:
        val = mul(val,(a,-b),d,r)
        doubles.append(mul((a,b),(a,b),d,r))
    words = [val]
    for x in doubles:
        words += [mul(w,x,d,r) for w in words]
    return words


def count(slots, d, r):
    left, right = half(slots[:12],d,r), half(slots[12:],d,r)
    lc, rc = Counter(x[0] for x in left), Counter(x[0] for x in right)
    common = lc.keys() & rc.keys()
    pair_count = sum(lc[a]*rc[a] for a in common)
    # Outside +/-1, a trace match selects exactly one of the right orientations.
    # At the self-inverse points both signed words give a hit.
    self_pairs = sum(lc[a]*rc[a] for a in (1,r-1))
    left_full, right_full = Counter(left), Counter(right)
    equal = sum(v*right_full[x] for x,v in left_full.items())
    inverse = sum(v*right_full[(x[0],-x[1]%r)] for x,v in left_full.items())
    assert pair_count+self_pairs == equal+inverse
    first = None
    if common:
        a = min(common)
        il = next(i for i,x in enumerate(left) if x[0]==a)
        ir = next(i for i,x in enumerate(right) if x[0]==a)
        ri = (ir<<1)|1
        if left[il]==right[ir]:
            ri ^= (1<<12)-1
        else:
            assert left[il]==(right[ir][0],-right[ir][1]%r)
        first = ((il<<1)|1) | (ri<<12)
    return {"left_traces":len(lc),"right_traces":len(rc),"left_elements":len(left_full),
            "right_elements":len(right_full),"common_traces":len(common),"trace_pairs":pair_count,
            "self_inverse_pairs":self_pairs,"signed_mask_hits":equal+inverse,
            "first_mask":first}


def prime_powers(n):
    sieve = bytearray([1])*(LIMIT+1)
    sieve[:2] = bytes(2)
    for i in range(2,LIMIT+1):
        if not sieve[i]:
            continue
        if i*i<=LIMIT:
            sieve[i*i:LIMIT+1:i] = bytes(1+(LIMIT-i*i)//i)
        if n%i:
            continue
        k = i
        while k<=LIMIT and n%k==0:
            yield k
            k*=i


def word(slots, mask, d, n):
    val = (1,0)
    for j,(a,b) in enumerate(slots):
        val = mul(val,(a,b if mask>>j&1 else -b),d,n)
    return val


def power_certificate(z, tau, d, r, sq):
    if sq is not None:
        k = (z[0]+sq*z[1])%r
        assert pow(k,tau,r)==1
        return
    # Consecutive half traces T_k(a), T_{k+1}(a) for z^k, z^{k+1}.
    # T_{2k+1}=2 T_k T_{k+1}-a, since norm(z)=1.
    a = z[0]
    x, y = 1, a
    for bit in bin(tau)[2:]:
        mid = (2*x*y-a)%r
        if bit=="0":
            x,y = (2*x*x-1)%r,mid
        else:
            x,y = mid,(2*y*y-1)%r
    assert x==1


def grade(v, pq, special, report):
    n = fmpz(v["n"])
    d = fmpz(v["D"])
    e = int(v["exponent"])
    assert e == (int(n)+1)*lcm(*range(1,65))
    primes = list(map(fmpz,pq))
    assert primes[0]*primes[1]==n and len(set(primes))==2
    roles = [1 if pow(d,(r-1)//2,r)==1 else -1 for r in primes]
    assert sorted(roles)==[-1,1] and all(gcd(int(d),int(r))==1 for r in primes)
    orders = [int(r)-sg for r,sg in zip(primes,roles,strict=True)]
    taus = [o//gcd(o,e) for o in orders]
    assert gcd(*taus)==1
    raw = {k:[tuple(map(fmpz,x)) for x in v[k]] for k in SOURCES}
    for slots in raw.values():
        assert len(slots)==24 and all((a*a-d*b*b)%n==1 for a,b in slots)
    axes = []
    for r,sg,o,tau in zip(primes,roles,orders,taus,strict=True):
        sq = d.sqrtmod(r) if sg==1 else None
        dims = []
        local = {key:[(a%r,b%r) for a,b in vals] for key,vals in raw.items()}
        for source,slots in local.items():
            for x in slots:
                power_certificate(x,tau,d,r,sq)
            base = count(slots,d,r)
            if base["first_mask"] is not None:
                assert word(slots,base["first_mask"],d,r)==(1,0)
            parity = None
            if tau%2==0:
                ch = power(word(slots,(1<<24)-1,d,r),tau//2,d,r)
                assert ch in [(1,0),(r-1,0)]
                parity = 1 if ch==(1,0) else -1
                assert parity==1 or base["signed_mask_hits"]==0
            dims.append({"source":source,"single_identity":slots.count((1,0)),
                         "unique_slots":len(set(slots)),"signed_word_quadratic_character":parity,
                         "full":base,"projections":[]})
            if special:
                for t in prime_powers(tau):
                    projected=[power(x,tau//t,d,r) for x in slots]
                    sub=count(projected,d,r)
                    if sub["first_mask"] is not None:
                        u=word(raw[source],sub["first_mask"],d,n)
                        a,b=power(u,tau//t,d,n)
                        g=gcd(int(n),gcd(int(a-1),int(b)))
                        assert g%int(r)==0
                        if 1<g<int(n):
                            sub["factor_key_first_mask_verified_gcd"]=str(g)
                    dims[-1]["projections"].append({"subgroup_cap":t,**sub})
        axes.append({"r":str(r),"legendre":sg,"role":"split" if sg==1 else "inert",
                     "norm_one_order":str(o),"exponent_image_order":str(tau),
                     "image_bits":tau.bit_length(),"exponent_image_index":str(o//tau),
                     "results":dims})
    joint = {}
    for i, source in enumerate(SOURCES):
        counts = [a["results"][i]["full"]["signed_mask_hits"] for a in axes]
        both = 0
        if all(counts):
            l = Counter(half(raw[source][:12],d,n))
            rr = Counter(half(raw[source][12:],d,n))
            both = sum(m*(rr[x]+rr[(x[0],-x[1]%n)]) for x,m in l.items())
        proper = sum(counts)-2*both
        assert (proper>0) == (report[source]["factor"] is not None)
        assert any(1<gcd(int(a-1),int(n))<int(n) for a,_ in raw[source]) == (report[source]["single"] is not None)
        joint[source] = {"hits_at_both_primes":both, "proper_signed_masks":proper}
    return {"label":v["label"],"cohort":v["cohort"],"n":str(n),"D":str(d),"axes":axes,"joint":joint}


def main():
    cpu, wall = process_time(),perf_counter()
    panels, hashes, outcome_hashes = {}, {}, {}
    for cohort in ("hard","solved","matched"):
        path = HERE/f"miller-relative-{cohort}-lanes.jsonl"
        outcomes = HERE/f"miller-relative-{cohort}.jsonl"
        hashes[path.name] = sha256(path.read_bytes()).hexdigest()
        outcome_hashes[outcomes.name] = sha256(outcomes.read_bytes()).hexdigest()
        entries = list(map(json.loads,path.read_text().splitlines()))
        reports = list(map(json.loads,outcomes.read_text().splitlines()))
        assert len(entries)==len(reports)==28 and len({v["n"] for v in entries})==28
        for v, report in zip(entries,reports,strict=True):
            assert v["label"] == report["label"]
            assert report["n_sha256"] == sha256(v["n"].encode()).hexdigest()
        if cohort != "hard":
            panels[cohort] = list(zip(entries,reports,strict=True))
    historical = json.loads((HERE/"bielliptic-horizontal-grading-keys.json").read_text())
    gen = json.loads((HERE/"six-isogeny-neighbor-generated-keys.json").read_text())
    # Map generated products numerically as this producer may use its own labels.
    generated = {str(int(p)*int(q)):[p,q] for p,q in gen.values()}
    results = []
    for cohort, pairs in panels.items():
        for v,report in pairs:
            k = historical[v["n"]] if cohort=="solved" else generated[v["n"]]
            special = cohort=="solved" and v["label"] in ("row25","row28","RSA-250","RSA-896")
            results.append(grade(v,k,special,report))
    print(json.dumps({"lanes_sha256":hashes,"n_only_receipts_sha256":outcome_hashes,
                      "prime_power_limit":LIMIT,"inputs":results,
                      "cpu_s":process_time()-cpu,"wall_s":perf_counter()-wall},indent=2))


if __name__=="__main__":
    main()
