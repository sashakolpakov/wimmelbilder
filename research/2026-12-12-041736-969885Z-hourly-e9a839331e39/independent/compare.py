"""Compare independent complete search traces and rooted norm outputs with the primary JSON."""
import base64
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import sys
import zlib


def check_trace(ind,main):
    obtained=zlib.decompress(base64.b64decode(ind["zlib_base64_ascii_digits"]))
    sought=zlib.decompress(base64.b64decode(main["zlib_base64"]))
    assert hashlib.sha256(obtained).hexdigest()==ind["sha256_ascii_digits"]
    assert hashlib.sha256(sought).hexdigest()==main["raw_sha256"]
    assert len(obtained)==len(sought)==ind["attempts"]==main["attempts"]
    assert bytes((c-48+1)%7 for c in obtained)==sought
    return len(sought)


def generated(bits):
    """Independently confirm fixture generation after both acquisitions, by trial division."""
    y=2**(bits//2)
    def pick(side,lo,hi):
        name=f"all-sheet-conic-holdout-v1|{bits}|{side}"
        start=int.from_bytes(hashlib.sha256(name.encode("ascii")).digest(),"big") %(hi-lo)
        for j in range(hi-lo):
            v=lo+(start+j)%(hi-lo)
            if v>=2 and all(v%i for i in range(2,math.isqrt(v)+1)):
                return v
        raise ValueError(name)
    return pick("p",23*y//32,25*y//32)*pick("q",27*y//32,29*y//32)


def compute(own_path,main_path,protocol_path):
    protocol=hashlib.sha256(Path(protocol_path).read_bytes()).hexdigest()
    ri=Path(own_path).read_bytes();rm=Path(main_path).read_bytes()
    own=json.loads(ri); main=json.loads(rm)
    assert protocol==own["protocol_sha256"]==main["protocol_sha256"]=="2df226383ff0e547bf922b74d36ff78a3ff444bd0cd3fb02658df514d5db8538"
    assert [p["N"] for p in own["panels"]]==[generated(k) for k in [24,32,40,48]]==[p["N"] for p in main["panels"]]
    jobs={(c["N"],c["lower_center"],c["v"],c["channel"]):c for c in own["channels"]}
    covered=set()
    audit=[]
    labels=["D0","2D0"]
    for ind,primary in zip(own["panels"],main["panels"]):
        n=ind["N"]
        summary={"bits":n.bit_length(),"N":n}
        D0=math.isqrt(math.isqrt(n));assert D0==primary["D0"]
        assert ind["lower_start"]==primary["lower_start"]
        assert ind["lower_hits"]==[ln["b"] for ln in primary["lowers"]]
        summary["lower_attempts"]=check_trace(ind["lower_trace"],primary["lower_search"])
        summary["lower_rows"]=len(primary["lowers"])
        assert primary["stop"]==("eight_retained" if summary["lower_rows"]==8 else "center_cap")
        summary["upper_attempts"]=0
        summary["uppers_per_lower"]=[]
        stats={label:Counter() for label in labels}
        root_tests=0
        for ln in primary["lowers"]:
            b=ln["b"];up=ind["upper"][str(b)]
            assert up["v_hits"]==[l["v"] for l in ln["upper"]]
            summary["upper_attempts"]+=check_trace(up["trace"],ln["upper_search"])
            summary["uppers_per_lower"].append(len(ln["upper"]))
            assert ln["stop"]==("two_retained" if len(ln["upper"])==2 else "v_cap")
            low=[b-72,b,b+72];assert low==ln["lower_primes"]
            for top in ln["upper"]:
                k=top["v"];gap=144*n*k*k
                assert gap==top["gap"] and top["upper_primes"]==[ell+gap for ell in low]
                sizes={label:[0,0] for label in labels}
                for name,sc in top["channels"].items():
                    key=(n,b,k,name);indc=jobs[key];covered.add(key)
                    assert sc["C"]==indc["C"] and sc["h"]==indc["native_reference"]
                    assert sc["helper_primes"]==indc["primes"]
                    nroots=len(indc["roots"]);root_tests+=nroots
                    assert {int(w) for w in indc["roots"]}=={s["v"] for s in sc["roots"]}
                    actual=indc["points"]
                    fields=["a","b","d","helper_root","denominator_gcd","root_mod_N","minus_gcd","plus_gcd"]
                    assert sorted([p[f] for f in fields] for p in sc["points"])==actual
                    by_root=Counter(p[3] for p in actual)
                    assert all(s["point_count"]==by_root[s["v"]] for s in sc["roots"])
                    assert set(sc["base_helper_roots"])=={pow((-n)%ell,(ell+1)//4,ell) for ell in indc["primes"]}
                    for p in sc["points"]:
                        assert p["hit"]==any(g is not None and 1<g<n for g in (p["denominator_gcd"],p["minus_gcd"],p["plus_gcd"]))
                    for label,cap in zip(labels,[D0,2*D0]):
                        lst=[p for p in actual if p[2]<=cap]
                        hit=sum(any(g is not None and 1<g<n for g in (p[4],p[6],p[7])) for p in lst)
                        assert sc["stats"][label]=={"points":len(lst),"hit_points":hit,"distinct_native_roots":sorted({p[5] for p in lst if p[5] is not None})}
                        sizes[label][0]+=len(lst)
                        sizes[label][1]+=hit
                        stats[label]["empty_channels"]+=int(not lst)
                for label,(size,hit) in sizes.items():
                    expected=stats[label]
                    expected["rectangles"]+=1;expected["listed_points"]+=size;expected["hit_points"]+=hit
                    expected["no_points"]+=int(size==0)
                    expected["points_without_hit"]+=int(size>0 and hit==0)
                    expected["hit_rectangles"]+=int(hit>0)
        summary["rooted_lattices"]=root_tests
        for label in labels:
            computed={k:stats[label].get(k,0) for k in primary["stats"][label]}
            assert computed==primary["stats"][label]
            summary[label]=computed
        audit.append(summary)
    assert covered==set(jobs)
    return {"protocol_sha256":protocol,"primary_sha256":hashlib.sha256(rm).hexdigest(),
            "independent_sha256":hashlib.sha256(ri).hexdigest(),
            "tools":"Separate PARI/GP exact acquisition, square roots, LLL and qfminim(flag=2) at 256 decimals; Python exact verification and post-check of fixed-hash fixture construction.",
            "all_attempt_statuses_equal":True,"all_root_sets_equal":True,
            "all_point_coordinates_and_gcds_equal":True,"all_primary_summaries_equal":True,
            "panels":audit}
if __name__=="__main__":
    print(json.dumps(compute(*sys.argv[1:]),indent=2))
