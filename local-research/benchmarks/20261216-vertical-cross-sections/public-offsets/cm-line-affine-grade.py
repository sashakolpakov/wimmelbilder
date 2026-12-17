"""Independent affine grade of the sealed public CM Kummer campaign."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256, shake_256
from math import gcd, lcm, prod
from pathlib import Path
from subprocess import run
import json

from flint import fmpz

HERE = Path(__file__).resolve().parent
SEAL = "965a12ba3f10fef32a746849036a9c0ebae1709931fc0eded027c9cb565443b1"
ARMS = (5,13,17,29,37,41,53,61,73,89,97)
RAW_KEYS = ("prepared_infinity","torsion_gcd","eigen_chart","section_gcd")


def point_sum(P,Q,A,r):
    if not P:
        return Q
    if not Q:
        return P
    x,y=P
    z,w=Q
    if x==z:
        if (y+w)%r==0:
            return []
        slope=(3*x*x+A)*pow(2*y,-1,r)%r
    else:
        slope=(w-y)*pow(z-x,-1,r)%r
    xx=(slope*slope-x-z)%r
    return [xx,(slope*(x-xx)-y)%r]


def mul(k,P,A,r):
    Q=[]
    while k:
        if k&1:
            Q=point_sum(Q,P,A,r)
        P=point_sum(P,P,A,r)
        k//=2
    return Q


def independent_small(r,xraw,k,ell,eigen):
    d=(xraw**3-xraw)%r
    assert d
    A=-d*d%r
    P=[d*xraw%r,d*d%r]
    assert (P[1]**2-P[0]**3-A*P[0])%r==0
    Q=mul(k,P,A,r)
    return [Q,mul(ell,Q,A,r),mul(eigen,Q,A,r)]


def load_keys(small_only):
    if small_only:
        return {}
    old=json.loads((HERE/"bielliptic-horizontal-grading-keys.json").read_text())
    new=json.loads((HERE/"six-isogeny-neighbor-generated-keys.json").read_text())
    return {str(prod(map(int,pq))):list(map(int,pq)) for pq in [*old.values(),*new.values()]}


def row_proper(r,key,n):
    return key in r and 1<int(r[key])<n


def groups(mask,vals):
    return prod(r for r,v in zip(mask,vals,strict=True) if v)


def grade(rows,small_only):
    keys=load_keys(small_only)
    jobs=[]
    cases=[]
    coverage=defaultdict(Counter)
    raw_counts=defaultdict(Counter)
    raw_cases=defaultdict(lambda:defaultdict(set))
    for row in rows:
        n=int(row["n"])
        c=row["cohort"]
        label=row["label"]
        ell=next((a for a in ARMS if n%4==3 and pow(n,(a-1)//2,a)==a-1),None)
        assert row["ell"]==ell
        cov=coverage[c]
        cov["inputs"]+=1
        if ell is None:
            assert row["trials"]==[]
            continue
        cov["eligible"]+=1
        for trial in row["trials"]:
            cov["trials"]+=1
            for key in RAW_KEYS:
                if row_proper(trial,key,n):
                    g=int(trial[key])
                    assert n%g==0
                    raw_counts[c][key]+=1
                    raw_cases[c][key].add(label)
        if c=="hard" or (small_only and c not in ("small","sanity")):
            continue
        if c in ("small","sanity"):
            rr=sorted(int(p) for p,e in fmpz(n).factor() if e==1)
        else:
            rr=sorted(keys[str(n)])
        assert len(rr)==2 and prod(rr)==n
        eigen=next(z for z in range(1,ell) if (z*z+1)%ell==0)
        k=(n*n-1)*lcm(*range(1,257))
        while k%ell==0:
            k//=ell
        for rec in row["trials"]:
            j=rec["seed_index"]
            seed=f"cm-line-section-v1/{n}/{j}".encode()
            x=1+int.from_bytes(shake_256(seed).digest((n.bit_length()+31)//8),"big")%(n-1)
            case=dict(label=label,cohort=c,n=n,ell=ell,eigen=eigen,xraw=x,
                      seed_index=j,raw=rec,primes=rr,ids=[],affine=[])
            for r in rr:
                d=(x**3-x)%r
                if d==0:
                    case["ids"].append(None)
                    continue
                case["ids"].append(len(jobs))
                jobs.append((r,x%r,k,ell,eigen))
            cases.append(case)
    gp_head='enc(P)=if(#P==1,[],lift(P));\nf(r,x,k,l,a)={my(d=Mod(x^3-x,r),E=ellinit([-d^2,0]),P=[d*x,d^2],Q=ellmul(E,P,k));return([enc(Q),enc(ellmul(E,Q,l)),enc(ellmul(E,Q,a))]);}\n'
    gp_src=gp_head+"".join("print(f("+",".join(map(str,job))+"))\n" for job in jobs)
    gp=run(["gp","-q","-f"],input=gp_src,text=True,capture_output=True,check=True)
    assert not gp.stderr, gp.stderr
    native=[json.loads(line) for line in gp.stdout.splitlines()]
    assert len(native)==len(jobs)
    counters=defaultdict(Counter)
    labels=defaultdict(lambda:defaultdict(set))
    for case in cases:
        rr=case["primes"]
        c=case["cohort"]
        rec=case["raw"]
        n=case["n"]
        ell=case["ell"]
        for ix,r in zip(case.pop("ids"),rr,strict=True):
            if ix is None:
                case["affine"].append(dict(r=r,singular=True))
                continue
            Q,LQ,AQ=native[ix]
            if c in ("small","sanity"):
                assert native[ix]==independent_small(*jobs[ix])
            d=(case["xraw"]**3-case["xraw"])%r
            for U in (Q,LQ,AQ):
                if U:
                    x,y=U
                    assert (y*y-x*x*x+d*d*x)%r==0
            eigen_hit=bool(Q and AQ and (Q[0]+AQ[0])%r==0)
            if eigen_hit:
                assert (Q[1]**2+AQ[1]**2)%r==0
                if Q[1]:
                    assert r%4==1
            case["affine"].append(dict(r=r,singular=False,Q=Q,ellQ=LQ,eigenQ=AQ,
                Q_is_infinity=not Q,Q_order_ell=bool(Q and not LQ),
                eigen_hit=eigen_hit,normalized_x_zero=bool(Q and Q[0]==0)))
        aff=case["affine"]
        singular=any(v["singular"] for v in aff)
        events={}
        if not singular:
            early=groups(rr,[v["Q_is_infinity"] for v in aff])
            events["actual_prepared_infinity_gcd"]=early
            if early==1:
                events["actual_torsion_gcd"]=groups(rr,[v["Q_order_ell"] for v in aff])
                events["actual_eigen_chart_gcd"]=groups(rr,[not v["eigenQ"] for v in aff])
                events["actual_section_gcd"]=groups(rr,[v["eigen_hit"] for v in aff])
        def mark(name):
            counters[c][name]+=1
            labels[c][name].add(case["label"])
        if singular:
            mark("singular_base")
        if any(v.get("normalized_x_zero") for v in aff):
            mark("at_least_one_Q_with_x_zero")
        discrep=[]
        for key in RAW_KEYS:
            if key not in rec:
                continue
            actual_key="actual_"+key+("_gcd" if key=="prepared_infinity" else "")
            if actual_key in events and int(rec[key])!=events[actual_key]:
                discrep.append(key)
            genuine=actual_key in events and 1<events[actual_key]<n and int(rec[key])==events[actual_key]
            if genuine:
                mark("genuine_"+key)
        if discrep:
            mark("any_mismatched_field")
        if rec.get("two_native_lines",False):
            mark("program_claimed_two_lines")
        are_lines=not singular and all(v["Q_order_ell"] for v in aff)
        if are_lines:
            mark("two_true_order_ell_points")
        section_g=events.get("actual_section_gcd",1)
        if row_proper(rec,"section_gcd",n) and int(rec["section_gcd"])==section_g:
            if are_lines:
                mark("two_lines_plus_proper_section")
            if all(not row_proper(rec,k,n) for k in RAW_KEYS[:-1]):
                mark("genuine_section_with_no_earlier_proper_gcd_this_trial")
            if not are_lines:
                mark("genuine_section_outside_two_line_stratum")
        if rec.get("two_native_lines",False)!=are_lines:
            mark("misclassified_two_line_stratum")
        case["gcd_discrepancies"]=discrep
        case["actual_gcds"]=events
    graded={}
    for c in sorted({case['cohort'] for case in cases}):
        counts=counters[c]
        d={k:sorted(v) for k,v in labels[c].items()}
        sec=set(d.get("genuine_section_gcd",[]))
        preceding=set().union(*(set(d.get("genuine_"+k,[])) for k in RAW_KEYS[:-1]))
        d["genuine_section_with_no_earlier_gcd_on_any_trial"]=sorted(sec-preceding)
        local=[case for case in cases if case['cohort']==c]
        axes=[v for case in local for v in case['affine']]
        split=[case for case in local if any(1<g<case['n'] for g in case['actual_gcds'].values())]
        graded[c]=dict(graded_trials=len(local),graded_native_axes=len(axes),
            prepared_infinity_axes=sum(v.get('Q_is_infinity',False) for v in axes),
            prepared_order_ell_axes=sum(v.get('Q_order_ell',False) for v in axes),
            singular_axes=sum(v['singular'] for v in axes),
            zero_normalized_x_axes=sum(v.get('normalized_x_zero',False) for v in axes),
            gcd_mismatches=sum(len(case['gcd_discrepancies']) for case in local),
            trials_with_some_proper_gcd=len(split),input_labels_with_some_proper_gcd=sorted({case['label'] for case in split}),
            event_trials=counts,event_input_labels=d)
    return dict(seal_sha256=SEAL,method="PARI ellmul at affine (D*xraw,D^2); all small native outputs cross-checked by independent affine chord-and-tangent addition.",
        coverage=coverage,raw_trial_counts=raw_counts,
        raw_input_counts={c:{k:len(s) for k,s in v.items()} for c,v in raw_cases.items()},
        actual=graded,rows=cases)


def main():
    parser=ArgumentParser()
    parser.add_argument("--small-only",action="store_true")
    params=parser.parse_args()
    raw=(HERE/"cm-line-section-blind.jsonl").read_bytes()
    assert sha256(raw).hexdigest()==SEAL
    rows=[json.loads(line) for line in raw.splitlines()]
    assert len(rows)==133
    print(json.dumps(grade(rows,params.small_only),indent=2))


if __name__=="__main__":
    main()

