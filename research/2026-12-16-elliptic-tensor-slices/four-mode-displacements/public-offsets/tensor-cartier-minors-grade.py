"""Regrade existing numerical matrices and separately score known-prime eligibility."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import comb, gcd, isqrt, prod
from pathlib import Path
from time import process_time
import json
import statistics

HERE = Path(__file__).resolve().parent
PANELS = {
    "quintic_mod5": ("tensor-three-cyclotomic-mixed", "tensor-three-cyclotomic-keys"),
    "quintic_mod6": ("tensor-diagonal-fast-repeat-three", "tensor-diagonal-cartier-repeat-keys"),
    "quintic_medium": ("tensor-three-cyclotomic-middle", "tensor-three-cyclotomic-middle-keys"),
    "sextic_initial": ("tensor-diagonal-cartier-small", "tensor-diagonal-cartier-keys"),
    "sextic_repeat": ("tensor-diagonal-fast-repeat-bielliptic", "tensor-diagonal-cartier-repeat-keys"),
    "prescribed": ("cm-two-quartics-column-blind", "cm-formal-section-keys"),
}
RANK = {1: 2, 2: 1, 3: 1, 4: 0}

def read(name):
    return json.loads((HERE/(name+".json")).read_text())

def records(name):
    return [json.loads(s) for s in (HERE/(name+".jsonl")).read_text().splitlines()]

def delta(x, y, d):
    a, b = x
    c, e = y
    return a*c+d*b*e, a*e+b*c

def read_matrix(n, d, rec, primes):
    m = rec["matrix"]
    u = delta(m[0],m[3],d)
    v = delta(m[1],m[2],d)
    det = [(a-b)%n for a,b in zip(u,v,strict=True)]
    assert det == rec["det"]
    entries = [value for z in m for value in z]
    out = [gcd(n,*det), gcd(n,*entries[:4]), gcd(n,*entries)]
    assert rec["gcd"] == out[0]
    if "first_row_gcd" in rec:
        assert out[1] == rec["first_row_gcd"]
    for g, data in zip(out,(det,entries[:4],entries),strict=True):
        expected=prod(t for t in primes if all(a%t == 0 for a in data))
        assert g == expected and n%g == 0
    return out

def charts(row):
    if "charts" in row:
        return [dict(D=0,c0=1,c1=0,**row["charts"])]
    return row["arcs"]

def check_copy(actual, expected):
    for a,b in zip(actual,expected,strict=True):
        assert a["n"] == b["n"] and a["name"] == b["name"]
        for x,y in zip(charts(a),charts(b),strict=True):
            assert (x["D"],x["c0"],x["c1"]) == (y["D"],y["c0"],y["c1"])
            assert x["diagonal"]["matrix"]==y["diagonal"]["matrix"]

def small(panel, stem, key, portfolio):
    inp=records(stem)
    if panel=="quintic_mod6":
        check_copy(inp,records("tensor-three-cyclotomic-repeat"))
    elif panel=="sextic_repeat":
        check_copy(inp,records("tensor-diagonal-cartier-repeat"))
    keys=read(key)
    rows=[]
    timing=[]
    schemes=Counter()
    bychart={}
    first_row_checks=0
    for row in inp:
        n,name=row["n"],row["name"]
        ps=keys[name]
        assert prod(ps)==n
        marks=[]; flags=Counter()
        for i,chart in enumerate(charts(row)):
            d=chart["D"]
            matrix = chart.get("diagonal",chart)
            vec=tuple(v for pair in matrix["matrix"] for v in pair)
            timing.append((n,vec))
            gs=read_matrix(n,d,matrix,ps)
            if panel.startswith("quintic_"):
                data=(d,chart["c0"],chart["c1"])
                for p,other in (ps,ps[::-1]):
                    first_row_checks+=check_first_row(p,other,data,matrix["matrix"])
            split=[1<z<n for z in gs]
            ds=tuple((0 if d%p==0 else (1 if pow(d,(p-1)//2,p)==1 else -1)) for p in ps)
            scheme="base" if chart["c1"]==0 else ",".join(map(str,ds))
            schemes[scheme]+=1
            flags.update({k:val for k,val in zip(("det","row","entries"),split,strict=True)})
            flags["old"]+=any(split[:2])
            flags["new"]+=any(split)
            flags["sources"]+=any(1<chart[k]["gcd"]<n for k in ("cyclotomic","four_branches","three_branches") if k in chart)
            if len(chart)>0 and "plus" in chart:
                flags["sources"]+=any(1<chart[k]["gcd"]<n for k in ("plus","minus"))
            if panel=="prescribed":
                flags["column"]+=any(1<matrix[k]<n for k in ("first_gcd","second_gcd"))
            bucket=bychart.setdefault(str(i),Counter())
            for k,v in zip(("det","row","entries","old","new"),split+[any(split[:2]),any(split)],strict=True):
                bucket[k]+=v
            marks.append(dict(coords=[d,chart["c0"],chart["c1"]],gcds=gs))
        fl={k:bool(v) for k,v in flags.items()}
        if panel in ("quintic_mod5","quintic_mod6"):
            score=portfolio["mixed" if panel=="quintic_mod5" else "repeat"]["rows"][name]
            assert score["n"]==n and score["score"]["simple_any"]==fl["old"]
            fl["scalar2"]=score["score"]["fixed"]
            assert fl["scalar2"]==score["score"]["clock"]
        if marks:
            fl["gain"]=fl["new"] and not fl["old"]
            if panel!="prescribed":
                fl["old_only_over_sources"]=fl["old"] and not fl.get("sources",False)
                fl["new_only_over_sources"]=fl["new"] and not fl.get("sources",False)
            if "scalar2" in fl:
                fl["new_only_over_scalar2"]=fl["new"] and not fl["scalar2"]
                fl["scalar2_only"]=fl["scalar2"] and not fl["new"]
                fl["shared_scalar2"]=fl["new"] and fl["scalar2"]
        rows.append(dict(n=n,name=name,primes=ps,marks=marks,flags=fl))
    times=[]
    for _ in range(11):
        tic=process_time()
        for trial in range(100):
            answer=[gcd(n,*values) for n,values in timing]
        times.append((process_time()-tic)/100)
    assert len(answer)==len(timing)
    distinct={r["n"]:r for r in rows}
    ct=lambda rs:dict(sum((Counter(r["flags"]) for r in rs),Counter()))
    return dict(entries=len(rows),scored=sum(bool(r["marks"]) for r in rows),matrices=len(timing),
                totals=ct(rows),unique_moduli=len(distinct),unique_totals=ct(distinct.values()),
                new_gains=[r["n"] for r in distinct.values() if r["flags"].get("gain")],
                chart_type_counts=schemes,per_chart_atom_counts=bychart,first_row_native_checks=first_row_checks,
                cpu_seconds_for_extra_gcd_median=statistics.median(times),
                records=rows,sha256=sha256((HERE/(stem+".jsonl")).read_bytes()).hexdigest())

def support(p,m):
    if m%5:
        return False
    k=m//5
    while k:
        k,a=divmod(k,p)
        if 2*a>=p:
            return False
    return True

def native_zero(p,n):
    a,b,c,d=[support(p,i*n-j) for i in (1,2) for j in (1,2)]
    return (a and d) or (b and c), a or b, a or b or c or d

def high():
    grade=read("tensor-three-cyclotomic-size-grade")
    keys=read("bielliptic-horizontal-grading-keys")
    rows=[];counts={}
    for old in grade["rows"]:
        n=int(old["n"]); panel=old["panel"]
        row=dict(n=str(n),panel=panel,name=old["name"],high_coefficient_evaluated=False,
                 zero_entries_forced_by_support=n%5==4)
        counter=counts.setdefault(panel,Counter())
        counter["inputs"]+=1;counter["all_zero_forced_at_c0"]+=n%5==4
        if panel!="hard":
            ps=[int(v) for v in keys[str(n)]]
            assert prod(ps)==n
            ranks=[RANK[p%5] for p in ps]
            marks=[native_zero(p,n) for p in ps]
            gs=[prod(p for p,m in zip(ps,marks,strict=True) if not m[j]) for j in range(3)]
            assert [str(v) for v in gs[:2]]==[old["graded_zero_determinant_gcd"],old["graded_zero_row_gcd"]]
            outcomes=[1<g<n for g in gs]
            mixed=len(set(ranks))==2
            flags=dict(previous_mixed_rank=old["conditional_mixed_rank"],separated=mixed,
                       unshifted_det=outcomes[0],unshifted_row=outcomes[1],unshifted_entries=outcomes[2],
                       old_opportunity=old["conditional_mixed_rank"] or any(outcomes[:2]),
                       new_opportunity=mixed or any(outcomes),zero_chart_union=any(outcomes))
            row.update(ranks=ranks,zero_chart_gcds=list(map(str,gs)),flags=flags)
            counter.update(flags)
        rows.append(row)
    return dict(counts=counts,rows=rows)

def check_first_row(p, partner, data, matrix):
    """Direct central-binomial series and the moving-basis first-row formula."""
    residue=p%5
    if residue==1:
        return False
    d,c0,c1=(v%p for v in data)
    c=(c0,c1)
    def mul(x,y):
        a,b=delta(x,y,d)
        return a%p,b%p
    def times(x,t):
        return tuple(a*t%p for a in x)
    powers=[(1,0)]
    for _ in range(partner):
        powers.append(mul(powers[-1],c))
    def coeff(i):
        vals=[0,0]
        for k in range(i//5+1):
            b=comb(2*k,k)*pow(4,-k,p)*comb(i+2,i-5*k)%p
            for j,x in enumerate(powers[i-5*k]):
                vals[j]=(vals[j]+b*x)%p
        return vals
    def frob(x):
        return x[0],x[1]*pow(d,(p-1)//2,p)%p
    if residue==2:
        h=(-1)**((p-2)//5)*comb((p-1)//2,(p-2)//5)%p
        left=mul(c,coeff(partner-2))
        amp=frob(tuple((x-y)%p for x,y in zip(coeff(partner-1),left,strict=True)))
        v=times(amp,h); want=[mul(v,c),v]
    elif residue==3:
        h=(-1)**((2*p-1)//5)*comb((p-1)//2,(2*p-1)//5)%p
        want=[times(frob(coeff(partner-2)),h),(0,0)]
    else:
        want=[(0,0),(0,0)]
    assert want==[tuple(v%p for v in pair) for pair in matrix[:2]]
    return True

def zero_case(a,b,wide):
    def native(r,s,smaller):
        arr=[]
        for i in (1,2):
            for j in (1,2):
                valid=(i*r*s-j)%5==0 and (i*s)%5 in (1,2)
                arr.append(valid and not (smaller and wide and i==2))
        x,y,z,w=arr
        return (x and w) or (y and z),x or y,any(arr)
    return [l!=r for l,r in zip(native(a,b,True),native(b,a,False),strict=True)]

def estimated_incidence():
    ways=[]
    for p in range(1,5):
        for q in range(1,5):
            for wide,mass in [(False,Fraction(11,20)),(True,Fraction(9,20))]:
                cells=zero_case(p,q,wide)
                forced=any(cells)
                old=any(cells[:2])
                separated=RANK[p]!=RANK[q]
                chance=1 if forced else Fraction(3,4) if separated else 0
                ways.append((mass/16,chance,forced,separated,old))
    return {key:str(sum(w*indicator(c,forced,sep,old) for w,c,forced,sep,old in ways)) for key,indicator in
             dict(zero_only=lambda c,f,s,o:f,rank_only=lambda c,f,s,o:s,mixed_uncovered=lambda c,f,s,o:s and not f,
                  old_zero=lambda c,f,s,o:o,old_combined_lower=lambda c,f,s,o:1 if o else Fraction(3,4) if s else 0,
                  combined_lower=lambda c,f,s,o:c).items()}

def combined_charts():
    """Integrate the higher-rank side, allowing the two degrees to reuse a chart."""
    from itertools import product
    walls=sorted({Fraction(1),Fraction(2),Fraction(5,4),Fraction(7,4),Fraction(7,6)})
    totals=Counter()
    for lo,hi in zip(walls,walls[1:]):
        cdf=lambda s:5-4/s-s
        ratio=(lo+hi)/2
        weight=(cdf(hi)-cdf(lo))/(16*36)
        for a,b,c,d in product(range(1,5),range(1,5),range(1,7),range(1,7)):
            sides=[]; zero=False
            for ell,r,s in ((5,a,b),(7,c,d)):
                g=(ell-1)//2
                rank=lambda v:sum(i*v%ell<=g for i in range(1,g+1))
                if rank(r)!=rank(s):
                    sides.append(0 if rank(r)>rank(s) else 1)
                for i in range(1,g+1):
                    if i*r*s%ell>g: continue
                    at_q=i*r%ell<=g
                    at_p=i*s%ell<=g and 2*i*ratio<ell
                    zero|=(at_p!=at_q)
            totals['zero_any']+=weight*zero
            totals['same_D']+=weight*(1 if zero else 1-Fraction(1,4)**len(set(sides)))
            totals['fresh_D']+=weight*(1 if zero else 1-Fraction(1,4)**len(sides))
            totals['uncovered_both_same_higher_prime']+=weight*(not zero and len(sides)==2 and len(set(sides))==1)
    return {k:str(v) for k,v in totals.items()}

def main():
    portfolio=read("tensor-diagonal-cm-portfolio-grade")
    results={k:small(k,*args,portfolio) for k,args in PANELS.items()}
    for k in ("quintic_mod5","quintic_mod6","quintic_medium"):
        for r in results[k]["records"]:
            for m in r["marks"]:
                if all(v==0 for v in m["coords"]):
                    ps=r["primes"]; n=r["n"]
                    mark=[native_zero(p,n) for p in ps]
                    assert m["gcds"]==[prod(p for p,ok in zip(ps,mark,strict=True) if not ok[j]) for j in range(3)]
    direct_pairs=0
    for p in range(7,440):
        if any(p%d==0 for d in range(2,isqrt(p)+1)):continue
        for q in range(p+1,2*p):
            if any(q%d==0 for d in range(2,isqrt(q)+1)):continue
            wide=4*q>=5*(p+1)
            native=[x!=y for x,y in zip(native_zero(p,p*q),native_zero(q,p*q),strict=True)]
            assert native==zero_case(p%5,q%5,wide)
            direct_pairs+=1
    out=dict(combined=combined_charts(),direct_lucas_pairs=direct_pairs,protocol=sha256((HERE/"tensor-cartier-minors-protocol.md").read_bytes()).hexdigest(),
             panels=results,large=high(),dyadic_incidence=estimated_incidence())
    (HERE/"tensor-cartier-minors-grade.json").write_text(json.dumps(out,indent=1)+"\n")
    for k,g in results.items():
        print(k,g["scored"],g["totals"],g["new_gains"])
    print(out["large"]["counts"],out["dyadic_incidence"])

if __name__=="__main__":
    main()
