"""Registered independent finite spectra and deterministic boundary and prefix controls."""
from collections import Counter
from math import gcd
import json
from flint import fmpq as Q, fmpz
from tagged import degree, axis_energy, tagged_band, directed_global, recover_prefix


def first_tag(n):
    delta=2
    while fmpz(delta).jacobi(n)!=-1: delta+=1
    return delta


def inside(intervals,h):
    return any(a<=h<b for a,b in intervals)


def nano(x):
    return int((10**9*x).floor())


def run():
    p,q=10007,10009
    assert fmpz(p).is_prime() and fmpz(q).is_prime()
    stats=Counter()
    rows=[]
    prefixes=[]
    for a,b in [(1,1),(2,3),(3,2)]:
        d,e=p**a,q**b
        n=d*e
        delta=first_tag(n)
        # d is the active component of the positively tagged axis.
        if fmpz(delta).jacobi(e)<0:d,e=e,d
        assert fmpz(delta).jacobi(e)==1 and fmpz(delta).jacobi(d)==-1
        E=e*pow(e,-1,d); F=d*pow(d,-1,e)
        hplus=2*E%n
        roots={0,2,hplus,2*F%n}
        selected=[v for v in roots if v*(v-2)%n==0 and 1<gcd(v,n)<n
                  and fmpz(delta).jacobi(gcd(v,n))==1]
        assert selected==[hplus]
        public=[("empty",[]),("full",[(0,n)]),("half",[(0,n//2)]),
                ("two",[(0,n//9),(3*n//8,5*n//8)]),
                ("three",[(1,5),(n//4,n//4+11),(n-7,n)])]
        planted=[("at_selected",[(0,hplus)]),("after_selected",[(0,hplus+1)])]
        for B in (4,12,24,48):
            m,remainder=degree(B)
            w,C,err=axis_energy(B)
            assert err<=Q(1,2**B)
            assert min(p,q)>4*m
            scalar=directed_global(n,delta,B)
            assert scalar=={"mass":w[1],"error":err}
            stats["directed_singleton_grades"]+=1
            axes=[]
            for j in range(-m,m+1):
                if not j: continue
                h=2*j*E%n
                g=2*j*F%n
                assert (h-(-g))%n==2*j%n
                assert gcd(n,h)==e and gcd(n,g)==d
                axes.append((j,h,g,w[abs(j)]))
                stats["paired_native_indices"]+=1
            assert sum(t[3] for t in axes)==C
            panels={}
            for name,iv in public+planted:
                plus=sum((w0 for j,h,g,w0 in axes if inside(iv,h)),Q(0))
                minus=sum((w0 for j,h,g,w0 in axes if inside(iv,g)),Q(0))
                result=tagged_band(n,delta,B,iv)
                ans={"strict_proxy_asymmetry":plus!=minus}
                if "factor" in result:
                    G=result["factor"]
                    assert 1<G<n and n%G==0
                    ans.update(factor=G,stage=result["stage"])
                    stats["planted_splits" if name.startswith(('at_','after_')) else "public_splits"]+=1
                else:
                    assert plus==minus and plus+C-minus==result["mass"]
                    assert result["contrast"]==0
                    stats["public_clearances"]+=1
                if name=="half":
                    diff=lambda j:int(inside(iv,2*j*E%n))-int(inside(iv,2*j*F%n))
                    assert diff(1)==-diff(-1) and abs(diff(1))==1
                    ans["directed_j1_contrast"]=diff(1)
                panels[name]=ans
            if B==24:
                e_read=Q(1,10**7)
                used=[]
                def supplied(cut):
                    used.append(cut)
                    return (w[1] if hplus<cut else 0)+(e_read if cut%2 else -e_read)/4
                assert err+e_read/4 < e_read
                assert supplied(hplus)<Q(1,2000000)<supplied(hplus+1)
                loc,fac=recover_prefix(n,supplied)
                assert loc==hplus and fac==e
                prefixes.append(dict(n=n,address=loc,factor=fac,oracle_calls_excluding_endpoints=len(used)-2))
            rows.append(dict(n=n,delta=delta,bits=B,M=m,CM_floor_nano=nano(C),
                             singleton_floor_nano=nano(w[1]),abs_error_bound=str(err),masks=panels))
    n=(p*q)**2
    assert all(fmpz(delta).jacobi(n) in (0,1) for delta in range(1,257))
    stats["square_input_checked_tags"]=256
    print(json.dumps(dict(rows=rows,counts=dict(stats),conditional_prefix_decodes=prefixes),
                     indent=2,sort_keys=True))


if __name__=="__main__":run()
