from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import ceil,floor,gcd,isqrt
import json
from pathlib import Path
from check import active, certified_near, crossing, front, iroot, native_divs, start_square


def actual_packet(n,D,ds,native,j,G):
    L=n.bit_length()
    S=Q(n,D)
    h=floor(S/G)
    c=Q(8,25)*Q(5,6)**j
    lo,hi=ceil(c*S),floor(c*S*Q(101,100))
    start=lo+((lo+hi)//2-lo)//h*h
    end=min(hi,start+h-1)
    ell=certified_near((start+end)//2)
    ell2=certified_near(ell+ceil(Q(2*h,L**3)))
    assert start<=ell<ell2<=end and (ell2-ell)*L**3>=h
    assert gcd(ell*ell2,n*D)==1
    v1,e,d,s=active(n,D,ds,native,ell)
    v2,e2,d2,s2=active(n,D,ds,native,ell2)
    assert (e,d,s)==(e2,d2,s2) and e>1 and n*D//e<n and e*ell2<n
    return dict(j=j,x1=ell/S,x2=ell2/S,height1=v1,height2=v2,e=e,d=d,s=s)


def norm(pair,z):
    return sum((abs(z-r['x1'])+abs(z-r['x2']))/(r['x2']-r['x1']) for r in pair)


def trial(pair,n,D,z,way,mode,out):
    a,b=pair
    slope=Q(n,D)*(a['e']-b['e'])
    E=iroot(n**3,4)
    delta=E*max(norm(pair,0),norm(pair,1))/abs(slope)
    low,high=Q(0),Q(1)
    upper=n.bit_length()+2 if mode=='full' else 128
    for _ in range(upper):
        if mode=='full' and high-low<=delta:
            break
        mid=(low+high)/2
        v=slope*(mid-z)
        if abs(v)<=E*norm(pair,mid):
            right=way>0
            out['margin_decisions']+=1
            out['nonphysical_permitted']+=int(right!=(mid>z))
        else:
            right=(v*slope>0)
            out['strict_decisions']+=1
        if right:
            high=mid
        else:
            low=mid
    left,right=low-delta,high+delta
    assert 0<left<=z<=right<1
    if mode=='full':
        assert right-left<=3*delta
    return left,right


def run():
    saved=json.loads((Path(__file__).parent/'results.json').read_text())
    cases=[]
    for index,original in enumerate(saved['cases']):
        n=original['n'];low=index==0;L=n.bit_length()
        G=L**5 if low else iroot(n,1000)+1
        D,ds,_=front(n,low)
        ns=native_divs(original['native_factors'])
        rows=[actual_packet(n,D,ds,ns,j,G) for j in (range(63) if low else (0,3))]
        count=Counter()
        for p in combinations(rows,2):
            a,b=p
            z=crossing(a,b)
            assert z==Q(D**2,a['e']*b['e'])
            count['all_crossings']+=1
            if low and a['d']!=b['d']:
                continue
            count['useful_pairs']+=1
            g=(a['d'] if low else a['d']*b['d'])
            g0=gcd(g,n)
            assert (n if low else n*n)%g==0 and 1<g0<n
            k=Q(D**2,a['s']*b['s'])
            for mode in ('128','full'):
                for way in [-1,1]:
                    zl,zh=trial(p,n,D,z,way,mode,count)
                    if low:
                        A=start_square(k/zh)
                        B=isqrt((k/zl).numerator//(k/zl).denominator)
                    else:
                        A,B=ceil(k/zh),floor(k/zl)
                    assert A<=g<=B
                    count['verified_brackets']+=1
                    if A==B:
                        assert 1<gcd(A,n)<n
                        count['singleton_verified_gcds']+=1
        cases.append(dict(Omega=original['Omega'],input_bits=L,G=G,prime_pairs=len(rows),counts=dict(count)))
    print(json.dumps(cases,sort_keys=True,indent=2))
if __name__=='__main__':
    run()
