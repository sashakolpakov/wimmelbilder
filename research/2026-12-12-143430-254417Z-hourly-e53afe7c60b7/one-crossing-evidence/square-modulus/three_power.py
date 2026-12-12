from collections import Counter
from fractions import Fraction as Q
from math import ceil,floor,gcd
import json
from pathlib import Path
from check import active,certified_near,crossing,iroot,native_divs
from full_width import trial


def run_case(original):
    n=original['n']
    L=n.bit_length()
    D=1
    ds=[1]
    while D**7<n:
        D*=3
        ds.append(D)
    assert (D//3)**7<n<=D**7
    S=Q(n,D)
    G=iroot(n,1000)+1
    h=floor(S/G)
    ns=native_divs(original['native_factors'])
    rows=[]
    p=native=original['native_factors'][0][0]
    for j,(lower,upper) in enumerate(((Q(1,64),Q(17,1024)),(Q(23,128),Q(3,16)))):
        lo=ceil(S*lower); hi=floor(S*upper)
        start=lo+((lo+hi)//2-lo)//h*h
        end=min(hi,start+h-1)
        ell=certified_near((start+end)//2)
        ell2=certified_near(ell+ceil(Q(2*h,L**3)))
        assert gcd(ell*ell2,n*D)==1 and start<=ell<ell2<=end and (ell2-ell)*L**3>=h
        f,e,d,s=active(n,D,ds,ns,ell)
        f2,e2,d2,s2=active(n,D,ds,ns,ell2)
        assert (e,d,s)==(e2,d2,s2)
        assert 1<d<n and n*D//e<n and e*ell2<n
        rows.append(dict(j=j,x1=ell/S,x2=ell2/S,height1=f,height2=f2,e=e,d=d,s=s))
    a,b=rows
    assert a['e']>b['e']
    z=crossing(a,b)
    g=a['d']*b['d']
    assert z==Q(D**2,a['e']*b['e']) and 1<g<n and n*n%g==0
    k=Q(D**2,a['s']*b['s'])
    tabs=Counter()
    widths=[]
    for mode in ('128','full'):
        for way in (-1,1):
            zl,zh=trial(rows,n,D,z,way,mode,tabs)
            lo,hi=ceil(k/zh),floor(k/zl)
            assert lo<=g<=hi
            widths.append(hi-lo+1)
            if lo==hi:
                assert 1<gcd(lo,n)<n
    return dict(n=n,power=len(ds)-1,G=G,root=g,gcd=gcd(n,g),square_only=n%g!=0,
                integer_widths=widths,signs=dict(tabs))
if __name__=='__main__':
    data=json.loads((Path(__file__).parent/'results.json').read_text())
    print(json.dumps([run_case(x) for x in data['cases'][1:]],indent=2,sort_keys=True))
