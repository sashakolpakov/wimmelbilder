from collections import Counter
from fractions import Fraction as Q
from math import lcm, pi, sin
import json


def direct(n, q):
    l1, l3 = n-q, n-3*q
    den = lcm(l1, l3)
    cells = sorted(set(range(0,den+1,den//l1)) | set(range(0,den+1,den//l3)))
    return {(q+l1*a//den,3*q+l3*a//den): Q(b-a,den) for a,b in zip(cells,cells[1:])}


def structured(p,q):
    s=(p-1)//2
    noise=Counter(i-b for i in range(s-1) for b in range(s))
    out={}
    for w, ct in noise.items():
        left=int(w>=0)
        for d in range(left,left+2*q):
            x=p*q+w-s*d
            out[x,x+d]=Q(ct,s*(s-1)*2*q)
    return out


def main():
    records=[]
    cnt=Counter()
    for p in [5,7,11,13,17]:
        for q in [p,p*p,101]:
            real=direct(p*q,q)
            assert real==structured(p,q)
            cnt["native_tables"]+=1
            cnt["integer_pairs"]+=len(real)
            s=(p-1)//2
            for m in sorted({2,3,4,5,7,8,p-1,p,p+1}):
                table=Counter()
                for (x,y),mass in real.items():
                    table[x%m,y%m]+=mass
                e=Q(m*m,s*(s-1))
                bound=e+(1+e)*Q(m,2*q)
                tv=Q()
                for x in range(m):
                    for y in range(m):
                        deviation=abs(m*m*table[x,y]-1)
                        assert deviation<=bound
                        tv+=Q(deviation,2*m*m)
                        cnt["modular_cells"]+=1
                if m==p:
                    records.append([p,q,str(tv),round(float(tv),6)])
    peaks=[[p,(sin(pi*((p-1)//2-1)/p)*sin(pi*((p-1)//2)/p)/
              (((p-1)//2-1)*((p-1)//2)*sin(pi/p)**2))] for p in (101,1009)]
    print(json.dumps({"counts":cnt,"critical_tv":records,"critical_harmonics_float":peaks,
                      "limit":4/pi**2},indent=2,sort_keys=True))


if __name__=='__main__':
    main()
