"""Additional checkable witnesses in the three fields with a nontrivial preliminary bound."""
import json
import math
from pathlib import Path
from sympy import primerange, sqrt_mod, kronecker_symbol
from success_bounds import E,examine,stripped_order
from original_verifier import canonical,compose,power,square_times

def enrich(row):
    D=row['D'];I=(1,D%2,(D%2-D)//4);B=2*abs(D).bit_length()+8
    m,two=row['m'],row['two_lower'];rows=[]
    for p in primerange(3,1000):
        if kronecker_symbol(D,p)!=1:continue
        z=int(sqrt_mod(D,p))
        if (z-D)%2:z+=p
        a,b,c=f=canonical(p,z,(z*z-D)//(4*p))
        h=square_times(f,B,D);passed=power(h,E,D,I)==I
        if not passed:
            rows.append(dict(p=int(p),form=f,passed=False));continue
        order=stripped_order(h,D);u=power(f,E,D,I);height=0
        while u!=I:
            u=compose(u,u,D);height+=1
            assert height<=B
        m=math.lcm(m,order);two=max(two,2**(row['genus_rank']+max(0,height-1)))
        cap=row['norm_upper']//(m*two)
        bound=max((m*d)//math.gcd(m*d,E) for d in range(1,cap+1,2))
        rows.append(dict(p=int(p),form=f,passed=True,key=h,order=order,height=height,
                         lcm=m,two_lower=two,index_cap=cap,upper_image=bound))
        if bound==1 or len(rows)>=24:break
    return dict(index=row['index'],ell=row['helper'],D=D,witnesses=rows)


if __name__=='__main__':
    base=Path(__file__).resolve().parent
    records=json.loads((base/'bounds.json').read_bytes())
    print(json.dumps([enrich(r) for r in records if r['exact_upper_on_image']>1],indent=2))
