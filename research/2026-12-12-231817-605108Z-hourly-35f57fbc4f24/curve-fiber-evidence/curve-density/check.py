from hashlib import sha256
from math import gcd,lcm
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
PIN='9afb26e7a7a500fb0f5befe5c3580a14f099570fb51ff8f6579c1499660074d5'


def evaluate(coeff,x):
    out=0
    for c in reversed(coeff):out=out*x+c
    return out


def product(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):out[i+j]+=x*y
    return out


def bezout(coeffs,multipliers):
    out=[0]*max(len(a)+len(b)-1 for a,b in zip(coeffs,multipliers))
    for a,b in zip(coeffs,multipliers):
        for i,x in enumerate(product(a,b)):out[i]+=x
    while len(out)>1 and not out[-1]:out.pop()
    return out


def main():
    assert sha256((ROOT/'protocol.md').read_bytes()).hexdigest()==PIN
    # Resultant coefficients are polynomials in Z, in increasing X degree.
    families=[
      ('line',lambda x,y:y-x,0,1,[(0,-1),(1,)],[(0,),(1,)],1),
      ('square_graph',lambda x,y:y-x*x,0,1,[(0,-1),(0,),(1,)],[(0,),(0,),(1,)],1),
      ('double_cover',lambda x,y:y*y-x,0,2,[(0,0,1),(-1,)],[(0,),(-1,)],1),
      ('hyperbola',lambda x,y:y*y-x*x-1,1,2,[(-1,0,1),(0,2)],[(-2,),(0,1)],2),
      ('elliptic',lambda x,y:y*y-x*x*x-x-1,0,2,[(-1,0,1),(-1,),(0,),(-1,)],[(0,),(0,),(0,),(-1,)],1),
      ('slope_twelve',lambda x,y:y-12*x,0,1,[(0,-1),(12,)],[(0,),(1,)],12)]
    results=[];grid_checks=0;pair_checks=0;empty=0
    for name,F,shift,ydegree,coeffs,multipliers,C in families:
        assert bezout(coeffs,multipliers)==[C]
        D=len(coeffs)-1
        for x in range(-5,6):
            for z in range(-5,6):
                R=evaluate([evaluate(c,z) for c in coeffs],x)
                assert R==(-1)**ydegree*F(x,z+shift*x)
                grid_checks+=1
        cases=[]
        for r in (3,5,7,11,13,17,19,23,29,31):
            for M in (r-1,r+1):
                counts=[]
                for b in range(M):
                    xs=set()
                    for x in range(M):
                        for y in range(M):
                            pair_checks+=1
                            if F(x,y)%M==0 and (y-shift*x-b)%M==0:xs.add(x)
                    rr={x for x in range(M) if evaluate([evaluate(c,b) for c in coeffs],x)%M==0}
                    assert xs==rr
                    if xs:
                        B=(2*D*M)//len(xs)
                        completion=lcm(*range(1,B+1))**D
                        assert C*completion%M==0
                    else:
                        B=None;empty+=1
                    counts.append({'b':b,'X_count':len(xs),'B':B})
                cases.append({'r':r,'M':M,'counts':counts})
        results.append({'name':name,'degree_X':D,'integer_Bezout_constant':C,'cases':cases})
    # Deliberately invalid premises, kept as exact countercontrols.
    badM=100  # Also a native r-1 order, at the prime r=101.
    assert all((x*x-x*x)%badM==0 for x in range(badM))
    countercontrols={
      'common_Z_factor':{'M':badM,'F':'Y^2-X^2','H':'Y-X','b':0,'X_count':badM,'resultant':'Z*(Z+2X)','gcd_coefficients':'Z'},
      'concentrated_X':{'M':badM,'F':'Y-X','H':'Y','b':0,'mass_at_X0':1,'Bezout_constant':1},
      'varying_b':{'M':badM,'F':'Y-X','H':'Y','b':'X','X_count':badM,'Bezout_constant':1},
      'integer_Bezout_needed':{'M':12,'F':'Y-12X','H':'Y','b':0,'X_count':12,'Bezout_constant':12}}
    assert sum(1 for x in range(12) if 12*x%12==0)==12
    powers=[]
    for ell in (2,3,5):
        for e in range(1,6):
            M=ell**e;Q=ell**((e+1)//2)
            counts=[0]*M;classes=[set() for _ in range(M)]
            for x in range(M):
                b=x*x%M;counts[b]+=1;classes[b].add(x%Q)
            assert all(len(c)<=2 for c in classes)
            powers.append({'ell':ell,'exponent':e,'M':M,'b0_roots':counts[0],
                           'max_roots':max(counts),'max_projected_classes':max(map(len,classes))})
    print(json.dumps({'protocol_sha256':PIN,'families':results,'integer_resultant_grid_checks':grid_checks,
                      'literal_XY_checks':pair_checks,'empty_fixed_b_events':empty,
                      'countercontrols':countercontrols,'square_prime_powers':powers,
                      'all_assertions_passed':True,
                      'scope':'Exact finite eliminant/density checks; no claim of acquiring a native fixed-level fiber.'},sort_keys=True,indent=2))


if __name__=='__main__':main()
