#!/usr/bin/env python3
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import gcd
from random import Random
import json
from contractor import Feature,centered,short_roots,certify,hard_tv_bound,parameters,baseline,supply


def roots(n):return [w for w in range(n) if w*w%n==1 and w not in (1,n-1)]
def serial(q):return [q.numerator,q.denominator]
def tv(a,b):return sum(abs(a.get(k,0)-b.get(k,0)) for k in set(a)|set(b))/2


def laws(n,t0,d,H,features,w,window=None):
    native=Counter();public=Counter()
    for j in range(H):
        t=(t0+d*j)%n
        v=tuple(f.label(n,t,w*t%n) for f in features)
        if window is not None:v+=(int(window[0]<=j<window[1]),)
        native[v]+=1
        for z in range(n):
            v=tuple(f.label(n,t,z) for f in features)
            if window is not None:v+=(int(window[0]<=j<window[1]),)
            public[v]+=1
    return {k:F(v,H) for k,v in native.items()},{k:F(v,H*n) for k,v in public.items()}


def main():
    rng=Random(202612131623)
    audit_counts={'lists':0,'lll_lists':0,'roots':0,'max_dimension':0}
    def audit(n,a,c,lo,hi,got,cert):
        want=[y for y in range(lo,hi+1) if ((y-a)**2-c*c)%n==0]
        assert got==want
        if cert['dimension']:
            assert 0<cert['l1']<n**cert['multiplicity']
            audit_counts['lll_lists']+=1
        audit_counts['lists']+=1;audit_counts['roots']+=len(got)
        audit_counts['max_dimension']=max(audit_counts['max_dimension'],cert['dimension'])
    for n in [35,45,63,75,77,105,225,315,385]:
        for a,c in [(0,1),(3,2),(n-2,4)]:
            for lo in range(-n//2,n//2+1,7):
                hi=min(n//2,lo+6)
                got,cert=short_roots(n,a,c,lo,hi);audit(n,a,c,lo,hi,got,cert)
    n=1009*1013
    e=1009*pow(1009,-1,1013)%n;w=(2*e-1)%n;y=centered(w,n)
    got,cert=short_roots(n,0,1,y-7,y+7);audit(n,0,1,y-7,y+7,got,cert)
    assert y in got and cert['dimension']>0
    cases=[];clear_root_grades=0;parity_checks=0
    for n in [35,45,63,75,77,105,225]:
        inv2=pow(2,-1,n)
        menus=[(2,1,n,[Feature(0,inv2,0,0,(n+1)//2),Feature(0,1,0,0,(n+1)//2)],None),
               (3,2,n,[Feature(1,1,1,2,n//3)],None),
               (1,-2,2*n,[Feature(1,1,0,0,n//2)],(n//3,4*n//3)),
               (0,1,1,[Feature(0,1,0,0,n//2)],None)]
        for t0,d,H,features,window in menus:
            result=certify(n,t0,d,H,features,1,F(1,4),window,audit)
            entry={'n':n,'H':H,'window':window,'result':result,'native_tvs':[]}
            for w in roots(n):
                true,public=laws(n,t0,d,H,features,w,window)
                error=tv(true,public)
                entry['native_tvs'].append([w,serial(error)])
                if result.get('clear'):
                    for h in product(range(-1,2),repeat=len(features)):
                        A=sum(k*f.a for k,f in zip(h,features))%n
                        C=sum(k*f.b for k,f in zip(h,features))%n
                        if C==0:continue
                        assert gcd(C,n)==1
                        yy=centered(d*(A+C*w),n)
                        if result['period_shortcut']:assert yy!=0
                        else:
                            assert abs(yy)>result['Y']
                            assert F(n,2*H*abs(yy))<=F(1,4)
                        clear_root_grades+=1
                    bound=hard_tv_bound(n,len(features),1,F(1,8),F(1,4),window is not None)
                    assert error<=bound
            if 'factor' in result:assert 1<result['factor']<n and n%result['factor']==0
            cases.append(entry)
        for x in range(n):
            assert int(x%2==0)==int((inv2*x)%n<=(n-1)//2);parity_checks+=1
    # Actual positive clear certificate at a public 27-bit modulus, no native input.
    p,q=10007,10009;n=p*q;inv2=pow(2,-1,n)
    features=[Feature(inv2,inv2,0,0,(n+1)//2)]
    eta=F(1,10**7);D=1000;delta=F(3,100)
    large=certify(n,17,3,n,features,D,eta,None,audit)
    assert large.get('clear') and large['Y']==0
    bound=hard_tv_bound(n,1,D,delta,eta)
    assert bound<F(1,2)
    e=p*pow(p,-1,q)%n;w=(2*e-1)%n
    grades=[]
    for w in [w,(-w)%n]:
        image=n//gcd(inv2*(1+w),n)
        actual=F(image+1,2*image);base=F(n+1,2*n)
        assert abs(actual-base)<=bound
        grades.append({'w_reference':w,'image_size':image,'actual':serial(actual),'baseline':serial(base)})
    outputs=[baseline(n,17,3,n,features,rng) for _ in range(128)]
    # Conservative production parameters, checked for all stated r/epsilon regimes.
    parameter_grades=[]
    for r in range(1,5):
        for epsilon in [F(1,2),F(1,4),F(1,8)]:
            DD,dd,ee=parameters(r,epsilon);nn=8*DD+9
            bb=hard_tv_bound(nn,r,DD,dd,ee,True)
            assert bb<=epsilon
            parameter_grades.append({'r':r,'epsilon':serial(epsilon),'D':DD,'bound':serial(bb)})
    wrapper=[]
    for n in [35,45,77,105]:
        f=[Feature(0,pow(2,-1,n),0,0,(n+1)//2)]
        out=supply(n,0,1,n,f,F(1,2),rng)
        assert 1<out['factor']<n and n%out['factor']==0;wrapper.append(out)
    # Two adaptive steps of one persistent root; a fresh full-period dither each time.
    n=77;inv2=pow(2,-1,n);conditional={};joint_actual=Counter();joint_base=Counter()
    for w in roots(n):
        first=Feature(inv2,inv2,0,0,(n+1)//2)
        p1,b1=laws(n,0,1,n,[first],w)
        for label1,prob1 in p1.items():
            v=label1[0];second=Feature(inv2*(1+v),inv2,3*v,0,(n+1)//2)
            p2,b2=laws(n,2*v,1,n,[second],w)
            conditional[(w,v)]=tv(p2,b2)
            for label2,prob2 in p2.items():joint_actual[(v,label2[0])]+=prob1*prob2/F(len(roots(n)))
        for label1,prob1 in b1.items():
            v=label1[0];second=Feature(inv2*(1+v),inv2,3*v,0,(n+1)//2)
            _,b2=laws(n,2*v,1,n,[second],w)
            for label2,prob2 in b2.items():joint_base[(v,label2[0])]+=prob1*prob2/F(len(roots(n)))
    first_error=max(tv(*laws(n,0,1,n,[Feature(inv2,inv2,0,0,(n+1)//2)],w)) for w in roots(n))
    transcript_error=tv(joint_actual,joint_base)
    assert transcript_error<=first_error+max(conditional.values())
    print(json.dumps({'protocol':'registered dithered mixed-root intervals','root_audit':audit_counts,
                      'cases':cases,'cleared_native_frequency_grades':clear_root_grades,
                      'parity_identity_checks':parity_checks,
                      'large_clear':{'n':p*q,'certificate':large,'tv_bound':serial(bound),'grades':grades,
                                     'draw_digest':sha256(json.dumps(outputs).encode()).hexdigest()},
                      'production_parameter_checks':parameter_grades,'small_wrapper_exits':wrapper,
                      'adaptive':{'tv':serial(transcript_error),'hybrid_bound':serial(first_error+max(conditional.values()))},
                      'limitations':['The large clear run uses explicit lower-cutoff certificate parameters, not the conservative epsilon wrapper.',
                                     'No output exposes numerical j,t,z or a native root.',
                                     'Finite exact tests do not replace the stated Fejer boundary proof.']},sort_keys=True,indent=2))


if __name__=='__main__':main()
