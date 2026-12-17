"""Independent scalar local arithmetic and a full Gray-code enumeration on controls only."""
from fractions import Fraction
from hashlib import sha256
from math import gcd, prod
from pathlib import Path
from time import process_time
import json
from flint import fmpz
from run_tensor import HERE,SMOOTH,ordinary,raw_origin


def multiply(w,z,r,D):
    a,b=w;c,d=z
    return (a*c+b*d*D)%r,(a*d+b*c)%r


def power(w,k,r,D):
    res=(1,0)
    while k:
        if k%2:
            res=multiply(res,w,r,D)
        k//=2
        if k:
            w=multiply(w,w,r,D)
    return res


def order(w,upper,r,D):
    assert power(w,upper,r,D)==(1,0)
    e=upper
    for f,m in fmpz(upper).factor():
        for _ in range(m):
            if power(w,e//int(f),r,D)!=(1,0):
                break
            e//=int(f)
    return e


def enumerate_local(z,p,D):
    # Canonical first sign is +; traverse the remaining signs in Gray order.
    v=(1,0)
    for w in z:
        v=multiply(v,w,p,D)
    v2=[multiply(w,w,p,D) for w in z]
    g=0
    answer=bytearray([v==(1,0)])
    for i in range(1,1<<(len(z)-1)):
        low=i&-i
        g^=low
        coord=low.bit_length()
        a,b=v2[coord]
        v=multiply(v,(a,-b if g&low else b),p,D)
        answer.append(v==(1,0))
    return answer


def small_orders(d,B):
    fs=fmpz(d).factor()
    divs=[(1,1)]
    for ell,v in fs:
        ell=int(ell)
        old=divs;divs=old[:]
        for j in range(1,v+1):
            dj=ell**j
            divs.extend((a*dj,b*(dj-dj//ell)) for a,b in old)
    return Fraction(sum(phi for e,phi in divs if e<=B),d)


def cheb(m,u):
    return m*u/(1+(m-1)*u)


def grade(row,p,q):
    start=process_time()
    n=p*q
    assert int(row['n'])==n and fmpz(p).is_prime() and fmpz(q).is_prime()
    h=row['h'];B=(1<<h)-1;D=row['D'];E=SMOOTH*(n*n-1)<<(n.bit_length()+1)
    z0=[]; es=[];ds=[];sequences=[[],[]]
    for r in (p,q):
        chi=int(fmpz(D).jacobi(r))
        d=(r-chi)//gcd(r-chi,E)
        ds.append(d)
        wr=[]
        for i in range(h):
            w,_=raw_origin(n,D,i,[],[])
            wr.append(power(w,E,r,D))
        first=tuple(int(s,16)%r for s in row['first_retained'])
        assert first==wr[0]
        es.append(order(first,d,r,D))
        same=[wr[0]]
        for i in range(1,h):
            same.append(multiply(same[-1],same[-1],r,D))
        sequences[0].append(enumerate_local(wr,r,D))
        sequences[1].append(enumerate_local(same,r,D))
    assert gcd(*ds)==1
    counts={}
    for key,(lp,lq) in zip(('independent','one_origin'),sequences):
        both=sum(x&y for x,y in zip(lp,lq));proper=sum(lp)+sum(lq)-2*both
        assert bool(row[key]['hit'])==(proper>0)
        if row[key]['hit']:
            assert row[key]['hit']['factor'] in (p,q)
        counts[key]=dict(p=sum(lp),q=sum(lq),both=both,proper=proper)
    assert (min(es)<=B and tuple(es)!=(1,1))==(counts['one_origin']['proper']>0)
    dp,dq=ds
    u=Fraction(1,dp)+Fraction(1,dq)-Fraction(2,dp*dq)
    m=1<<(h-2)
    prob=cheb(2*m,u)
    s,t=(small_orders(d,B) for d in ds)
    both_large=(1-s)*(1-t)
    control=1-both_large-Fraction(1,dp*dq)
    joint=1-Fraction(1,dp*dq)*(1-cheb(m,u))
    if both_large:
        joint-=both_large*(1-cheb(m,2*u-Fraction(2,dp*dq)))
    return dict(label=row['label'],p=str(p),q=str(q),native_residual_sizes=ds,
                first_native_orders=es,classes=counts,
                ideal_independent_lower=float(prob),ideal_control_exact=float(control),
                ideal_joint_lower=float(joint),grade_cpu=process_time()-start)


if __name__=='__main__':
    rows=[json.loads(z) for z in (HERE/'controls.jsonl').read_text().splitlines()]
    assert len(rows)==18
    result=[]
    for row in rows:
        label=row['label']
        if label=='near': p,q=1000003,1000033
        elif label=='ratio': p,q=1000003,7000003
        else:
            j=int(label.split('-')[1]);p,q=ordinary(j,0),ordinary(j,1)
        result.append(grade(row,p,q))
    (HERE/'controls-grading.json').write_text(json.dumps(result,indent=2)+'\n')
