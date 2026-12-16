"""Literal prime-field multiplication jets from the elliptic addition law in t=-x/y."""
import hashlib
import json
from math import gcd
from pathlib import Path
from runpy import run_path
from time import process_time
from flint import nmod_poly


HERE=Path(__file__).resolve().parent
BASE=run_path(str(HERE/'bielliptic-prescribed-row.py'))


def local_jet(p,q):
    n=p*q
    h=(n-1)//4+1
    z=nmod_poly([0,1],p); one=nmod_poly([1],p); half=(p+1)//2
    def mul(a,b): return a.mul_low(b,h)
    def div(a,b):
        assert b[0]!=0
        return mul(a,b.inverse_series_trunc(h))

    # X=t²x=(1+sqrt(1+4z))/2, Y=t³y=-X for the canonical formal point.
    S=one; lim=1
    while lim<h:
        lim=min(h,2*lim)
        S=((S+(one+4*z).mul_low(S.inverse_series_trunc(lim),lim))*half).truncate(lim)
    x0=(one+S)*half
    P=(x0,-x0)

    def add(A,B):
        X,Y=A;U,V=B
        if (U-X)[0]:
            m=div(V-Y,U-X)
        else:
            # This includes an exact tangent and avoids division by a near-zero secant.
            m=div(mul(U,U)+mul(U,X)+mul(X,X)-z,V+Y)
        x=mul(m,m)-X-U
        return x,mul(m,X-x)-Y

    def mult(a,U):
        assert a>0 and a%p
        Q=U
        for b in bin(a)[3:]:
            Q=add(Q,Q)
            if b=='1':Q=add(Q,U)
        return Q

    Q=mult(q,P)
    X,Y=mult(p-1,Q);U,V=Q
    H=U-X;R=V-Y;HH=mul(H,H)
    S=mul(R,R)-mul(X+U,HH)
    T=div(mul(S,H),mul(R,S)-mul(mul(R,X),HH)+mul(Y,mul(H,HH)))
    # t([N]P)=t*T(z). Verify sparse powers *after* computing the complete jet.
    ans={4*j+1:int(k) for j,k in enumerate(T) if k}
    assert all(i%p==0 and i<=n for i in ans)
    return ans


def arc_value(p,q,jet,D,a,b):
    D,a,b=D%p,a%p,b%p
    def multiply(v,w):
        return ((v[0]*w[0]+D*v[1]*w[1])%p,(v[0]*w[1]+v[1]*w[0])%p)
    # Frobenius maps s to s*D^((p-1)/2), also when D=0 in the dual-number algebra.
    c=(a,b*pow(D,(p-1)//2,p)%p)
    # Horner substitution in V=U^p; multiply by V/(1-cV) by its coefficient recurrence.
    A=[(0,0)]*(q+1)
    for k in range(q,-1,-1):
        B=[(0,0)]*(q+1)
        prev=(0,0)
        for j in range(1,q+1):
            y=multiply(c,prev)
            prev=((A[j-1][0]+y[0])%p,(A[j-1][1]+y[1])%p)
            B[j]=prev
        B[0]=(jet.get(p*k,0),0)
        A=B
    return A[q]


def crt(a,p,b,q):
    return ((b-a)*pow(p,-1,q)%q)*p+a


def run():
    key=json.loads((HERE/'cm-formal-section-keys.json').read_text())
    results={}
    for name,pq in key.items():
        tic=process_time()
        p,q=pq;n=p*q
        j1,j2=local_jet(p,q),local_jet(q,p)
        arc_regs=[(0,0,0),(0,1,0)]+[tuple(BASE['uniform'](n,f'formal/arcs/{i}/{v}') for v in ('D','c0','c1')) for i in range(2)]
        warcs=[]
        for D,a,b in arc_regs:
            w1,w2=arc_value(p,q,j1,D,a,b),arc_value(q,p,j2,D,a,b)
            pair=[crt(x,p,y,q) for x,y in zip(w1,w2)]
            warcs.append(dict(D=D,c0=a,c1=b,native={str(p):w1,str(q):w2},real=pair[0],imag=pair[1],
                              factor=gcd(n,*pair)))
        first=min(set(j1)|set(j2),default=None)
        leading=None if first is None else crt(j1.get(first,0),p,j2.get(first,0),q)
        results[name]=dict(n=n,jets={str(p):j1,str(q):j2},arcs=warcs,first=first,leading=leading,
                           leading_gcd=None if leading is None else gcd(leading,n),cpu=process_time()-tic)
    result=HERE/'cm-formal-section-independent-grade.json'
    result.write_text(json.dumps(results,indent=1)+'\n')
    print(len(results),sum(v['cpu'] for v in results.values()),hashlib.sha256(result.read_bytes()).hexdigest())


if __name__=='__main__':
    run()

