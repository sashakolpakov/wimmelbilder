"""Input-only relative two-isogeny Miller sections and equal-section Cayley comparator."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from math import gcd,lcm
from pathlib import Path
from runpy import run_path
from time import process_time,monotonic
import json

from flint import fmpz,fmpz_mod_poly_ctx


HERE=Path(__file__).resolve().parent
BASE=run_path(str(HERE/"miller-linked-isogeny.py"))
BENCH=BASE["bench"]
S=lcm(*range(1,65))
ONE=(1,0)


class Algebra:
    def __init__(self,n,D,found):
        self.n=n
        self.D=D
        self.found=found
        self.ring=fmpz_mod_poly_ctx(n)
        self.modulus=self.ring([-D,0,1])

    def add(self,x,y):
        return (x[0]+y[0])%self.n,(x[1]+y[1])%self.n

    def sub(self,x,y):
        return (x[0]-y[0])%self.n,(x[1]-y[1])%self.n

    def scale(self,k,x):
        return k*x[0]%self.n,k*x[1]%self.n

    def mul(self,x,y):
        a,b=x
        c,d=y
        n=self.n
        bd=b*d%n
        return (a*c+self.D*bd)%n,(a*d+b*c)%n

    def conj(self,x):
        return x[0],-x[1]%self.n

    def norm(self,x):
        return (x[0]*x[0]-self.D*(x[1]*x[1]%self.n))%self.n

    def inv(self,x,label):
        norm=self.norm(x)
        BENCH.require_unit(norm,self.n,self.found,label)
        return self.scale(pow(norm,-1,self.n),self.conj(x))

    def power(self,x,k):
        z=self.ring(list(x)).pow_mod(k,self.modulus)
        return int(z[0]),int(z[1])


def state_at_point(P,s,alpha,beta,A):
    x,y=P
    X=A.sub((x,0),s)
    inv=A.inv(X,"quotient argument")
    xnew=A.add(A.add(X,alpha),A.mul(beta,inv))
    ynew=A.scale(y,A.sub(ONE,A.mul(beta,A.mul(inv,inv))))
    return xnew,ynew


def miller(P,Q,a,b,A):
    x,y=P
    X,Y=Q
    f=ONE
    for h in range(11):
        deriv=A.add(A.add(A.scale(3,A.mul(x,x)),A.scale(2,A.mul(a,x))),b)
        slope=A.mul(deriv,A.inv(A.scale(2,y),"Miller doubling norm"))
        xx=A.sub(A.sub(A.mul(slope,slope),a),A.scale(2,x))
        yy=A.sub(A.mul(slope,A.sub(x,xx)),y)
        line=A.sub(A.sub(Y,y),A.mul(slope,A.sub(X,x)))
        vertical=A.sub(X,xx)
        BENCH.require_unit(A.norm(line),A.n,A.found,"Miller tangent norm")
        ratio=A.mul(line,A.inv(vertical,"Miller vertical norm"))
        f=A.mul(A.mul(f,f),ratio)
        if h==0:
            first_inv=A.inv(f,"Miller normalization")
        x,y=xx,yy
    return A.mul(f,A.power(first_inv,2047))


def make_bank(n):
    found=[]
    for attempt in range(128):
        u,v,a=(BENCH.draw(n,"miller-relative-24-v1",attempt,k) for k in range(3))
        try:
            BENCH.require_unit(u,n,found,"base abscissa")
            b=(v*v*pow(u,-1,n)-u*u-a*u)%n
            D=(a*a-4*b)%n
            BENCH.require_unit(b*D,n,found,"base curve discriminant")
            if fmpz(D).jacobi(n)!=-1:
                continue
            A=Algebra(n,D,found)
            half=(n+1)//2
            s=(-a*half%n,half)
            alpha=A.add(A.scale(3,s),(a,0))
            beta=A.add(A.mul(s,A.add(A.scale(3,s),(2*a,0))),(b,0))
            ac=A.scale(-2,alpha)
            bc=A.sub(A.mul(alpha,alpha),A.scale(4,beta))
            curve=(a,b)
            pts=BASE["multiples"]((u,v),curve,n,found)
            for k in range(82,118):
                x,y=pts[k-1]
                BENCH.require_unit(u-x,n,found,"shared point continuation")
                slope=(v-y)*pow(u-x,-1,n)%n
                xx=(slope*slope-a-u-x)%n
                pts[k]=xx,(slope*(u-xx)-v)%n
            curves=[]
            for i in range(1,25):
                P=state_at_point(pts[i],s,alpha,beta,A)
                Q=state_at_point(pts[69+2*i],s,alpha,beta,A)
                f=miller(P,Q,ac,bc,A)
                value=A.mul(f,A.inv(A.conj(f),"relative norm denominator"))
                assert A.norm(value)==1
                curves.append(value)
            return A,attempt,curves,found
        except BENCH.BadChart:
            continue
    raise ArithmeticError("relative chart attempt cap")


def cayley(A):
    vals=[]
    for i in range(24):
        for k in range(128):
            t=BENCH.draw(A.n,"miller-cayley-24-v1",i,k)
            try:
                v=A.mul((t,1),A.inv((t,-1),"Cayley denominator"))
                assert A.norm(v)==1
                vals.append(v)
                break
            except BENCH.BadChart:
                continue
        else:
            raise ArithmeticError("Cayley chart attempt cap")
    return vals


def half_table(vals,A):
    active=[(ONE,0)]
    for i,v in enumerate(vals):
        options=[(v,1<<i)] if i==0 else [(v,1<<i),(A.conj(v),0)]
        active=[(A.mul(a,b),mask|bit) for a,mask in active for b,bit in options]
    result=defaultdict(list)
    for (x,y),mask in active:
        result[x].append((y,mask))
    return result


def search(vals,A):
    left,right=half_table(vals[:12],A),half_table(vals[12:],A)
    keys=list(right)
    common=left.keys()&right.keys()
    report=dict(masks=2**23,left_half_traces=len(left),right_half_traces=len(right),
                full_trace_intersections=len(common),factor=None)
    for x in common:
        for y,ml in left[x]:
            for z,mr in right[x]:
                for sign in (1,-1):
                    g=gcd(y-sign*z,A.n)
                    if 1<g<A.n:
                        report.update(factor=str(g),hit="opposite component directions",hit_half_masks=[ml,mr])
                        return report
    polynomials=[A.ring([-x,1]) for x in left]
    while len(polynomials)>1:
        nxt=[a*b for a,b in zip(polynomials[::2],polynomials[1::2])]
        if len(polynomials)%2:
            nxt.append(polynomials[-1])
        polynomials=nxt
    f=polynomials[0]
    values=[int(v) for v in f.multipoint_evaluate(keys)]
    if common:
        idx=[j for j,x in enumerate(keys) if x in common]
        deriv=f.derivative().multipoint_evaluate([keys[j] for j in idx])
        for j,d in zip(idx,deriv):
            values[j]=int(d)
    remainder=1
    for v in values:
        remainder=remainder*v%A.n
    if gcd(remainder,A.n)>1:
        for x,v in zip(keys,values):
            if gcd(v,A.n)==1:
                continue
            for y in left:
                g=gcd(x-y,A.n)
                if 1<g<A.n:
                    report.update(factor=str(g),hit="local trace",hit_half_masks=[left[y][0][1],right[x][0][1]])
                    return report
        raise ArithmeticError("batch with no proper local hit")
    return report


def main():
    parser=ArgumentParser()
    parser.add_argument("cohort",choices=["solved","hard","matched"])
    parser.add_argument("--lanes",required=True,type=Path)
    args=parser.parse_args()
    input_name="six-isogeny-neighbor-inputs.json" if args.cohort=="matched" else "cf-qr-multiplier-panel-inputs.json"
    inputs=json.loads((HERE/input_name).read_text())
    selected=[r for r in inputs if r["cohort"]==args.cohort]
    assert len(selected)==28
    with args.lanes.open("w") as lanes:
        for row in selected:
            n=int(row["n"])
            start,wall=process_time(),monotonic()
            A,attempt,curves,setup=make_bank(n)
            curve_setup_cpu=process_time()-start
            A.found=[]
            units=cayley(A)
            common=dict(label=row["label"],cohort=row["cohort"],n=str(n),D=str(A.D),
                        exponent=str((n+1)*S))
            raw_out=dict(**common)
            report=dict(label=row["label"],cohort=row["cohort"],n_sha256=sha256(str(n).encode()).hexdigest(),
                        attempt=attempt,curve_setup=setup,cayley_setup=A.found,
                        jacobi=-1,curve_setup_cpu=curve_setup_cpu)
            for key,raw in (("curves",curves),("torus",units)):
                local_start=process_time()
                vals=[A.power(v,(n+1)*S) for v in raw]
                assert all(A.norm(v)==1 for v in vals)
                result=search(vals,A)
                result["single"]=next((str(g) for x,y in vals if 1<(g:=gcd(x-1,n))<n),None)
                result["distinct_powered_values"]=len(set(vals))
                result["section_cpu"]=process_time()-local_start
                if result["factor"]:
                    assert n%int(result["factor"])==0 and 1<int(result["factor"])<n
                report[key]=result
                raw_out[key]=[[str(a),str(b)] for a,b in vals]
            print(json.dumps(raw_out),file=lanes,flush=True)
            report.update(total_cpu=process_time()-start,total_wall=monotonic()-wall)
            print(json.dumps(report),flush=True)


if __name__=="__main__":
    main()
