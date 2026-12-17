"""Jump to a written QRT half-step and test its four coordinate fibres over odd n."""
import json
from collections import Counter
from hashlib import sha256
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path
from time import process_time
import sys

HERE = Path(__file__).resolve().parent
WALK = run_path(str(HERE / "torsor-coordinate-walk.py"))
FIBRES = ("x_inf", "x_zero", "y_zero", "y_inf")
HIGH_K = (1 << 127) - 1
O = None


def multiplier(n, A, C, X, Y):
    """Division polynomials for y²=x³+Ax²+Cx. Return Jacobian (N_x,N_y,D)."""
    two_y = 2*Y % n
    fourth = pow(two_y,4,n)
    p3 = (3*X**4 + 4*A*X**3 + 6*C*X**2 - C*C) % n
    p4 = (2*X**6 + 4*A*X**5 + 10*C*X**4 - 10*C*C*X**2
          - 4*A*C*C*X - 2*C**3) % n

    values = {0:0, 1:1, 2:1, 3:p3, 4:p4}
    def fn(j):
        # psi_j, divided symbolically by 2y for even j. The explicit stack
        # also supports clocks whose bit lengths exceed Python's call depth.
        if j < 0:
            return -fn(-j) % n
        pending = [j]
        while pending:
            index = pending[-1]
            if index in values:
                pending.pop()
                continue
            m, odd = divmod(index, 2)
            dependencies = (m+2,m,m-1,m+1) if odd else (m,m+2,m-1,m-2,m+1)
            missing = [d for d in dependencies if d not in values]
            if missing:
                pending.extend(missing)
                continue
            if odd:
                u = values[m+2]*pow(values[m],3,n) % n
                v = values[m-1]*pow(values[m+1],3,n) % n
                result = u*fourth-v if m%2==0 else u-v*fourth
            else:
                result = values[m]*(values[m+2]*pow(values[m-1],2,n)-values[m-2]*pow(values[m+1],2,n))
            values[index] = result % n
            pending.pop()
        return values[j]

    def psi(j):
        return fn(j)*(1 if j%2 else two_y)%n

    def at(j):
        if j == 0:
            return (1,1,0)
        if j < 0:
            u,v,w = at(-j)
            return (u,-v%n,w)
        D = psi(j)
        xx = (X*D*D-psi(j+1)*psi(j-1))%n
        t = (fn(j+2)*pow(fn(j-1),2,n)-fn(j-2)*pow(fn(j+1),2,n))%n
        yy = t*(Y if j%2 else (n+1)//2)%n
        return xx,yy,D

    return at, lambda: len(values)


def jacobian_curve(n,a,b,c,d):
    return (c*c-4*(b+a*d))%n,16*a*b*d%n


def phi(P,a,b,c,p):
    """Projective continuation on the smooth biquadratic, p prime."""
    x,y = P
    if x is None:
        return O
    w = (-c*x if y is None else 2*(1-a*x*x)*y+c*x)%p
    return 4*a*b*x*x%p, 4*a*b*x*w%p


def controlled_clock(n,a,b,c,d,x,y):
    A,C = jacobian_curve(n,a,b,c,d)
    if n%2!=1 or gcd(2*a*b*d*x*y*(A*A-4*C),n)!=1:
        raise ValueError("requires regular odd model and unit initial x,y")
    X,Y = phi((x,y),a,b,c,n)
    get, cache_info = multiplier(n,A,C,4*a*d%n,4*a*c*d%n)
    def pair(j):
        u,v,w = get(j)
        ww = w*w%n
        www = ww*w%n
        same = gcd(n,u-X*ww,v+Y*www)
        translated = gcd(n,X*u-C*ww,X*X*v-C*Y*www)
        return same,translated
    def at_half(h):
        if h<0:
            raise ValueError("half-step must be nonnegative")
        k,v = divmod(h,2)
        return dict(zip(FIBRES,pair(2*k)+pair(2*k+(1 if v else -1))))
    return at_half,cache_info


def field_add(P,Q,A,C,p):
    if P is O:
        return Q
    if Q is O:
        return P
    x,y=P
    z,w=Q
    if x!=z:
        s=(w-y)*pow(z-x,-1,p)%p
    elif (y+w)%p==0:
        return O
    else:
        s=(3*x*x+2*A*x+C)*pow(2*y,-1,p)%p
    xx=(s*s-A-x-z)%p
    return xx,(s*(x-xx)-y)%p


def field_scale(k,P,A,C,p):
    R=O
    while k:
        if k%2:
            R=field_add(R,P,A,C,p)
        P=field_add(P,P,A,C,p)
        k//=2
    return R


def field_neg(P,p):
    return O if P is O else (P[0],-P[1]%p)


def census():
    total=Counter()
    for p in (5,7,11,13):
        pts=list(range(p))+[None]
        census_a=range(1,p) if p<=7 else (1,2)
        for a,b,c,d in product(census_a,range(1,p),range(p),range(1,p)):
            A,C=jacobian_curve(p,a,b,c,d)
            if (A*A-4*C)%p==0:
                total["singular_skipped"]+=1
                continue
            total["smooth_models"]+=1
            total["c_zero"]+=int(c==0)
            total["b_eq_ad"]+=int((b-a*d)%p==0)
            B=(4*a*d%p,4*a*c*d%p)
            T=(0,0)
            shift=field_add(B,B,A,C,p)
            inf_y=field_add(B,T,A,C,p)
            get,_=multiplier(p,A,C,*B)
            for j in (0,1,2,3,4,5,6,7,8,13,p,2*p,HIGH_K):
                xx,yy,dd=get(j)
                assert (yy*yy-xx**3-A*xx*xx*dd**2-C*xx*dd**4)%p==0
                assert dd or (xx and yy)
                point=O if not dd else (xx*pow(dd,-2,p)%p,yy*pow(dd,-3,p)%p)
                assert point==field_scale(j,B,A,C,p)
                total["division_vs_group"]+=1
            cols={x:[] for x in pts}
            rows={y:[] for y in pts}
            for x in pts:
                for y in pts:
                    if x is None:
                        yes=(y is not None and (b-a*y*y)%p==0)
                    elif y is None:
                        yes=(1-a*x*x)%p==0
                    else:
                        yes=((1-a*x*x)*y*y+c*x*y+b*x*x-d)%p==0
                    if yes:
                        cols[x].append(y)
                        rows[y].append(x)
            def other(items,v):
                assert 1<=len(items)<=2 and v in items
                return items[0] if len(items)==1 or items[1]==v else items[1]
            ordinary_image=Counter()
            for x,ys in cols.items():
                for y in ys:
                    Z=phi((x,y),a,b,c,p)
                    if x not in (None,0) and y not in (None,0):
                        ordinary_image[Z]+=1
                    if Z is not O:
                        u,v=Z
                        assert (v*v-u**3-A*u*u-C*u)%p==0
                    assert [Z==v for v in (O,T,B,inf_y)]==[x is None,x==0,y==0,y is None]
                    v=other(ys,y)
                    h=other(rows[y],x)
                    assert phi((x,v),a,b,c,p)==field_neg(Z,p)
                    assert phi((h,y),a,b,c,p)==field_add(shift,field_neg(Z,p),A,C,p)
                    total["projective_points"]+=1
                    total["vertical_singleton"]+=int(len(ys)==1)
                    total["horizontal_singleton"]+=int(len(rows[y])==1)
                    for key,condition in zip(FIBRES,(x is None,x==0,y==0,y is None)):
                        total[key]+=int(condition)
            assert all(v==2 for v in ordinary_image.values())
            total["two_lift_ordinary_targets"]+=len(ordinary_image)
    return dict(total)


def prefix(n,a,b,c,d,x,y,clock):
    counts=Counter()
    first=None
    for h in range(65):
        got=clock(h)
        if h:
            vertical=h%2==1
            den=(1-a*x*x if vertical else b-a*y*y)%n
            g=gcd(n,den)
            if g!=1:
                key="y_inf" if vertical else "x_inf"
                assert got[key]==g
                counts["affine_poles_checked"]+=1
                if first is None and g<n:
                    first=dict(half=h, fibre=key, gcd=g, cofactor=n//g)
                break
            if vertical:
                y=(-y-c*x*pow(den,-1,n))%n
            else:
                x=(-x-c*y*pow(den,-1,n))%n
        expected=dict(zip(FIBRES,(1,gcd(n,x),gcd(n,y),1)))
        assert got==expected and ((1-a*x*x)*y*y+c*x*y+b*x*x-d)%n==0
        counts["finite_clock_checks"]+=1
        if first is None:
            for key,g in got.items():
                if 1<g<n:
                    first=dict(half=h, fibre=key, gcd=g, cofactor=n//g)
                    break
    return dict(counts),first


def modulus(n,seed):
    started=process_time()
    a=1
    b,d,x,y,setup=WALK["program"](n,seed)
    c=(d-b*x*x-y*y+a*x*x*y*y)*pow(x*y,-1,n)%n
    A,C=jacobian_curve(n,a,b,c,d)
    g=gcd(n,A*A-4*C)
    if g!=1:
        return dict(seed=seed,setup=setup,discriminant_gcd=g)
    clock,info=controlled_clock(n,a,b,c,d,x,y)
    counts,first=prefix(n,a,b,c,d,x,y,clock)
    high,hi_info=controlled_clock(n,a,b,c,d,x,y)
    both=[high(2*HIGH_K),high(2*HIGH_K+1)]
    for record in both:
        assert all(n%g==0 and g*(n//g)==n for g in record.values())
    return dict(seed=seed,setup=setup,first_prefix_factor=first,prefix_counts=counts,
                high_clock_gcds=both,high_only_eds_states=hi_info(),
                cpu_seconds=round(process_time()-started,4))


def public_row(path,name):
    with path.open() as stream:
        for line in stream:
            row=line.split()
            if row and row[0]==name:
                assert len(row)==2
                return int(row[1])
    raise KeyError(name)


def run():
    table=WALK["CM"]
    cases=[("case00",table/"small.tsv",range(4)),("case18",table/"small.tsv",range(4)),
           ("balanced-0",HERE/"elliptic-large-balanced.tsv",range(1)),
           ("issued-470",table/"large.tsv",range(1))]
    output={"large_k":str(HIGH_K),"halves":["2k","2k+1"],"division_state": "normalised psi_j"}
    output["model_source_sha256"]=sha256((HERE/"torsor-coordinate-walk.py").read_bytes()).hexdigest()
    output["jump_source_sha256"]=sha256(Path(__file__).read_bytes()).hexdigest()
    output["field_census"]=census()
    output["moduli"]=[]
    for name,path,seeds in cases:
        n=public_row(path,name)
        output["moduli"].append(dict(label=name,n=n,trials=[modulus(n,s) for s in seeds]))
    return output


if __name__=="__main__":
    if len(sys.argv)==1:
        print(json.dumps(run(),indent=2))
    elif len(sys.argv)==4:
        n,seed,half=map(int,sys.argv[1:])
        b,d,x,y,setup=WALK["program"](n,seed)
        c=(d-b*x*x-y*y+x*x*y*y)*pow(x*y,-1,n)%n
        clock,stats=controlled_clock(n,1,b,c,d,x,y)
        print(json.dumps(dict(n=n,generation_gcds=setup,half=half,fibres=clock(half),
                              normalized_division_polynomials=stats())))
    else:
        raise SystemExit("usage: torsor-coordinate-jump.py [N SEED NONNEGATIVE_HALF_STEP]")
