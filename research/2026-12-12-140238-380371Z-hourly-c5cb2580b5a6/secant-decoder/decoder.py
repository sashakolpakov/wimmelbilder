"""Exact-arithmetic decoding of first cutoffs from secants or projective crossings."""
from fractions import Fraction as Q
from math import ceil, floor, isqrt, prod


class Inconclusive(ValueError):
    """A degeneracy, empty box, or explicit work cap prevents verification."""


def sqrt_floor(x):
    if x < 0:
        raise Inconclusive("negative square")
    return isqrt(x.numerator // x.denominator)


def sqrt_ceil(x):
    y = sqrt_floor(x)
    return y + (y*y != x)


def native_intervals(n, D_factors, e_low, e_high):
    """All small-side native divisor windows, with overlaps merged."""
    ds = [1]
    for p,a in D_factors:
        ds = [x*p**k for x in ds for k in range(a+1)]
    intervals = []
    mid = isqrt(n)
    for b in ds:
        low = max(2,-(-e_low//b))
        high = min(n-1,e_high//b)
        if low <= min(mid,high):
            intervals.append((low,min(mid,high)))
        low = max(low,mid+1)
        if low <= high:
            intervals.append((-(-n//high),n//low))
    merged = []
    for low,high in sorted(intervals):
        if low > high:
            continue
        if merged and low<=merged[-1][1]+1:
            merged[-1]=(merged[-1][0],max(merged[-1][1],high))
        else:
            merged.append((low,high))
    return merged


def factor_in_box(n, D_factors, e_box, cap=3_000_000, backend="scan"):
    windows = native_intervals(n,D_factors,*e_box)
    used = 0
    for low,high in windows:
        if backend=="scan":
            for v in range(low,high+1):
                if cap is not None and used>=cap:
                    return {"factor":None,"status":"cap","work_units":used}
                used += 1
                if n%v==0 and 1<v<n:
                    return {"factor":v,"status":"verified","work_units":used}
        elif backend=="lattice":
            from lattice import search_interval
            cost, v, stopped = search_interval(n,low,high,None if cap is None else cap-used)
            used += cost
            if v is not None:
                assert 1<v<n and n%v==0
                return {"factor":v,"status":"verified","work_units":used}
            if stopped:
                return {"factor":None,"status":"cap","work_units":used}
        else:
            raise ValueError("unknown divisor search backend")
    return {"factor":None,"status":"empty","work_units":used}


def crossing_box(D, intervals):
    """Enclose the integer middle slope from (x12,x13,x23), S=n/D."""
    (a,b),(c,d),(e,f)=[tuple(map(Q,i)) for i in intervals]
    if any(lo<=0 or hi<lo for lo,hi in ((a,b),(c,d),(e,f))):
        raise Inconclusive("unordered or nonpositive crossing enclosure")
    lo = sqrt_ceil(D*D*c/(b*f))
    hi = sqrt_floor(D*D*d/(a*e))
    if hi < lo:
        raise Inconclusive("crossing data allow no integer middle slope")
    return lo,hi


def measured_line(pair, E):
    (p,y),(q,z)=pair
    p,q,y,z,E=map(Q,(p,q,y,z,E))
    if p<=0 or q<=p or E<0:
        raise ValueError("require increasing positive coordinates and E >= 0")
    slope = (z-y)/(q-p)
    intercept = (q*y-p*z)/(q-p)
    return slope,intercept,2*E/(q-p),E*(p+q)/(q-p)


def difference(line1,line2):
    s1,b1,es1,eb1=line1
    s2,b2,es2,eb2=line2
    z,w=s1-s2,b2-b1
    return (z-es1-es2,z+es1+es2),(w-eb1-eb2,w+eb1+eb2)


def ratio_interval(n,D,line1,line2):
    (a,b),(c,d)=difference(line1,line2)
    if a<=0<=b:
        raise Inconclusive("slope order unresolved")
    values=[Q(D,n)*w/z for w in (c,d) for z in (a,b)]
    if min(values)<=0:
        raise Inconclusive("positive crossing unresolved")
    return min(values),max(values)


def six_reading_box(n,D,pairs,E):
    if len(pairs)!=3:
        raise ValueError("require exactly three secants")
    lines = [measured_line(p,E) for p in pairs]
    intervals = [ratio_interval(n,D,lines[i],lines[j]) for i,j in ((0,1),(0,2),(1,2))]
    return crossing_box(D,intervals)


def two_reading_pair_box(n,D,pairs,E):
    """Second slope from two measured lines, assuming calibrated unit gain."""
    (zl,zh),(wl,wh)=difference(*(measured_line(p,E) for p in pairs))
    zl, zh, wl, wh = max(1,ceil(zl)),floor(zh),max(1,ceil(wl)),floor(wh)
    if zh<zl or wh<wl:
        raise Inconclusive("ordered integer differences unavailable")
    def root_floor(z,w):
        C=n*D
        # The positive root is (sqrt((wz)^2+4wCz)-wz)/(2w).
        return (isqrt((w*z)**2+4*w*C*z)-w*z)//(2*w)
    lo=root_floor(zl,wh)
    if wh*lo*(lo+zl)!=n*D*zl:
        lo+=1
    hi=root_floor(zh,wl)
    if lo>hi:
        raise Inconclusive("no integer second slope")
    return lo,hi


def sign_crossings(compare, eta, steps):
    """Three certified x in [0,1]. Each crossing exceeds eta.
    
    compare(i,j,x) has opposite Boolean values on opposite sides of the
    unknown x_ij, except within eta. A fixed unknown orientation per pair
    is allowed. Zero must be an unambiguous calibration probe.
    """
    eta=Q(eta)
    if not 0<=eta<1 or steps<0:
        raise ValueError("invalid ambiguity width or step count")
    boxes=[]
    for i,j in ((0,1),(0,2),(1,2)):
        lo,hi=Q(0),Q(1)
        left=bool(compare(i,j,lo))
        for _ in range(steps):
            mid=(lo+hi)/2
            if bool(compare(i,j,mid))==left:
                lo=max(lo,mid-eta)
            else:
                hi=min(hi,mid+eta)
        boxes.append((lo,hi))
    return boxes


def main():
    """Read one request object from stdin and write a verified result as JSON."""
    import json
    import sys
    req=json.load(sys.stdin)
    n=int(req["n"])
    factors=[(int(p),int(a)) for p,a in req["D_factors"]]
    if (n<3 or n%2==0 or any(p<2 or a<1 for p,a in factors)
            or len({p for p,a in factors})!=len(factors)):
        raise ValueError("require odd n and a supplied prime-power factorization of D")
    D=prod(p**a for p,a in factors)
    mode=req["mode"]
    try:
        if mode=="crossings":
            box=crossing_box(D,req["intervals"])
        elif mode=="sign_transcript":
            bits=req["bits"]
            steps=int(req["steps"])
            if len(bits)!=3*(steps+1) or any(type(b) is not bool for b in bits):
                raise ValueError("wrong Boolean transcript")
            it=iter(bits)
            boxes=sign_crossings(lambda i,j,x:next(it),Q(req["eta"]),steps)
            box=crossing_box(D,boxes)
        elif mode in ("four","six"):
            pairs=[[(int(l),Q(v)) for l,v in pair] for pair in req["pairs"]]
            if len(pairs)!=(2 if mode=="four" else 3) or any(len(pair)!=2 for pair in pairs):
                raise ValueError("wrong number of secant pairs or endpoints")
            calc=two_reading_pair_box if mode=="four" else six_reading_box
            box=calc(n,D,pairs,Q(req["E"]))
        else:
            raise ValueError("unrecognized mode")
        result=factor_in_box(n,factors,box,req.get("cap",3_000_000),
                             req.get("backend","scan"))
        result["slope_interval"]=box
    except Inconclusive as exc:
        result={"status":"inconclusive","reason":str(exc),"factor":None}
    print(json.dumps(result,sort_keys=True))


if __name__=="__main__":
    main()
