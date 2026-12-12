"""Certified integer-index search for signed sums of positive rational powers."""
from fractions import Fraction
from math import gcd, isqrt


def ceiling(x):
    return -((-x.numerator)//x.denominator)


def exponent_enclosure(x, k, scale):
    """Floor/ceiling bounds at fixed scale, clipped to [0,1]."""
    lo = x.numerator*scale//x.denominator
    hi = ceiling(x*scale)
    a = b = scale
    while k:
        if k & 1:
            a = a*lo//scale
            b = min(scale, (b*hi+scale-1)//scale)
        k //= 2
        if k:
            lo = lo*lo//scale
            hi = min(scale, (hi*hi+scale-1)//scale)
    return a,b


def smallest_gap(bases):
    return min((1-Fraction(x,y) for x,y in zip(bases,bases[1:])),default=Fraction(1))


def merge(parts):
    out=[]
    for a,b,sign in sorted(parts):
        if out and a==out[-1][1]+1 and sign==out[-1][2]:
            out[-1]=(out[-1][0],b,sign)
        else:
            out.append((a,b,sign))
    return out


def sign_chart(bases,coeffs,left,right,offset,tol,stats):
    if left>right:
        return []
    r=len(bases)
    ratios=[Fraction(x,bases[-1]) for x in bases]
    def classify(k):
        stats['evaluations']+=1
        bits=max(24,2+(1/tol).numerator.bit_length()+k.bit_length()+r.bit_length())
        while True:
            scale=1<<bits
            lo=hi=offset
            for c,x in zip(coeffs,ratios):
                l,h=exponent_enclosure(x,k,scale)
                if c<0:
                    l,h=h,l
                lo+=c*Fraction(l,scale)
                hi+=c*Fraction(h,scale)
            if hi<0:
                return -1
            if lo>0:
                return 1
            if hi-lo<=tol:
                return 0
            bits*=2
    if r==1:
        return [(left,right,classify(left))]
    lower=[c*(x-1) for c,x in zip(coeffs[:-1],ratios[:-1])]
    edges=sign_chart(bases[:-1],lower,left,right-1,0,tol,stats)
    result=[]
    for a,b,orient in edges+[(right,right,0)]:
        if orient==0:
            result.extend((k,k,classify(k)) for k in range(a,b+1))
            continue
        while a<=b:
            k=(a+b)//2
            sign=classify(k)
            if sign==orient:
                result.append((k,b,sign))
                b=k-1
            elif sign==-orient:
                result.append((a,k,sign))
                a=k+1
            else:
                l=max(a,k-r)
                h=min(b,k+r)
                if l>a:
                    result.append((a,l-1,-orient))
                result.extend((i,i,classify(i)) for i in range(l,h+1))
                if h<b:
                    result.append((h+1,b,orient))
                break
    return merge(result)


def chart_candidates(bases,coeffs,left,right,stats):
    m=len(bases)
    tau=(smallest_gap(bases)/2)**m / 64
    charts=[sign_chart(bases,coeffs,left,right,sign*tau,tau/8,stats) for sign in (1,-1)]
    cursor=[0,0]
    admitted=[]
    while cursor[0]<len(charts[0]) and cursor[1]<len(charts[1]):
        a,b,sa=charts[0][cursor[0]]
        c,d,sb=charts[1][cursor[1]]
        if sa>=0 and sb<=0:
            admitted.extend(range(max(a,c),min(b,d)+1))
        if b<=d:
            cursor[0]+=1
        if d<=b:
            cursor[1]+=1
    return tau,admitted


def diagonal_report(n,eigenvalues,B,stats):
    weights={}
    for x in eigenvalues:
        if x:
            weights[abs(x)]=weights.get(abs(x),0)+(1 if x>0 else -1)
    bases=sorted(x for x,c in weights.items() if c)
    coeffs=[Fraction(weights[x]) for x in bases]
    if not bases or bases[-1]==1:
        return "constant",sum(coeffs)
    tau=(smallest_gap(bases)/2)**len(bases)/64
    width=2*(ceiling(Fraction(len(eigenvalues)+B+1,1)/tau).bit_length()+1)
    bound=isqrt(n)
    for u in range(bound,max(1,bound-width)-1,-1):
        if u>1 and n%u==0:
            return "close",u
    _,possible=chart_candidates(bases,coeffs,bound,n//3,stats)
    for t in possible:
        g=gcd(t,n)
        if 1<g<n:
            return "chart",g
    return "no small-lift certificate",None
