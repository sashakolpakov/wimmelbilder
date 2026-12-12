"""Exact plane-slice checks over small fields and residue rings."""
from collections import Counter
from itertools import product
from math import gcd
from random import Random
import json

RNG=Random(1238122405)

def inv(x,n):
    return pow(x,-1,n)

def unit(x,n):
    return gcd(x,n)==1

def on_short(A,B,P,n):
    x,y=P
    return (y*y-x**3-A*x-B)%n==0

def on_plane(co,P,n):
    a,b,c,d,e,g=co; x,y=P
    return (x*y*(x-y)+a*x*x+b*x*y+c*y*y+d*x+e*y+g)%n==0

def points(A,B,p):
    roots={}
    for y in range(p):
        roots.setdefault(y*y%p,[]).append(y)
    return [(x,y) for x in range(p) for y in roots.get((x**3+A*x+B)%p,[])]

def encode(A,B,first,second,c,y0,n):
    x1,y1=first; x2,y2=second; delta=(x2-x1)%n
    B0=2*y1*inv(delta,n)%n
    B1=2*(y2-y1)*inv(delta,n)%n
    C0=(3*x1+delta-B1*B1*inv(4,n))%n
    a=(B0-y0)%n
    b=(B1-2*c+2*y0)%n
    d=(C0-2*c*y0+y0*y0-2*a*c-b*y0)%n
    e=(delta-c*c-b*c)%n
    g=(-delta*y0-a*c*c-d*c)%n
    return (a,b,c,d,e,g)

def decode(co,n):
    a,b,c,d,e,g=co
    delta=(c*c+b*c+e)%n
    y0=-(a*c*c+d*c+g)*inv(delta,n)%n
    B0=(y0+a)%n; B1=(2*c-2*y0+b)%n
    C0=(2*c*y0-y0*y0+2*a*c+b*y0+d)%n
    l2=(C0-delta+B1*B1*inv(4,n))%n
    l1=(-C0+B0*B1*inv(2,n))%n; l0=B0*B0*inv(4,n)%n
    A=(delta*l1-l2*l2*inv(3,n))%n
    B=(delta*delta*l0-delta*l1*l2*inv(3,n)+2*l2**3*inv(27,n))%n
    one=(l2*inv(3,n)%n,delta*B0*inv(2,n)%n)
    two=((delta+one[0])%n,delta*(B0+B1)*inv(2,n)%n)
    return A,B,one,two,c,y0

def plane_point(first,second,P,c,y0,n):
    x1,y1=first; x2,y2=second; x,y=P; delta=(x2-x1)%n
    V=(x-x1)*inv(delta,n)%n
    if not unit(V*(V-1),n):
        return None,'V'
    W=(y+y1+(y2-y1)*V)*inv(delta,n)%n
    if not unit(W,n):
        return None,'W'
    return ((c+W*inv(V*(V-1),n))%n,(y0+W*inv(V-1,n))%n),None

def inverse_point(first,second,plane,c,y0,n):
    x,y=plane
    V=(y-y0)*inv(x-c,n)%n
    W=(V-1)*(y-y0)%n
    delta=(second[0]-first[0])%n
    return ((delta*V+first[0])%n,(delta*W-first[1]-(second[1]-first[1])*V)%n)

def solve_plane(point_list,p):
    # Unknowns in order 1,x,y,x²,xy,y². Only used with six input points.
    rows=[[1,x,y,x*x%p,x*y%p,y*y%p,-x*y*(x-y)%p] for x,y in point_list]
    for j in range(6):
        pos=next((i for i in range(j,6) if rows[i][j]%p),None)
        if pos is None: return None
        rows[j],rows[pos]=rows[pos],rows[j]
        s=inv(rows[j][j],p)
        rows[j]=[v*s%p for v in rows[j]]
        for i in range(6):
            if i!=j:
                u=rows[i][j]
                rows[i]=[(v-u*w)%p for v,w in zip(rows[i],rows[j])]
    g,d,e,a,b,c=[row[-1] for row in rows]
    return a,b,c,d,e,g

def exhaustive(p):
    stats=Counter()
    for A,B in product(range(p),repeat=2):
        pts=points(A,B,p)
        for one,two in product(pts,repeat=2):
            if not one[1]*two[1] or one[0]==two[0]:
                stats['first_invalid']+=1
                continue
            stats['first_valid']+=1
            if (4*A**3+27*B**2)%p==0: stats['first_valid_singular']+=1
            for c,y0 in [(0,0),(1,2)]:
                co=encode(A,B,one,two,c,y0,p)
                assert decode(co,p)==(A,B,one,two,c,y0)
                for pt in pts:
                    kind,err=plane_point(one,two,pt,c,y0,p)
                    if pt[1]==0: stats['extra_zero_ordinate']+=1
                    if err:
                        stats['extra_failed_'+err]+=1
                    else:
                        assert on_plane(co,kind,p) and inverse_point(one,two,kind,c,y0,p)==pt
                        stats['point_roundtrips']+=1
    if p in (5,7):
        count=0
        for co in product(range(p),repeat=6):
            try: A,B,one,two,c,y0=decode(co,p)
            except ValueError: continue
            if not one[1]*two[1]: continue
            assert on_short(A,B,one,p) and on_short(A,B,two,p)
            assert encode(A,B,one,two,c,y0,p)==co
            count+=1
        assert count==p*p*stats['first_valid']
        stats['plane_valid_count']=count
    return stats

def sample(p,rng):
    A,B,c,y0=[rng.randrange(p) for _ in range(4)]; pts=points(A,B,p)
    if not pts: return 'empty',None
    bank=[rng.choice(pts) for _ in range(8)]
    if any(y==0 for x,y in bank): return 'zero', None
    if bank[0][0]==bank[1][0]: return 'same_abscissa',None
    co=encode(A,B,*bank[:2],c,y0,p)
    extras=[]
    for P in bank[2:]:
        z,err=plane_point(*bank[:2],P,c,y0,p)
        if err:return err,None
        extras.append(z)
    solved=solve_plane(extras,p)
    if solved is None:return 'rank',None
    assert solved==co and decode(co,p)==(A,B,*bank[:2],c,y0)
    for z,P in zip(extras,bank[2:]):
        assert on_plane(co,z,p) and inverse_point(*bank[:2],z,c,y0,p)==P
    return 'good',(A,B,bank,c,y0,extras)

def first_short(p,rng):
    for _ in range(3000):
        _,good=sample(p,rng)
        if good:return good[0],good[1],good[2],good[3],good[4]
    for A,B in product(range(p),repeat=2):
        ps=[P for P in points(A,B,p) if P[1]]
        for one,two,three in product(ps,repeat=3):
            if one[0]!=two[0] and not plane_point(one,two,three,0,0,p)[1]:
                return A,B,[one,two,three],0,0
    raise ValueError('No declared small fixture')

def lift(data,p,n,rng):
    A,B,bank,c,y0=data
    A+=p*rng.randrange(n//p);B+=p*rng.randrange(n//p)
    c+=p*rng.randrange(n//p);y0+=p*rng.randrange(n//p)
    lifted=[]
    for x,y in bank:
        x+=p*rng.randrange(n//p)
        yy=next(yy for yy in range(y,n,p) if on_short(A,B,(x,yy),n))
        lifted.append((x,yy))
    return A,B,lifted,c,y0

def main():
    finite={str(p):exhaustive(p) for p in (5,7,11)}
    random={}
    for p in (17,29,101):
        counts=Counter()
        for _ in range(300):
            k,bank=sample(p,RNG);counts[k]+=1
            if bank and p==101 and 'degenerate_controls' not in counts:
                A,B,pts,c,y0,extra=bank
                assert solve_plane(extra[:5]+[extra[4]],p) is None
                neg=(pts[0][0],-pts[0][1]%p)
                assert plane_point(*pts[:2],neg,c,y0,p)[1]=='V'
                counts['degenerate_controls']=2
        random[str(p)]=counts
    assert random['101']['degenerate_controls']==2
    # f(x)=x^3+5 mod 25, x=0 has zero mod 5 but no square-valued lift at 0.
    assert 5 not in [s*s%25 for s in range(25)]
    ring={}
    rng=Random(1238122406)
    for n,parts in [(25,[(5,25)]),(49,[(7,49)]),(35,[(5,5),(7,7)]),(77,[(7,7),(11,11)])]:
        data=[lift(first_short(p,rng),p,h,rng) for p,h in parts]
        m=min(len(d[2]) for d in data)
        CRT=lambda vals: sum(x*(n//h)*inv(n//h,h) for x,(_,h) in zip(vals,parts))%n
        A,B,c,y0=[CRT(d[j] for d in data) for j in (0,1,3,4)]
        bank=[(CRT(d[2][i][0] for d in data),CRT(d[2][i][1] for d in data)) for i in range(m)]
        co=encode(A,B,*bank[:2],c,y0,n)
        assert decode(co,n)==(A,B,*bank[:2],c,y0)
        for P in bank[2:]:
            z,err=plane_point(*bank[:2],P,c,y0,n)
            assert not err and on_plane(co,z,n) and inverse_point(*bank[:2],z,c,y0,n)==P
        for label in (1,2,3,5):
            if not unit(label,n):continue
            aa=A*inv(label**2,n)%n;bb=B*inv(label**3,n)%n
            for x,y in bank:
                old=x*inv(label,n)%n
                u=label**2*inv(y,n)%n
                assert ((old**3+aa*old+bb)*u*u)%n==label
        ring[n]=m
    print(json.dumps({'exhaustive':finite,'seeded':random,'ring_arity':ring},indent=2,sort_keys=True))
if __name__=='__main__': main()
