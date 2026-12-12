from collections import Counter,deque
from itertools import product
from math import gcd,isqrt,lcm
from random import Random
import hashlib,json
from algebra import Algebra
from check_algebra import survivors,scalar


class Curve:
    def __init__(self,p):
        self.p=p;self.a=-34**2%p
        self.points=[None]+[(x,y) for x in range(p) for y in range(p)
                            if (y*y-x*x*x-self.a*x)%p==0]
        self.index={P:i for i,P in enumerate(self.points)}
        self.add=[[self.index[self.plus(P,Q)] for Q in self.points] for P in self.points]
        self.neg=[self.index[None if P is None else (P[0],-P[1]%p)] for P in self.points]
        self.H=set(self.add[i][i] for i in range(len(self.points)))

    def plus(self,P,Q):
        if P is None:return Q
        if Q is None:return P
        p=self.p;x,y=P;u,v=Q
        if x==u and (y+v)%p==0:return None
        slope=((3*x*x+self.a)*pow(2*y,-1,p) if P==Q else (v-y)*pow(u-x,-1,p))%p
        z=(slope*slope-x-u)%p
        return z,(slope*(x-z)-y)%p

    def order(self,i):
        j=0
        for k in range(1,len(self.points)+1):
            j=self.add[j][i]
            if j==0:return k
        raise AssertionError('order')


def span(E,F,gens):
    out={(0,0)};queue=deque(out)
    while queue:
        a,b=queue.popleft()
        for x,y in gens:
            c=E.add[a][x],F.add[b][y]
            if c not in out:out.add(c);queue.append(c)
    return out


def signed(E,F,item,eps):
    pidx,qidx=item['double_indices']
    return (pidx if eps[0]==1 else E.neg[pidx],qidx if eps[1]==1 else F.neg[qidx])


def crt(a,b,p,q):return (a+p*((b-a)*pow(p,-1,q)%q))%(p*q)


def chi(a,p):return 0 if a%p==0 else (1 if pow(a%p,(p-1)//2,p)==1 else -1)


def control():
    p,q=59,79;n=p*q;E=Curve(p);F=Curve(q)
    assert len(E.H)==15 and len(F.H)==20
    rng=Random(202612122);proposals=[];eligible=[]
    for attempt in range(4096):
        x=rng.randrange(n);d=(x*x*x-34**2*x)%n
        row=dict(attempt=attempt,x=x,radicand=d)
        g=gcd(d,n)
        if g!=1:row['status']='nonunit';row['gcd']=g
        elif isqrt(d)**2==d:row['status']='integer-square'
        else:
            roots=[]
            for ell in (p,q):roots.append([y for y in range(1,ell) if y*y%ell==d%ell])
            if not all(roots):row['status']='not-split-at-both'
            else:
                yp,yq=roots[0][0],roots[1][0]
                i,j=E.index[x%p,yp],F.index[x%q,yq]
                di,dj=E.add[i][i],F.add[j][j]
                row['status']='reference-eligible'
                item=dict(attempt=attempt,x=x,radicand=d,reference_roots=(yp,yq),
                          double_indices=(di,dj),double_local_orders=(E.order(di),F.order(dj)))
                eligible.append(item)
        proposals.append(row)
        if len(eligible)==64:break
    assert len(eligible)==64
    first=next((a for a in eligible if a['double_local_orders']==(15,20)),None)
    assert first is not None
    signs=list(product((-1,1),repeat=4));tried=[];second=None
    for candidate in eligible:
        if candidate['attempt']==first['attempt']:continue
        sizes=[]
        for eps in signs:
            gens=[signed(E,F,first,eps[:2]),signed(E,F,candidate,eps[2:])]
            sizes.append(len(span(E,F,gens)))
        tried.append(dict(attempt=candidate['attempt'],all_sign_subgroup_sizes=sizes))
        if set(sizes)=={len(E.H)*len(F.H)}:second=candidate;break
    assert second is not None
    cyclic_sizes=[len(span(E,F,[signed(E,F,first,eps)])) for eps in product((-1,1),repeat=2)]
    assert set(cyclic_sizes)=={60}
    base=(E.index[(-16)%p,120%p],F.index[(-16)%q,120%q])
    basepattern=tuple(chi(-16-r,ell) for ell in (p,q) for r in (0,34,-34))
    true_sites=set(x for x in range(n) if tuple(chi(x-r,ell) for ell in (p,q)
                   for r in (0,34,-34))==basepattern)
    exponent=lcm(*(E.order(x) for x in E.H),*(F.order(x) for x in F.H))
    assert exponent==60
    row_reports=[];reference_hist=None
    for eps in signs:
        g1=signed(E,F,first,eps[:2]);g2=signed(E,F,second,eps[2:])
        lists=[]
        for g in (g1,g2):
            aa=[(0,0)]
            for _ in range(1,exponent):aa.append((E.add[aa[-1][0]][g[0]],F.add[aa[-1][1]][g[1]]))
            lists.append(aa)
        points=Counter();xs=Counter();excluded=0
        for a,b in product(*lists):
            h=E.add[a[0]][b[0]],F.add[a[1]][b[1]];points[h]+=1
            R=E.points[E.add[base[0]][h[0]]];S=F.points[F.add[base[1]][h[1]]]
            if R is None or S is None or R[1]==0 or S[1]==0:excluded+=1;continue
            x=crt(R[0],S[0],p,q)
            assert tuple(chi(x-r,ell) for ell in (p,q) for r in (0,34,-34))==basepattern
            xs[x]+=1
        assert set(points)==set(product(E.H,F.H)) and set(points.values())=={12}
        assert set(xs)==true_sites and set(xs.values())=={48}
        if reference_hist is None:reference_hist=xs
        else:assert reference_hist==xs
        row_reports.append(dict(signs=eps,product_group_size=len(points),point_multiplicity=12,
               unit_x_count=len(xs),x_multiplicity=48,excluded_coefficient_pairs=excluded))
    algebra_paths=[]
    rad=[first['radicand'],second['radicand']]
    A=Algebra.multiquadratic(n,rad);T=[0,1,0,0];U=[0,0,1,0]
    for eps in signs:
        a=crt(eps[0]*first['reference_roots'][0]%p,eps[1]*first['reference_roots'][1]%q,p,q)
        b=crt(eps[2]*second['reference_roots'][0]%p,eps[3]*second['reference_roots'][1]%q,p,q)
        C,r1=A.split([-a,1,0,0],'kernel')
        C,r2=C.split(C.project_global([-b,0,1,0]),'kernel')
        assert C.d==1 and scalar(C,T)==a and scalar(C,U)==b
        sp=survivors(C,[first['reference_roots'][0],second['reference_roots'][0]],p)
        sq=survivors(C,[first['reference_roots'][1],second['reference_roots'][1]],q)
        assert sp==[(eps[0],eps[2])] and sq==[(eps[1],eps[3])]
        algebra_paths.append(dict(signs=eps,dimensions=(4,r1['dimension_after'],r2['dimension_after']),
                                 T_scalar=a,U_scalar=b))
    return dict(n=n,curve_A=-34**2,field_group_sizes=(len(E.points),len(F.points)),
        doubled_group_sizes=(len(E.H),len(F.H)),public_rng_seed=202612122,
        proposal_count=len(proposals),proposals=proposals,eligible_count=len(eligible),
        selected_auxiliaries=(first,second),second_seed_search=tried,
        single_seed_all_sign_sizes=cyclic_sizes,single_seed_index=5,
        all_sign_reports=row_reports,reference_exponent=exponent,
        coefficient_pairs_checked=len(signs)*exponent**2,
        common_true_unit_sites=sorted(true_sites),base_six_sign_pattern=basepattern,
        all_sign_formal_restrictions=algebra_paths)
