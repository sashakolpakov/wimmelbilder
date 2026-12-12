"""Exhaust the native-sign transfer, sparse annihilator, and transcript medians."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, prod, sqrt
import json


def leg(x, p):
    u = pow(x, (p-1)//2, p)
    return -1 if u == p-1 else u


def jac(x, ps):
    return prod(leg(x, p) for p in ps)


def transfer(ps):
    n = prod(ps)
    units = [r for r in range(n) if gcd(n, r) == 1]
    classes = {r: tuple(leg(r,p) for p in ps) for r in units}
    cells = sorted(set(classes.values()))
    comparisons = 0
    for a in (1, 2):
        for h in units:
            sums = Counter()
            for r in units:
                sums[classes[r]] += jac(a*r+h,ps)
            target = classes[(h*pow(a,-1,n))%n]
            for cell in cells:
                assert sums[cell] == ((-1)**len(ps))*jac(h,ps)*(cell==target)
                comparisons += 1
    elliptic = 0
    for c,d in combinations(range(1,6),2):
        if gcd(c*d*(d-c),n) != 1:
            continue
        for p in ps:
            local = sum(leg((r+c)*(r+d),p) for r in range(1,p))
            cubic = sum(leg(r*(r+c)*(r+d),p) for r in range(1,p))
            points = 1+sum((z*z - r*(r+c)*(r+d))%p == 0 for r in range(p) for z in range(p))
            assert local == -1-leg(c*d,p)
            assert cubic == points-p-1
            elliptic += 2
    return {'n':n, 'unit_transfer_cells':comparisons, 'two_shift_coefficients':elliptic}


def solve(a,b):
    rows = [list(map(Q,row))+[Q(x)] for row,x in zip(a,b)]
    for j in range(len(b)):
        nz = next(i for i in range(j,len(b)) if rows[i][j])
        rows[j],rows[nz] = rows[nz],rows[j]
        scale = rows[j][j]
        rows[j] = [x/scale for x in rows[j]]
        for i in range(len(b)):
            if i != j:
                mult = rows[i][j]
                rows[i] = [x-mult*y for x,y in zip(rows[i],rows[j])]
    return [r[-1] for r in rows]


def ratio_table(cells,p,q):
    n = sum(sum(v.values()) for v in cells.values())
    corr = Q(0)
    corr_j = Q(0)
    direct = 0.
    for obs,cs in cells.items():
        count = sum(cs.values())
        plus = cs[1];minus = cs[-1];j=obs[0]
        distance = 2*(1+sqrt(p/q)*j)
        # Either possible F value can be chosen as median.
        direct += min(plus,minus)*distance/n
        bias = abs(plus-minus)
        corr += Q(bias,n);corr_j += Q(bias*j,n)
    mean_j = Q(sum(obs[0]*sum(v.values()) for obs,v in cells.items()),n)
    # The mean of J can be nonzero upon removing transcripts with a zero.
    ratio = 1 + sqrt(p/q)*float(mean_j)-float(corr)-sqrt(p/q)*float(corr_j)
    assert abs(ratio-direct) < 1e-12
    return {'outputs':len(cells), 'units':n,'mean_J':str(mean_j),
            'abs_conditional_X':str(corr),'J_weighted_abs_conditional_X':str(corr_j),
            'median_absolute_loss_over_public_bound':ratio}


def semiprime(p,q):
    n=p*q
    ps=(p,q)
    rows=[];xs=[];ys=[]
    fixed=defaultdict(Counter);adaptive=defaultdict(Counter)
    for r in range(n):
        if gcd(r,n) != 1:
            continue
        x,y=(leg(r,s) for s in ps); j=x*y
        z=[jac(r+c,ps) for c in (1,2,3)]
        rows.append([1,j,z[0],z[1],z[0]*z[1]])
        xs.append(x);ys.append(y)
        fixed[(j,*z)][x]+=1
        obs=[j]
        for k in range(1,4):
            c=2*k-int(obs[-1]==1)
            obs.append(jac(r+c,ps))
            if obs[-1]==0:
                break
        adaptive[tuple(obs)][x]+=1
    count=len(rows)
    assert Q(sum(xs),count)==Q(sum(ys),count)==Q(sum(a*b for a,b in zip(xs,ys)),count)==0
    columns=list(zip(*rows))
    dot=lambda v,w: sum(a*b for a,b in zip(v,w))
    gram=[[dot(v,w) for w in columns] for v in columns]
    coeff=solve(gram,[dot(xs,w) for w in columns])
    dual=[x-dot(coeff,row) for row,x in zip(rows,xs)]
    assert all(dot(dual,c)==0 for c in columns)
    denom=count*max(map(abs,dual))
    ax=dot(xs,dual)/denom
    ay=dot(ys,dual)/denom
    ratio=float(ax)+sqrt(p/q)*float(ay)
    assert 0 <= ratio <= 1+1e-12
    r={'n':n,'unit_count':count,'dual_lower_bound_components':[str(ax),str(ay)],
       'dual_lower_to_public_upper':ratio}
    for name,data in [('fixed',fixed),('adaptive',adaptive)]:
        r[name]=ratio_table(data,p,q)
        r[name+'_no_zeros']=ratio_table({k:v for k,v in data.items() if 0 not in k},p,q)
    return r


if __name__=="__main__":
    print(json.dumps({'transfer':[transfer(ps) for ps in ((3,5),(5,7),(3,5,7))],
                      'semiprimes':[semiprime(*ps) for ps in ((11,13),(17,19),(29,37),(43,47))]},
                     indent=2,sort_keys=True))
