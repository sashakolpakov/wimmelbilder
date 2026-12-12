"""Predeclared exact posterior and Haar-TV checks; no Monte Carlo."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd,prod
import json
from orbit import chi,order,phi,local,weight_order,weight_parent,direct_global,stringify


def literal_local(p,k):
    parents=list(range(1,p));addresses={u:tuple(pow(u,i+1,p) for i in range(k)) for u in parents}
    counters={u:Counter() for u in parents}
    for coeff in product(range(p),repeat=k):
        values=[]
        for x in range(p):
            z=1
            for c in reversed(coeff):z=(z*x+c)%p
            values.append(chi(z,p))
        for u in parents:counters[u][tuple(values[x] for x in addresses[u])]+=1
    orders=Counter(order(u,p) for u in parents)
    assert orders=={r:phi(r) for r in range(1,p) if (p-1)%r==0}
    records=[];sum_z=F(0)
    for signs in product((-1,1),repeat=k):
        raw=[]
        for u in parents:
            count=sum(n*prod(1+e*s for e,s in zip(signs,word)) for word,n in counters[u].items())
            w=F(count,p**k)
            assert w==weight_parent(p,k,signs,u)==weight_order(p,k,signs,order(u,p))
            raw.append(w)
        row=local(p,k,signs)
        assert row['Z']==sum(raw,F(0))/(p-1)
        assert row['alpha']==raw[0]/sum(raw,F(0))
        sum_z+=row['Z']
        records.append({'signs':''.join('+' if s==1 else '-' for s in signs),**row})
    assert sum_z==2**k
    return {'p':p,'k':k,'coefficient_parent_pairs':p**k*(p-1),'sign_parent_checks':2**k*(p-1),
            'order_counts':orders,'posteriors':records}


def all_square(parts):
    p=min(p for p,e in parts);k=p.bit_length();words={q:(1,)*k for q,e in parts}
    got=direct_global(parts,k,words)
    return {'parts':parts,'k':k,'local_alpha':{q:local(q,k,words[q])['alpha'] for q,e in parts},**got}


def scramble_case(p,q,pure):
    other=q if pure==p else p;n=p*q;k=pure.bit_length()
    c=next(c for c in range(1,n) if gcd(c,n)==1 and chi(c,pure)==1 and chi(c,other)==-1)
    avg_split=avg_extract=avg_other=F(0);rows=[]
    for bits in product((0,1),repeat=k):
        words={pure:(1,)*k,other:tuple((-1)**b for b in bits)}
        got=direct_global(((p,1),(q,1)),k,words)
        alpha=local(pure,k,words[pure])['alpha'];beta=local(other,k,words[other])['alpha']
        assert got['pure_extraction'][pure]==alpha*(1-beta)
        avg_split+=got['split'];avg_extract+=got['pure_extraction'][pure];avg_other+=beta
        rows.append({'bits':bits,'split':got['split'],'pure_extraction':got['pure_extraction'][pure],
                     'other_alpha':beta})
    return {'n':n,'pure_prime':pure,'other_prime':other,'C':c,'k':k,
            'mean_split':avg_split/2**k,'mean_pure_extraction':avg_extract/2**k,
            'mean_other_alpha':avg_other/2**k,'targets':rows}


def haar_case(parts,k):
    ps=[p for p,e in parts];signs=list(product((-1,1),repeat=k))
    gs={p:local(p,k,(1,)*k)['generic'] for p in ps}
    if not all(gs.values()):return None
    haar=true=norm=F(0);max_tv=F(0)
    for ss in product(signs,repeat=len(ps)):
        zs=[local(p,k,s)['Z'] for p,s in zip(ps,ss)]
        tv=1-prod(gs[p]/z for p,z in zip(ps,zs))
        haar+=tv;true+=prod(zs)*tv;norm+=prod(zs);max_tv=max(max_tv,tv)
    den=2**(k*len(ps));haar/=den;true/=den
    assert norm==den
    expected=1-prod(sum((local(p,k,s)['generic_post'] for s in signs),F(0))/2**k for p in ps)
    prior=1-prod(gs.values())
    assert haar==expected and true==prior and haar<=prior
    planted=1-prod(local(p,k,(1,)*k)['generic_post'] for p in ps)
    return {'n':prod(p**e for p,e in parts),'parts':parts,'k':k,'haar_mean_tv':haar,
            'actual_output_mean_tv':true,'prior_short_probability':prior,'all_plus_tv':planted,'max_tv':max_tv}


def main():
    literal=[literal_local(p,k) for p in (3,5,7,11,13) for k in (2,3,4)]
    ns=[((5,1),(7,1)),((5,1),(11,1)),((7,1),(11,1)),((7,1),(13,1)),((5,2),(7,1)),((3,2),(5,1))]
    bounds=[]
    for p in (3,5,7,11,13,17,19):
        for k in range(2,33):
            w1=weight_order(p,k,(1,)*k,1);w2=weight_order(p,k,(1,)*k,2)
            assert w2>=F(p-1,2*p)*w1
            row=local(p,k,(1,)*k)
            assert row['alpha']<=F(2*p,3*p-1)
        bounds.append({'p':p,'k_range':[2,32],'uniform_alpha_bound':F(2*p,3*p-1)})
    out={'literal_local':literal,'literal_coefficient_parent_pairs':sum(x['coefficient_parent_pairs'] for x in literal),
         'literal_sign_parent_checks':sum(x['sign_parent_checks'] for x in literal),
         'all_square':[all_square(parts) for parts in ns],
         'independent_bit_targets':[scramble_case(p,q,pure) for p,q in ((5,7),(5,11),(7,11),(7,13)) for pure in (p,q)],
         'haar_tv':[r for parts in ns for k in (2,3,4) if (r:=haar_case(parts,k)) is not None],
         'order_two_bounds':bounds}
    print(json.dumps(stringify(out),sort_keys=True,indent=2))

if __name__=='__main__':main()
