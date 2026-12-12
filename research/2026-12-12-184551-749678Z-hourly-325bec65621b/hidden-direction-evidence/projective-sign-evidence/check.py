"""Exact cyclic Fourier-template signs, literal deletion laws, and a blind CRT fixture."""
from collections import Counter
from functools import lru_cache
from math import isqrt, prod
import json
from flint import fmpz, fmpz_poly


def prime(v): return bool(fmpz(v).is_prime())


def distinct_factors(v):
    answer=[]
    d=2
    while d*d<=v:
        if v%d==0:
            answer.append(d)
            while v%d==0: v//=d
        d+=1
    if v>1: answer.append(v)
    return answer


def direct(ell, chi, delta, y):
    return sum((y*v%ell)*chi[(1+v)%ell] for v in range(1,ell) if chi[v]==-delta)


@lru_cache(maxsize=32)
def data(ell):
    m=ell-1
    divisors=distinct_factors(m)
    g=next(a for a in range(2,ell) if all(pow(a,m//d,ell)!=1 for d in divisors))
    xs=[pow(g,j,ell) for j in range(m)]
    logs={v:j for j,v in enumerate(xs)}
    ch=[0]*ell
    for j,x in enumerate(xs):ch[x]=1 if j%2==0 else -1
    full={}; signs={}
    for delta in (-1,1):
        rev=[0]*m
        for j,x in enumerate(xs):
            if ch[x]==-delta: rev[-j%m]=ch[(1+x)%ell]
        conv=fmpz_poly(xs)*fmpz_poly(rev)
        vals=tuple(int(conv[j]+conv[j+m]) for j in range(m))
        assert all(z%ell==(-delta)*((ell-1)//2)**2*x%ell for x,z in zip(xs,vals))
        assert all(vals[(j+m//2)%m]==ell*((delta-1)//2)-val for j,val in enumerate(vals))
        assert all(vals)
        full[delta]=vals
        signs[delta]=bytes(int(z>0) for z in vals)
    return xs,logs,ch,full,signs


def flip(b): return b.translate(bytes.maketrans(bytes([0,1]),bytes([1,0])))


def shifts(table,word):
    doubled=table+table[:-1]
    j=doubled.find(word)
    while j!=-1:
        yield j
        j=doubled.find(word,j+1)


def projective(table,word):
    return (list(shifts(table,word)),list(shifts(table,flip(word))))


def census():
    sets={}; summary={-1:Counter(),1:Counter()}
    cross=[]; comparisons=0
    for ell in range(7,212,4):
        if not prime(ell):continue
        xs,_,chi,arrays,signs=data(ell)
        rec={}
        for delta in (-1,1):
            for x,y in zip(xs,arrays[delta]):
                assert y==direct(ell,chi,delta,x)
                comparisons+=1
            plus,minus=projective(signs[delta],signs[delta])
            subgroup=sorted(xs[i] for i in plus+minus)
            assert 1 in subgroup and all((a*b)%ell in subgroup for a in subgroup for b in subgroup)
            rec[delta]=dict(order=len(subgroup),positive=len(plus),negative=len(minus),multipliers=subgroup)
            summary[delta][len(subgroup)]+=1
        plus,minus=projective(signs[1],signs[-1])
        if plus or minus:
            cross.append(dict(ell=ell,positive_multipliers=[xs[j] for j in plus],
                              negative_multipliers=[xs[j] for j in minus]))
        sets[ell]=rec
    return dict(primes=len(sets),direct_comparisons=comparisons,by_order=summary,
                cross_template=cross,stabilizers=sets)


def native_small():
    counts=Counter()
    for p,q in [(3,5),(5,5),(3,9),(5,7),(7,7),(11,11),(37,43)]:
        n=p*q
        for ell in [7,11,19,23,31,43]:
            if n%ell==0:continue
            xs,logs,chi,arr,_=data(ell)
            delta=chi[p%ell];orient=-chi[(1+p)%ell]
            counts['eligible_arms']+=1
            if not orient:counts['exceptional_arms']+=1
            for r0 in xs:
                M=n*r0
                combined=0
                for t in range(1,ell):
                    if chi[t]!=-chi[M%ell]: continue
                    pair=[]
                    for r in (t,ell-t):
                        eps=-chi[M*r%ell]
                        assert eps*r%ell==t
                        raw=sum(chi[(a+p)*(a+eps*q*r0*r)%ell] for a in range(2,ell))
                        pair.append(raw);counts['native_terms']+=ell-2
                    assert pair[0]==pair[1]
                    combined+=t*sum(pair)
                y=pow((q*r0)%ell,-1,ell)
                assert combined==2*orient*arr[delta][logs[y]]
                counts['physical_outer_addresses']+=1
                if not orient:
                    assert combined==0
                    counts['flat_addresses']+=1
    return counts


def fixture(p,q,start):
    n=p*q; modulus=1; records=[]; ell=start
    while modulus<=n**5:
        if prime(ell) and n%ell:
            xs,logs,ch,_,signs=data(ell)
            native=pow(q,-1,ell)
            delta=ch[p%ell];orient=-ch[(1+p)%ell]
            if orient:
                s=native
            else:
                s=next(a for a in range(1,ell) if a!=native and (1+n*a)%ell)
                delta=ch[n*s%ell];orient=-ch[(1+n*s)%ell]
            j=logs[s]
            word=signs[delta][j:]+signs[delta][:j]
            if orient==-1: word=flip(word)
            if (1+p)%ell:
                for k in (0,len(xs)//2,len(xs)-1):
                    v=direct(ell,ch,delta,s*xs[k]%ell)
                    assert word[k]==int((-ch[(1+p)%ell])*v>0)
            records.append((ell,word))
            modulus*=ell
        ell+=4
    return records


def convergents(a,b):
    an,ac,bn,bc=0,1,1,0
    while b:
        k,r=divmod(a,b)
        x,y=k*ac+an,k*bc+bn
        yield x,y
        an,ac,bn,bc=ac,x,bc,y
        a,b=b,r


def decode(n,records):
    x=0;mod=1;kept={};erasures=[]; profile=Counter();projection=Counter()
    for ell,word in records:
        xs,_,chi,_,signs=data(ell)
        possible=set();unfiltered=set()
        for delta in (-1,1):
            for o,js in zip((1,-1),projective(signs[delta],word)):
                for j in js:
                    s=xs[j]
                    unfiltered.add(s)
                    if chi[n*s%ell]==delta and -chi[(1+n*s)%ell]==o:
                        possible.add(pow(s,-2,ell))
        profile[len(unfiltered)]+=1;projection[len(possible)]+=1
        if len(possible)!=1:
            erasures.append(ell)
            continue
        z=possible.pop()
        x+=mod*((z-x)*pow(mod,-1,ell)%ell)
        mod*=ell
        kept[ell]=z
    trials=[]
    for a,b in convergents(x,mod):
        quotient,r=divmod(a*mod,b)
        if r:continue
        h=x-quotient
        if not 4<=h<n*n:continue
        t=isqrt(h)
        trials.append(dict(denominator=b,guessed_square=h,exact_square=t*t==h))
        if t*t==h and 1<t<n and n%t==0:
            return sorted((t,n//t)),kept,erasures,profile,projection,trials
    return None,kept,erasures,profile,projection,trials


def integration(p,q,lower):
    n=p*q
    records=fixture(p,q,lower)
    got,kept,erased,counts,projection,trials=decode(n,records)
    wrong=[ell for ell,z in kept.items() if z!=q*q%ell]
    bad=[ell for ell,_ in records if (1+p)%ell==0]
    assert set(wrong)<=set(bad)
    return dict(bits=n.bit_length(),n=n,arms=len(records),range=[records[0][0],records[-1][0]],
                addressed_directions=sum(ell-1 for ell,_ in records),native_exceptional=bad,
                corrupted_retained=wrong,erasures=erased,provisional_list_sizes=counts,
                consistency_filtered_square_list_sizes=projection,retained_modulus_bits=prod(kept).bit_length(),
                tried_square_candidates=trials,blind_result=got,success=got==[p,q])


if __name__=='__main__':
    small=census()
    physical=native_small()
    a=integration(8796093110239,17592186220507,19)
    b=integration(664613997892457936451903530140184963,996920996838686904677855295210326351,263)
    print(json.dumps(dict(census=small,physical=physical,integrated=[a,b]),indent=2,sort_keys=True))
