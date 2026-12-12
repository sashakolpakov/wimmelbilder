"""One observed member of each opposite outer-address pair, including a hostile choice."""
from collections import Counter
from fractions import Fraction as F
from math import isqrt, prod
from random import Random
import json
from check import convergents, data, prime


def choose(ell,s,delta):
    xs,logs,_,arr,_=data(ell)
    gs=arr[delta]; gen=logs[s]; order=ell-1
    selected=[]
    for y in range(1,(ell+1)//2):
        z=ell-y
        first=abs(gs[(gen+logs[y])%order])
        other=abs(gs[(gen+logs[z])%order])
        selected.append(y if first<=other else z)
    return selected


def measured(ell,s,delta,sites):
    xs,logs,_,arr,_=data(ell)
    gs=arr[delta]; j=logs[s]; ord=ell-1
    survived=sum(abs(gs[(j+logs[y])%ord]) for y in sites)
    full=sum(abs(a) for a in gs)
    assert len(sites)==ord//2 and len(set(sites)|{ell-u for u in sites})==ord
    assert 4*survived >= 2*full-ell*ord
    if delta==1: assert 2*survived==full
    return F(survived,full)


def lower_census():
    arms=Counter();below=[];ties=Counter();mins={1:F(1),-1:F(1)}
    for ell in range(7,212,4):
        if not prime(ell): continue
        xs,logs,_,arr,_=data(ell)
        for d in (-1,1):
            chosen=choose(ell,1,d)
            frac=measured(ell,1,d,chosen);mins[d]=min(mins[d],frac)
            ties[d]+=sum(abs(arr[d][logs[x]])==abs(arr[d][logs[ell-x]]) for x in chosen)
            arms[d]+=1
            if frac<F(1,4): below.append([ell,d,str(frac)])
    return dict(checked_by_delta=arms,ties=ties,minimum={a:str(b) for a,b in mins.items()},
                below_quarter=below)


def potential(n,ell,rec):
    xs,logs,chi,_,tables=data(ell); m=ell-1
    points=[(logs[y],b) for y,b in rec]
    allres=set(); residues=set()
    for delta in (-1,1):
        tbl=tables[delta]
        for j,s in enumerate(xs):
            o=(1 if tbl[(j+points[0][0])%m]==points[0][1] else -1)
            if any((tbl[(j+k)%m]==b)!=(o==1) for k,b in points[1:]):
                continue
            allres.add(s)
            if chi[n*s%ell]==delta and -chi[(1+n*s)%ell]==o:
                residues.add(pow(s,-2,ell))
    return allres,residues


def fixture(p,q,start,cap=None):
    n=p*q; product=1; ell=start; rec=[]
    while product<=n**5 and (cap is None or len(rec)<cap):
        if prime(ell) and n%ell:
            xs,logs,chi,_,tables=data(ell)
            s=pow(q,-1,ell)
            if (1+p)%ell==0: s=next(t for t in range(1,ell) if t!=s and (1+n*t)%ell)
            d=chi[n*s%ell];orient=-chi[(1+n*s)%ell]
            sites=choose(ell,s,d)
            measured(ell,s,d,sites)
            tbl=tables[d]; j=logs[s]
            readings=[(y,int(bool(tbl[(j+logs[y])%(ell-1)])==(orient==1))) for y in sites]
            rec.append((ell,readings)); product*=ell
        ell+=4
    return rec


def blind(n,records):
    x=0;mod=1; kept={};erased=[];raw=Counter();graded=Counter()
    for ell,obs in records:
        c,square=potential(n,ell,obs)
        raw[len(c)]+=1;graded[len(square)]+=1
        if len(square)!=1:
            erased.append(ell);continue
        v=next(iter(square));kept[ell]=v
        x+=mod*((v-x)*pow(mod,-1,ell)%ell);mod*=ell
    trials=[]
    for a,b in convergents(x,mod):
        quot,rem=divmod(a*mod,b); h=x-quot
        if rem or not 4<=h<n*n:continue
        d=isqrt(h)
        trials.append(dict(den=b,square_candidate=h,square=d*d==h))
        if d*d==h and 1<d<n and n%d==0:
            return sorted((d,n//d)),kept,erased,raw,graded,trials
    return None,kept,erased,raw,graded,trials


def hostile(p,q,start,cap=None):
    rec=fixture(p,q,start,cap);n=p*q
    if cap:
        store={};erased=[];raw=Counter();graded=Counter()
        for ell,obs in rec:
            c,z=potential(n,ell,obs);raw[len(c)]+=1;graded[len(z)]+=1
            if len(z)!=1:erased.append(ell)
            else:store[ell]=next(iter(z))
        ans=None;trials=[]
    else:
        ans,store,erased,raw,graded,trials=blind(n,rec)
    wrong=[ell for ell,z in store.items() if z!=q*q%ell]
    bad=[ell for ell,_ in rec if (p+1)%ell==0]
    assert set(wrong)<=set(bad)
    return dict(bits=n.bit_length(),arms=len(rec),directions=sum(len(w) for _,w in rec),
                range=[rec[0][0],rec[-1][0]],raw_sizes=raw,square_sizes=graded,erasures=erased,
                native_exceptional=bad,corrupt_retained=wrong,retained_bits=prod(store).bit_length(),
                global_requested=cap is None,blind_result=ans,trials=trials)


def literal():
    ell=83;p=5;q=7;n=p*q;h=(ell-3)//4
    lo=((1<<(h-1))+n-1)//n;hi=((1<<h)-1)//n
    xs,logs,chi,_,tbl=data(ell); s=pow(q,-1,ell); d=chi[p];o=-chi[1+p]
    rng=Random(12121839);trials=0; addresses=[];raw=[];dirs=[];classes=Counter()
    for j in range(1,(ell+1)//2):
        possible=[v for z in (j,ell-j) for v in range(lo+(z-lo)%ell,hi+1,ell) if v%2]
        for _ in range(10000):
            r=rng.choice(possible);trials+=1
            if prime(r):break
        else: raise RuntimeError('registered prime cap exhausted')
        assert r>n and (n*r).bit_length()==h
        bit=(tbl[d][logs[s*pow(r,-1,ell)%ell]]>0)==(o==1)
        y=pow(r,-1,ell);raw.append(r);addresses.append(y);dirs.append((y,int(bit)))
        classes['smaller' if r%ell==j else 'larger']+=1
    mass=measured(ell,s,d,addresses)
    _,square=potential(n,ell,dirs)
    assert q*q%ell in square
    return dict(ell=ell,h=h,n=n,prime_pads=raw,certified_pads=len(raw),odd_proposals=trials,
                present_square_residues=sorted(square),true_q_square=q*q%ell,
                signed_class_counts=classes,fraction_of_full_mass=str(mass))


if __name__=='__main__':
    one=hostile(8796093110239,17592186220507,19)
    two=hostile(664613997892457936451903530140184963,996920996838686904677855295210326351,263,cap=8)
    print(json.dumps(dict(census=lower_census(),hostile=[one,two],literal=literal()),
                     indent=2,sort_keys=True))
