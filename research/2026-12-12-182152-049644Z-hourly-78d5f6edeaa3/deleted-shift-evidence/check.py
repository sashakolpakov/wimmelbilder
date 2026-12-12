"""One-deletion census, and known-factor generation separated from blind decoding."""
from fractions import Fraction
from math import gcd, isqrt
import json
import numpy as np


def prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n) + 1))


def table(ell):
    vals = [-1]*ell
    vals[0] = 0
    for i in range(1, ell):
        vals[i*i % ell] = 1
    return vals


def err_fraction(z):
    return {'exact':str(z), 'decimal':float(z)}


def small():
    totals = dict(arms=0, repeated_base_arms=0, plus_arms=0, minus_arms=0,
                  native_fill_atoms=0, full_deleted_fibers=0,
                  exceptional_deleted_shifts=0, gram_entries=0, clipped_frame_witnesses=0)
    for p,q in [(5,7),(5,5),(5,15),(7,55),(17,23),(101,103)]:
        n = p*q
        for ell in range(7,84,4):
            if not prime(ell) or n % ell == 0:
                continue
            chi = table(ell)
            eps = -chi[n%ell]
            d = eps*n % ell
            s = (p+eps*q) % ell
            totals['arms'] += 1
            totals['plus_arms' if eps==1 else 'minus_arms'] += 1
            totals['repeated_base_arms'] += gcd(p,q)>1
            signed = []
            preimages = [[] for _ in range(ell)]
            w = [((17*u*u+3*u+1)%11)-5 for u in range(1,ell)]
            for u in range(1,ell):
                c = (u+d*pow(u,-1,ell))%ell
                preimages[c].append(u)
                target = -chi[u]*chi[(c+s)%ell]
                score=0
                for a in range(1,ell):
                    if a == u:
                        continue
                    raw = chi[(a+p)*(a+eps*q)%ell]
                    for fill in (-1,1):
                        score += raw if raw else fill
                        totals['native_fill_atoms'] += 1
                assert score == 2*target
                totals['full_deleted_fibers'] += 1
                totals['exceptional_deleted_shifts'] += target==0
                signed.append(score)
            exact_tv = Fraction(sum(map(abs,signed)), 4*(ell-1)*(ell-2))
            forecast = (1 - Fraction(2,ell-1)) / (2*(ell-2))
            assert exact_tv == forecast and all(len(c) in (0,2) for c in preimages)
            for t in range(ell):
                for h in range(ell):
                    gram=sum(chi[(v+t)%ell]*chi[(v+h)%ell] for v in range(ell))
                    assert gram == (ell-1 if t==h else -1)
                    totals['gram_entries']+=1
            pull=[sum(-w[u-1]*chi[u] for u in arr) for arr in preimages]
            scores=[sum(k*chi[(c+t)%ell] for c,k in enumerate(pull)) for t in range(ell)]
            assert sum(x*x for x in scores) == ell*sum(x*x for x in pull)-sum(pull)**2
            assert sum(x*x for x in scores) <= 2*ell*sum(x*x for x in w)
            totals['clipped_frame_witnesses']+=1
    return totals


def choose_arms(n):
    P=1
    arms=[]
    ell=263
    while P<=n*n:
        if prime(ell) and gcd(ell,n)==1:
            arms.append(ell)
            P*=ell
        ell+=4
    return arms


def public_geometry(n,ell):
    ch=np.asarray(table(ell),dtype=np.int64)
    eps=-int(ch[n%ell]); d=eps*n % ell
    us=np.arange(1,ell,dtype=np.int64)
    cs=np.asarray([(u+d*pow(u,-1,ell))%ell for u in range(1,ell)],dtype=np.int64)
    return eps,ch,us,cs


def known_factor_histograms(p,q,arms,N,noisy,rng):
    """Hierarchical iid-record generator; signs are binary64 binomial probabilities."""
    K=len(arms)
    arm_counts=rng.multinomial(N,np.full(K,1/K))
    hists=[]
    baseline=tv=Fraction()
    for ix,(ell,na) in enumerate(zip(arms,arm_counts)):
        eps,ch,us,cs=public_geometry(p*q,ell)
        native=(p+eps*q)%ell
        pattern=-ch[us]*ch[(cs+native)%ell]
        forged=noisy and ix in (2,5)
        signed=-ch[us]*ch[(cs+native+1)%ell] if forged else pattern
        den=2*(ell-2) if noisy and not forged else ell-2
        ncell=rng.multinomial(int(na),np.full(ell-1,1/(ell-1)))
        pos=rng.binomial(ncell,(1+signed/den)/2)
        diff=2*pos-ncell
        hists.append(diff)
        baseline+=Fraction(sum(abs(int(z)) for z in pattern), 2*K*(ell-1)*(ell-2))
        tv+=Fraction(sum(abs(int(t)*den-int(f)*(ell-2)) for t,f in zip(pattern,signed)),
                      2*K*(ell-1)*(ell-2)*den)
    assert sum(int(k) for k in arm_counts)==N
    return hists,baseline,tv


def convergents(a,b):
    x2,x1,y2,y1=0,1,1,0
    while b:
        k,rem=divmod(a,b)
        x2,x1=x1,k*x1+x2
        y2,y1=y1,k*y1+y2
        yield x1,y1
        a,b=b,rem


def from_crt(n,residues):
    x,M=0,1
    for ell,h in residues:
        x+=M*((h-x)*pow(M,-1,ell)%ell)
        M*=ell
    tried=0
    for a,b in convergents(x,M):
        if (a*M)%b:
            continue
        H=x-a*M//b
        if H<2*n or H>=n*n:
            continue
        tried+=1
        s,t=isqrt(H+2*n),isqrt(H-2*n)
        if s*s==H+2*n and t*t==H-2*n and (s-t)%2==0:
            d=(s-t)//2
            if 1<d<n and n%d==0:
                return (d,n//d),tried,M.bit_length()
    return None,tried,M.bit_length()


def blind(n,arms,N,hists):
    K=len(arms)
    rows=[]
    residues=[]
    for ell,signed in zip(arms,hists):
        eps,ch,us,cs=public_geometry(n,ell)
        scale=K*(ell-1)*(ell-2)
        assert max(abs(int(x))*scale for x in signed)<2**63 and N*(ell-1)<2**63
        capped=np.clip(signed*scale,-N,N)
        coefs=-capped*ch[us]
        scores=np.asarray([int(np.dot(coefs,ch[(cs+t)%ell])) for t in range(ell)])
        t=int(np.argmax(scores))
        best=int(scores[t])
        second=max(int(c) for i,c in enumerate(scores) if i!=t)
        rows.append((ell,t,Fraction(best-second,N*(ell-1))))
        residues.append((ell,(t*t-2*eps*n)%ell))
    factors,tried,bits=from_crt(n,residues)
    return factors,tried,bits,rows


def large():
    p=664613997892457936451903530140184963
    q=996920996838686904677855295210326351
    n=p*q
    arms=choose_arms(n)
    K=len(arms); N=K*32*(max(arms)-2)**3
    out={'bits':n.bit_length(),'n':str(n),'arms':K,'range':[arms[0],arms[-1]],
         'represented_records_per_stream':N,'signed_histogram_cells':sum(ell-1 for ell in arms)}
    for noisy,seed in [(False,12121810),(True,12121811)]:
        hists,w,tv=known_factor_histograms(p,q,arms,N,noisy,np.random.Generator(np.random.PCG64(seed)))
        fact,tried,bits,rows=blind(n,arms,N,hists)
        errors=[]
        for ix,(ell,t,_) in enumerate(rows):
            eps=-table(ell)[n%ell]
            s=(p+eps*q)%ell
            if t!=s:
                errors.append(dict(arm_index=ix,ell=ell,epsilon=eps,true=s,recovered=t))
        out['noisy' if noisy else 'clean']={
            'seed':seed,'w':err_fraction(w),'full_TV':err_fraction(tv),'TV_ratio':err_fraction(tv/w),
            'forged_indices':[2,5] if noisy else [],'trace_errors':errors,
            'minimum_normalized_winner_gap':err_fraction(min(g for _,_,g in rows)),
            'verified_factors':[str(d) for d in fact] if fact else None,
            'tested_CRT_integer_candidates':tried,'CRT_product_bits':bits}
    return out


if __name__=='__main__':
    print(json.dumps({'small':small(),'large':large()},sort_keys=True,indent=2))
