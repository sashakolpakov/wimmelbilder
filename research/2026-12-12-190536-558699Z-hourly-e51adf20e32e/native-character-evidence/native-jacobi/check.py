from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt
import json


def table(p):
    squares={u*u % p for u in range(1,p)}
    return [0 if u==0 else (1 if u in squares else -1) for u in range(p)]


def raw(t, chi, k):
    return tuple(chi[(t-i)%len(chi)] for i in range(k))


def tally(out, pword, qword, coins, factor):
    for bits in coins:
        jacobi=tuple(a*b if a*b else c for a,b,c in zip(pword,qword,bits))
        out[pword,jacobi] += factor


def joint(p,q,k):
    cp,cq=table(p),table(q)
    signs=list(product((-1,1),repeat=k))
    direct=Counter()
    for x in range(p*q):
        first=raw(x,cp,k)
        values=[cp[(x-i)%p]*cq[(x-i)%q] for i in range(k)]
        for bits in signs:
            jac=tuple(t if t else f for t,f in zip(values,bits))
            direct[first,jac]+=1
    hp=Counter(raw(t,cp,k) for t in range(p))
    hq=Counter(raw(t,cq,k) for t in range(q))
    mixed=Counter()
    for a,hits in hp.items():
        for b,count in hq.items():
            tally(mixed,a,b,signs,hits*count)
    assert mixed==direct
    positive=0
    for j in signs:
        denom=sum(direct[a,j] for a in hp)
        if denom:
            assert [Fraction(direct[a,j],denom) for a in hp] == [
                Fraction(mixed[a,j],sum(mixed[b,j] for b in hp)) for a in hp]
            positive+=1
    return dict(p=p,q=q,k=k,positive_Jacobi_words=positive,
                full_mass_cells=len(direct),physical_fill_records=p*q*(2**k))


def larger_gate():
    p,k=257,2
    B=k*(1<<k)
    g=lambda j:min(Fraction(1),Fraction(2*B,1<<(j//2)))
    # Both gates are 1 at this particular input. The exact raw mixture
    # remains valid; a second larger case below exercises a partial gate.
    rows=[]
    for q in (521,4099):
        n=p*q;j0=isqrt(n).bit_length()-1;jq=q.bit_length()-1;den=1<<(jq//2)
        cp=table(q);h=Counter(raw(t,cp,k) for t in range(q))
        vals=list(product((-1,0,1),repeat=k));off=Counter();found=repair=0
        probs={w:Fraction(h[w],q) for w in vals}
        flat={w:(Fraction(1,1<<k) if 0 not in w else Fraction(0)) for w in vals}
        for t in range(1,den+1):
            reached=Fraction(t,den)<=g(j0)
            use=Fraction(t,den)<=g(jq)
            assert not use or reached
            found+=int(reached);repair+=int(use)
            for w in vals:
                mass=(probs[w]-(1-g(jq))*flat[w])/g(jq) if use else flat[w]
                assert mass>=0
                off[w]+=mass/den
        assert off==probs
        rows.append(dict(p=p,q=q,tickets=den,find=found,repair=repair))
    return rows


if __name__=="__main__":
    cases=[joint(p,q,k) for p,q in ((3,5),(5,7),(7,11),(11,17),(17,67),(19,71)) for k in (2,3)]
    print(json.dumps(dict(joint=cases,larger_prime=larger_gate()),indent=2,sort_keys=True))
