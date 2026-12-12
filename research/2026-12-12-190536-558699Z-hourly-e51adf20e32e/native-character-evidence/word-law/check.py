"""Preregistered exact hidden-prime gate and independent forward-law grading."""
from fractions import Fraction
from itertools import product,combinations
from math import isqrt,prod
import json
from sampler import HiddenPrimeWords,field_law,gate,rational_weights


def chi(x,p):
    x%=p
    if x==0:return 0
    return 1 if pow(x,(p-1)//2,p)==1 else -1


def reference_joint(p,k):
    # Explicit independent zero fills, unlike the production Walsh path.
    out={};marg={v:Fraction() for v in product((-1,1),repeat=k)}
    for T in range(p):
        raw=[chi(T-i,p) for i in range(k)]
        zero=[i for i,x in enumerate(raw) if x==0]
        for coins in product((-1,1),repeat=len(zero)):
            row=raw[:]
            for i,x in zip(zero,coins):row[i]=x
            row=tuple(row);mass=Fraction(1,p*(1<<len(zero)))
            out[T,row]=out.get((T,row),Fraction())+mass;marg[row]+=mass
    return out,marg


def prime(p):
    return p>=2 and all(p%d for d in range(2,isqrt(p)+1))


def gate_controls():
    cases=[(9,3),(27,3),(125,5),(257**2,257),(257*521,257),
           (257**2*263,257),(257*65537,257),(4099**2,4099),(4099**3,4099)]
    results=[];total_tickets=off_tickets=opened_tickets=0
    for n,pref in cases:
        assert prime(pref) and n%pref==0 and all(n%d for d in range(3,pref,2))
        for k in (2,3):
            model=HiddenPrimeWords(n,k);_,reference=reference_joint(pref,k)
            total={v:Fraction() for v in reference};opened=0;divisions=0;types=set();kernels=set()
            for ticket in range(1,model.D+1):
                before=model.field_builds
                law,meta=model.branch(ticket)
                expected=Fraction(ticket,model.D)<=gate(k,pref.bit_length()-1)
                assert meta['opened']==expected
                if meta['opened']:
                    assert meta['p']==pref;opened+=1;types.add(meta['method'])
                else:
                    assert model.field_builds==before
                labels,weights,den=rational_weights(law)
                assert all(Fraction(w,den)==law[v] for v,w in zip(labels,weights))
                kernels.add(tuple(law[v] for v in reference))
                for v,mass in law.items():total[v]+=mass/model.D
                divisions+=meta['divisions']
            assert total==reference and model.field_builds==1
            assert Fraction(opened,model.D)==gate(k,pref.bit_length()-1)
            total_tickets+=model.D;opened_tickets+=opened;off_tickets+=model.D-opened
            results.append(dict(n=n,k=k,reference_p=pref,grid_size=model.D,gate=str(Fraction(opened,model.D)),
                opened_tickets=opened,fair_tickets=model.D-opened,trial_divisions=divisions,
                field_builds=model.field_builds,methods=sorted(types),distinct_branch_laws=len(kernels),
                probabilities=[str(reference[v]) for v in reference],exact_match=True))
    return dict(cases=results,total_tickets=total_tickets,opened_tickets=opened_tickets,
                fair_tickets=off_tickets)


def field_controls():
    transform_count=quartics=pointwise=pattern_counts=conditional_cells=zero_likelihood_cells=0
    report=[]
    for p in (7,11,257,4099):
        assert prime(p)
        k=4;joint,marg=reference_joint(p,k);walsh,_=field_law(p,k)
        assert walsh==marg
        for size in (2,4):
            for roots in combinations(range(k),size):
                original=sum(chi(prod(x-b for b in roots),p) for x in range(p))
                for a in roots:
                    transformed=sum(chi(prod(1+(a-b)*z for b in roots if b!=a),p) for z in range(p))
                    assert original==transformed-1
                    seen=set()
                    for z in range(1,p):
                        x=(a+pow(z,-1,p))%p
                        assert x!=a and x not in seen;seen.add(x)
                        assert chi(prod(x-b for b in roots),p)==chi(prod(1+(a-b)*z for b in roots if b!=a),p)
                        pointwise+=1
                    assert seen==set(range(p))-{a}
                    transform_count+=1;quartics+=int(size==4)
        positive=0
        for v,mass in marg.items():
            pattern_counts+=1
            if mass==0:continue
            positive+=1
            conditioned_sum=Fraction()
            for T in range(p):
                likelihood=Fraction(prod(1+v[i]*chi(T-i,p) for i in range(k)),1<<k)
                actual=joint.get((T,v),Fraction())
                assert likelihood/p==actual
                conditioned=actual/mass
                assert conditioned==likelihood/(p*mass)
                conditioned_sum+=conditioned;conditional_cells+=1
                zero_likelihood_cells+=int(likelihood==0)
            assert conditioned_sum==1
        report.append(dict(p=p,positive_patterns=positive,probabilities=[str(marg[v]) for v in marg]))
    return dict(fields=report,even_degree_root_transforms=transform_count,quartic_root_transforms=quartics,
       pointwise_bijection_checks=pointwise,patterns=pattern_counts,conditional_cells=conditional_cells,
       zero_likelihood_cells=zero_likelihood_cells)


if __name__=='__main__':
    print(json.dumps(dict(gates=gate_controls(),fields=field_controls()),indent=2,sort_keys=True))
