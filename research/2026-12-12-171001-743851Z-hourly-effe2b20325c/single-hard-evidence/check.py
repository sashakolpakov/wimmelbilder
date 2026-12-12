"""Finite controls for the discrete, Haar and common-resonance branches."""
from fractions import Fraction as F
from math import gcd,isqrt
from collections import Counter
from flint import fmpz
import json
from hard_sampler import Ticket,native_cdf,common_cdf,sample,least_to
from address_base import sample_pad
from random import Random

def run():
    bounded=0
    for n in range(25,530,2):
        for M in range(1,isqrt(n)+3):
            truth=next((d for d in range(2,min(M,isqrt(n))+1) if n%d==0),None)
            assert least_to(n,M)==truth
            bounded+=1
    paths=Counter()
    grade=0
    cdf_checks=0
    joint=0
    for n,p,c in ((25,5,29),(35,5,83),(49,7,59),(77,7,97),(125,5,137),(143,11,149),(245,5,251),(385,5,397)):
        s=(p-1)//2
        cuts=(F(1,17),F(5,16),F(3,5))
        for a in (0,c,-c,1,-1,2,-2,n,-n,p,c-p,(c+n)//2,(c-n)//2,2**70+3):
            score=Counter((a*((-2*(i-j))*pow(p,-1,c)%c))%c for i in range(s-1) for j in range(s))
            cdfs=[]
            for t in cuts:
                truth=F(sum(v for k,v in score.items() if F(k,c)<t),s*(s-1))
                assert truth==native_cdf(n,c,a,p,t)
                cdf_checks+=1
                cdfs.append(truth)
            for sem in ((True,False) if fmpz(n//p).is_prime() else (False,)):
                for seed in [1,77,223]:
                    res=sample(n,c,a,cuts,seed,semiprime=sem,max_tests=10**5,max_bounded=20000)
                    paths[res['path']]+=1
                    if 'label' in res:
                        ticket=Ticket(seed,(128*n*(1+len(cuts))).bit_length())
                        assert res['label']==sum(ticket.cell(x) for x in cdfs)
                        grade+=1
                    else:
                        assert 1<res['factor']<n and n%res['factor']==0
            # Independently check the common finite subgroup for all small h<p.
            for h in range(1,p):
                x=F((-2*a*pow(p,-1,c))%c,c)
                for z in range(-2*h*abs(a)//c-2,-2*h*abs(a)//c+3):
                    if (2*a*h+c*z)%n:continue
                    y=-F(2*a*h,c)-z
                    k=h*x-y/p
                    assert k.denominator==1 and gcd(k.numerator,h)==gcd(z,h)
                    for t,actual in zip(cuts,cdfs):
                        d=abs(actual-common_cdf(t,h,z,y))
                        assert d<=F(256,p)*(h+abs(y))
                    joint+=1
    # Quantify the resonant CDF check at much larger p without enumeration;
    # y lies near zero or has order one, depending on the pad scale.
    large=[]
    for p,q in [(1000003,1000033),(664613997892457936451903530140184963,996920996838686904677855295210326351)]:
        n=p*q;c=sample_pad(n,Random(51233))
        for multiplier in (1,1+2*(c//(4*n))):
            if multiplier%2==0:multiplier+=1
            a=(c+multiplier*n)//2
            y=-F(multiplier*n,c)
            assert F((-2*a*pow(p,-1,c))%c,c)-y/p==1
            cuts=(F(1,9),F(1,3),F(3,4))
            cert=[]
            for t in cuts:
                delta=abs(native_cdf(n,c,a,p,t)-common_cdf(t,1,-1,y))
                assert delta<=F(512,p)
                cert.append([delta.numerator,delta.denominator])
            for seed in (77,378):
                out=sample(n,c,a,cuts,seed,semiprime=True,max_tests=10**5,max_bounded=10**6)
                ticket=Ticket(seed,(128*n*(1+len(cuts))).bit_length())
                assert out['label']==sum(ticket.cell(native_cdf(n,c,a,p,t)) for t in cuts)
                paths[out['path']]+=1
                large.append(dict(n_bits=n.bit_length(),multiplier=str(multiplier),path=out['path'],tests=out['tests'],label=out['label']))
    for h in (1,2,5,9):
        for z in range(h+1):
            d=h//gcd(h,z)
            for k in range(d+1):
                assert common_cdf(F(k,d),h,z,0)==F(k,d)
    return dict(bounded_searches=bounded,small_cdfs=cdf_checks,small_same_ticket_labels=grade,common_subgroups=joint,paths=dict(paths),large=large)
if __name__=='__main__':print(json.dumps(run(),indent=2))
