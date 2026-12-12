from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, lcm
import json
from flint import acb, arb, ctx

ctx.prec = 128

def candidate_list(n, m, s, b, inverse_error):
    r = isqrt(n)
    g = gcd(s, m)
    reduced_modulus = m // g
    least_residue = min(s % m, (-s) % m)
    max_prime = min(r, 1 + 3*m*inverse_error // (2*least_residue))
    max_displacement = m*inverse_error // (2*r)
    first = -max_displacement + (-2*b + max_displacement) % g
    inverse = pow(s//g, -1, reduced_modulus)
    candidates = set()
    for j in range(first, max_displacement+1, g):
        residue = (1 + inverse * ((j+2*b)//g)) % reduced_modulus
        start = 5 + (residue-5) % reduced_modulus
        candidates.update(range(start, max_prime+1, reduced_modulus))
    return candidates

def direct_joint(n, q):
    span1, span3 = n-q, n-3*q
    den = lcm(span1, span3)
    cuts = sorted(set(range(0,den,den//span1)) | set(range(0,den,den//span3)) | {den})
    pair = Counter()
    for left,right in zip(cuts,cuts[1:]):
        pair[q + span1*left//den,3*q + span3*left//den] += right-left
    return den,pair

def slab_phase_counts(m,a,b,p,q):
    P=p-1
    s=(a+b)%m
    first = Counter((j*(s*P-2*b))%m for j in range(q))
    second = Counter()
    def clipped(z):
        return max(0,min(P-2,z))
    for k in range(P):
        for d in range(-2,1):
            weight=clipped((d+1)*P+2*k)-clipped(d*P+2*k)
            second[(s*k+b*d)%m]+=weight
    shares=[0]*m
    for r,number in first.items():
        for t,mass in second.items():
            shares[((a+3*b)*q+r+t)%m] += number*mass
    return q*P*(P-2),shares

def main():
    totals=Counter()
    for n in (25,35,49,55,77,125,175,245,343):
        p=next(d for d in range(2,isqrt(n)+1) if n%d==0)
        q=n//p
        den,law=direct_joint(n,q)
        differences=Counter()
        for (u,v),weight in law.items():
            differences[v-u]+=weight
        fair=Counter(2*k-x-y for k in range(1,q+1) for x in (0,1) for y in (0,1))
        assert set(differences)==set(fair)
        assert all(weight*4*q==fair[d]*den for d,weight in differences.items())
        totals['full_difference_distributions']+=1
        for m in range(2,min(9,isqrt(n))+1):
            roots=[acb(0,2*arb.pi()*j/m).exp() for j in range(m)]
            joint_residues=Counter()
            for (u,v),weight in law.items():
                joint_residues[u%m,v%m]+=weight
            for a in range(m):
                for b in range(m):
                    exact=[0]*m
                    for (u,v),weight in joint_residues.items():
                        exact[(a*u+b*v)%m]+=weight
                    qden,counts=slab_phase_counts(m,a,b,p,q)
                    assert all(c*den==v*qden for c,v in zip(counts,exact))
                    totals['factorized_harmonics']+=1
                    s=(a+b)%m
                    if not s:
                        continue
                    amplitude=abs(sum((w*z for w,z in zip(exact,roots)),acb(0))/den)
                    for inv in (4,8,16):
                        totals['transverse_calls']+=1
                        candidates=candidate_list(n,m,s,b,inv)
                        totals['maximum_written_candidates']=max(totals['maximum_written_candidates'],len(candidates))
                        if p in candidates:
                            totals['least_factor_returnable']+=1
                        elif amplitude.upper()<=arb(1)/inv:
                            totals['direct_ball_small']+=1
                        else:
                            # Covers exact equality at the prescribed bound, if present.
                            P=p-1
                            sym=min(s,m-s)
                            k=(s*P-2*b)%m
                            sym2=min(k,m-k)
                            fs=min(Fraction(1),Fraction(3*m,2*P*sym))
                            ds=1 if not sym2 else min(Fraction(1),Fraction(m,2*q*sym2))
                            assert ds*fs<=Fraction(1,inv)
                            totals['analytic_boundary']+=1
    print(json.dumps(dict(totals),sort_keys=True,indent=2))
if __name__=='__main__':
    main()
