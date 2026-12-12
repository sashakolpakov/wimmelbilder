"""Public quadratic filters, with known-factor grading kept separate."""
from itertools import combinations,product
from math import gcd
from fractions import Fraction
from flint import arb,acb,acb_mat,ctx
import json
ctx.prec=192
TOL=arb(2)**-110


def ar(x):
    return arb(x.numerator)/x.denominator if isinstance(x,Fraction) else arb(x)
def root(a,n):
    z=arb(2*(a%n))/n
    return acb(z.cos_pi(),z.sin_pi())
def norm(z):return (z*z.conjugate()).real
def zero(z):
    assert z.contains(0) and z.abs_upper()<TOL,str(z)
def le(a,b):assert (a-b).upper()<TOL,(str(a),str(b))
def factors_reference(n):
    out=[];p=2
    while p*p<=n:
        if n%p==0:
            e=0
            while n%p==0:n//=p;e+=1
            out.append((p,e))
        p+=1
    if n>1:out.append((n,1))
    return out
def geometric(q,H,n,roots):
    if q==0:return acb(1)
    z=roots[q]
    return (z**H-1)/(H*(z-1))


tensor=[];point_checks=0;cdf_checks=0;direct_checks=0
for n in (5,9,13,15,21,25,27,35,45,49,77,105,125,143,175,385,1001):
    H=1
    while H*H<16*n**3:H*=2
    assert H*H>=16*n**3 and (H//2)**2<16*n**3
    bits=H.bit_length()-1
    roots=[root(k,n) for k in range(n)]
    qs=[u*(u-1)%n for u in range(n)]
    idempotents=[u for u,q in enumerate(qs) if q==0]
    reference=factors_reference(n)
    assert len(idempotents)==2**len(reference)
    assert all(1<gcd(u,n)<n for u in idempotents if u not in (0,1))
    amplitudes=[acb(1) for _ in range(n)]
    prefixes=[]
    for depth in range(bits+1):
        h=1<<depth
        expected=[geometric(q,h,n,roots) for q in qs]
        for x,y in zip(amplitudes,expected):zero(x-y);point_checks+=1
        ws=list(map(norm,amplitudes));rs=list(map(norm,expected))
        total=sum(ws,arb(0));r_total=sum(rs,arb(0))
        assert total>0
        cdf=arb(0);refcdf=arb(0);cuts=[]
        selected={0,1,n//4,n//2,n-1,n}
        if 0 in selected:cuts.append({'cut':0,'mass':'0'})
        for u in range(n):
            cdf+=ws[u]/total;refcdf+=rs[u]/r_total
            zero(cdf-refcdf);cdf_checks+=1
            if u+1 in selected:cuts.append({'cut':u+1,'mass':str(cdf)})
        zero(cdf-1)
        prefixes.append({'depth':depth,'frequency_terms':h,'mean_intensity':str(total/n),'cdf':cuts})
        if depth<bits:
            amplitudes=[x*(1+roots[(h*q)%n])/2 for x,q in zip(amplitudes,qs)]
    if n<=105:
        for u,q in enumerate(qs):
            if q==0:direct=acb(1)
            else:
                period=n//gcd(q,n)
                remainder=H%period
                direct=sum((roots[(q*j)%n] for j in range(remainder)),acb(0))/H
            zero(amplitudes[u]-direct);direct_checks+=1
    leakage=sum((ws[u] for u in range(n) if qs[u]),arb(0))
    bound=Fraction(n**3,4*H*H)
    le(leakage,ar(bound));le(ar(bound),arb(1)/64)
    for u in idempotents:zero(ws[u]-1)
    rootproper=sum((ws[u] for u in idempotents if u not in (0,1)),arb(0))/total
    allproper=sum((ws[u] for u in range(n) if 1<gcd(u,n)<n),arb(0))/total
    le(rootproper,allproper)
    # The normalization is an unnormalized sum over sites, not its Haar mean.
    zero(total-len(idempotents)-leakage)
    tensor.append({'n':n,'H':H,'bits':bits,'reference_factorization':reference,
                   'idempotents':idempotents,'leakage':str(leakage),'leakage_bound':str(bound),
                   'total_weight':str(total),'idempotent_probability':str(ar(len(idempotents))/total),
                   'nontrivial_idempotent_probability':str(rootproper),'proper_gcd_probability':str(allproper),
                   'prefixes':prefixes})


banks=[];summaries=[];gauss_checks=0;sign_checks=0;optimal_checks=0
for n in (9,15,25,27,35,77,105,143):
    qs=[u*(u-1)%n for u in range(n)]
    roots=[root(k,n) for k in range(n)]
    gs={h:sum((roots[(h*q)%n] for q in qs),acb(0))/n for h in range(-5,6)}
    nontrivial=sum(q==0 for q in qs)-2
    maxima=[]
    for k in (1,2,3):
        lower=1-ar(k-1)/arb(n).sqrt()
        assert lower>0
        for aa in combinations(range(6),k):
            if any(gcd(x-y,n)!=1 for x,y in combinations(aa,2)):continue
            G=acb_mat([[gs[y-x] for y in aa] for x in aa])
            for i in range(k):
                zero(G[i,i]-1)
                for j in range(i):zero(norm(G[i,j])-arb(1)/n);gauss_checks+=1
            for cs in product((-1,1),repeat=k):
                Z=sum((cs[i]*cs[j]*G[i,j] for i in range(k) for j in range(k)),acb(0))
                zero(Z.imag);le(lower*k,Z.real)
                mass=ar(Fraction(nontrivial*sum(cs)**2,n))/Z.real
                stated=ar(Fraction(k*nontrivial,n))/lower
                le(mass,stated);sign_checks+=1
            Gi=G.inv()
            c=[sum((Gi[i,j] for j in range(k)),acb(0)) for i in range(k)]
            optimal=ar(Fraction(nontrivial,n))*sum(c,acb(0))
            zero(optimal.imag)
            stated=ar(Fraction(k*nontrivial,n))/lower
            le(optimal.real,stated);le(optimal.real,arb(1))
            # Independent direct all-site evaluation of the maximizing vector.
            vals=[norm(sum((c[j]*roots[(aa[j]*q)%n] for j in range(k)),acb(0))) for q in qs]
            z_direct=sum(vals,arb(0))/n
            hit=sum((vals[u] for u,q in enumerate(qs) if q==0 and u not in (0,1)),arb(0))/(n*z_direct)
            zero(hit-optimal.real);optimal_checks+=1
            banks.append({'n':n,'frequencies':aa,'Gram':[[str(G[i,j]) for j in range(k)] for i in range(k)],
                          'Gram_lower':str(lower),'optimal_nontrivial_root_probability':str(optimal.real),'stated_bound':str(stated)})
            maxima.append((optimal.real,aa))
    summaries.append({'n':n,'banks':len(maxima),'max_lower_bound':str(max(x.lower() for x,_ in maxima)),
                      'max_upper_bound':str(max(x.upper() for x,_ in maxima))})

n=35;bad=sum((root(5*u*(u-1),n) for u in range(n)),acb(0))/n
zero(norm(bad)-arb(1)/7)
assert norm(bad)>arb(1)/35
negative={'n':35,'frequencies':[0,5],'difference_gcd':gcd(35,5),'Gauss_squared_magnitude':str(norm(bad)),
          'unit_claim_squared_magnitude':'1/35','status':'unit guard fails and gives a proper public factor'}
print(json.dumps({'scope':'Public finite forward filters and Grams; no quadratic-tilt sampler acquired',
                  'counts':{'product_geometric_points':point_checks,'all_normalized_prefix_cuts':cdf_checks,
                            'direct_period_sums':direct_checks,'unit_Gauss_checks':gauss_checks,
                            'sign_vector_checks':sign_checks,'optimal_bank_checks':optimal_checks},
                  'tensor':tensor,'banks':banks,'bank_maxima':summaries,'nonunit_countercontrol':negative,'failures':[]},
                 indent=2,sort_keys=True))
