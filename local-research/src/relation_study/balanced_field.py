"""Tiny exact two-block polynomial and one-sided local squareclass witnesses.

This deliberately enumerates toy inputs and is NOT the asymptotic source law.
"""
import argparse
import collections
import json
import math
import random
import time
from flint import fmpz_poly,nmod_poly


def prime_table(stop):
    arr=bytearray(b'\x01')*(stop+1)
    arr[:2]=b'\x00\x00'
    for p in range(2,math.isqrt(stop)+1):
        if arr[p]:arr[p*p::p]=b'\x00'*(((stop-p*p)//p)+1)
    return arr


def anchors(n,max_denominators=100):
    if n<9 or n%2==0 or n>100000 or max_denominators<1:
        raise ValueError('odd N in 9..100000 and positive cap required')
    sieve=prime_table(n)
    denominators=[v for v in range(n//2+1,n) if sieve[v]]
    tested_h=pair_tests=0
    for counter,v in enumerate(denominators[:max_denominators],1):
        roots=collections.defaultdict(list)
        for h in range(1,n):
            tested_h+=1
            u=(v*h*h)%n
            if u>n//2 and sieve[u] and (u-v)%16==0:
                roots[u].append(h)
        ordered=sorted(roots)
        if v not in roots:continue
        seen=collections.defaultdict(list)
        for i,a in enumerate(ordered):
            for b in ordered[i+1:]:
                pair_tests+=1
                for c,d in seen[a+b]:
                    nodes=sorted({a,b,c,d})
                    if len(nodes)!=4 or v not in nodes:continue
                    if nodes[0]+nodes[3]!=nodes[1]+nodes[2]:continue
                    for j in range(4):
                        for k in range(j):
                            g=math.gcd(nodes[j]-nodes[k],n)
                            if 1<g<n:
                                return {'N':n,'factor':g,'exit':'difference_gcd',
                                        'h_enumerated':tested_h,'pair_tests':pair_tests,
                                        'denominators_tested':counter,
                                        'candidate_u_count':len(ordered)}
                            if g!=1:raise AssertionError('distinct short differences must be units or proper factors')
                    chosen={u:roots[u][0] for u in nodes if u!=v}
                    if any((v*h*h-u)%n for u,h in chosen.items()):raise AssertionError('bad root')
                    return {'N':n,'v':v,'nodes':nodes,'private_roots':chosen,
                            'h_enumerated':tested_h,'pair_tests':pair_tests,
                            'denominators_tested':counter,'candidate_u_count':len(ordered),
                            'source_law':'exhaustive first-match toy, NOT the randomized asymptotic law'}
                seen[a+b].append((a,b))
    return {'N':n,'exit':'no_anchors_within_cap','h_enumerated':tested_h,'pair_tests':pair_tests}


def _irreducible_mod(poly,p):
    f=nmod_poly([int(c)%p for c in poly.coeffs()],p)
    if f.degree()!=13:return False
    unit,factors=f.factor()
    return len(factors)==1 and factors[0][0].degree()==13 and factors[0][1]==1


def make_field(n,record,seed=100,aux=10009,max_attempts=1000):
    nodes=record['nodes']; v=record['v']
    if len(nodes)!=4 or nodes[0]+nodes[3]!=nodes[1]+nodes[2] or v not in nodes:
        raise ValueError('invalid anchors')
    outer=(nodes[3]-nodes[0])//2
    inner=(nodes[2]-nodes[1])//2
    M=outer*inner
    aux_sieve=prime_table(aux)
    if aux<=10000 or not aux_sieve[aux]:
        raise ValueError('aux must be a prime > 10000')
    if math.gcd(aux,n*M)!=1 or len({u%aux for u in nodes})!=4:
        raise ValueError('aux collides with input/support/anchor residues')
    if math.gcd(M,n)!=1:
        g=math.gcd(M,n)
        if 1<g<n:return {'factor':g,'exit':'M_gcd','irreducibility_attempts':0}
        raise ValueError('M not a unit')
    x=fmpz_poly([0,1]); A=(x-nodes[0])*(x-nodes[3]); B=(x-nodes[1])*(x-nodes[2])
    C=inner*inner-A; D=A*B*B
    rng=random.Random(seed)
    Hbar=None;tries=0
    for tries in range(1,max_attempts+1):
        coeff=[rng.randrange(aux) for _ in range(7)]+[1]
        trial=C+D*fmpz_poly(coeff)
        if _irreducible_mod(trial,aux):
            Hbar=coeff;break
    if Hbar is None:return {'exit':'irreducible_cap','irreducibility_attempts':tries}
    target=A*x**5
    target_coeff=[int(target[j]) for j in range(8)]
    inverse=pow(M,-1,aux)
    coeff=[]
    for j in range(7):
        r=target_coeff[j]%M
        coeff.append(r+M*(((Hbar[j]-r)*inverse)%aux))
    coeff.append(1)
    H=fmpz_poly(coeff)
    F=C+D*H
    delta=(aux*M*int(D(0)))%n
    g=math.gcd(delta,n)
    if 1<g<n:return {'factor':g,'exit':'root_delta_gcd','irreducibility_attempts':tries}
    if g!=1:raise ValueError('root offset is not a unit')
    correction=(-int(F(0))*pow(delta,-1,n))%n
    H+=aux*M*correction
    F=C+D*H
    derivative=int(F.derivative()(0))%n
    g=math.gcd(derivative,n)
    if 1<g<n:return {'factor':g,'exit':'derivative_gcd','irreducibility_attempts':tries}
    if g==n:
        H+=aux*M*x
        F=C+D*H
        derivative=int(F.derivative()(0))%n
        if math.gcd(derivative,n)!=1:raise AssertionError('derivative correction failed')
    # All higher coefficients are nonnegative; negative at N implies H<0 on [0,N].
    nu=1+int(H(n))//(aux*n*M)
    H-=aux*n*M*nu
    F=C+D*H
    if F.degree()!=13 or int(F[13])!=1 or int(F(0))%n or math.gcd(int(F.derivative()(0)),n)!=1:
        raise AssertionError('field construction guard failed')
    if any(int(H[j])<0 for j in range(1,8)) or int(H(n))>=0:
        raise AssertionError('real-sign repair failed')
    expected=[inner**2,outer**2,outer**2,inner**2]
    actual=[int(F(u)) for u in nodes]
    if actual!=expected or not _irreducible_mod(F,aux):raise AssertionError('target or irreducibility certificate failed')
    # Exact norms are resultants; coefficients and resultants are public arithmetic.
    if int(F.resultant(A))!=inner**4 or int(F.resultant(B))!=outer**4:
        raise AssertionError('norm identity failed')
    return {'N':n,'seed':seed,'aux_prime':aux,'irreducibility_attempts':tries,
            'nodes':nodes,'v':v,'inner':inner,'outer':outer,'M':M,
            'H_coefficients':[int(c) for c in H.coeffs()],
            'F_coefficients':[int(c) for c in F.coeffs()],
            'A_coefficients':[int(c) for c in A.coeffs()],
            'B_coefficients':[int(c) for c in B.coeffs()],
            'F_derivative_mod_N':int(F.derivative()(0))%n,
            'verified_targets':actual,'verified_norms':[inner**4,outer**4],
            'exit':'field','source_law':'conditioned toy; N below asymptotic source guards'}


def rank2(rows):
    independent=set(rows)-{(0,0)}
    return 0 if not independent else (1 if len(independent)==1 else 2)


def verify_witness(field,witness):
    """Independently verify one good-prime, degree-one nonsquare witness."""
    p=int(witness['prime']);root=int(witness['root'])
    if p<3 or p>100000 or p%2==0 or not prime_table(p)[p] or not 0<=root<p:
        return False
    F=nmod_poly([int(x)%p for x in field['F_coefficients']],p)
    if F.degree()!=13 or F.gcd(F.derivative()).degree()!=0 or int(F(root))!=0:
        return False
    observed=[]
    for key in ('A','B'):
        value=int(nmod_poly([int(x)%p for x in field[key+'_coefficients']],p)(root))
        if value==0 or value!=witness[key+'_residue']:
            return False
        symbol=pow(value,(p-1)//2,p)
        if symbol not in (1,p-1):return False
        observed.append(int(symbol==p-1))
    return observed==witness['row'] and observed!=[0,0]


def local_witnesses(field,prime_limit=1000):
    if prime_limit<3 or prime_limit>100000:raise ValueError('prime limit 3..100000 required')
    F=field['F_coefficients'];A=field['A_coefficients'];B=field['B_coefficients']
    good=bad=roots=zero=0;rows=[];witnesses=[]
    sieve=prime_table(prime_limit)
    for p in range(3,prime_limit+1,2):
        if not sieve[p]:continue
        f=nmod_poly([x%p for x in F],p)
        if f.degree()!=13 or f.gcd(f.derivative()).degree()!=0:
            bad+=1;continue
        good+=1
        for root,multiplicity in f.roots():
            roots+=1;r=int(root)
            av=int(nmod_poly([x%p for x in A],p)(r))
            bv=int(nmod_poly([x%p for x in B],p)(r))
            if av==0 or bv==0:zero+=1;continue
            ca=pow(av,(p-1)//2,p);cb=pow(bv,(p-1)//2,p)
            if ca not in (1,p-1) or cb not in (1,p-1):raise AssertionError('Legendre failure')
            row=(int(ca==p-1),int(cb==p-1));rows.append(row)
            if row!=(0,0):witnesses.append({'prime':p,'root':r,'A_residue':av,'B_residue':bv,'row':list(row)})
    counts={f'{a}{b}':rows.count((a,b)) for a in range(2) for b in range(2)}
    return {'prime_limit':prime_limit,'good_primes':good,'bad_primes_skipped':bad,
            'degree_one_roots':roots,'zero_residues_skipped':zero,'sign_rows':counts,
            'local_witness_rank':rank2(rows),'witnesses':witnesses,
            'interpretation':'rank 2 proves both classes independent for this field; rank <2 is inconclusive',
            'scope':'good odd primes only; irreducible field and squarefree reductions checked'}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n',type=int,default=101*113)
    ap.add_argument('--seed',type=int,default=100)
    ap.add_argument('--prime-limit',type=int,default=1000)
    ap.add_argument('--output',default='var/local-research/results/relations/balanced-field.json')
    args=ap.parse_args()
    start=time.perf_counter();a=anchors(args.n)
    if 'nodes' not in a:result={'anchor':a}
    else:
        f=make_field(args.n,a,args.seed)
        result={'anchor':a,'field':f}
        if f.get('exit')=='field':result['local']=local_witnesses(f,args.prime_limit)
    result['seconds']=time.perf_counter()-start
    import pathlib
    pathlib.Path(args.output).parent.mkdir(parents=True,exist_ok=True)
    pathlib.Path(args.output).write_text(json.dumps(result,indent=2)+'\n')
    print('elapsed',round(result['seconds'],3),'anchor',a.get('nodes'),'exit',result.get('field',{}).get('exit',a.get('exit')))
    if 'local' in result:print('rank',result['local']['local_witness_rank'],'rows',result['local']['sign_rows'],'good primes',result['local']['good_primes'])


if __name__=='__main__':main()
