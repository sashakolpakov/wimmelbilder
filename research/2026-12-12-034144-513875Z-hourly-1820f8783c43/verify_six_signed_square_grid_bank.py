"""Finite local check of a six-cell conic coefficient bank. Python 3, SymPy and PARI/GP."""
from itertools import product
from math import gcd, prod, isqrt
from collections import Counter
from functools import cache
import sys
import json
import subprocess
from sympy import primerange, isprime, sqrt_mod, jacobi_symbol

N = 77
rho = int(sys.argv[1]) if len(sys.argv)>1 else 2
assert rho in (1,2)
target = rho*rho % N
tau = int(jacobi_symbol(-1,N)*jacobi_symbol(rho,N))
delta = tau*N
GOOD_BOUND = 32768
cells = list(product(range(2),range(3)))
small = [int(p) for p in primerange(3,48) if N%p]
APodd = N*prod(small)
native_ap = 1+prod(small)*((rho-1)*pow(prod(small),-1,N)%N)
ap = next(native_ap+k*APodd for k in range(8) if (native_ap+k*APodd)%8 == 3)
def sign(a,p):
    m = pow(int(a)%p,(p-1)//2,p)
    return 0 if m==0 else 1 if m==1 else -1
def requested(at,other,p):
    i,j=at; u,v=other
    return sign(2*(v-j),p) if i==u else sign(u-i,p) if j==v else 1
pairs=[]; co=[]; examined=[]
@cache
def nth_candidate(j):
    v=ap+8*APodd*j
    return v if isprime(v) else 0
for index,cell in enumerate(cells):
    old_atoms=[r for pair in pairs for r in pair]
    wanted=tuple(requested(cells[k//2],cell,p) for k,p in enumerate(old_atoms))
    seen={}
    for step in range(2000000):
        r=nth_candidate(step)
        if not r or r in old_atoms: continue
        v=tuple(sign(r,p) for p in old_atoms)
        if any(v[2*k]*v[2*k+1] != requested(cell,cells[k],r) for k in range(index)): continue
        desired=tuple(a*b for a,b in zip(wanted,v))
        if desired in seen:
            pair=(seen[desired],r)
            break
        seen.setdefault(v,r)
    else:
        raise ArithmeticError("bounded fixture search")
    pairs.append(pair);co.append(prod(pair));examined.append(step+1)
for k,pair in enumerate(pairs):
    assert co[k]%N == target
    for p in pair:
        assert isprime(p) and p%8==3 and sign(delta,p)==1 and p>GOOD_BOUND
        for h,c in enumerate(co):
            if h!=k: assert sign(c,p)==requested(cells[k],cells[h],p)

@cache
def sqrt_prime(v,p):
    if p%4==3: return pow(v,(p+1)//4,p)
    return int(sqrt_mod(v,p))
def lift(v,p):
    r=sqrt_prime(v%p,p)
    assert r and (r*r-v)%p==0
    return (r+p*((v-r*r)//p*pow(2*r,-1,p)%p))%(p*p)
def native_vec(p,t,s,w,exc=None):
    m=p*p; ans=[]
    for k,(i,j) in enumerate(cells):
        f=t+2*j*s*s+i*delta*w*w
        if k==exc: x=1
        else: x=lift(f*pow(co[k],-1,m)%m,p)
        assert (co[k]*x*x-f)%m==0
        ans.append(x)
    return ans
helper_tests=[]
for k,pair in enumerate(pairs):
    i,j=cells[k]
    for p in pair:
        g=next(g for g in range(1,10000)
               if all(sign(2*(v-j)+(u-i)*g*g,p)==1
                      for u,v in cells if i!=u and j!=v))
        w=g*pow(sqrt_prime(delta%p,p),-1,p)%p
        t=co[k]-2*j-i*delta*w*w
        native_vec(p,t,1,w,k)
        helper_tests.append(dict(index=k,prime=p,g=g))
# Enumerate every good prime through the universal cutoff, plus the native primes.
# Search for nonzero roots in every cell, then verify an actual solution modulo p^2.
tally=Counter(); max_t=0; max_w=0
for p in map(int,primerange(3,GOOD_BOUND+1)):
    if N%p==0 or p in small:
        t,s,w=1,p,p
        tag="native" if N%p==0 else "small prescribed"
    else:
        s=1; v=[c%p for c in co]
        qr=bytearray(p)
        for z in range(1,(p+1)//2):qr[z*z%p]=1
        found=False
        for w in range(1,p):
            shifts=[(2*j+i*delta*w*w)%p for i,j in cells]
            if len(set(shifts))!=6: continue
            inv=[pow(b,-1,p) for b in v]
            for t in range(p):
                if all(qr[(t+a)*b%p] for a,b in zip(shifts,inv)):
                    found=True; break
            if found:break
        assert found,p
        tag="enumerated";max_t=max(t,max_t);max_w=max(w,max_w)
    native_vec(p,t,s,w); tally[tag]+=1
assert all(c%8==1 for c in co) # s=w=8,t=1 local at 2.
L0,_,L2,H0,_,H2=co
ordinary=[(H0,L0,1),(H2,L2,1),(L0*H2,L2*H0,-1)]
labels=[r for pair in pairs for r in pair]
code=f"addprimes({labels});\n"
for a,b,e in ordinary:
    code+=f"m=matdiagonal([{a},-{b},-({e})]);print(Vec(qfsolve(m)));\n"
run=subprocess.run(["gp","-q","-f"],input=code,text=True,capture_output=True,check=True)
assert not run.stderr.strip(),run.stderr
points=[json.loads(line) for line in run.stdout.splitlines()]
assert len(points)==3
for (a,b,e),(x,y,z) in zip(ordinary,points):
    assert any((x,y,z)) and a*x*x-b*y*y==e*z*z
print(json.dumps(dict(N=N, target=target, atomic_native_residue=rho, tag=tau, cells=cells, grouped_known_primes=pairs,
                      AP_candidates_examined=examined, all_requested_symbols_checked=True,
                      helper_prime_square_checks=helper_tests, odd_small_prime_square_checks=dict(tally),
                      exhaustive_cutoff=GOOD_BOUND, dyadic_unit_square_criterion=True,
                      largest_enumerated_t=max_t,largest_enumerated_w=max_w,
                      ordinary_channel_coefficients=ordinary,ordinary_channel_points=points,
                      global_grid_point_claimed=False),indent=2))
