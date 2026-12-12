from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import gcd
import json


def trim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def divrem(a, b):
    a = a[:]
    q = [0] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and any(a):
        i = len(a) - len(b)
        c = a[-1]
        assert b[-1] == 1
        q[i] += c
        for j, v in enumerate(b):
            a[i+j] -= c*v
        trim(a)
    return trim(q), trim(a)


@lru_cache(None)
def cyclo(n):
    a = [-1] + [0]*(n-1) + [1]
    for d in range(1, n):
        if n % d == 0:
            a, r = divrem(a, list(cyclo(d)))
            assert r == [0]
    return tuple(a)


def factors(n):
    out = []
    d = 2
    while d*d <= n:
        e = 0
        while n % d == 0:
            n //= d
            e += 1
        if e:
            out.append((d,e))
        d += 1
    if n > 1:
        out.append((n,1))
    return out


def phi(n):
    v = n
    for p,_ in factors(n):
        v = v//p*(p-1)
    return v


def J(n):
    v = 1
    for p,e in factors(n):
        v *= (p**(2*e+1)+1)//(p+1)
    return v


def nearest(x):
    return (2*x.numerator+x.denominator)//(2*x.denominator)


counts = {}
trace_cases = 0
for n in range(3,50,2):
    g = [1 if x % 2 == 0 else -1 for x in range(n)]
    corr = [sum(g[b]*g[(b+d)%n] for b in range(n)) for d in range(n)]
    for a in sorted({0,1,2,n-1}):
        Q = [x*(x-a)%n for x in range(n)]
        for t in range(n):
            hist = [0]*n
            for x in range(n):
                for y in range(n):
                    hist[t*(Q[x]-Q[y])%n] += corr[(y-x)%n]
            hist[0] -= n*n//gcd(t,n)
            assert divrem(hist,list(cyclo(n)))[1] == [0], (n,a,t)
            trace_cases += 1
counts['exact_cyclotomic_trace_cases'] = trace_cases

j_cases = pad_cases = 0
for n in range(3,256,2):
    direct = sum(d*phi(d) for d in range(1,n+1) if n%d == 0)
    assert direct == J(n)
    assert sum(Fraction(n,gcd(t,n)) for t in range(n))/n == Fraction(J(n),n)
    j_cases += 1
    if n%3:
        for z in (n,n*n):
            r = 1
            while r < 64*z:
                r *= 3
            alpha = Fraction(J(r),r)
            mu = Fraction(J(z*r),z*r)
            for err in (Fraction(-1,8),Fraction(1,8)):
                assert nearest((mu+err)*z/alpha) == J(z)
                pad_cases += 1
counts['divisor_sum_cases'] = j_cases
counts['perturbed_padding_recoveries'] = pad_cases

mixed_cases = 0
for n in (15,21,35,55,77):
    mixed = [v for v in range(n) if (v*v-1)%n == 0 and v not in (1,n-1)]
    assert len(mixed) == 2
    g = [1 if x%2 == 0 else -1 for x in range(n)]
    for a in range(n):
        if gcd(a,n) != 1:
            continue
        roots = [x for x in range(n) if x*(x-a)%n == 0]
        residual = [x for x in roots if x not in (0,a)]
        assert len(residual) == 2
        actual = Fraction(sum(sum(g[(b+x)%n] for x in residual)**2 for b in range(n)),n)
        for v in mixed:
            s = a*pow(2,-1,n)*v%n
            predicted = 4-Fraction(8*min(s,n-s),n)
            assert actual == predicted, (n,a,v,actual,predicted)
            mixed_cases += 1
counts['independent_time_mixed_responses'] = mixed_cases

phi6_cases = 0
for p in (5,7,11,13):
    for e in range(1,13):
        if e%3:
            K = J(p**e)*J(p**(2*e))
            assert K%(p*p-p+1) == 0 and K%2 == 1
            phi6_cases += 1
counts['phi6_divisibility_cases'] = phi6_cases

def jacobi(a,n):
    a %= n
    ans = 1
    while a:
        while a%2 == 0:
            a //= 2
            if n%8 in (3,5):
                ans = -ans
        a,n = n,a
        if a%4 == n%4 == 3:
            ans = -ans
        a %= n
    return ans if n == 1 else 0

coupled_cases = 0
for n in (9,15,25,27,35,45):
    g = [1 if x%2 == 0 else -1 for x in range(n)]
    corr = [sum(g[b]*g[(b+r)%n] for b in range(n)) for r in range(n)]
    inv4 = pow(4,-1,n)
    for a,c,h in product(sorted({1,2,n-1}),sorted({1,2,n-1}),sorted({0,1,2,3,n-1})):
        Q = [x*(x-a)%n for x in range(n)]
        for t in range(n):
            if gcd(t,n) != 1 or gcd(1+h*t,n) != 1:
                continue
            u = t*pow(1+h*t,-1,n)%n
            lhs = [0]*n
            rhs = [0]*n
            for x in range(n):
                for y in range(n):
                    lhs[(t*Q[x]-u*Q[y])%n] += corr[(x-y+c)%n]
            sg = jacobi(t*u,n)
            phase = (u-t)*a*a*inv4%n
            for k in range(n):
                for r in range(n):
                    rhs[(k*r+h*k*k*inv4+k*c+phase)%n] += sg*corr[r]
            assert divrem([x-y for x,y in zip(lhs,rhs)],list(cyclo(n)))[1] == [0], (n,a,c,h,t,u)
            coupled_cases += 1
counts['exact_coupled_pair_cases'] = coupled_cases

p = 5
def irreducible_low(degree):
    for cs in product(range(p), repeat=degree):
        if all((sum(cs[i]*x**i for i in range(degree))+x**degree)%p != 0
               for x in range(p)):
            return list(cs)+[1]
    raise AssertionError('no irreducible')

f3, f2 = irreducible_low(3), irreducible_low(2)
def monomial_mod(i, f):
    r = divrem([0]*i+[1],f)[1]
    return [x%p for x in r]+[0]*(len(f)-1-len(r))

table = {}
for a in range(6):
    for b in range(6):
        x = monomial_mod(a//2+b//2,f3)
        y = monomial_mod(a%2+b%2,f2)
        table[a,b] = [(2*i+j,x[i]*y[j]%p) for i in range(3) for j in range(2) if x[i]*y[j]%p]

def mul(a,b):
    out = [0]*6
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            if u and v:
                for k,c in table[i,j]:
                    out[k] += u*v*c
    return tuple(x%p for x in out)

def power(a,k):
    out = (1,0,0,0,0,0)
    while k:
        if k&1:
            out = mul(out,a)
        k //= 2
        if k:
            a = mul(a,a)
    return out

tensor_cases = 0
for z in product(range(p),repeat=6):
    v = power(z,p*p-p+1)
    for i in range(3):
        for j in range(i+1,3):
            assert (v[2*i]*v[2*j+1]-v[2*i+1]*v[2*j])%p == 0
    tensor_cases += 1
counts['irreducible_tensor_elements'] = tensor_cases
counts['irreducible_cubic'] = f3
counts['irreducible_quadratic'] = f2
split = []
for k in (1,3):
    hits = nonzero_hits = nonzero = 0
    for vals in product(range(p),repeat=4):
        a,b,c,d = (pow(x,k,p) for x in vals)
        hit = (a*d-b*c)%p != 0
        hits += hit
        if all(vals):
            nonzero += 1
            nonzero_hits += hit
    assert 2*nonzero_hits >= nonzero
    split.append({'exponent':k,'total':p**4,'nonzero_determinants':hits,
                  'all_entries_nonzero':nonzero,'conditional_nonzero_determinants':nonzero_hits})
counts['split_matrix_controls'] = split
print(json.dumps({'status':'PASS','counts':counts},indent=2,sort_keys=True))
