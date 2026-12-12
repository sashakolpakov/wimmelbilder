from math import gcd
import json

def jacobi(a,n):
    sign=1
    a%=n
    while a:
        while a%2==0:
            a//=2
            if n%8 in (3,5):
                sign=-sign
        if a%4==n%4==3:
            sign=-sign
        a,n=n%a,a
    return sign if n==1 else 0

def main():
    cases = graded = differing = 0
    for n in range(3,122,2):
        primes = [p for p in range(3,n+1,2)
                  if n%p==0 and all(p%d for d in range(2,1+int(p**0.5)))]
        if any(n%(p*p)==0 for p in primes):
            continue
        roots = [t for t in range(n) if (t*t-1)%n==0]
        for ell in sorted({1,2,5%n,n-1}):
            if gcd(ell,n)>1:
                continue
            cases += 1
            fiber = [0]*n
            for h in range(1,n):
                if gcd(h,n)==1:
                    fiber[(h+ell**2*pow(h,-1,n))%n] += jacobi(h,n)
            for v in range(n):
                local=1
                for p in primes:
                    local*=jacobi(v+2*ell,p)+jacobi(v-2*ell,p)
                all_roots=sum(jacobi(v+2*ell*t,n) for t in roots)
                known=jacobi(v+2*ell,n)+jacobi(v-2*ell,n)
                assert fiber[v]==local==all_roots
                differing+=int(known!=all_roots)
                graded+=1
    print(json.dumps(dict(cases=cases,graded=graded,known_only_differences=differing),sort_keys=True))

if __name__=='__main__':
    main()
