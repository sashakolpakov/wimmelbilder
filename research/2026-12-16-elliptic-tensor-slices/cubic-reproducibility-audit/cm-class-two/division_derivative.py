"""Exact integer-index divided derivative of an odd division polynomial."""
from flint import fmpz_mod_ctx


def seeds(x,a,b):
    f=x**3+a*x+b
    base=[0*x,1+0*x,1+0*x,3*x**4+6*a*x*x+12*b*x-a*a,
          2*(x**6+5*a*x**4+20*b*x**3-5*a*a*x*x-4*a*b*x-8*b*b-a**3)]
    return base,16*f*f


def targets(n):
    todo={n};all_nodes=set()
    while todo:
        i=todo.pop()
        if i<5 or i in all_nodes:
            continue
        all_nodes.add(i);k=i//2
        todo.update(range(k-1 if i%2 else k-2,k+3))
    return sorted(all_nodes)


def evaluate(n,a,b,x, nodes=None):
    # Ring for (value, formal x-derivative), with ε²=0.
    ring=fmpz_mod_ctx(n*n)
    x=ring(x); a=ring(a); b=ring(b)
    base,d4=seeds(x,a,b)
    deriv=[ring(0),ring(0),ring(0),12*(x**3+a*x+b),
           2*(6*x**5+20*a*x**3+60*b*x*x-10*a*a*x-4*a*b)]
    fourth=(d4,32*(x**3+a*x+b)*(3*x*x+a))
    values=dict(enumerate(zip(base,deriv)));powers={}

    def times(P,Q):
        return P[0]*Q[0],P[1]*Q[0]+P[0]*Q[1]
    def subtract(P,Q):
        return P[0]-Q[0],P[1]-Q[1]
    def power(i,t):
        if (i,t) not in powers:
            v,u=values[i]
            powers[i,t]=(v*v,2*v*u) if t==2 else (v**3,3*v*v*u)
        return powers[i,t]
    for i in targets(n) if nodes is None else nodes:
        k=i//2
        if i%2:
            left=times(values[k+2],power(k,3))
            right=times(values[k-1],power(k+1,3))
            if k%2:
                right=times(fourth,right)
            else:
                left=times(fourth,left)
            values[i]=subtract(left,right)
        else:
            left=times(values[k+2],power(k-1,2))
            right=times(values[k-2],power(k+1,2))
            values[i]=times(values[k],subtract(left,right))
    v,u=map(int,values[n])
    quotient,rem=divmod(u,n)
    assert rem==0
    return v%n,quotient


def check_exact(max_index=25):
    from flint import fmpz_poly
    from functools import cache
    from math import gcd
    n_checks=0
    for a,b in [(-1,0),(0,1),(1,1),(-3,9)]:
        x=fmpz_poly([0,1])
        base,d4=seeds(x,a,b)
        @cache
        def poly(i):
            if i<5:
                return base[i]
            k=i//2
            if i%2:
                left=poly(k+2)*poly(k)**3
                right=poly(k-1)*poly(k+1)**3
                return left-d4*right if k%2 else d4*left-right
            return poly(k)*(poly(k+2)*poly(k-1)**2-poly(k-2)*poly(k+1)**2)
        for n in range(3,max_index+1,2):
            p=poly(n).derivative(); assert all(int(c)%n==0 for c in p)
            assert int(p[p.degree()])//n == (n*n-1)//2
            for site in range(7):
                got=evaluate(n,a,b,site)
                assert (int(poly(n)(site))%n,int(p(site))//n%n) == got
                n_checks+=1
    return n_checks
