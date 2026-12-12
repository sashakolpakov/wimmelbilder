from fractions import Fraction as F
from math import prod
import json
import sympy as sp

FIXTURES=(((3,2),),((3,2),(5,1)),((13,1),(17,1),(19,1)),((101,1),(103,1),(107,1)),((3,1),(1009,1)),((5,3),(101,2)))
MODES=('nearest','upper','lower','alternating')

def emulate(n,pp):
    L=(2*n-1).bit_length(); H=512*L; P=800*L; Q=P+4
    powers={p:[pow(2*p-1,H),pow(p,H)] for p,e in pp}
    output={mode:[] for mode in MODES}
    for j in range(2*L+1):
        num=den=1
        for p,e in pp:
            A,B=powers[p]
            num*=p*p*A+(2*p-1)*(p-2)*B
            den*=p*p*(A+(p-2)*B)
        # Work with the exact failure mass, so no subtraction of close floats.
        scaled=(den-num)<<Q; a,rem=divmod(scaled,den)
        central=a+int(2*rem>=den)
        # M upper means a lower failure probability, and conversely.
        upper=a-16+int(rem!=0); lower=a+16
        for mode in MODES:
            failure=central if mode=='nearest' else upper if mode=='upper' else lower if mode=='lower' else (upper if j%2==0 else lower)
            assert abs(failure*den-scaled)<=16*den
            mnum=(1<<Q)-failure
            output[mode].append((mnum,Q))
        for p,e in pp:
            powers[p][0]*=2*p-1; powers[p][1]*=p
    return output

def positive_definite(A):
    n=len(A); lower=[[F(0) for _ in range(n)] for _ in range(n)]; diagonal=[]
    for i in range(n):
        for j in range(i):
            lower[i][j]=(A[i][j]-sum(lower[i][a]*diagonal[a]*lower[j][a] for a in range(j)))/diagonal[j]
        d=A[i][i]-sum(lower[i][a]**2*diagonal[a] for a in range(i))
        if d<=0:return False
        diagonal.append(d); lower[i][i]=F(1)
    return True

def solve(A,b):
    n=len(A); aug=[list(row)+[rhs] for row,rhs in zip(A,b)]
    for c in range(n):
        pivot=next(i for i in range(c,n) if aug[i][c])
        aug[c],aug[pivot]=aug[pivot],aug[c]
        z=aug[c][c]; aug[c]=[x/z for x in aug[c]]
        for i in range(n):
            if i!=c:
                z=aug[i][c]
                if z:aug[i]=[x-z*y for x,y in zip(aug[i],aug[c])]
    return [row[-1] for row in aug]

def decode(n,readings):
    L=(2*n-1).bit_length(); H=512*L
    assert len(readings)==2*L+1
    ys=[F(((1<<bits)-mnum)<<(H+j),1<<bits) for j,(mnum,bits) in enumerate(readings)]
    tau=F(1,1<<(20*L)); count=None
    for r in range(1,L+1):
        A=[[ys[i+j]-(tau if i==j else 0) for j in range(r)] for i in range(r)]
        if not positive_definite(A):count=r-1; first_fail=r; break
    assert count and count<L
    K=[[ys[i+j] for j in range(count)] for i in range(count)]
    measured=solve(K,[-ys[count+i] for i in range(count)])
    coeff=[x.limit_denominator(1<<(2*L)) for x in measured]
    X=sp.Symbol('X')
    poly=sp.Poly(X**count+sum(sp.Rational(c.numerator,c.denominator)*X**i for i,c in enumerate(coeff)),X,domain=sp.QQ)
    roots=sp.polys.polytools.ground_roots(poly)
    assert len(roots)==count and all(m==1 for m in roots.values())
    pairs=[]; remaining=n
    for root in roots:
        beta=F(int(root.p),int(root.q))
        p=beta/(2*(beta-1))
        assert p.denominator==1
        p=p.numerator
        assert p>1 and sp.isprime(p) and remaining%p==0
        e=0
        while remaining%p==0:remaining//=p;e+=1
        pairs.append((p,e))
    assert remaining==1
    return {'native_count':count,'first_failing_rank':first_fail,'recurrence_coefficients':[str(x) for x in coeff],
            'roots':sorted(str(x) for x in roots),'factorization':sorted(pairs)}

out=[]
for fixture in FIXTURES:
    n=prod(p**e for p,e in fixture); reads=emulate(n,fixture)
    for mode in MODES:
        result=decode(n,reads[mode])
        assert result['factorization']==list(fixture)
        result.update(n=n,L=(2*n-1).bit_length(),error_mode=mode,readings=len(reads[mode]))
        out.append(result)
print(json.dumps({'sympy_version':sp.__version__,'cases':out},indent=2,sort_keys=True))
