"""Known-field grading of public supplied-vector arithmetic and integer lattices."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations,product
from math import gcd
from random import Random
import json
from flint import fmpz_mat
from vector import factor_or_certificate,normalize

FIXTURES=((3,5),(3,7),(5,7),(5,11),(7,11),(11,13))


def smith_nonzero(matrix):
    s=matrix.snf()
    return [int(s[i,i]) for i in range(min(s.nrows(),s.ncols())) if s[i,i]]


def canonical(v):return tuple(sorted((a,m) for a,m in v.items() if m))


def main():
    counts=Counter()
    reports=[]
    rng=Random(20261213017)
    for p,q in FIXTURES:
        n=p*q
        def crt(i,j):return (i+p*((j-i)*pow(p,-1,q)%q))%n
        R=[[0]*n for _ in range(p+q)]
        D=[[0]*n for _ in range(p+q+2)]
        for a in range(n):
            R[a%p][a]=1
            R[p+a%q][a]=1
            D[a%p][a]+=1
            D[(a+1)%p][a]+=1
            D[p][a]=-2
            D[p+1+a%q][a]+=1
            D[p+1+(a+1)%q][a]+=1
            D[-1][a]=-2
        RM,DM=fmpz_mat(R),fmpz_mat(D)
        rank=p+q-1
        assert RM.rank()==DM.rank()==rank
        sr,sd=smith_nonzero(RM),smith_nonzero(DM)
        assert sr==[1]*rank
        assert sd==[1]*(rank-1)+[2]
        basis=[]
        interior=[]
        for i in range(1,p):
            for j in range(1,q):
                basis.append({crt(i,j):1,crt(i,0):-1,crt(0,j):-1,0:1})
                interior.append(crt(i,j))
        B=fmpz_mat([[v.get(a,0) for v in basis] for a in range(n)])
        assert B.rank()==(p-1)*(q-1)
        assert RM*B==fmpz_mat(p+q,len(basis))
        assert DM*B==fmpz_mat(p+q+2,len(basis))
        assert smith_nonzero(B)==[1]*len(basis)
        for i,a in enumerate(interior):
            assert [int(B[a,j]) for j in range(len(basis))]==[int(i==j) for j in range(len(basis))]
        counts["smith_form_checks"]+=3

        C=fmpz_mat([[n*int(a==b)-p*int(a%p==b%p)-q*int(a%q==b%q)+1
                    for b in range(n)] for a in range(n)])
        assert C*C==C*n and C*B==B*n
        assert RM*C==fmpz_mat(p+q,n) and C.rank()==len(basis)
        axes=[]
        for h in range(n):
            eigen=n-n*int(h%q==0)-n*int(h%p==0)+n*int(h==0)
            assert eigen==(n if gcd(h,n)==1 else 0)
            if eigen==0:axes.append(h)
        assert len(axes)==rank
        counts["exact_fourier_modes"]+=n

        for _ in range(12):
            M=[[rng.randrange(-4,5) for _ in range(q)] for _ in range(p)]
            rows=list(map(sum,M));cols=[sum(M[i][j] for i in range(p)) for j in range(q)]
            total=sum(rows)
            anchored=[[M[i][j]-rows[i]*int(j==0)-cols[j]*int(i==0)+total*int(i==0 and j==0)
                       for j in range(q)] for i in range(p)]
            assert all(sum(row)==0 for row in anchored)
            assert all(sum(anchored[i][j] for i in range(p))==0 for j in range(q))
            orth=[[F(M[i][j])-F(rows[i],q)-F(cols[j],p)+F(total,n) for j in range(q)]
                  for i in range(p)]
            assert all(sum(row)==0 for row in orth)
            assert all(sum(orth[i][j] for i in range(p))==0 for j in range(q))
            flat=[M[a%p][a%q] for a in range(n)]
            calc=C*fmpz_mat([[a] for a in flat])
            assert all(F(int(calc[a,0]),n)==orth[a%p][a%q] for a in range(n))
            for i in range(1,p):
                for j in range(1,q):
                    residual=lambda i,j:F(M[i][j])-orth[i][j]
                    assert residual(i,j)-residual(i,0)-residual(0,j)+residual(0,0)==0
            counts["integer_and_orthogonal_projection_cases"]+=1

        local=Counter()
        def grade(entries,source):
            entries=list(entries)
            v=normalize(n,entries)
            out=factor_or_certificate(n,entries)
            r=[sum(m for a,m in v.items() if a%p==i) for i in range(p)]
            c=[sum(m for a,m in v.items() if a%q==j) for j in range(q)]
            relation=not any(r+c)
            divisor_p=[r[i]+r[(i-1)%p] for i in range(p)]+[-2*sum(r)]
            divisor_q=[c[j]+c[(j-1)%q] for j in range(q)]+[-2*sum(c)]
            assert relation==(not any(divisor_p+divisor_q))
            if out["kind"]=="factor":
                assert 1<out["factor"]<n and n%out["factor"]==0
            elif out["kind"]=="zero":assert not v
            else:
                assert any(divisor_p) and any(divisor_q) and not relation
                if out["certificate"]=="positive_native_rows":
                    a=out["positive_address"]
                    assert r[a%p]>0 and c[a%q]>0
            if relation and v:assert out["kind"]=="factor"
            counts["public_vector_calls"]+=1
            counts["public_"+out["kind"]]+=1
            counts["public_gcd_calls"]+=out["gcd_calls"]
            local[source+"_"+out["kind"]]+=1

        rectangles=set()
        for i,k in combinations(range(p),2):
            for j,l in combinations(range(q),2):
                base={crt(i,j):1,crt(k,l):1,crt(i,l):-1,crt(k,j):-1}
                for sign in (-1,1):
                    v={a:sign*m for a,m in base.items()}
                    key=canonical(v)
                    assert key not in rectangles
                    rectangles.add(key)
                    assert sum(m*m for m in v.values())==4
                    grade(key,"minimal")
        expected=n*(p-1)*(q-1)//2
        assert len(rectangles)==expected
        counts["signed_minimal_rectangles"]+=expected

        if n in (15,21):
            found=set()
            for size in range(1,5):
                for support in combinations(range(n),size):
                    for signs in product((-1,1),repeat=size):
                        counts["short_vectors_checked"]+=1
                        if sum(signs):continue
                        v=dict(zip(support,signs))
                        if all(sum(v.get(crt(i,j),0) for j in range(q))==0 for i in range(p)) and \
                           all(sum(v.get(crt(i,j),0) for i in range(p))==0 for j in range(q)):
                            found.add(canonical(v))
            for a in range(n):
                for sign in (-2,2):
                    assert sum({a:sign}.values())!=0
                    counts["short_vectors_checked"]+=1
            assert found==rectangles

        mixed=(crt(0,1),crt(1,0))
        assert set(mixed)=={a for a in range(2,n) if a*(a-1)%n==0}
        anchor={0:1,1:1,mixed[0]:-1,mixed[1]:-1}
        assert canonical(anchor) in rectangles
        grade(anchor.items(),"opposite_zero_one")
        for trial in range(32):
            v={}
            for _ in range(4+trial%13):
                b=rng.choice(basis);coef=rng.randrange(-3,4)
                for a,m in b.items():v[a]=v.get(a,0)+coef*m
            grade(v.items(),"long_relation")
            support=rng.sample(range(n),min(12,n))
            coeff=[rng.randrange(-5,6) for _ in support[:-1]]
            coeff.append(-sum(coeff))
            grade(zip(support,coeff),"arbitrary_zero_total")
        for entries in ([(0,1)],[(0,1),(1,-1)],[(0,n),(1,-n)],
                        [(0,1),(n,-1)],[(0,2),(1,-1),(n,-2),(n+1,1)]):
            grade(entries,"explicit_certificate")
        reports.append({"n":n,"reference_primes":[p,q],"kernel_rank":len(basis),
                        "row_column_smith":sr,"divisor_smith":sd,"axis_count":len(axes),
                        "minimal_vectors":expected,"opposite_zero_one_mixed_sites":mixed,
                        "vector_outcomes":dict(local)})
    print(json.dumps({"scope":"integer lattice/reference grading and public supplied-vector gcd only",
                      "counts":dict(counts),"fixtures":reports},indent=2,sort_keys=True))


if __name__=="__main__":main()
