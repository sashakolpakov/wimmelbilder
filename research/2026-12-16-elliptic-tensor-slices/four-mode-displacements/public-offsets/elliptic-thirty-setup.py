"""Build the seven reduced coordinate algebras and their automorphisms in characteristic zero."""
from itertools import combinations, product
from math import prod
from pathlib import Path
import json
from flint import fmpq, fmpq_mat, fmpq_poly, fmpz_poly

HERE=Path(__file__).resolve().parent
T=fmpq_poly([0,1])
P=fmpq_poly(fmpz_poly.cyclotomic(77))
D=(2,3,5)
tau=(34,23,15)
unit=fmpq_poly([1])

def mono(k):
    return T**(k%77)%P

def shift(v,g):
    return sum((a*mono(i*g) for i,a in enumerate(v.coeffs()) if a),fmpq_poly([]))%P

def at(poly,site,mod):
    val=fmpq_poly([])
    for a in reversed(poly.coeffs()):
        val=(val*site+a)%mod
    return val

X=sum((mono(11*j) for j in (1,2,4)),fmpq_poly([]))-sum((mono(11*j) for j in (3,5,6)),fmpq_poly([]))
Y=mono(11)+mono(-11)
def pair(j):
    return mono(j*7)+mono(-j*7)
V=2+pair(1)+pair(2)-pair(4)
axes=[X%P,Y%P,V%P]
F=fmpq_poly([43,-73,20,17,-9,1])
assert at(F,V,P)==0
assert (shift(V,15)*(4*V**3-4*V**2-28*V+41)-(V**4+14*V**2-82*V+90))%P==0


def build(ids):
    d=prod(D[j] for j in ids)
    alpha=sum((axes[j] for j in ids),fmpq_poly([]))
    powers=[unit]
    for _ in range(d):
        powers.append((powers[-1]*alpha)%P)
    # Independent coefficient positions for powers 0,...,d-1.
    table=fmpq_mat([[v[i] for i in range(60)] for v in powers[:-1]])
    R,rank=table.rref()
    assert rank==d
    pivots=[next(i for i in range(60) if R[j,i]) for j in range(d)]
    M=fmpq_mat([[v[i] for v in powers[:-1]] for i in pivots])
    inverse=M.inv()
    def to_small(v):
        col=inverse*fmpq_mat([[v[i]] for i in pivots])
        ans=fmpq_poly([col[j,0] for j in range(d)])
        assert at(ans,alpha,P)==v
        return ans
    modulus=T**d-to_small(powers[-1])
    assert all(c.q==1 for c in modulus.coeffs())
    mp=fmpz_poly([int(c) for c in modulus.coeffs()])
    discriminant=int(mp.resultant(mp.derivative()))
    coords=list(product(*[range(D[i]) for i in ids]))
    autos=[prod(pow(tau[i],e,77) for i,e in zip(ids,exps))%77 for exps in coords]
    shifts={g:to_small(shift(alpha,g)) for g in autos}
    center_data={}
    for c in (1,2):
        num,den=unit,unit
        for choices in product((0,1),repeat=len(ids)):
            g=prod(tau[i] for i,p in zip(ids,choices) if p)%77
            if sum(choices)%2:
                den=den*(c+shifts[g])%modulus
            else:
                num=num*(c+shifts[g])%modulus
        gcd,s,_=den.xgcd(modulus)
        assert gcd==1
        W=num*s%modulus
        center_data[str(c)]=[str(x) for x in W.coeffs()]
    return {'dimension':d,'ids':ids,'modulus':[str(c) for c in modulus.coeffs()],
            'automorphisms':autos,'shifts':[[str(x) for x in shifts[g].coeffs()] for g in autos],
            'center_words':center_data,'discriminant':str(abs(discriminant))}


if __name__=='__main__':
    rows=[build(ids) for k in (1,2,3) for ids in combinations(range(3),k)]
    target=HERE/'elliptic-thirty-models.json'
    target.write_text(json.dumps(rows,separators=(',',':'))+'\n')
    print([(r['ids'],r['dimension']) for r in rows],target.stat().st_size)
