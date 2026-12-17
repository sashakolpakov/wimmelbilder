"""Independent native section grading and small field direct Richelot checks."""
import json
from pathlib import Path
from runpy import run_path
from math import prod

from flint import fmpz_mod_poly_ctx, fq_default_ctx, fmpz_poly
from sympy import Poly, resultant, symbols

HERE=Path(__file__).resolve().parent
M=run_path(str(HERE/'genus-two-richelot.py'))
DATA=M['poly_table']()
FIXED=M['FIXED']
PARTITIONS=M['PARTITIONS']


def native_census(p):
    ctx=fmpz_mod_poly_ctx(p)
    x=ctx([0,1])
    smooth=prod(x-i for i in FIXED)
    def convert(v):
        return ctx(M['asints'](v))
    def join(f,g):
        return (f*g)//f.gcd(g)
    first=second=ctx.one()
    for a,guard,s in DATA:
        af=convert(a)
        af=af//af.gcd(smooth)
        first=join(first,af)
        ban=smooth*convert(a)*convert(guard)
        for h in s:
            for f,e in h.factor()[1]:
                hf=convert(f)
                hf=hf//hf.gcd(ban)
                if hf.degree()<=0:
                    continue
                linear=hf.gcd(x.pow_mod(p,hf)-x)
                second=join(second,linear)
    both=first.gcd(second).degree()
    return dict(first=first.degree(),second=second.degree(),both=both,
                all=first.degree()+second.degree()-both,second_only=second.degree()-both)


def direct(p):
    F=fq_default_ctx(p,2)
    totals=[0,0,0]
    for z in range(p):
        if z in FIXED:
            continue
        points=[F(a) for a in (*FIXED,z)]
        for k,pi in enumerate(PARTITIONS):
            a,guard,polys=DATA[k]
            if int(a(z)*guard(z))%p==0:
                continue
            quad=[(F(1),-(points[u]+points[v]),points[u]*points[v]) for u,v in pi]
            pairs=[]
            for j in range(3):
                a,b,c=M['bracket'](quad[(j+1)%3],quad[(j+2)%3])
                d=(b*b-4*a*c).sqrt()
                pairs.extend(((-b+d)/(2*a),(-b-d)/(2*a)))
            actual=[False]*4
            for alt in PARTITIONS:
                internal=[u//2 for u,v in alt if u//2==v//2]
                if len(internal)==3:
                    continue
                target=internal[0] if internal else 3
                dd=M['determinant']([(F(1),-(pairs[u]+pairs[v]),pairs[u]*pairs[v]) for u,v in alt])
                totals[0]+=1
                if dd==0:
                    totals[1]+=1
                    actual[target]=True
            predicted=[int(h(z))%p==0 for h in polys]
            assert actual==predicted,(p,z,k)
            totals[2]+=len(polys)
    return dict(partition_determinants=totals[0],zero_determinants=totals[1],
                orbit_norm_comparisons=totals[2])


def simple_surface():
    p=17
    roots=(*FIXED,13)
    def chi(k):
        r=pow(k%p,(p-1)//2,p)
        return -1 if r==p-1 else r
    nonsquare=next(v for v in range(2,p) if chi(v)==-1)
    n1=2+sum(1+chi(prod(a-i for i in roots)) for a in range(p))
    n2=2+sum(1+chi(prod((a-i)**2-nonsquare*b*b for i in roots))
             for a in range(p) for b in range(p))
    x,y=symbols('x y')
    tr=p+1-n1
    p2=(tr*tr+n2-1-p*p)//2
    P=y**4-tr*y**3+p2*y*y-p*tr*y+p*p
    assert Poly(P,y).is_irreducible
    R=Poly(resultant(P,P.subs(y,x*y),y),x).exquo(Poly((x-1)**4,x))
    _,fs=R.factor_list()
    assert all(f.LC()>1 and f.is_irreducible and f.primitive()[0]==1 for f,e in fs)
    return dict(prime=p,branch_points=roots,points_f1=n1,points_f2=n2,
                frobenius=str(P),quotient_factors=[[str(f.as_expr()),e] for f,e in fs])


def ladder_witnesses():
    rows=dict(line.split() for line in M['PANELS']['ladder'].read_text().splitlines())
    saved=json.loads((HERE/'genus-two-richelot-ladder.json').read_text())['inputs']
    clean={}
    for label,receipt in saved.items():
        hits=receipt['hits']
        if any(h['stage']=='first' for h in hits):
            continue
        for h in hits:
            if h['stage']!='second_3':
                continue
            n,p,z,k=int(rows[label]),int(h['divisor']),int(h['z']),h['partition']
            local={}
            for r in (p,n//p):
                F=fq_default_ctx(r,2)
                pts=[F(t) for t in (*FIXED,z)]
                pi=PARTITIONS[k]
                gs=[(F(1),-(pts[i]+pts[j]),pts[i]*pts[j]) for i,j in pi]
                assert M['determinant'](gs)!=0
                roots=[]
                for j in range(3):
                    a,b,c=M['bracket'](gs[(j+1)%3],gs[(j+2)%3])
                    root=(b*b-4*a*c).sqrt()
                    roots.extend(((-b+root)/(2*a),(-b-root)/(2*a)))
                local[str(r)]=[j for j,alt in enumerate(PARTITIONS)
                    if M['determinant']([(F(1),-(roots[i]+roots[l]),roots[i]*roots[l])
                                          for i,l in alt])==0]
            assert local[str(p)] and not local[str(n//p)]
            clean.setdefault(label,[]).append(dict(n=n,z=z,first=k,degenerations=local))
    return clean


def main():
    key=json.loads(M['PANELS']['known'].with_name('grading-key.json').read_text())
    out={"known_census":{k['challenge']:{a:native_census(int(k[a])) for a in ('p','q')} for k in key},
         "small_fields":{str(p):direct(p) for p in (17,23,31,41,59,101)},
         "absolute_simplicity":simple_surface(),"second_step_witnesses":ladder_witnesses()}
    (HERE/'genus-two-richelot-grade.json').write_text(json.dumps(out,indent=1)+'\n')


if __name__=='__main__':
    main()

