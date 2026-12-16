"""Compare one frozen CM pair section with two same-address scalar policies."""

import hashlib
import json
import subprocess
from collections import Counter
from functools import cache
from math import gcd,isqrt,prod
from pathlib import Path
from time import perf_counter

from flint import fmpz,fmpz_poly


HERE=Path(__file__).resolve().parent
PANELS={'historical':HERE.parents[1]/'cubic-reproducibility-audit/known-rsa/N.tsv',
        'size_matched':HERE/'elliptic-large-balanced.tsv','challenges':HERE/'user-rsa-28-decimals.tsv'}
SMALL=HERE/'torsor-linked-twist-freeze.json'
OFFSETS=range(-4096,4097)
BATCH=64
POLICIES=('unary','pair','pair_square')


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def public_polynomials():
    gp='for(d=3,500,if(isfundamental(-d)&&qfbclassno(-d)==5,H=polclass(-d);R=polresultant(H,subst(H,x,x+y),x)/y^5;if(poldegree(R,y)!=20||sum(j=1,10,abs(polcoef(R,2*j-1,y))),error("invalid resultant"));print([-d,Vecrev(H),vector(11,j,polcoef(R,2*j-2,y))])))\n'
    process=subprocess.run(['gp','-fq','-s','256M'],input=gp,capture_output=True,text=True,check=True)
    if process.stderr.strip():
        raise RuntimeError(process.stderr)
    rows=[json.loads(line) for line in process.stdout.splitlines()]
    assert rows and all(-500<=D<0 and len(h)==6 and len(q)==11 for D,h,q in rows)
    result={}
    x=fmpz_poly([0,1])
    for D,h,q in rows:
        H,Q=fmpz_poly(h),fmpz_poly(q)
        assert H[5]==1 and Q[10]==1
        for z in (1,2,7):
            assert H.resultant(H(x+z))==z**5*Q(z*z)
        result[D]=(H,Q,Q(x*x))
    return result


def near_zero(poly):
    vals=[poly(i) for i in OFFSETS]
    products=[prod(vals[i:i+BATCH]) for i in range(0,len(vals),BATCH)]
    return vals,products


def near_sqrt(n,poly):
    start=isqrt(n)+OFFSETS.start
    column=[int(poly(start+i)%n) for i in range(poly.degree()+1)]
    diag=[]
    while column:
        diag.append(column[0]);column=[(v-u)%n for u,v in zip(column,column[1:])]
    vals=[]
    for _ in OFFSETS:
        vals.append(diag[0])
        for i in range(len(diag)-1):
            total=diag[i]+diag[i+1]
            diag[i]=total-n if total>=n else total
    assert vals[-1]==int(poly(start+len(vals)-1)%n)
    products=(prod(map(fmpz,vals[i:i+BATCH])) for i in range(0,len(vals),BATCH))
    return vals,products


def verified(n,g):
    assert 1<g<n and n%g==0 and g*(n//g)==n
    return str(g)


def scan(n,poly,low):
    result={'proper_divisors':[],'whole_zeros':0,'windows':{},'witnesses':{}}
    factors=set()
    for name,center in [('zero',0),('sqrt',isqrt(n))]:
        vals,products=low if center==0 else near_sqrt(n,poly)
        hits=whole=0
        for b,p in enumerate(products):
            if gcd(int(p%n),n)==1:
                continue
            for i in range(b*BATCH,min((b+1)*BATCH,len(vals))):
                t=center+OFFSETS[i]; g=gcd(int(vals[i]%n),n)
                if 1<g<n:
                    assert gcd(int(poly(t)%n),n)==g
                    factors.add(g); hits+=1
                    result['witnesses'].setdefault('proper',{'t':t,'d':verified(n,g)})
                elif g==n:
                    whole+=1;result['witnesses'].setdefault('whole',t)
        result['whole_zeros']+=whole
        result['windows'][name]=[hits,whole]
    result['proper_divisors']=[verified(n,d) for d in sorted(factors)]
    return result


def run_catalog(catalog):
    @cache
    def low_tables(D):
        return [near_zero(poly) for poly in catalog[D]]

    def solve(n):
        result={'discriminant':None,'policies':{},'setup_divisors':{}}
        for D,polys in catalog.items():
            symbol=fmpz(D).jacobi(n)
            if symbol==0:
                g=gcd(D,n)
                if 1<g<n: result['setup_divisors']['selection']=verified(n,g)
            if symbol!=-1: continue
            result['discriminant']=D
            for name,poly,low in zip(POLICIES,polys,low_tables(D)):
                g=gcd(int(poly.discriminant()%n),n)
                if 1<g<n: result['setup_divisors'][name]=verified(n,g)
                result['policies'][name]=scan(n,poly,low)
            break
        return result
    return solve


def score(rows):
    sets={name:{tag for tag,r in rows.items() if r['policies'].get(name,{}).get('proper_divisors')}
          for name in POLICIES}
    return {'population':len(rows),'selected':sum(r['discriminant'] is not None for r in rows.values()),
            'discriminant_histogram':dict(Counter(str(r['discriminant']) for r in rows.values())),
            'proper_inputs':{k:len(s) for k,s in sets.items()},
            'whole_inputs':{k:sum(bool(r['policies'].get(k,{}).get('whole_zeros')) for r in rows.values()) for k in POLICIES},
            'pair_only_vs_unary':sorted(sets['pair']-sets['unary']),
            'unary_only_vs_pair':sorted(sets['unary']-sets['pair']),
            'setup_factor_inputs':sum(bool(r['setup_divisors']) for r in rows.values())}


def main():
    protocol=HERE/'cm-class-five-j-pair-section-protocol.md'
    assert digest(protocol)=='e4b8cff7a5f9d4e459cd49868281c774be79e47153cf6e2b93b928ea5fb970fb'
    catalog=public_polynomials(); solve=run_catalog(catalog)
    groups={'ordinary':[(label,int(n)) for cohort,label,n in json.loads(SMALL.read_text())['rows']
                        if cohort in ('fresh-24','fresh-29','fresh-32')]}
    assert len(groups['ordinary'])==96
    for key,path in PANELS.items():
        groups[key]=[(label,int(n)) for label,n in (line.split() for line in path.read_text().splitlines() if line.strip())]
        assert len(groups[key])==28
    receipt={'protocol_sha256':digest(protocol),'solver_sha256':digest(Path(__file__)),
             'input_sha256':{k:digest(p) for k,p in {'ordinary':SMALL,**PANELS}.items()},
             'H_and_Q':{str(D):[[int(c) for c in poly] for poly in polys[:2]] for D,polys in catalog.items()},'panels':{}}
    for key,inputs in groups.items():
        tick=perf_counter(); rows={label:solve(n) for label,n in inputs}; summary=score(rows)
        summary['seconds']=round(perf_counter()-tick,3)
        print(key,summary,flush=True)
        receipt['panels'][key]={'score':summary,'rows':rows}
    out=HERE/'cm-class-five-j-pair-section.json';tmp=out.with_suffix('.json.tmp')
    tmp.write_text(json.dumps(receipt,separators=(',',':'))+'\n');tmp.replace(out)


if __name__=='__main__':
    main()
