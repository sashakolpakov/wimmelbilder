"""Re-evaluate original two-exponent column determinants for each proper hit."""
from collections import Counter,defaultdict
from hashlib import sha256
from math import gcd
from pathlib import Path
from runpy import run_path
import json,sys
from flint import fmpz_mod_poly_ctx

ROOT=Path(__file__).resolve().parent
NORM=run_path(str(ROOT/'cubic-rank-cayley.py'))['norm3']


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def power_det(z,modulus,s,t,n):
    zs=pow(z,s,modulus);zt=pow(z,t,modulus)
    return gcd(n,int(zs[1])*int(zt[2])-int(zt[1])*int(zs[2]))


def index(x,a,n):
    b,c=int(x[1]),int(x[2])
    return (b**3-3*b*c*c+a*c**3)%n


def corrected(n,r):
    return r is not None and 1<int(r)<n


def main(translated):
    stem='cubic-schur-translated' if translated else 'cubic-schur-sweep'
    raw=ROOT/(stem+'-rows.jsonl'); rows=list(map(json.loads,raw.read_text().splitlines()))
    frozen=json.loads((ROOT/(stem+'-manifest.json')).read_text())
    assert [[r['family'],r['label'],r['n']] for r in rows]==frozen['rows'][:len(rows)]
    base_file=ROOT/'cubic-rank-cayley-rows.jsonl'
    base={r['n']:r for r in map(json.loads,base_file.read_text().splitlines())}
    groups=defaultdict(Counter); successes=[]
    for row in rows:
        n=int(row['n']);first=base[row['n']];a=first['a'];ctx=fmpz_mod_poly_ctx(n);x=ctx.gen()
        result=groups[row['family']];result['inputs']+=1
        marks={};guards=False;known_base=[]
        for mode in ('cub','quadratic'):
            known_base.extend(g for z in first[mode] for g in z['ends'])
        known_base.extend(v['rank2'] for v in first['cub']);known_base.extend(v['rank1'] for v in first['cub'])
        known_base.extend(first.get('cubic_guards',[]));known_base.extend([first['setup_gcd'],first.get('quadratic_guard','1')])
        has_base=any(corrected(n,g) for g in known_base)
        for kind in ('cub','quadratic'):
            available=[row[kind]] if translated and row[kind] else ([] if translated else row[kind])
            has_divided=has_regular=has_raw=has_generic=has_guard=False
            for k,read in enumerate(available):
                result[kind+'_count']+=read['pair_count']
                result[kind+'_cpu']+=read['cpu_s']
                grank=int(read['rank_g']);has_divided|=bool(read['hit'])
                has_guard|=bool(read['h_guard'])
                guards|=bool(read['h_guard'])
                if not read['hit']:continue
                b=first[kind][k]
                hit=read['hit'];i,j=hit['i'],hit['j']+(n if translated else 0)
                s,t=i+1,j+1
                g=int(hit['factor']);raw_g=int(hit['raw_g'])
                assert 1<g<n and n%g==0 and raw_g==gcd(n,g*grank)
                has_regular|=grank==1;has_raw|=raw_g<n
                if kind=='cub':
                    u,v,w=map(int,b['z'])
                    e1=(3*u+6*w)%n
                    e2=(NORM((u+1,v,w),a)-NORM((u-1,v,w),a)-2)//2%n
                    e3=NORM((u,v,w),a)%n
                else:
                    T=int(b['trace']);e1=e2=(T+1)%n;e3=1
                char=x**3-e1*x*x+e2*x-e3
                assert power_det(x,char,s,t,n)==g
                native_simple=None
                if kind=='cub':
                    mod=x**3-3*x+a;z=ctx(list(map(int,b['z'])))
                    assert power_det(z,mod,s,t,n)==raw_g
                    generic=all(gcd(g,index(pow(z,e,mod),a,n))==1 for e in (1,s,t,t-s))
                    native_simple=generic;has_generic|=generic
                elif grank==1:
                    # On each nondegenerate native torus, the three root-of-unity factors are exact.
                    mod=x*x-T*x+1;u=x
                    values=[(pow(u,e,mod)-1)%mod for e in (s,t,t-s)]
                    prod_poly=ctx.one()
                    for f in values:prod_poly=prod_poly*f%mod
                    norm=(int(prod_poly[0])**2+T*int(prod_poly[0])*int(prod_poly[1])+int(prod_poly[1])**2)%n
                    assert gcd(n,norm)==g
                successes.append(dict(kind=kind,family=row['family'],label=row['label'],n=str(n),clock=k,i=i,j=str(j),
                                      factor=str(g),raw_g=str(raw_g),rank_g=str(grank),all_four_powers_keep_three_native_images=native_simple,
                                      primary_any=has_base,h_guard=read['h_guard']))
            for name,flag in (('divided',has_divided),('regular',has_regular),('raw',has_raw),('generic',has_generic),('guard',has_guard),('any_read',has_guard or has_divided)):
                if flag:result[kind+'_'+name]+=1
            marks[kind]=has_regular
        result['regular_union']+=int(any(marks.values()))
        result['regular_both']+=int(all(marks.values()))
        result['new_cub_after_both']+=int(marks['cub'] and not (marks['quadratic'] or guards or has_base))
        result['new_quad_after_both']+=int(marks['quadratic'] and not (marks['cub'] or guards or has_base))
    report=dict(rows_sha256=digest(raw),base_sha256=digest(base_file),inputs=len(rows),unvisited=len(frozen['rows'])-len(rows),
                groups=groups,verified_witnesses=successes)
    (ROOT/(stem+'-grade.json')).write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(groups))
if __name__=='__main__':main(len(sys.argv)>1 and sys.argv[1]=='translated')
