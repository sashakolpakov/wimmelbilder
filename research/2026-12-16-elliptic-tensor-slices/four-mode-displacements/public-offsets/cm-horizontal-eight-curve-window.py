"""A modulus-only scan of eight-curve sums, with all registered comparators."""

from hashlib import sha256
from itertools import combinations
from math import factorial,gcd,isqrt,prod
from pathlib import Path
from runpy import run_path
from time import perf_counter
import json

from flint import fmpz, fmpz_mat, fmpz_poly, fmpz_mod_poly_ctx
from cm_horizontal_registered_traces import compile_traces, trace_digest, NonunitGuard

HERE=Path(__file__).resolve().parent
ARMS=run_path(str(HERE/'cm-horizontal-orbit-section.py'))['discriminants']
LABELS=('fresh-24-00','matched-hard-0','hard-0')
WIDTH=16386//2


def digest(path): return sha256(path.read_bytes()).hexdigest()


def source(n,ring):
    h=17
    for D in ARMS(h):
        g=gcd(D,n)
        if g!=1: raise NonunitGuard('discriminant selection',g)
        if fmpz(D).jacobi(n)==-1: break
    else: raise ValueError('empty class-number-17 selector')
    integral=fmpz_poly.hilbert_class_poly(D); H=ring(list(integral)); x=ring.gen()
    g=gcd(int(integral.discriminant()%n),n)
    if g!=1: raise NonunitGuard('Hilbert discriminant',g)
    def mul(a,b): return a.mul_mod(b,H)
    c0=x**3-162000*x**2+8748000000*x-157464000000000
    c1=1488*x**2+40773375*x+8748000000
    c2=-x**2+1488*x-162000
    a=b=c=ring(0)
    for t in reversed(list(H)):
        a,b,c=ring(int(t))-mul(c0,c),a-mul(c1,c),b-mul(c2,c)
    rows=[]; term=c
    for _ in range(h):
        rows.append([int(term[k]) for k in range(h)]); term=(x*term)%H
    ch=fmpz_mat(rows).charpoly(); constant=int(ch[0])%n
    g=gcd(n,constant)
    if g!=1: raise NonunitGuard('neighbor leading norm',g)
    inv=ring(1)
    for k in range(h-1,0,-1): inv=mul(inv,c)+int(ch[k])%n
    inv *= -pow(constant,-1,n)
    assert mul(inv,c)==ring(1)
    S,P=-mul(b,inv),mul(a,inv)
    return D,compile_traces(n,list(integral),list(map(int,S)),list(map(int,P)))


def build_characteristic(n,R,H):
    h=H.degree(); integral_H=fmpz_poly(list(map(int,H)))
    tr=[h]
    for k in range(1,h):
        tr.append((-k*int(H[h-k])-sum(int(H[h-i])*tr[k-i] for i in range(1,k)))%n)
    def char(value):
        v=value; powers=[0]; monic=[1]
        for k in range(1,h+1):
            if (g:=gcd(k,n))!=1: raise NonunitGuard('Newton index',g)
            powers.append(sum(int(c)*tr[j] for j,c in enumerate(v))%n)
            monic.append(-sum(monic[i]*powers[k-i] for i in range(k))*pow(k,-1,n)%n)
            if k<h: v=v.mul_mod(value,H)
        p=R(monic[::-1]); lift=fmpz_poly(list(map(int,R(1)-value)))
        assert int(p(1))==int(integral_H.resultant(lift)%n)
        return p
    return char


def product_tree(items,R):
    terms=list(items)
    while len(terms)>1:
        terms=[terms[i]*terms[i+1] if i+1<len(terms) else terms[i] for i in range(0,len(terms),2)]
    return terms[0] if terms else R(1)


def distinct(n,poly):
    deg=poly.degree(); high=gcd(factorial(deg),n)
    if high!=1: return {'characteristic_guard':str(high),'geometric_roots':None}
    a,b=poly,poly.derivative()
    while b:
        lead=int(b.leading_coefficient()); guard=gcd(lead,n)
        if guard!=1: return {'pivot_gcd':str(guard),'geometric_roots':None}
        b*=pow(lead,-1,n); a,b=b,a%b
    return {'gcd_degree':a.degree(),'geometric_roots':deg-a.degree()}


def fast_window(n,ring):
    fac=[1]
    for j in range(1,WIDTH):fac.append(fac[-1]*j%n)
    if gcd(n,fac[-1])!=1:
        return lambda p,c: list(map(int,p.multipoint_evaluate(list(range(c,c+WIDTH)))))
    inv=[0]*WIDTH; inv[-1]=pow(fac[-1],-1,n)
    for j in range(WIDTH-1,0,-1):inv[j-1]=inv[j]*j%n
    exp_plus=ring(inv)
    def evaluate(p,c):
        d=p.degree(); prefix=p.multipoint_evaluate(list(range(c,c+d+1)))
        scaled=ring([int(v)*inv[j]%n for j,v in enumerate(prefix)])
        minus=ring([inv[j] if j%2==0 else -inv[j] for j in range(d+1)])
        coefficients=(scaled*minus).truncate(d+1)
        expanded=coefficients*exp_plus
        vals=[int(expanded[j])*fac[j]%n for j in range(WIDTH)]
        for j in (0,d,min(WIDTH-1,d+31),WIDTH//2,WIDTH-1): assert vals[j]==int(p(c+j))
        return vals
    return evaluate


def scan(n,R,terms,window):
    total=product_tree([p for _,p in terms],R)
    out={'constituents':len(terms),'degree':total.degree(),'distinctness':distinct(n,total),'windows':{},'divisors':[]}
    divisors=set()
    for name,center in [('zero',0),('sqrt',isqrt(n))]:
        start=center-WIDTH//2; vals=window(total,start); proper=whole=common=0; examples=[]
        for b in range(0,WIDTH,64):
            if gcd(int(prod(map(fmpz,vals[b:b+64]))%n),n)==1:continue
            for j in range(b,min(WIDTH,b+64)):
                g=gcd(n,vals[j]); t=start+j
                if g==1: continue
                assert vals[j]==int(total(t)); proper+=g<n; whole+=g==n
                if 1<g<n:divisors.add(g)
                details=[]
                for label,p in terms:
                    d=gcd(int(p(t)),n)
                    if d>1: details.append([label,str(d)])
                    if 1<d<n: divisors.add(d)
                assert details
                common+=any(int(d)==n for _,d in details)
                examples.append({'t':t,'aggregate_gcd':str(g),'constituents':details})
        out['windows'][name]={'aggregate_proper':proper,'aggregate_whole':whole,'whole_constituent':common,'matches':examples}
    for d in divisors: assert 1<d<n and n%d==0 and d*(n//d)==n
    out['divisors']=list(map(str,sorted(divisors)))
    return out


def solve(n,expected):
    R=fmpz_mod_poly_ctx(n); D,coords=source(n,R); H=coords['H']
    one=trace_digest(coords['original'],17); two=trace_digest(coords['doubled'],17)
    assert (one,two)==expected
    char=build_characteristic(n,R,H); evaluate=fast_window(n,R)
    out={'n':str(n),'D':D,'guards':coords['guards'],'digest_original':one,'digest_doubled':two,'models':{}}
    for key,base in [('original','x'),('doubled','doubled_x')]:
        traces=coords[key]; zero=R(0)
        sets=[([a+1 for a in choice],char(sum((traces[a] for a in choice),zero))) for choice in combinations(range(8),4)]
        out['models'][key]={name:scan(n,R,terms,evaluate) for name,terms in
                            [('base_unary',[('base',char(coords[base]))]),
                             ('trace_unary',[(i+1,char(v)) for i,v in enumerate(traces)]),('eight_curve',sets)]}
    return out


def main():
    proto=HERE/'cm-horizontal-eight-curve-window-protocol.md'; assert digest(proto)=='21c295368927750fc0dbeacddee36816efa163c72c3a068d64133d99a0d70212'
    files=['cm-horizontal-orbit-section.jsonl','cm-horizontal-kummer-extension.jsonl']; hashes=[digest(HERE/f) for f in files]
    assert hashes==['979fad574e2eaddd4528d42bfa6f9cc80f17c13749a669f172a3625db940ca1e','cb5afb22727424535c89d0e8504187e7434d3d7f6abf2ad12b0bfb5e82fcd78c']
    streams=[list(map(json.loads,(HERE/path).read_text().splitlines()))[1:] for path in files]
    result={'protocol_sha256':digest(proto),'code_sha256':digest(Path(__file__)),
            'helper_sha256':digest(HERE/'cm_horizontal_registered_traces.py'),'parent_sha256':hashes,'rows':{}}
    for label in LABELS:
        row,= [r for r in streams[0] if r['label']==label and r['class_number']==17]
        also,=[r for r in streams[1] if r['label']==label and r['h']==17]
        tick=perf_counter(); n=int(row['n'])
        try: report=solve(n,(row['trace_digest'],also['doubled_trace_digest']))
        except NonunitGuard as g:
            d=g.divisor; assert n%d==0
            report={'n':str(n),'setup_stage':g.name,'gcd':str(d)}
        report['seconds']=round(perf_counter()-tick,3); result['rows'][label]=report
        print(label,report['seconds'],{m:{p:(len(v['divisors']),v['distinctness']) for p,v in d.items()} for m,d in report.get('models',{}).items()},flush=True)
        out=HERE/'cm-horizontal-eight-curve-window.json'; tmp=out.with_suffix('.json.tmp')
        tmp.write_text(json.dumps(result,separators=(',',':'))+'\n');tmp.replace(out)


if __name__=='__main__': main()
