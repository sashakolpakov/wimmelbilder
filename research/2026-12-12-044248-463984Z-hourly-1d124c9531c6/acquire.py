"""Run the frozen imaginary conic holdout given only its four numerical moduli."""
import base64
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import hashlib
import itertools
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import zlib
from sympy import isprime as prime_screen

PROTOCOL='2df226383ff0e547bf922b74d36ff78a3ff444bd0cd3fb02658df514d5db8538'
STATUS=('ok','composite_0','composite_1','composite_2','color_0','color_1','color_2')


class CertifiedPrimes:
    def __init__(self):
        self.gp=subprocess.Popen([shutil.which('gp'),'-fq'],stdin=subprocess.PIPE,
                                 stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,bufsize=1)

    @lru_cache(maxsize=8192)
    def prime(self,n):
        if not prime_screen(n):
            return False
        self.gp.stdin.write(f'print(isprime({n}))\n')
        self.gp.stdin.flush()
        val=self.gp.stdout.readline().strip()
        if val not in ('0','1'):
            raise RuntimeError(f'PARI certificate failed at {n}: {val}')
        return val=='1'

    def close(self):
        self.gp.stdin.close()
        code=self.gp.wait()
        err=self.gp.stderr.read()
        if code or err:
            raise RuntimeError(f'PARI exited {code}: {err}')


def classify(N,row,oracle):
    for i,p in enumerate(row):
        if not oracle.prime(p):
            return 1+i
    for i,p in enumerate(row):
        if pow(N%p,(p-1)//2,p)!=p-1:
            return 4+i
    return 0


def status_trace(codes):
    data=bytes(codes)
    tally=Counter(codes)
    return {'attempts':len(data),'counts':{name:tally[i] for i,name in enumerate(STATUS)},
            'status_bytes_encoding':'one unsigned byte per candidate in scan order, zlib then base64',
            'raw_sha256':hashlib.sha256(data).hexdigest(),
            'zlib_base64':base64.b64encode(zlib.compress(data,9)).decode('ascii')}


def helper_points(C,N,v,D):
    def product(a,b):
        return a[0]*b[0]+N*a[1]*b[1]
    u,w=(C,0),(v,1)
    while True:
        if product(u,u)>product(w,w):
            u,w=w,u
        n=round(Fraction(product(u,w),product(u,u)))
        if n==0:break
        w=tuple(a-n*b for a,b in zip(w,u))
    aa,ab,bb=product(u,u),product(u,w),product(w,w)
    det=aa*bb-ab*ab
    assert det==N*C*C and 2*abs(ab)<=aa<=bb
    limit=C*D*D
    jmax=math.isqrt(aa*limit//det)
    for j in range(-jmax,jmax+1):
        if j==0:
            krange=(-1,1)
        else:
            side=math.isqrt(aa*limit-j*j*det)
            krange=range(-((side+ab*j)//aa),(side-ab*j)//aa+1)
        for k in krange:
            a,b=tuple(k*x+j*y for x,y in zip(u,w))
            n=product((a,b),(a,b))
            if n>limit or math.gcd(a,b)!=1:continue
            assert n%C==0 and (a-v*b)%C==0
            d=math.isqrt(n//C)
            if C*d*d==n and d>0:
                assert math.gcd(b,C)==1
                yield (a,b,d)


def list_channel(N,primes,h,D0):
    C=math.prod(primes)
    assert len(set(primes))==len(primes) and math.gcd(N,C)==1 and (h*h-C)%N==0
    rs=[pow((-N)%p,(p+1)//4,p) for p in primes]
    assert all(p%8==3 and (r*r+N)%p==0 for p,r in zip(primes,rs))
    projectors=[C//p*pow(C//p,-1,p) for p in primes]
    points=[]; roots=[]; seen=set()
    for signs in itertools.product((1,-1),repeat=len(primes)):
        v=sum(t*s*r for t,s,r in zip(projectors,signs,rs))%C
        count=0
        for a,b,d in helper_points(C,N,v,2*D0):
            assert (a,b,d) not in seen
            seen.add((a,b,d))
            denominator_gcd=math.gcd(d,N)
            root=lower=upper=None
            if denominator_gcd==1:
                root=a*pow(d,-1,N)%N
                assert (root*root-C)%N==0
                lower=math.gcd(root-h,N)
                upper=math.gcd(root+h,N)
            hits=[g for g in (denominator_gcd,lower,upper) if g is not None and 1<g<N]
            assert all(N%g==0 for g in hits)
            points.append({'a':a,'b':b,'d':d,'helper_root':v,'denominator_gcd':denominator_gcd,
                           'root_mod_N':root,'minus_gcd':lower,'plus_gcd':upper,'hit':bool(hits)})
            count+=1
        roots.append({'signs':signs,'v':v,'point_count':count})
    points.sort(key=lambda p:(p['d'],p['a'],p['b']))
    stats={}
    for name,D in [('D0',D0),('2D0',2*D0)]:
        keep=[p for p in points if p['d']<=D]
        stats[name]={'points':len(keep),'hit_points':sum(p['hit'] for p in keep),
                     'distinct_native_roots':sorted({p['root_mod_N'] for p in keep if p['root_mod_N'] is not None})}
    return {'C':C,'helper_primes':primes,'base_helper_roots':rs,'h':h,'roots':roots,'points':points,'stats':stats}


def analyze(N,lr,ur,D0):
    assert all(u-l==ur[0]-lr[0] for u,l in zip(ur,lr))
    channels={k:list_channel(N,[l,u],l%N,D0) for k,l,u in zip(('left','center','right'),lr,ur)}
    channels['crossed']=list_channel(N,[lr[0],lr[2],ur[0],ur[2]],lr[0]*ur[2]%N,D0)
    return channels


def panel(N,oracle):
    D0=math.isqrt(math.isqrt(N))
    lower_first=(1<<24)*N
    lower_first+=(11-lower_first)%24
    codes=[]; lowers=[]
    for j in range(250000):
        b=lower_first+24*j
        lr=[b-72,b,b+72]
        code=classify(N,lr,oracle)
        codes.append(code)
        if code:continue
        ups=[]; upper_codes=[]
        for v in range(1,4097):
            gap=144*N*v*v
            ur=[x+gap for x in lr]
            code=classify(N,ur,oracle)
            upper_codes.append(code)
            if code:continue
            channels=analyze(N,lr,ur,D0)
            ups.append({'v':v,'gap':gap,'upper_primes':ur,'channels':channels})
            if len(ups)==2:break
        lowers.append({'b':b,'lower_primes':lr,'upper_search':status_trace(upper_codes),
                       'stop':'two_retained' if len(ups)==2 else 'v_cap','upper':ups})
        if len(lowers)==8:break
    out={'N':N,'bits':N.bit_length(),'D0':D0,'lower_start':lower_first,
         'lower_search':status_trace(codes),'stop':'eight_retained' if len(lowers)==8 else 'center_cap',
         'lowers':lowers}
    rects=[up for l in lowers for up in l['upper']]
    stats={}
    for label in ('D0','2D0'):
        rows=[[ch['stats'][label] for ch in r['channels'].values()] for r in rects]
        stats[label]={'rectangles':len(rects),'no_points':sum(not any(c['points'] for c in row) for row in rows),
                      'points_without_hit':sum(any(c['points'] for c in row) and not any(c['hit_points'] for c in row) for row in rows),
                      'hit_rectangles':sum(any(c['hit_points'] for c in row) for row in rows),
                      'empty_channels':sum(c['points']==0 for row in rows for c in row),
                      'listed_points':sum(c['points'] for row in rows for c in row),
                      'hit_points':sum(c['hit_points'] for row in rows for c in row)}
    out['stats']=stats
    return out


def main(moduli_path):
    oracle=CertifiedPrimes()
    panels=[]
    try:
        for N in json.loads(Path(moduli_path).read_text()):
            try:
                panels.append(panel(N,oracle))
            except Exception as e:
                panels.append({'N':N,'error':str(e),'error_class':type(e).__name__})
    finally:
        oracle.close()
    return {'protocol_sha256':PROTOCOL,'status_byte_codes':list(STATUS),'panels':panels}


if __name__=='__main__':
    print(json.dumps(main(sys.argv[1]),indent=2))
