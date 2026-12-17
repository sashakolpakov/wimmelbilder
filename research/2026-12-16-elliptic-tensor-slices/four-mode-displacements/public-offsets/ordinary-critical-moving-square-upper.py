"""Frozen upper prime assignment. Pass --clean to recompute all curve coordinates from n."""
import hashlib
import json
import math
import sys
from pathlib import Path
from runpy import run_path
from time import monotonic, process_time
from flint import fmpz

HERE=Path(__file__).resolve().parent
BASE=run_path(str(HERE/'ordinary-critical-moving-square-pencil.py'))
CACHE_SHA256='27d9c68bccc68afdecfb3643f355d12d2870fce85cbe7ea3ee769b12a4498bf9'

def solve(n,r):
    floor=math.isqrt(n)
    low,high=floor+1,2*(floor+(floor*floor!=n))
    d=int(r['D'])
    tmax=int(fmpz(n).root(5))
    assert int(r['n'])==n and tmax**5<=n<(tmax+1)**5
    xp,xq=int(r['x_MP']),int(r['x_MQ'])
    lifts={'sum':(xp+xq)%n,'difference':(xp-xq)%n}
    out=dict(n=str(n),D=str(d),T=str(tmax),low=str(low),high=str(high),certificate_min_divisor=str(floor//2),
             x_MP=str(xp),x_MQ=str(xq),sections={},factors=[],setup_gcds={})
    for guard,value in [('discriminant',68),('D',d)]+list(lifts.items()):
        g=math.gcd(n,value)
        out['setup_gcds'][guard]=str(g)
        if 1<g<n:
            assert n%g==0
            out['factors'].append(str(g))
    for tag,lift in lifts.items():
        x0=lift%d
        sec=dict(section_lift=str(lift),x0=str(x0),windows=[],zero_parameter_in_range=(-x0)%d<=tmax)
        for sign,k,left,right in BASE['windows'](x0,d,tmax,low,high):
            w=BASE['window'](n,left,right,floor//2,tmax)
            w.update(sign=sign,k=k)
            for p in map(int,w['factors']):
                t=(sign*p-x0)%d
                assert t<=tmax and n%p==0
                out['factors'].append(str(p))
            sec['windows'].append(w)
        out['sections'][tag]=sec
    return out

if __name__=='__main__':
    clean=sys.argv[1:]==['--clean']
    if not clean:
        if sys.argv[1:]: raise ValueError("unknown argument")
        cache=(HERE/'ordinary-critical-cross-slice-matched-hard.jsonl').read_bytes()
        assert hashlib.sha256(cache).hexdigest()==CACHE_SHA256
        setup={int(r['n']):r for r in map(json.loads,cache.splitlines())}
    for line in sys.stdin:
        n=int(line)
        cpu,wall=process_time(),monotonic()
        result=solve(n,BASE['solve'](n) if clean else setup[n])
        result.update(cpu_s=process_time()-cpu,wall_s=monotonic()-wall,
                      source='fresh' if clean else CACHE_SHA256)
        print(json.dumps(result,separators=(',',':')),flush=True)
