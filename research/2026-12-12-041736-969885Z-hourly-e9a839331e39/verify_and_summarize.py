"""Post-run fixture-key, integer identity, status-stream and primary endpoint audit."""
import base64
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import sys
import zlib


def trace(t, codes):
    raw=zlib.decompress(base64.b64decode(t['zlib_base64']))
    assert len(raw)==t['attempts'] and hashlib.sha256(raw).hexdigest()==t['raw_sha256']
    assert Counter(raw)==Counter({i:t['counts'][s] for i,s in enumerate(codes) if t['counts'][s]})
    return raw


def certified_small_prime(n):
    return n>=2 and all(n%i for i in range(2,math.isqrt(n)+1))


def main(folder):
    protocol=(folder/'protocol.txt').read_bytes()
    acq=json.loads((folder/'results.json').read_bytes())
    key=json.loads((folder/'fixture_verification_key.json').read_bytes())
    assert hashlib.sha256(protocol).hexdigest()==acq['protocol_sha256']
    syms=acq['status_byte_codes'];summary=[]; totals=Counter()
    for t,secret in zip(acq['panels'],key,strict=True):
        N,p,q=secret['N'],secret['p']['prime'],secret['q']['prime']
        assert N==t['N']==p*q and all(certified_small_prime(x) for x in (p,q))
        for which in ('p','q'):
            seed=secret[which]
            lo,hi=seed['interval']
            digest=hashlib.sha256(seed['label'].encode()).hexdigest()
            assert seed['digest']==digest and seed['start']==lo+int(digest,16)%(hi-lo)
            assert all(not certified_small_prime(lo+(seed['start']-lo+j)%(hi-lo))
                       for j in range((seed['prime']-seed['start'])%(hi-lo)))
        lower=trace(t['lower_search'],syms)
        assert [t['lower_start']+24*j for j,e in enumerate(lower) if e==0]==[r['b'] for r in t['lowers']]
        assert t['lower_start']>=2**24*N and t['lower_start']-24<2**24*N and t['lower_start']%24==11
        assert (len(t['lowers'])==8 and lower[-1]==0) or len(lower)==250000
        h=t['D0']; count=Counter(lower_attempts=len(lower),retained_lower=len(t['lowers']))
        bounds={name:Counter() for name in ('D0','2D0')}
        hit_records=[]
        for lr in t['lowers']:
            L=lr['lower_primes']
            assert L==[lr['b']+i for i in (-72,0,72)]
            ups=trace(lr['upper_search'],syms)
            assert [v for v,e in enumerate(ups,1) if e==0]==[u['v'] for u in lr['upper']]
            assert (len(lr['upper'])==2 and ups[-1]==0) or len(ups)==4096
            count['upper_attempts']+=len(ups)
            count['lowers_without_upper']+=int(not lr['upper'])
            for u in lr['upper']:
                U=u['upper_primes']; assert U==[l+144*N*u['v']**2 for l in L]
                count['rectangles']+=1
                envelope={name:[0,0] for name in bounds}
                for name,c in u['channels'].items():
                    C,ref=c['C'],c['h']; ps=c['helper_primes']
                    assert len(ps)==len(set(ps)) and C==math.prod(ps) and ref**2%N==C%N
                    assert len(c['roots'])==2**len(ps)==len({v['v'] for v in c['roots']})
                    for v in c['roots']:
                        assert (v['v']**2+N)%C==0
                    seen=set()
                    for t0 in c['points']:
                        a,b,d=t0['a'],t0['b'],t0['d']
                        assert 0<d<=2*h and math.gcd(a,b)==1 and a*a+N*b*b==C*d*d
                        assert (a-t0['helper_root']*b)%C==0 and (a,b,d) not in seen
                        seen.add((a,b,d))
                        assert math.gcd(d,N)==t0['denominator_gcd']==1
                        z=a*pow(d,-1,N)%N
                        cuts=(math.gcd(z-ref,N),math.gcd(z+ref,N))
                        assert z==t0['root_mod_N'] and cuts==(t0['minus_gcd'],t0['plus_gcd'])
                        assert t0['hit']==any(g in (p,q) for g in cuts)
                    for label,K in [('D0',h),('2D0',2*h)]:
                        points=[z for z in c['points'] if z['d']<=K]
                        hits=[z for z in points if z['hit']]
                        assert len(points)==c['stats'][label]['points']
                        assert len(hits)==c['stats'][label]['hit_points']
                        envelope[label][0]+=len(points);envelope[label][1]+=len(hits)
                        bounds[label]['empty_channels']+=not points
                        if label=='2D0' and hits:
                            hit_records.append({'b':lr['b'],'v':u['v'],'channel':name,
                                  'denominators':sorted({z['d'] for z in hits})})
                for label,(nph,nhits) in envelope.items():
                    z=bounds[label]
                    z['rectangles']+=1;z['listed_points']+=nph;z['hit_points']+=nhits
                    z['no_points']+=not nph;z['points_without_hit']+=bool(nph and not nhits)
                    z['hit_rectangles']+=bool(nhits)
        for label,c in bounds.items():assert c==Counter(t['stats'][label])
        summary.append({'bits':N.bit_length(),'N':N,'verification_factors':[p,q],'D0':h,
                        'search':dict(count),'bounds':{k:dict(v) for k,v in bounds.items()},
                        'hit_records':hit_records})
        totals.update(count)
    return {'protocol_sha256':acq['protocol_sha256'],'panels':summary,'search_totals':dict(totals),
            'bound_totals':{label:dict(sum((Counter(s['bounds'][label]) for s in summary),Counter()))
                            for label in ('D0','2D0')},'key_used_only_in_postrun_checks':True}
if __name__=='__main__':
    print(json.dumps(main(Path(sys.argv[1])),indent=2))
