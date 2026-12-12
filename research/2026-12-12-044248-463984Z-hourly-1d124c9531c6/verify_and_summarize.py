"""Post-search exact verification. Only this step opens the separate factor key."""
import base64
import hashlib
import itertools
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import zlib

def certify(values):
    vals=sorted(set(values))
    inp='\n'.join(f'print(isprime({n}))' for n in vals)+'\n'
    r=subprocess.run([shutil.which('gp'),'-fq'],input=inp,text=True,capture_output=True,check=True)
    assert not r.stderr and r.stdout.split()==['1']*len(vals)

def check_trace(trace):
    raw=zlib.decompress(base64.b64decode(trace['zlib_base64']))
    assert len(raw)==trace['attempts']
    assert hashlib.sha256(raw).hexdigest()==trace['raw_sha256']
    names=('ok','composite_0','composite_1','composite_2','color_0','color_1','color_2')
    assert {name:raw.count(i) for i,name in enumerate(names)}==trace['counts']

def score(rows,N,mult,base):
    cutoff=math.isqrt(math.isqrt(N))
    active=[(row,w) for row in rows for w in row['records']
            if w['residual']<=mult*cutoff and (not base or w['m']==1)]
    def tally(hit):
        keep=[(r,w) for r,w in active if not hit or w['mixed']]
        return dict(rectangles=len({(r['center'],r['v']) for r,w in keep}),
                    points=len({(r['center'],r['v'],r['channel'],w['a'],w['b'],w['d']) for r,w in keep}))
    return dict(nonempty=tally(False),mixed=tally(True))

def verify(folder):
    freeze=json.loads((folder/'freeze-manifest.json').read_text())
    for item in freeze['files']:
        assert hashlib.sha256((folder/item['path']).read_bytes()).hexdigest()==item['sha256']
    fixtures=json.loads((folder/'moduli.json').read_text())
    keypath=folder/'verification-key/fixture_verification_key.json'
    rawkey=keypath.read_bytes()
    record=json.loads((folder/'fixture-generation.json').read_text())
    assert hashlib.sha256(rawkey).hexdigest()==record['key_sha256']
    keys=json.loads(rawkey)
    assert len(fixtures)==len(keys)==4
    primes=[];summaries=[];checked=hit_count=0
    for f,k in zip(fixtures,keys):
        N=f['N'];assert all(f[t]==k[t] for t in ('index','N','bits'))
        p,q=k['p']['prime'],k['q']['prime'];primes.extend([p,q])
        assert p*q==N and p<q and N.bit_length()==f['bits']
        for side in ('p','q'):
            entry=k[side];lo,hi=entry['interval'];Y=1<<(f['bits']//2)
            u,v=(23,25) if side=='p' else (27,29)
            assert [lo,hi]==[u*Y//32,v*Y//32]
            assert lo<=entry['prime']<hi
            hx=hashlib.sha256(entry['label'].encode('ascii')).hexdigest()
            assert hx==entry['sha256'] and entry['start']==lo+int(hx,16)%(hi-lo)
        outdir=folder/f"panel-{f['index']}"
        astatus=json.loads((outdir/'acquisition-status.json').read_text())
        wstatus=json.loads((outdir/'windows-status.json').read_text())
        summary=dict(f,acquisition_status=astatus,windows_status=wstatus)
        if astatus['status']!='complete':
            summaries.append(summary);continue
        a=json.loads((outdir/'acquisition.json').read_text())['panels'][0]
        if 'error' in a:
            summary['acquisition_error']=a['error'];summaries.append(summary);continue
        assert a['N']==N
        check_trace(a['lower_search'])
        assert a['lower_search']['attempts']<=250000 and len(a['lowers'])<=8
        rects={}
        for lower in a['lowers']:
            lo=lower['lower_primes'];b=lower['b']
            assert lo==[b-72,b,b+72]
            assert b>=2**24*N and b%24==11
            assert (b-a['lower_start'])%24==0
            check_trace(lower['upper_search'])
            assert lower['upper_search']['attempts']<=4096 and len(lower['upper'])<=2
            primes.extend(lo)
            for ell in lo:assert pow(N%ell,(ell-1)//2,ell)==ell-1
            for upper in lower['upper']:
                hi=upper['upper_primes'];v=upper['v']
                assert 1<=v<=4096 and hi==[ell+144*N*v*v for ell in lo]
                assert len(set(lo+hi))==6
                primes.extend(hi)
                for ell in hi:assert pow(N%ell,(ell-1)//2,ell)==ell-1
                rects[(b,v)]=(lo,hi)
        summary.update(lower_centers=a['lower_search']['attempts'],lower_rows=len(a['lowers']),
                       upper_shifts=sum(l['upper_search']['attempts'] for l in a['lowers']),
                       lower_without_upper=sum(not l['upper'] for l in a['lowers']),
                       lower_cap=a['stop']=='center_cap',
                       upper_caps=sum(l['stop']=='v_cap' for l in a['lowers']),
                       rectangles=len(rects))
        if wstatus['status']!='complete':
            summaries.append(summary);continue
        wdata=json.loads((outdir/'windows.json').read_text())[0]
        assert wdata['N']==N and wdata['rectangles']==len(rects)
        assert len(wdata['rows'])==4*len(rects)
        for row in wdata['rows']:
            lo,hi=rects[(row['center'],row['v'])]
            if row['channel']=='crossed': factors=[lo[0],lo[2],hi[0],hi[2]];h=lo[0]*hi[2]%N
            else:
                j=('left','center','right').index(row['channel']);factors=[lo[j],hi[j]];h=lo[j]%N
            C=math.prod(factors)
            assert math.gcd(C,N)==1 and (C-h*h)%N==0
            for rec in row['records']:
                aa,bb,d=rec['a'],rec['b'],rec['d'];checked+=1
                assert aa>=0 and bb>=0 and d>0 and math.gcd(aa,bb)==1
                assert aa*aa+N*bb*bb==C*d*d
                assert d==rec['m']*rec['residual'] and rec['residual']<=2*wdata['cutoff']
                assert math.gcd(d,N)==1 and rec['h']==h
                root=aa*pow(d,-1,N)%N
                assert root==rec['root'] and (root*root-C)%N==0
                gs=[math.gcd(root-h,N),math.gcd(root+h,N)]
                assert gs==rec['gcds'] and rec['mixed']==any(1<g<N for g in gs)
                if rec['mixed']:
                    hit_count+=1
                    assert set(gs)=={p,q}
        scores={str(j):{name:score(wdata['rows'],N,j,name=='base') for name in ('base','all')} for j in (1,2)}
        assert scores==wdata['scores']
        # Original acquisition includes all coordinate signs; compare invariant point sets.
        for j in (1,2):
            for mode in ('base','all'):
                sc=scores[str(j)][mode]
                sc['no_points']=len(rects)-sc['nonempty']['rectangles']
                sc['points_without_hit']=sc['nonempty']['rectangles']-sc['mixed']['rectangles']
            orig=a['stats']['D0' if j==1 else '2D0']
            base=scores[str(j)]['base']
            assert orig['hit_rectangles']==base['mixed']['rectangles']
            assert orig['no_points']==base['no_points']
        summary.update(scores=scores,disks=wdata['disks'],
                       primitive_tests=wdata['tested_primitive_directions_up_to_sign'],
                       denominators=sorted({r['d'] for row in wdata['rows'] for r in row['records'] if r['mixed']}))
        summaries.append(summary)
    certify(primes)
    return dict(status='PASS',source_checksums_match=True,factor_key_unchanged=True,
                checked_records=checked,checked_mixed_records=hit_count,
                certified_distinct_primes=len(set(primes)),panels=summaries,
                note='Independent exact identities and native gcd checks; primary enumeration is the unchanged published search.')

if __name__=='__main__':print(json.dumps(verify(Path(sys.argv[1])),indent=2))
