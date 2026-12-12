"""Post-lock independent GP class, square-collision, native-mark and fixture verifier."""
import ast
from collections import Counter,defaultdict
import hashlib
import itertools
import json
import math
from pathlib import Path
import shutil
import statistics
import subprocess
import sys

GP_ENGINE=r'''one(M,p,k)={
my(e=abs(k),t0,n,r,F,Z,T,U,V,g,K);
if(e==0,print([[1,0,M],[1,0,M],1,0]);return());
t0=lift(sqrt(Mod(-M,p)));t0=min(t0,p-t0);
F=Qfb(p,-2*t0,(t0*t0+M)/p);
K=Vec(qfbred(qfbpow(F,k)));g=Vec(qfbred(qfbpow(F,2*k)));
n=p^(2*e);r=lift(sqrt(-M+O(p^(2*e))));
if(r%p!=t0,r=(-r)%n);if(k<0,r=(-r)%n);
Z=qfbredsl2(Qfb(n,-2*r,(r*r+M)/n));T=Z[2];
if(Vec(Z[1])!=g || matdet(T)!=1,error("orientation error"));
U=lift(Mod(n*T[1,1]-r*T[2,1],M)/Mod(p^e,M));
V=lift(Mod(n*T[1,2]-r*T[2,2],M)/Mod(p^e,M));
print([K,g,U,V]);
};'''

def gp(lines):
    s=subprocess.run([shutil.which('gp'),'-fq'],input='\n'.join(lines)+'\n',text=True,capture_output=True,check=True)
    assert not s.stderr,s.stderr[:700]
    return s.stdout.splitlines()

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def stats(arm,eligible):
    words=arm['words']
    chosen=[pair for pair in arm['pairs'] if all(words[i]['label'] in eligible or words[i]['exponent']==0 for i in pair['indices'])]
    cats=Counter(p['category'] for p in chosen)
    kinds=Counter(p['pair_kind'] for p in chosen)
    mixed=[p for p in chosen if p['category']=='mixed']
    return {'labels':len(eligible),'pairs':len(chosen),'counts':dict(sorted(cats.items())),
            'pair_kinds':dict(sorted(kinds.items())),'mixed_pair_kinds':dict(sorted(Counter(p['pair_kind'] for p in mixed).items())),
            'mixed_buckets':len({tuple(words[p['indices'][0]]['sqclass']) for p in mixed}),
            'hit':bool(mixed),'twist_only_pairs':sum(p['twist_only_return'] for p in chosen)}

def arm_check(data,name):
    N,M=data['N'],data['M']
    labels=data[name+'_acquisition']['labels']
    arm=data[name]
    words=arm['words']
    ordered=[(1,0)]+[(p,k) for p in labels for k in range(-16,17) if k]
    assert ordered==[(w['label'],w['exponent']) for w in words]
    messages=[GP_ENGINE]+[f'one({M},{p},{k})' for p,k in ordered]
    groups=defaultdict(list);components=[]
    for i,line in enumerate(gp(messages)):
        a,g,u,v=ast.literal_eval(line);w=words[i]
        assert a==w['class'] and g==w['sqclass']
        groups[tuple(g)].append(i)
        components.append((u,v))
    assert len(components)==len(words) and len(groups)==arm['squared_key_count']
    expected={}
    for g,ids in groups.items():
        if len(ids)<2:continue
        t=next(t for t in range(8) if math.gcd(g[0]+g[1]*t+g[2]*t*t,N)==1)
        # The first reduced basis vector plus t times the second is the same
        # oriented ray in each canonical form. Native evaluation divides by the
        # half-word norm. The quotient of two resulting units is its sign.
        sv={i:(components[i][0]+t*components[i][1])%N for i in ids}
        for i,j in itertools.combinations(ids,2):
            z=sv[i]*pow(sv[j],-1,N)%N
            assert z*z%N==1
            expected[(i,j)]=min(z,(-z)%N)
    assert len(expected)==len(arm['pairs'])
    for pair in arm['pairs']:
        i,j=pair['indices']
        z=pair['root'];assert expected.pop((i,j))==min(z,(-z)%N)
        x,y=pair['generator'];a=pair['quotient_norm']
        assert x*x+M*y*y==a*a and z==x*pow(a,-1,N)%N
        gs=[math.gcd(z-1,N),math.gcd(z+1,N)]
        assert gs==pair['native_gcds']
        mixed=any(1<u<N for u in gs)
        assert pair['category']==('mixed' if mixed else ('equal_class' if words[i]['class']==words[j]['class'] else 'synchronized_nonprincipal'))
        if mixed:assert math.prod(gs)==N and min(gs)>1
        zm=x*pow(a,-1,M)%M
        cg=[math.gcd(zm-1,M),math.gcd(zm+1,M)]
        assert cg==pair['twist_gcds'] and pair['twist_only_return']==any(1<h<M and math.gcd(h,N)==1 for h in cg)
    assert not expected
    return stats(arm,set(labels))

def symbol(p,l):
    v=pow(l%p,(p-1)//2,p);assert v in (1,p-1)
    return '+' if v==1 else '-'

def fixture_check(entry):
    seed='native-3adic-complement-pairing-v1-20261212'
    Y=2**(entry['bits']//2)
    for s,lo,hi in [('p',23*Y//32,25*Y//32),('q',27*Y//32,29*Y//32)]:
        label=f"{seed}|{entry['index']}|{entry['bits']}|{s}"
        h=hashlib.sha256(label.encode()).hexdigest();start=lo+int(h,16)%(hi-lo)
        assert entry[s]['interval']==[lo,hi] and entry[s]['start']==start and entry[s]['sha256']==h
        chk=int(gp([f'print(nextprime({start}))'])[0])
        if chk>=hi:chk=int(gp([f'print(nextprime({lo}))'])[0])
        assert chk==entry[s]['prime']
    assert entry['p']['prime']*entry['q']['prime']==entry['N']

def verify_acquisition(data):
    N,M=data['N'],data['M'];a=data['shear_acquisition'];u=a['u'];t0=a['t0']
    assert u*u<=N<(3*u)**2 and (t0*t0+M)%u==0 and math.gcd((t0*t0+M)//u,6)==1
    assert a['r']<=u//2 and 0<a['r']<u and u%3==0 and (a['r']**2+M)%u==0
    assert t0%u==a['r'] and all(math.gcd((i*i+M)//u,6)>1 for i in range(a['r'],t0,u))
    labels=[];factors=set();events=[]
    for j,row in enumerate(a['rows']):
        t=t0+6*u*j;v=(t*t+M)//u
        assert row['t']==t and row['j']==j and row['v']==v
        if 'skipped' in row:
            assert v>=N and j==len(a['rows'])-1
            continue
        ff=row['factors'];assert v<N and math.prod(p**e for p,e in ff)==v
        assert len({p for p,e in ff})==len(ff) and ff==sorted(ff)
        new=[];overflow=[]
        for p,e in ff:
            factors.add(p);g=math.gcd(p,N)
            if 1<g<N: events.append({'j':j,'prime':p,'gcd':g})
            if p%2 and M%p and p not in labels:
                assert pow(-M%p,(p-1)//2,p)==1
                if len(labels)<32:new.append(p);labels.append(p)
                else:overflow.append(p)
        assert new==row['new_labels'] and overflow==row['overflow']
    assert events==a['native_gcd_events'] and labels==a['labels']
    assert gp([f'print(isprime({v}))' for v in sorted(factors)])==['1']*len(factors)
    baseline=data['baseline_acquisition']
    primes=ast.literal_eval(gp([f'print(primes([3,{2*baseline["odd_candidates"]+1}]))'])[0])
    assert len(primes)==baseline['prime_candidates']
    assert [p for p in primes if M%p and pow(-M%p,(p-1)//2,p)==1]==baseline['labels']
    assert len(baseline['labels'])==len(labels)
    return {'factored_complements':sum('factors' in r for r in a['rows']),'last_j':a['rows'][-1]['j'],
            'complement_factorizations_native_gcds':len(events),'distinct_complement_prime_factors':len(factors),
            'baseline_odd_candidates':baseline['odd_candidates'],'baseline_primes_tested':len(primes),
            'overlap_labels':sorted(set(labels)&set(baseline['labels'])),
            'prime_label_ranges':{name:[min(data[name+'_acquisition']['labels']),max(data[name+'_acquisition']['labels'])] for name in ('shear','baseline')}}

def verify(base):
    freeze=json.loads((base/'freeze.json').read_text());assert all(sha(base/k)==v for k,v in freeze.items())
    lock=json.loads((base/'primary-lock.json').read_text())
    fixed=json.loads((base/'fixtures.json').read_text())
    gen=json.loads((base/'fixture-generation.json').read_text())
    assert len(lock)==len(fixed)==8 and gen['public_sha256']==sha(base/'fixtures.json')
    src=base/'verification-key/factors.json';assert gen['key_sha256']==sha(src)
    keys=json.loads(src.read_text())
    out=[]
    for f,k,status in zip(fixed,keys,lock,strict=True):
        assert f=={n:k[n] for n in f};fixture_check(k)
        panel=base/f"panel-{f['index']}";assert sha(panel/'search.json')==status['output_sha256']
        if status['state']!='completed':
            out.append({**f,'status':status['state']});continue
        a=json.loads((panel/'search.json').read_text())
        assert all(a[n]==f[n] for n in f);p,q=k['p']['prime'],k['q']['prime']
        info={**f,'s':a['s'],'status':'replayed','acquisition':verify_acquisition(a)}
        profiles={}
        for name in ('shear','baseline'):
            info[name]=arm_check(a,name)
            pp=defaultdict(list)
            for l in a[name+'_acquisition']['labels']:
                pp[symbol(p,l)+symbol(q,l)].append(l)
            profiles[name]=pp
            for pair in a[name]['pairs']:
                if pair['category']=='mixed':assert set(pair['native_gcds'])=={p,q}
        info['post_key_native_legendre_counts']={n:{g:len(v) for g,v in d.items()} for n,d in profiles.items()}
        info['matched_profile']={}
        for name in profiles:
            keep=set()
            for g in ('++','+-','-+','--'):
                count=min(len(profiles['shear'][g]),len(profiles['baseline'][g]))
                keep.update(profiles[name][g][:count])
            info['matched_profile'][name]=stats(a[name],keep)
        out.append(info)
    return {'scope':'Independent exact GP keys, compact reduced-basis marks and complete collision inventory; hidden factor key first read after the primary lock.', 'primary_lock_sha256':sha(base/'primary-lock.json'),'panels':out}

if __name__=='__main__':
    print(json.dumps(verify(Path(__file__).resolve().parent),indent=2))
