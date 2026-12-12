"""Check the frozen split-prime-square panel against the earlier spread evidence."""
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import sys


def trial_prime(p):
    return p > 1 and all(p % r for r in range(2, math.isqrt(p) + 1))


def centered_form(a, value, disc):
    value %= 2*a
    if value > a:
        value -= 2*a
    assert (value*value-disc) % (4*a) == 0
    return [a, value, (value*value-disc)//(4*a)]


def selected(n, ell, disc):
    limit = math.isqrt(math.isqrt((abs(disc)-1)//4))
    assert 4*limit**4 < abs(disc) <= 4*(limit+1)**4
    raw_seed = f'prime-square-ideal-panel-v1|{n}|{ell}'.encode('ascii')
    rand = random.Random(int(hashlib.sha256(raw_seed).hexdigest(), 16))
    probes, factors = [], []
    for _ in range(256):
        p = rand.randrange(3, limit+1, 2)
        g = math.gcd(p,n)
        if 1 < g < n:
            factors.append(g)
        roots = []
        if not trial_prime(p):
            result = 'composite'
        elif disc % p == 0:
            result = 'ramified'
        else:
            roots = [r for r in range(p) if r*r % p == disc % p]
            result = 'split' if roots else 'inert'
        probes.append([p,result])
        if not roots:
            continue
        assert len(roots) == 2
        bit = rand.getrandbits(1)
        r = roots[bit]
        b = r if (r-disc) % 2 == 0 else r+p
        form = centered_form(p,b,disc)
        correction = (disc-r*r)//p * pow(2*r,-1,p) % p
        lift = r + p*correction
        b2 = lift if (lift-disc) % 2 == 0 else lift+p*p
        square = centered_form(p*p,b2,disc)
        assert square[0] <= square[2] and abs(square[1]) <= square[0]
        return dict(limit=limit,probes=probes,direct_candidate_gcds=factors,
                    orientation=bit,form=form),square
    return dict(limit=limit,probes=probes,direct_candidate_gcds=factors,
                orientation=None,form=None),None


def decode_result(raw, disc, n):
    original, v, square, oddkey, v2, oddtest, terminal, height = raw
    unit = [1,disc%2,(disc%2-disc)//4]
    def report(key,value,last,h):
        if last is None or last == unit:
            divisors = []
        else:
            a,b,c = last
            assert b==0 or abs(b)==a or a==c
            candidates = (a,c) if b==0 else ((a,4*c-a) if abs(b)==a else (2*a-b,2*a+b))
            divisors = sorted({math.gcd(n,z) for z in candidates}-{1,n})
        return dict(key=key,image=value,relation=value==unit,height=h,terminal=last,cuts=divisors)
    if height < 0:
        terminal, height = None,None
    return dict(form=original,E_power=v,
                direct=report(square,v2,v if v2==unit else None,int(v!=unit) if v2==unit else None),
                projected=report(oddkey,oddtest,terminal,height))


def run(primary_path, spread_root):
    expected=json.loads(primary_path.read_bytes())
    old={}
    for lock in json.loads((spread_root/'primary/lock.json').read_bytes()):
        raw=(spread_root/'primary'/lock['name']).read_bytes()
        assert hashlib.sha256(raw).hexdigest()==lock['sha256']
        r=json.loads(raw)
        for f in r['fields']:
            old[r['N'],f['ell']]=(f['D'],f['draw'])
    assert len(expected)==len(old)==144
    e=math.lcm(*range(1,1001))
    e//=e & -e
    gp=r'''
runform(a,b,c,B,E)={my(f=Qfb(a,b,c),v=qfbred(qfbpow(f,E)),t=v,h=0,u=qfbred(qfbpow(f,0)),last=u);
while(t!=u && h<B,last=t;t=qfbred(qfbpow(t,2));h++);
print([Vec(f),Vec(v),Vec(qfbred(qfbpow(f,2))),Vec(qfbred(qfbpow(f,2^B))),Vec(qfbred(qfbpow(v,2))),Vec(t),Vec(last),if(t==u,h,-1)]);
}
'''
    commands=[]; compare=[]; seen=set(); proposed=0
    for row in expected:
        n,ell,disc=row['N'],row['ell'],row['D']
        d,draw=old[n,ell]
        assert (n,ell) not in seen and disc==d
        seen.add((n,ell))
        assert draw['proposals']==row['uniform_proposals']
        acq,sq=selected(n,ell,disc)
        assert acq==row['prime_acquisition']
        proposed+=len(acq['probes'])
        for name, f in [('prime',acq['form']),('uniform',draw['form'])]:
            if f is None:
                assert row[name] is None
                continue
            B=2*abs(disc).bit_length()+8
            commands.append(f'runform({f[0]},{f[1]},{f[2]},{B},{e});')
            compare.append((n,disc,name,row[name],sq))
    result=subprocess.run(['gp','-fq'],input=gp+'\n'.join(commands)+'\n',
                          text=True,capture_output=True,check=True)
    assert not result.stderr,result.stderr
    totals={}; split_inputs={}
    for (n,disc,name,target,sq),line in zip(compare,result.stdout.splitlines(),strict=True):
        got=decode_result(json.loads(line),disc,n)
        assert got==target,(n,disc,name,got,target)
        if name=='prime':
            assert got['direct']['key']==sq
        for arm in ['direct','projected']:
            key=name+'_'+arm
            counts=totals.setdefault(key,[0,0])
            hits=split_inputs.setdefault(key,set())
            counts[0]+=int(got[arm]['relation'])
            counts[1]+=int(bool(got[arm]['cuts']))
            if got[arm]['cuts']:
                hits.add(n)
    return dict(fields=len(seen),probe_count=proposed,pari_forms=len(compare),
                results={k:dict(relations=t[0],splitting_draws=t[1],split_inputs=len(split_inputs[k]))
                         for k,t in totals.items()})


if __name__=='__main__':
    print(json.dumps(run(Path(sys.argv[1]),Path(sys.argv[2])),indent=2))
