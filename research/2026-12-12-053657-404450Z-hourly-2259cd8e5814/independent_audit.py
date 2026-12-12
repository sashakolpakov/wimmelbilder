"""Post-outcome audit using prime factorizations and independent PARI group arithmetic."""
import argparse, ast, hashlib, json, math, shutil, subprocess
from pathlib import Path
from sympy import factorint, isprime

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def factor(n):
    f = {int(p): int(e) for p, e in factorint(n).items()}
    assert math.prod(p**e for p,e in f.items()) == n
    assert all(isprime(p) for p in f)
    return f

def kernel(values, facts):
    primes = sorted({p for n in values for p,e in facts[n].items() if e % 2})
    positions = {p:j for j,p in enumerate(primes)}
    pivots, answer = {}, []
    for j,n in enumerate(values):
        vector = sum(1 << positions[p] for p,e in facts[n].items() if e % 2)
        word = 1 << j
        while vector:
            i = vector.bit_length()-1
            if i not in pivots:
                pivots[i] = vector, word
                break
            v,w = pivots[i]
            vector ^= v
            word ^= w
        if vector == 0:
            answer.append([i for i in range(len(values)) if word >> i & 1])
    for indices in answer:
        product = math.prod(values[i] for i in indices)
        assert math.isqrt(product)**2 == product
    return answer

def main(panel, package):
    scores = json.loads((panel/'scores.json').read_text())
    parity = json.loads((panel/'parity.json').read_text())['fields']
    assert len(scores) == len(parity) == 144
    fields, pins = {}, {}
    for entry in json.loads((package/'primary/lock.json').read_text()):
        p = package/'primary'/entry['name']
        assert digest(p) == entry['sha256']
        pins['primary/'+entry['name']] = digest(p)
        data = json.loads(p.read_text())
        for field in data['fields']:
            fields[field['D']] = (data['N'],field)
    mechanism = {x['D']:x['exact_observed_image_element_orders'][0]
                 for x in json.loads((package/'mechanism.json').read_text())}
    assert len(fields) == 144
    all_norms = sorted({a for s in scores for a in s['leading_norms']})
    facts = {n:factor(n) for n in all_norms}
    E = math.lcm(*range(1,1001)); E >>= (E & -E).bit_length()-1
    gp = [f'ex={E};',
      'inspect(f,g,m,ps,B,rs)={my(w=f,fs=vector(64),im,t,u);for(i=1,64,fs[i]=Vec(w);w=qfbred(qfbcomp(w,w)));im=qfbred(qfbpow(f,ex));if(Vec(qfbred(qfbpow(im,m)))[1]!=1,error("order upper"));for(i=1,#ps,if(Vec(qfbred(qfbpow(im,m/ps[i])))[1]==1,error("order minimal")));u=qfbred(qfbpow(g,ex*m));t=qfbred(Qfb(1,Vec(f)[2]%2,(Vec(f)[2]%2-(Vec(f)[2]^2-4*Vec(f)[1]*Vec(f)[3]))/4));while(Vec(u)[1]!=1,t=u;u=qfbred(qfbcomp(u,u)));return([fs,vector(5,i,Vec(qfbred(qfbpow(im,rs[i])))[1]==1),Vec(t)]);}']
    records = []
    for s,p in zip(scores,parity,strict=True):
        assert (s['N'],s['ell'],s['D']) == (p['N'],p['ell'],p['D'])
        N,D = s['N'],s['D']; _,f = fields[D]
        norms = s['leading_norms']; assert len(norms)==64
        assert s['order'] == mechanism[D]
        direct = sorted({math.gcd(a,N) for a in norms if 1<math.gcd(a,N)<N})
        assert direct == p['direct_gcd']
        unit_indices = [j for j,a in enumerate(norms) if math.gcd(a,N)==1]
        values = [norms[j] for j in unit_indices]
        ker = kernel(values,facts)
        assert len(ker) == p['dimension']
        if p['first']:
            assert p['first']['unit_positions'] in ker
            z = p['first']['z']; assert z*z % N == 1
            assert sorted({math.gcd(z-1,N),math.gcd(z+1,N)}) == p['parity_gcd']
        inventory = [1,E,
            math.prod(a//(a&-a) for a in norms),
            math.prod(a//(a&-a) for n in norms for a in (n-1,n,n+1) if a>0)]
        inventory.append(E*inventory[-1])
        order=s['order']; B=2*abs(D).bit_length()+8
        residues=[pow(a,B,order) for a in inventory]
        remaining=[order//math.gcd(order,a) for a in residues]
        assert remaining == s['residual_orders']
        ps=sorted(factor(order)); key=f['draw']['key']; draw=f['draw']['form']
        gp.append('print(inspect(Qfb(%s),Qfb(%s),%s,%s,%s,%s))' %
                  (','.join(map(str,key)),','.join(map(str,draw)),order,ps,B,residues))
        records.append(dict(N=N,ell=s['ell'],D=D,unit_count=len(values),
            dependency_positions=ker,direct_gcd=direct,relation=[a==1 for a in remaining],
            expected_factors=s['factors_when_annihilated'],parity_gcd=p['parity_gcd']))
    result=subprocess.run([shutil.which('gp') or '/opt/homebrew/bin/gp','-fq'],
        input='\n'.join(gp)+'\n',capture_output=True,text=True,check=True)
    if result.stderr.strip(): raise RuntimeError(result.stderr)
    checked=[ast.literal_eval(x) for x in result.stdout.splitlines() if x.strip()]
    assert len(checked)==144
    for s,r,(forms,relations,terminal) in zip(scores,records,checked,strict=True):
        assert [f[0] for f in forms] == s['leading_norms']
        assert list(map(bool,relations)) == r['relation']
        for a,b,c in forms: assert b*b-4*a*c == r['D'] and math.gcd(a,math.gcd(b,c))==1
        a,b,c=terminal
        if a==1: sides=[]
        elif b==0: sides=[a,c]
        elif abs(b)==a: sides=[a,4*c-a]
        else: assert a==c; sides=[2*a-b,2*a+b]
        factors=sorted({math.gcd(x,r['N']) for x in sides if 1<math.gcd(x,r['N'])<r['N']})
        assert factors == r.pop('expected_factors')
        assert all(isprime(x) and r['N']%x==0 for x in factors)
        r['terminal']=terminal; r['factor_on_relation']=factors
    totals=[]
    for j in range(5):
        rr=[r for r in records if r['relation'][j]]
        ff=[r for r in rr if r['factor_on_relation']]
        totals.append(dict(arm=j,relation_fields=len(rr),relation_inputs=len({r['N'] for r in rr}),
            factor_fields=len(ff),factor_inputs=len({r['N'] for r in ff})))
    for name in ['design.txt','parity-design.txt','scores.json','parity.json','replay_norms.py','replay_parity.py']:
        pins[name]=digest(panel/name)
    pins['mechanism.json']=digest(package/'mechanism.json')
    pins['primary/lock.json']=digest(package/'primary/lock.json')
    return dict(scope='post-outcome audit; true prime factorizations used only for verification',
        norm_occurrences=144*64,distinct_norms=len(all_norms),input_pins=pins,
        factorizations={str(n):[[p,e] for p,e in sorted(facts[n].items())] for n in all_norms},
        totals=totals,nonzero_kernel_fields=[r for r in records if r['dependency_positions']],
        direct_factor_fields=sum(bool(r['direct_gcd']) for r in records),records=records)

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('panel',type=Path);a.add_argument('package',type=Path)
    ns=a.parse_args(); print(json.dumps(main(ns.panel,ns.package),indent=2))
