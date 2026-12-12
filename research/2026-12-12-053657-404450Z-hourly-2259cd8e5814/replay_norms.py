"""Score the immutable spread-helper panel using public squarings and odd norm products."""
import argparse
import ast
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path


def odd_part(n):
    return n // (n & -n)


def residual(order, inventory):
    while (shared := math.gcd(order, inventory)) > 1:
        order //= shared
    return order


def score(base):
    sys.path.insert(0, str(base))
    from original_verifier import compose, power
    from original_pilot import cut
    from sympy import factorint

    primary = base / 'primary'
    evidence = {f['D']: f['exact_observed_image_element_orders'][0]
                for f in json.loads((base / 'mechanism.json').read_bytes())}
    exponent = odd_part(math.lcm(*range(1, 1001)))
    records = []
    gp_commands = []
    expected = []
    for entry in json.loads((primary / 'lock.json').read_bytes()):
        raw = (primary / entry['name']).read_bytes()
        assert hashlib.sha256(raw).hexdigest() == entry['sha256']
        result = json.loads(raw)
        for f in result['fields']:
            D, draw = f['D'], f['draw']
            unit = (1, D % 2, (D % 2 - D) // 4)
            key = tuple(draw['key'])
            image = power(key, exponent, D, unit)
            assert image == tuple(draw['identity_test'])
            order = evidence[D]
            assert power(image, order, D, unit) == unit
            assert all(power(image, order // p, D, unit) != unit for p in factorint(order))
            norms = []
            word = key
            for _ in range(64):
                norms.append(word[0])
                word = compose(word, word, D)
            s0 = math.prod(odd_part(a) for a in norms)
            s1 = math.prod(odd_part(n) for a in norms for n in (a-1, a, a+1) if n > 0)
            inventories = (1, exponent, s0, s1, exponent*s1)
            remaining = [residual(order, s) for s in inventories]
            g = tuple(draw['form'])
            terminal = unit
            word = power(g, exponent*order, D, unit)
            while word != unit:
                terminal, word = word, compose(word, word, D)
            factors = cut(result['N'], terminal)
            if draw['relation']:
                assert sorted(draw['factors']) == factors
            # PARI recomputes all 64 norms and tests each exponent modulo the proved order.
            a,b,c = key
            B = 2*abs(D).bit_length()+8
            gp_commands.append(f'print(check(Qfb({a},{b},{c}),{order},{B}))')
            expected.append([norms, [int(r == 1) for r in remaining]])
            records.append(dict(N=result['N'], ell=f['ell'], D=D, order=order,
                                leading_norms=norms, residual_orders=remaining,
                                factors_when_annihilated=factors))
    gp = ['odd(n)=n/2^valuation(n,2);', f'ex={exponent};',
          'check(f,m,B)={my(w=f,ns=vector(64),s=1,t=1,ls,vals);for(j=1,64,my(a=Vec(w)[1]);ns[j]=a;s*=odd(a);for(k=max(1,a-1),a+1,t*=odd(k));w=qfbred(qfbcomp(w,w)));ls=[1,ex,s,t,ex*t];w=qfbred(qfbpow(f,ex));vals=vector(5,j,Vec(qfbred(qfbpow(w,lift(Mod(ls[j],m)^B))))[1]==1);return([ns,vals]);}',
          *gp_commands]
    checked = subprocess.run(['gp','-fq'], input='\n'.join(gp)+'\n',capture_output=True,text=True,check=True)
    if checked.stderr.strip():
        raise RuntimeError(checked.stderr)
    assert [ast.literal_eval(line) for line in checked.stdout.splitlines()] == expected
    return records


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('spread_package', type=Path)
    args = parser.parse_args()
    print(json.dumps(score(args.spread_package.resolve()), indent=2))
