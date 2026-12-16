"""Independent endpoint calculation in the literal tensor algebra over each known prime."""
import json
from pathlib import Path
from time import process_time
from fractions import Fraction

here=Path(__file__).resolve().parent
audit=here.parent.parent/'cubic-reproducibility-audit'
models=json.loads((audit/'two-cm-torsion-orbits-dec15/models.json').read_text())
inputs=json.loads((audit/'known-rsa/grading-key.json').read_text())
key={int(k['p'])*int(k['q']):(int(k['p']),int(k['q'])) for k in inputs}
for _,p,q in (line.split() for line in (here/'tensor-power-rank-ladder-grade.tsv').read_text().splitlines()):
    key[int(p)*int(q)]=(int(p),int(q))


def coeff(d,r):
    raw=[Fraction(u) for u in models[str(d)]['coefficients']]
    return [k.numerator*pow(k.denominator,-1,r) % r for k in raw]


def multiply(v, w, f, g, r):
    h=[[0]*5 for _ in range(5)]
    for i in range(3):
        for j in range(3):
            for a in range(3):
                for b in range(3):
                    h[i+a][j+b]+=v[3*i+j]*w[3*a+b]
    for i in (4,3):
        for j in range(5):
            h[i-2][j]-=h[i][j]*f[0]
            h[i-3][j]-=h[i][j]*f[1]
    for j in (4,3):
        for i in range(3):
            h[i][j-2]-=h[i][j]*g[0]
            h[i][j-3]-=h[i][j]*g[1]
    return [h[i][j]%r for i in range(3) for j in range(3)]


def literal_power(m, f, g, r):
    base=[1,1,0,1,0,0,0,0,0]
    value=[1]+[0]*8
    while m:
        if m%2:
            value=multiply(value,base,f,g,r)
        base=multiply(base,base,f,g,r)
        m//=2
    return value


def determinants(v,r):
    minor=(v[4]*v[8]-v[5]*v[7])%r
    full=(v[0]*minor-v[1]*(v[3]*v[8]-v[5]*v[6])+v[2]*(v[3]*v[7]-v[4]*v[6]))%r
    return full,minor


def main():
    start=process_time()
    evidence=[]
    for panel in ('known','ladder'):
        rr=[json.loads(line) for line in (here/f'tensor-power-rank-{panel}.jsonl').read_text().splitlines()]
        keys_checked=0
        for row in rr:
            n=int(row['n'])
            p,q=key[n]
            assert p*q==n
            if 'guard' in row:
                assert int(row['guard']) in (p,q)
                continue
            k,l=row['models']
            for r,s in ((p,q),(q,p)):
                f,g=coeff(k,r),coeff(l,r)
                # At exponent N, raise the complementary-prime power by the native Frobenius.
                full,mixed=determinants(literal_power(s,f,g,r),r)
                for label,vanish in [('endpoint full determinant',full==0),('endpoint mixed minor',mixed==0)]:
                    group=row['groups'][label]
                    assert vanish==(group['global_zeros']>0 or int(group['batch_gcd'])%r==0)
                    keys_checked+=1
            for name,group in row['groups'].items():
                for fact,ticket in group['witnesses'].items():
                    fac=int(fact)
                    assert fac in (p,q) and n%fac==0
                    if name.endswith('full determinant') or name.endswith('mixed minor'):
                        length=int(ticket.split()[0])
                        exponent=n>>(n.bit_length()-length)
                        witnesses=[]
                        for r in (p,q):
                            dets=determinants(literal_power(exponent,coeff(k,r),coeff(l,r),r),r)
                            witnesses.append(dets[0 if name.endswith('full determinant') else 1])
                        assert (witnesses[0]==0)==(fac==p)
                        assert (witnesses[1]==0)==(fac==q)
                        evidence.append(dict(panel=panel,id=row['id'],n=str(n),factor=fact,stage=name,ticket=ticket,native_values=witnesses,p=str(p),q=str(q)))
        print(panel,keys_checked,'native endpoint rank checks')
    out={'endpoint_rank_checks':4*sum(not r.get('guard') for cohort in ('known','ladder') for r in [json.loads(line) for line in (here/f'tensor-power-rank-{cohort}.jsonl').read_text().splitlines()]),'rank_witnesses':evidence,'cpu_s':round(process_time()-start,6)}
    (here/'tensor-power-rank-native-grade.json').write_text(json.dumps(out,indent=1)+'\n')
    print(json.dumps(out))

if __name__=='__main__':
    main()
