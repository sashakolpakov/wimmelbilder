"""Audit the ordinary-point and small zeta-polynomial certificates using independent PARI arithmetic."""
from pathlib import Path
from hashlib import sha256
import subprocess
import json

HERE=Path(__file__).resolve().parent


def main():
    source=HERE/'cm-two-quartics-grade.json'
    data=json.loads(source.read_text());code=['bad=0;']
    count=small=0
    for panel in ('known','matched','small'):
        rows=[json.loads(l) for l in (HERE/f'cm-two-quartics-{panel}.jsonl').read_text().splitlines()]
        if panel=='small':
            u=data['unbalanced_r_equals_one_mod_s']; extra=dict(u['curve']); extra.update(name='extra1027',n=u['n'])
            rows.append(extra)
        for row in rows:
            if row['status']!='constructed':continue
            native=(data['unbalanced_r_equals_one_mod_s']['grade'] if row['name']=='extra1027' else data[panel]['rows'][row['name']])
            for rtxt,gr in native.items():
                r=int(rtxt)
                if panel=='small':
                    h=row['diagonal'];a,b=gr['selected_trace'],gr['other_trace']
                    code.append(f'P=hyperellcharpoly(Mod(1,{r})*Polrev({h})); if(P!=(x^2-({a})*x+{r})*(x^2-({b})*x+{r}),bad++);')
                    small+=1;continue
                cases=list(zip(row['cubics'],[gr['ordinary_certificates'][k] for k in ('plus','minus','other')]))
                if 'selected_ordinary_certificate' in gr:
                    cases.append((row['selected_quotient'],gr['selected_ordinary_certificate']))
                for co,cert in cases:
                    if cert is None:continue
                    a,b,c=co; x,y=cert['point'];u,v=cert['multiple']
                    code.append(f'E=ellinit([0,{a%r},0,{b%r},{c%r}],{r});A=Mod(1,{r})*[{x},{y}];B=Mod(1,{r})*[{u},{v}];if(!ellisoncurve(E,A)||!ellisoncurve(E,B)||ellmul(E,A,{r+1})!=B,bad++);')
                    count+=1
    code.append('print(bad);')
    prog=subprocess.run(['gp','-fq'],input='\n'.join(code)+'\n',text=True,capture_output=True,check=True)
    assert not prog.stderr and prog.stdout.strip()=='0',(prog.stderr,prog.stdout)
    receipt={'grade_sha256':sha256(source.read_bytes()).hexdigest(),'verified_ordinary_witnesses':count,
             'verified_native_sextic_frobenius_factorizations':small,'errors':0}
    (HERE/'cm-two-quartics-pari-grade.json').write_text(json.dumps(receipt,indent=1)+'\n')
    print(receipt)


if __name__=='__main__':main()

