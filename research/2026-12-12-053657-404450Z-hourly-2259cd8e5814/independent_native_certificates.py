"""Verify the six singleton cases with PARI number-field ideal arithmetic.

Pass the spread pilot's primary directory. No study arithmetic is imported.
"""
import json
from pathlib import Path
import subprocess
import sys

primary = Path(sys.argv[1])
cases = {
    (175674564248723, 149): 45,
    (209477389952009, 59): 63,
    (209477389952009, 79): 5,
    (209477389952009, 101): 29,
    (194371673179553, 163): 40,
}
fixtures = []
for record in json.loads((primary / 'lock.json').read_bytes()):
    data = json.loads((primary / record['name']).read_bytes())
    for f in data['fields']:
        pair = (data['N'], f['ell'])
        if pair in cases:
            fixtures.append((*pair, cases[pair], f['D'], f['draw']['form']))
assert len(fixtures) == 5
fixtures.append((2419, 17, -1, -41123, [49, -25, 213]))

# The polynomial variable is the power-basis integer w=(d+sqrt(D))/2.
# Use NF ideals throughout, converting the shortest vector back from nf.zk.
program = r'''
default(realprecision,160);
conjelt(z,d)=subst(z,x,d-x);
nfideal(nf,F,d,conjflag)={my(w=if(conjflag,d-x,x));return(idealhnf(nf,component(F,1),w-(component(F,2)+d)/2));}
run(N,D,j,seed)={my(d=D%2,P=x^2-d*x+(d^2-D)/4,nf=nfinit(P),B=2*logint(-D,2)+10,Kform,Hform);
if(j<0,Hform=seed;Kform=qfbred(qfbpow(seed,2)),Kform=qfbred(qfbpow(seed,2^(B+j-1)));Hform=qfbred(qfbpow(Kform,2)));
if(qfbred(qfbpow(Kform,2))!=Hform,error("half mismatch"));
my(a=component(Hform,1),A=component(Kform,1),t=sqrtint(a));
if(t^2!=a || gcd(N,A*a)!=1,error("norm guard"));
my(H=nfideal(nf,Hform,d,0),K=nfideal(nf,Kform,d,0),Hb=nfideal(nf,Hform,d,1));
my(J=idealadd(nf,H,t),Prod=idealmul(nf,idealpow(nf,K,2),Hb));
if(idealpow(nf,J,2)!=H || idealnorm(nf,J)!=t,error("integral ideal square root"));
my(z=vector(2,i,lift(nfbasistoalg(nf,Prod[,i]))),Q=matrix(2,2,i,k,nfelttrace(nf,Mod(z[i]*conjelt(z[k],d),P))));
my(vals=qfminim(Q,2*A^2*a,3,2),v=vals[3][,1],gamma=z[1]*v[1]+z[2]*v[2]);
if(nfeltnorm(nf,gamma)!=A^2*a || idealhnf(nf,gamma)!=Prod,error("principal generator"));
my(scalar=lift(Mod(subst(gamma,x,Mod(d,N)/2),N)),root=lift(Mod(scalar,N)/A),ratio=lift(Mod(root,N)/t));
if((root^2-a)%N || (ratio^2-1)%N,error("root guard"));
print([a,A,t,root,ratio,gcd(ratio-1,N),gcd(ratio+1,N)]);
}
'''
for N, ell, j, D, form in fixtures:
    program += f'run({N},{D},{j},Qfb({",".join(map(str,form))}));\n'
run = subprocess.run(['gp', '-fq'], input=program, text=True, capture_output=True, check=True)
assert not run.stderr, run.stderr
rows = []
for case, line in zip(fixtures, run.stdout.splitlines(), strict=True):
    N, ell, j, D, _ = case
    a, A, t, root, ratio, minus, plus = json.loads(line)
    expected = {(209477389952009,79):183978437543455,(194371673179553,163):119287805257087,(2419,17):1887}.get((N,ell),1)
    assert ratio in (expected, N-expected)
    rows.append(dict(N=N,ell=ell,position=j,norm=a,half_norm=A,integer_root=t,
                     native_root=root,ratio=ratio,gcd_minus=minus,gcd_plus=plus))
print(json.dumps(rows,indent=2))
