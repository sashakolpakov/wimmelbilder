from itertools import combinations
from pathlib import Path
import hashlib,json,math,subprocess
import sympy as sp
base=Path('/tmp/20261212-shear-saturation')
panel=Path('/tmp/20261212-shear-paired-connected-replay')
peeling=json.loads((base/'peel-results.json').read_bytes())
for entry in peeling:
 idx=entry['index']
 p=json.loads((panel/f'panel-{idx}'/'search.json').read_bytes())
 fact=p['shear_acquisition'];exp=0;u=fact['u']
 while 3**exp<u: exp+=1
 primes=sorted({3}|{ell for row in fact['rows'] for ell,ex in row['factors']})
 rows=sp.zeros(len(fact['rows']),len(primes))
 for i,row in enumerate(fact['rows']):
  for ell,ex in [(3,exp),*row['factors']]:
   roots=sp.sqrt_mod(-p['M'],ell,all_roots=True)
   assert len(roots)==2 and -row['t']%ell in roots
   rows[i,primes.index(ell)]=ex if -row['t']%ell==min(roots) else -ex
 pivs=entry['unit_pivots'];det=rows.extract([x['row'] for x in pivs],[primes.index(x['prime']) for x in pivs]).det()
 assert abs(det)==1
 # A rational kernel basis annihilates exactly the rational row span;
 # primitivity from the whole-row unit minor promotes this to integer membership.
 kernel=sp.Matrix.hstack(*rows.nullspace())
 for arm in ('shear','baseline'):
  buckets={};allzero=(0,)*kernel.cols
  for wi,wo in enumerate(p[arm]['words']):
   l,k=wo['label'],wo['exponent']
   if not k: key=(allzero,0,0)
   elif l not in primes: key=(allzero,l,k)
   else: key=(tuple(k*x for x in kernel.row(primes.index(l))),0,0)
   buckets.setdefault(key,[]).append(wi)
  pairs=sorted(pair for b in buckets.values() for pair in combinations(b,2))
  assert list(map(list,pairs))==entry['arms'][arm]['forced_indices']
 print(idx,*rows.shape,det,len(entry['arms']['shear']['forced_indices']),len(entry['arms']['baseline']['forced_indices']))
gp=subprocess.run(['gp','-fq'],input='for(i=1,2,F=if(i==1,Qfb(3,2,54),Qfb(10,6,17)); print(vector(4,j,Vec(qfbred(qfbpow(F,2^(j-1)))))))\n',text=True,capture_output=True,check=True)
print(gp.stdout.strip(),gp.stderr)
assert ['[[3, 2, 54], [9, 2, 18], [2, 2, 81], [1, 0, 161]]','[[10, 6, 17], [9, 2, 18], [2, 2, 81], [1, 0, 161]]']==gp.stdout.splitlines()
# 4*900+8*30(theta-7)+17*(theta-7)^2 = 16+2theta.
assert (4*900-8*210-17*112,8*30-17*14)==(16,2)
assert 16**2+161*2**2==900 and 16*pow(30,-1,161)%161==22
assert [math.gcd(22+j,161) for j in [-1,1]]==[7,23]
