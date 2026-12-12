"""Independent frozen 3mod8/no-tag helper generation; shares only public utilities."""
from pathlib import Path
import importlib.util,json,hashlib,math,random,time,traceback
root=Path(__file__).resolve().parent
protocol_path=root/'native-blind-tagfree-helper-protocol-20261212.json'
cfg=json.loads(protocol_path.read_text())
spec=importlib.util.spec_from_file_location('utilities',root/'native-blind-tagged-helper-experiment-20261212.py')
u=importlib.util.module_from_spec(spec);spec.loader.exec_module(u)
u.DEADLINE=time.monotonic()+cfg['caps']['total_seconds']


def unit_class(M,N,known_primes,rng):
 for count in range(1,cfg['caps']['residue_attempts_per_pair']+1):
  b=3+8*rng.randrange(M//8)
  if math.gcd(b,M)!=1:continue
  if u.jacobi(N,b)!=1:continue
  if any(pow(b%p,(p-1)//2,p)!=1 for p in known_primes):continue
  return b,count
 raise RuntimeError('residue search cap')


def generate(N,c,rng):
 M=8*N;target=u.crt_pair(c,N,1,8)
 b,a1=unit_class(M,N,[],rng)
 p,s1=u.prime_in_class(b,M,set())
 q,s2=u.prime_in_class(target*pow(b,-1,M)%M,M,{p})
 A=p*q
 MB=8*N*A;targetB=u.crt_pair(c,N,2*A-1,8*A)
 b2,a2=unit_class(MB,N,[p,q],rng)
 r,s3=u.prime_in_class(b2,MB,{p,q})
 s,s4=u.prime_in_class(targetB*pow(b2,-1,MB)%MB,MB,{p,q,r})
 B=r*s;helpers=[p,q,r,s]
 assert len(set(helpers))==4 and all(v%8==3 for v in helpers)
 assert all(u.gp(f'print(isprime({v}));')==1 for v in helpers)
 assert math.gcd(A*B,N)==1 and A%N==B%N==c and A%8==B%8==1
 assert all(pow(N%v,(v-1)//2,v)==1 for v in helpers)
 assert all(B%v==v-1 and pow(B%v,(v-1)//2,v)==v-1 for v in (p,q))
 assert all(pow(A%v,(v-1)//2,v)==1 for v in (r,s))
 assert B>2*A
 return {'A':A,'B':B,'helper_primes':helpers,'A_bits':A.bit_length(),'B_bits':B.bit_length(),
         'search_modulus_bits':[M.bit_length(),MB.bit_length()],'unit_class_attempts':[a1,a2],
         'AP_searches':[s1,s2,s3,s4],'all_primality_and_congruence_checks_pass':True}


def main():
 private_rng=random.Random(cfg['private_rng_seed']);generator_rng=random.Random(cfg['helper_rng_seed'])
 rows=[];start=time.monotonic()
 for i,N in enumerate(cfg['native_inputs']):
  attempts=0
  while True:
   attempts+=1;t=private_rng.randrange(1,N)
   if math.gcd(t,N)==1:break
  c=t*t%N;commit=hashlib.sha256(f'{i}:{N}:{t}'.encode()).hexdigest();del t
  row={'index':i,'N':N,'tau':1,'public_square':c,'private_root_commitment':commit,'private_unit_draws':attempts}
  try:
   gen=generate(N,c,generator_rng);row['generator']=gen
   A=gen['A'];B=gen['B'];helpers=gen['helper_primes']
   try:
    raw=u.gp(f'addprimes({helpers});v=qfsolve(matdiagonal([{A},-{B},-1]));print(Vec(v));')
    row['regular_seed']=u.point_report(raw,N,[A,-B,-1])
   except Exception as exc:row['regular_seed']={'error':repr(exc)}
   try:
    signed=u.signed_seed(N,1,gen)
    signed['raw_content_native_gcd']=math.gcd(signed['integer_content'],N)
    row['signed_seed']=signed
   except Exception as exc:row['signed_seed']={'error':repr(exc),'traceback':traceback.format_exc()}
   row['status']='generated'
  except Exception as exc:row.update(status='ERROR_OR_CAP',error=repr(exc),traceback=traceback.format_exc())
  rows.append(row)
  print(json.dumps({'N':N,'c':c,'status':row['status'],
     'regular_gcds':row.get('regular_seed',{}).get('coordinate_gcds'),
     'signed_gcds':row.get('signed_seed',{}).get('coordinate_gcds'),
     'signed_ratio':row.get('signed_seed',{}).get('native_ratio'),
     'raw_content_gcd':row.get('signed_seed',{}).get('raw_content_native_gcd')}),flush=True)
 report={'protocol_sha256':hashlib.sha256(protocol_path.read_bytes()).hexdigest(),
         'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         'utility_engine_sha256':hashlib.sha256((root/'native-blind-tagged-helper-experiment-20261212.py').read_bytes()).hexdigest(),
         'elapsed_seconds':time.monotonic()-start,'rows':rows,
         'summary':{'attempted':len(rows),'generated':sum(r['status']=='generated' for r in rows),
          'regular_verified':sum('primitive_point' in r.get('regular_seed',{}) for r in rows),
          'regular_coordinate_hits':sum(r.get('regular_seed',{}).get('any_coordinate_hit',False) for r in rows),
          'signed_verified':sum('primitive_point' in r.get('signed_seed',{}) for r in rows),
          'signed_coordinate_hits':sum(r.get('signed_seed',{}).get('any_coordinate_hit',False) for r in rows),
          'signed_mixed_ratio_hits':sum(r.get('signed_seed',{}).get('mixed_ratio_hit',False) for r in rows)},
         'scope':'Separate frozen four-input smoke experiment. Plain native inputs, private-root RNG separated from generator. Only known helper primes are supplied to regular qfsolve; signed construction is a certificate-lattice SVP, with no native factorization requested. No asymptotic rate or target-cost prime search is inferred.'}
 out=root/'native-blind-tagfree-helper-results-20261212.json';out.write_text(json.dumps(report,indent=2)+'\n')
 print(report['summary'],len(out.read_bytes()),hashlib.sha256(out.read_bytes()).hexdigest(),flush=True)

if __name__=='__main__':main()
