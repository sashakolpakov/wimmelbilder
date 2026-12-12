"""Independent PARI replay of the fixed saved certificate balls, with no new input selection."""
import ast, hashlib, json, math, shutil, subprocess, sys
from pathlib import Path
src=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('check_rectangle_short_norm_orientations.json')
j=json.loads(src.read_text())
cases=[]
lines=['default(parisizemax, 1000000000);','default(realprecision, 128);']
for name,c in j['channels'].items():
 N,C,h=c['N'],c['C'],c['reference_native_root']
 for row in c['by_orientation']:
  v=row['helper_root']; modulus=N*C
  aw=N*((v*pow(N,-1,C))%C)
  ad=C*((h*pow(C,-1,N))%N)
  # Solve E=vW (mod C), E=hD (mod N), and E+W+D=0 (mod 2).
  if aw%2==0: aw+=modulus
  if ad%2==0: ad+=modulus
  idx=len(cases); cases.append((name,c,row))
  lines += [f'B=[{2*modulus},{aw},{ad};0,1,0;0,0,1];',
            f'G=B~*matdiagonal([1,{N},{C}])*B;',
            'U=qflllgram(G); R=B*U;',
            f'Z=qfminim(U~*G*U,{2*N*C},,2);',
            f'print([{idx},Z[1],apply(vv->Vec(R*vv),Vec(Z[3]))]);']
run=subprocess.run([shutil.which('gp') or '/opt/homebrew/bin/gp','-q','-f'],input='\n'.join(lines)+'\n',text=True,capture_output=True,timeout=40)
if run.returncode or '***   at top-level:' in run.stderr: raise RuntimeError((run.returncode,run.stderr))
records=[]
def canonical(v):
 v=tuple(v)
 return v if next(x for x in v if x)>0 else tuple(-x for x in v)
for line in run.stdout.splitlines():
 line=line.strip()
 if not line.startswith('['): continue
 idx,twice,vs=ast.literal_eval(line)
 name,c,row=cases[idx]; N,C,kappa,h=c['N'],c['C'],c['kappa'],c['reference_native_root'];v=row['helper_root']
 got={canonical(x) for x in vs}
 expected={(w['E'],w['W'],w['D']) for w in row['witnesses']}
 assert len(got)*2==twice and len(got)==row['raw_vector_count_up_to_sign']
 assert got==expected,(name,row['signs'],got^expected)
 for E,W,D in got:
  assert E*E-kappa*N*W*W-C*D*D==0
  assert E*E+N*W*W+C*D*D<=2*N*C
  assert (E-h*D)%N==0 and (E-v*W)%C==0
  assert math.gcd(D,N)==1
 records.append({'channel':name,'helper_signs':row['signs'],'up_to_sign_count':len(got),'all_vectors_match':True,'all_native_denominators_unit':True})
assert len(records)==len(cases)==28
out={'scope':'Independent exhaustive replay of the saved fixed N=4087 Hermite balls; no new source sampling. Negative inherited native sign follows by (E,W,D)->(-E,-W,D).',
     'input_file':src.name,'input_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),
     'engine':'PARI qflllgram and robust qfminim flag 2 at 128 decimal digits, independently reconstructed certificate basis',
     'initial_attempt':'Default qfminim precision failed before producing any counts; replay increased precision and used robust flag 2.',
     'orientation_count':len(records),'total_vectors_up_to_sign_with_orientation_multiplicity':sum(r['up_to_sign_count'] for r in records),'all_match':True,'records':records,
     'gp_stderr':run.stderr}
print(json.dumps(out,indent=2))
