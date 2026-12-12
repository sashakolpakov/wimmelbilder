"""Replay the independently written fixed public real-conic fixture."""
from pathlib import Path
import hashlib,json,subprocess,sys,time,math
here=Path(__file__).resolve().parent
fixture=here/'all_sheet_norm_solver_real_fixture.json'
f=json.loads(fixture.read_text())
cmd=[sys.executable,str(here/'all_sheet_norm_solver.py'),str(f['N']),str(f['C']),
     '--kappa','1','--D',str(f['D']),'--B',str(f['B']),
     '--roots',','.join(map(str,f['roots'])),'--max-candidates','200000']
start=time.monotonic()
try:
 r=subprocess.run(cmd,text=True,capture_output=True,timeout=30)
 if r.returncode: out={'complete':False,'error':r.stderr,'returncode':r.returncode}
 else:
  out=json.loads(r.stdout)
  for a,b,d in out['points']:
   assert a*a-f['N']*b*b==f['C']*d*d and math.gcd(a,b)==1
   assert max(abs(a),abs(b))<=1<<f['B'] and 1<=d<=f['D']
  # The frozen B happens to put the entire height box below sqrt(C).
  if (1<<f['B'])**2 < f['C']:
   assert out['points']==[]
   out['independent_empty_reason']='a^2 <= 2^(2B) < C, while a^2-N*b^2=C*d^2 >= C'
except subprocess.TimeoutExpired:
 out={'complete':False,'error':'prespecified 30-second timeout'}
out['fixture_sha256']=hashlib.sha256(fixture.read_bytes()).hexdigest()
out['solver_sha256']=hashlib.sha256((here/'all_sheet_norm_solver.py').read_bytes()).hexdigest()
out['elapsed_seconds']=time.monotonic()-start
print(json.dumps(out,indent=2))
