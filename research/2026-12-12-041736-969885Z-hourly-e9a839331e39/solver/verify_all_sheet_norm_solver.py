"""Frozen small-panel verification of the reusable all-sheet norm solver."""
import importlib.util, json, hashlib, math, time
from pathlib import Path
from fractions import Fraction as F
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('solver',HERE/'all_sheet_norm_solver.py')
solver=importlib.util.module_from_spec(spec);spec.loader.exec_module(solver)
protocol_path=HERE/'all_sheet_solver_verification_protocol_20261212.json'
protocol=json.loads(protocol_path.read_text())
started=time.monotonic(); records=[]; errors=[]; solve_calls=0

def brute(N,C,kappa,roots,D,B):
    if kappa==-1:
        amax=math.isqrt(C*D*D);bmax=math.isqrt(C*D*D//N)
    else:
        amax=bmax=1<<B
    out=set()
    for a in range(-amax,amax+1):
        for b in range(-bmax,bmax+1):
            if math.gcd(a,b)!=1 or not any((a-v*b)%C==0 for v in roots):continue
            val=a*a-kappa*N*b*b
            if val<=0 or val%C:continue
            d=math.isqrt(val//C)
            if d*d==val//C and 1<=d<=D:out.add((a,b,d))
    return out

for N in protocol['small_panel']['N']:
 for C in protocol['small_panel']['C']:
  if math.gcd(N,C)!=1:continue
  for kappa in (-1,1):
   roots=[v for v in range(C) if (v*v-kappa*N)%C==0]
   for D in protocol['small_panel']['D']:
    for B in ([None] if kappa==-1 else protocol['small_panel']['real_B']):
     if time.monotonic()-started>60:
        errors.append({'kind':'small_panel_timeout'});break
     try:
      answer=solver.list_points(N,C,kappa,roots,D,B)
      expected=brute(N,C,kappa,roots,D,B)
      got=set(map(tuple,answer['points']));assert got==expected,(got-expected,expected-got)
      solve_calls+=1
      for v in roots:
       one=solver.list_points(N,C,kappa,[v],D,B)
       assert set(map(tuple,one['points']))=={p for p in expected if (p[0]-v*p[1])%C==0}
       solve_calls+=1
      duplicate=solver.list_points(N,C,kappa,roots+roots,D,B)
      assert duplicate['points']==answer['points'];solve_calls+=1
      records.append({'N':N,'C':C,'kappa':kappa,'D':D,'B':B,'roots':roots,
                      'point_count':len(got),'candidate_tests':answer['stats']['candidate_tests'],
                      'accepted_before_dedup':answer['stats']['accepted_before_dedup'],
                      'points':answer['points'],'passed':True})
     except Exception as exc:
      errors.append({'kind':'case_failure','N':N,'C':C,'kappa':kappa,'D':D,'B':B,'error':repr(exc)})
      raise
    if errors:break
   if errors:break
  if errors:break
 if errors:break

ties=[]
metric=(F(1),F(1,2),F(1))
for radius in (1,2,4,9):
 stats={'candidate_tests':0}
 got=set(solver.primitive_disk(((1,0),(0,1)),metric,F(radius),stats))
 expected={(a,b) for a in range(-10,11) for b in range(-10,11)
           if math.gcd(a,b)==1 and a*a+a*b+b*b<=radius}
 assert got==expected
 ties.append({'radius_squared':radius,'primitive_count':len(got),'candidate_tests':stats['candidate_tests'],'passed':True})

out={'protocol_sha256':hashlib.sha256(protocol_path.read_bytes()).hexdigest(),
     'solver_sha256':hashlib.sha256((HERE/'all_sheet_norm_solver.py').read_bytes()).hexdigest(),
     'scope':'Exhaustive fixed small-panel implementation verification, not a source-success census.',
     'case_count':len(records),'solver_calls':solve_calls,'all_passed':not errors,'errors':errors,
     'elapsed_seconds':time.monotonic()-started,'planar_ties':ties,'cases':records}
print(json.dumps(out,indent=2))
