"""Signed certificate replay on the original fixed helper pairs; no resampling."""
from pathlib import Path
import importlib.util,json,hashlib,time,traceback
root=Path(__file__).resolve().parent
source=root/'native-blind-tagged-helper-results-20261212.json'
spec=importlib.util.spec_from_file_location('tagged',root/'native-blind-tagged-helper-experiment-20261212.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
d=json.loads(source.read_text());rows=[];start=time.monotonic()
for r in d['rows']:
 row={'index':r['index'],'N':r['N'],'public_square':r['public_square'],'A':r['generator']['A'],'B':r['generator']['B']}
 try:row.update(status='PASS',signed_seed=m.signed_seed(r['N'],r['T'],r['generator']))
 except Exception as e:row.update(status='ERROR',error=repr(e),traceback=traceback.format_exc())
 rows.append(row)
 print(json.dumps({'N':r['N'],'status':row['status'],'gcds':row.get('signed_seed',{}).get('coordinate_gcds'),'ratio':row.get('signed_seed',{}).get('native_ratio')}),flush=True)
result={'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'corrected_engine_sha256':hashlib.sha256((root/'native-blind-tagged-helper-experiment-20261212.py').read_bytes()).hexdigest(),
 'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'elapsed_seconds':time.monotonic()-start,
 'correction':'The initial check serialized PARI qfminim\'s real approximation to the minimum norm. The corrected engine returns v^T diag(A,B,TN)v as an exact integer, computed from the same lattice vector. All helper pairs, public squares and native inputs are frozen; no source or regular-seed selection was rerun.',
 'rows':rows,'summary':{'verified':sum(r['status']=='PASS' for r in rows),'coordinate_hits':sum(r.get('signed_seed',{}).get('any_coordinate_hit',False) for r in rows),'mixed_ratio_hits':sum(r.get('signed_seed',{}).get('mixed_ratio_hit',False) for r in rows)}}
out=root/'native-blind-tagged-helper-signed-verification-20261212.json';out.write_text(json.dumps(result,indent=2)+'\n')
print(result['summary'],len(out.read_bytes()),hashlib.sha256(out.read_bytes()).hexdigest(),flush=True)
