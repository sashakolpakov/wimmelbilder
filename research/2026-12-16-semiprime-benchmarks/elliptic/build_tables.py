"""Render per-input checkpoint tables from sealed local receipts. Supply archive root and destination."""
import collections,csv,hashlib,json,math,sys
from pathlib import Path
root=Path(sys.argv[1]);out=Path(sys.argv[2]);base=root/'local-research-reviews-2026-12-12/cubic-reproducibility-audit'
cm=base/'cm-control';rt=base/'rational-twist-tensor';sources={}
def source(p):
    raw=p.read_bytes();sources[str(p.relative_to(root))]=hashlib.sha256(raw).hexdigest();return raw.decode()
def rows(p):return list(map(json.loads,source(p).splitlines()))
def tsv(p):return dict(l.split('\t')[:2] for l in source(p).splitlines())
def fmt(seq):return ','.join(map(str,seq))
def save(name,head,values):
    with (out/name).open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(head);w.writerows(values)
def grade_gcd(g,n):
    assert n%g==0 and 1<g<n;return g
def proper(gs,n):return sorted({grade_gcd(int(g),n) for g in gs if g is not None and 1<int(g)<n})
def cohort(key):return 'corrected RSA' if key.startswith('issued-') else 'CSAIL2019' if key.startswith('external-') else 'small known' if key.startswith('case') else 'ordinary balanced'
ids={};primekey=json.loads(source(base/'known-rsa/grading-key.json'))
for r in primekey:
    ids[int(r['p'])*int(r['q'])]=r['challenge']
nums=tsv(cm/'large.tsv'); selections={r['id']:r['choice'] for r in rows(cm/'large.jsonl')};cmgrade=json.loads(source(cm/'grade.json'));selection=[]
for group,record in cmgrade['large'].items():
    for r in record['rows']:
        key=r['id'];n=int(nums[key]);choice=selections[key]; assert choice['D']==r['first'];elig=r['eligible'];selection.append((group,key,ids.get(n,''),n,n.bit_length(),choice['D'],choice['j'],fmt(elig),'yes' if len(elig)>=3 else 'no','local reduction types certified; numeric large traces unmeasured','',''))
save('cm-selection.tsv',('cohort','receipt_id','historical_name_if_verified_by_integer','n','bits','selected_CM_discriminant','selected_j','eligible_discriminants','three_curve_pair_menu_certified','measurement','actual_divisor','actual_cofactor'),selection)
val=[]
for f in ['paired-torsion-opposite.jsonl','paired-torsion-trace.jsonl']:
    for r in rows(cm/f):
        key=r['label'];n=int(r['n']);menus=['opposite'] if 'opposite' in f else ['original','related'];
        for menu in menus:
            ops=[z for z in r['rows'] if z.get('menu')==menu]; good=[z for z in ops if 'joint_gcd' in z]; g=proper((z.get('joint_gcd') for z in ops),n); guards=[]
            for z in ops:
                for k in ['weight_gcd','den','twists','individual_gcds']:
                    t=z.get(k,[]); guards.extend(t if isinstance(t,list) else [t]);
            guard=proper([x for x in guards if isinstance(x,(int,str))],n)
            pairs=sorted({'/'.join(map(str,z['curves'])) for z in ops if 'curves' in z}); seeds=sorted({z['seed'] for z in ops if 'seed' in z});dsc='evaluated' if good else 'guard only' if ops else 'no eligible pair'
            val.append((cohort(key),key,n,n.bit_length(),menu,fmt(pairs),fmt(seeds),len(good),dsc,fmt(g),fmt(n//x for x in g),fmt(guard)))
save('paired-torsion.tsv',('cohort','receipt_id','n','bits','pair_menu','CM_discriminants_or_source_labels','start_indices_observed','determinants_evaluated','arithmetic_status','proper_tensor_determinant_divisors','corresponding_cofactors','proper_guard_divisors_from_recorded_rows'),val)
# Short rational quotient repeated on larger historical and hard controls, plus two fresh cohorts.
val=[]
for group,f in [('historical RSA','quotient-known.jsonl'),('corrected RSA','quotient-hard.jsonl'),('ordinary rational-quotient controls','quotient-ordinary.jsonl'),('crossover','quotient-cross.jsonl')]:
    for r in rows(rt/f):
        n=int(r['n']);rec=[group,r['name'],ids.get(n,''),n,n.bit_length(),fmt(r['curves'])];
        for arm in ('tensor','single'):
            a=r[arm];gf=proper([a.get('guard_factor')],n);rf=proper(a.get('factors',[]),n);rec.extend((a.get('regular_pairs',0),'regular comparison' if 'regular_pairs' in a else 'arithmetic guard',fmt(rf),fmt(n//x for x in rf),fmt(gf),fmt(n//x for x in gf)))
        val.append(rec)
save('rational-quotient.tsv',['cohort','receipt_id','historical_name_if_verified_by_integer','n','bits','twists']+[f'{arm}_{v}' for arm in ['tensor','shifted_single'] for v in ['regular_comparisons','finished_at','proper_regular_divisors','regular_cofactors','proper_guard_divisors','guard_cofactors']],val)
val=[]
for r in rows(rt/'mersenne-quotient-blind.jsonl'):
    n=int(r['n']);assert n==2**r['exponent']-1
    for arm,a in r.get('arms',{}).items():
        raw=proper(a.get('raw',{}).get('proper_numerator_gcds',{}),n);h=proper(a.get('H',{}).get('proper_numerator_gcds',{}),n);guard=proper([a.get('guard_factor')],n)
        val.append(('M'+str(r['exponent']),r['exponent'],n,arm,fmt(r['curves']),a.get('H',{}).get('regular_pairs',0),a.get('guard_stage','both comparisons'),fmt(guard),fmt(n//x for x in guard),fmt(raw),fmt(n//x for x in raw),fmt(h),fmt(n//x for x in h),a.get('H',{}).get('hit_support',{}).get('8',0)))
save('mersenne-quotient.tsv',('input','exponent','n','arm','twists','regular_comparisons_per_function','finished_at','proper_guard_divisors','guard_cofactors','raw_divisors','raw_cofactors','quotient_divisors','quotient_cofactors','quotient_hits_with_eight_nonzero_coefficients'),val)
(out/'receipt-sha256.json').write_text(json.dumps(sources,indent=2)+'\n')
# Same two computed Kummer clocks on the CM pair (1728,8000).
po=root/'local-research-reviews-2026-12-12/four-mode-displacements/public-offsets'
small=json.loads(source(po/'two-cm-eight-crossed-small.json'))
clocks=json.loads(source(po/'two-cm-eight-crossed-clocks-results.json'))['rows']
val=[]
for r in clocks+[ex['row'] for ex in small['examples'].values()]:
    a=r['inspection'];n=int(r['n']);ds=r['proper_divisors'];p=proper(ds.get('pivot',[]) if isinstance(ds,dict) else [],n);f=proper(ds.get('resultant',[]) if isinstance(ds,dict) else [],n);degs=a.get('degrees_at_g_and_complement',[])
    val.append([r['cohort'],r['label'],ids.get(n,''),n,n.bit_length(),r['clock'],r['x'],r['s'],a['unit_checks'],a['kind'],a['degree'],fmt(p),fmt(n//x for x in p),fmt(f),fmt(n//x for x in f),fmt(degs)])
save('coupled-kummer.tsv',['cohort','source_id','historical_name_if_verified_by_integer','n','bits','scalar_clock','public_x','scale','unit_checks','euclid_exit','exit_degree','proper_pivot_divisors','pivot_cofactors','proper_final_resultant_divisors','resultant_cofactors','local_degrees_at_g_and_complement_if_graded'],val)
(out/'receipt-sha256.json').write_text(json.dumps(sources,indent=2)+'\n')
