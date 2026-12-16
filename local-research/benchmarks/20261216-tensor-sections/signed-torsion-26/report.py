"""Render the already graded experiment; every factor line comes from its receipt."""
import json
from pathlib import Path
from math import gcd

HERE=Path(__file__).resolve().parent
S=json.loads((HERE/'summary.json').read_text())
H=[json.loads(s) for s in (HERE/'hard.jsonl').read_text().splitlines()]
C=[json.loads(s) for s in (HERE/'controls.jsonl').read_text().splitlines()]
G={z['label']:z for z in json.loads((HERE/'controls-grading.json').read_text())}
o=[]
o.append('# Signed 26-curve two-torsion tensor on the 28 public challenges\n')
o.append(f'The complete modulus-only pipeline returned **{S["hard"]["combined_verified"]}/28 verified splits**. The independent tensor used 26 public Cayley origins per input. Its comparison arm used the same first origin and its successive powers of two. Both used identically powered two-torsion coordinates. Each 26-slot arm covered 33,554,432 signed products up to global inversion, with two 4,096-entry half lists before exact deduplication. Across 28 challenges this is 939,524,096 written sign classes per arm. [Fixed protocol](PROTOCOL.md) · [Driver](run_tensor.py) · [Complete proof](THEOREM.md) · [Hard receipts](hard.jsonl)\n')
o.append('The abscissas of the two complementary nonzero roots of x(x²−2uᵢ x+1) are zᵢ and zᵢ⁻¹, with zᵢ=uᵢ+vᵢ√D. Their native E-th powers are the eigenvalues of the coordinate multiplication operator on the complementary two-torsion pair. The tensor multiplies these eigenvalues across slots. A one-prime sign-word identity yields a proper gcd. The driver checked raw discriminants, singleton identities and both orientations of every candidate whole-modulus abscissa encountered on the path to a verified result. Every reported word was multiplied out in the quadratic algebra.\n')
o.append('| Cohort | Earlier split on either path | Independent tensor-word split | One-origin word split | Unique inputs split anywhere |')
o.append('| --- | ---: | ---: | ---: | ---: |')
for key,title,rs in [('hard','Official RSA',H),('ordinary','Fresh 44-bit-per-prime controls',C[:16]),('known','Two written controls',C[16:])]:
    s=S[key]
    pre=sum(bool(r.get('initial') or r.get('setup') or any(r.get('singular',[])) or any(r.get('singleton',[]))) for r in rs)
    o.append(f'| {title} ({len(rs)}) | {pre} | {len(s["independent_hits"])} | {len(s["one_origin_hits"])} | {s["combined_verified"]} |')
o.append('\nThe word columns include direct word witnesses on any input already split by an earlier stage. The official cohort came solely from its indexed modulus file. The 16 new ordinary inputs were generated from a separate frozen seed. Written known splits entered the experiment only as their products. [Control receipts](controls.jsonl) · [Independent native Gray-code enumeration](controls-grading.json)\n')
if S['hard']['combined_verified']==0 and all(r[k]['product_gcd']==1 for r in H for k in ('one_origin','independent')):
    o.append('All 56 hard product gcds were 1. No tested word reached identity at even one native prime. On every semiprime in the hard panel, the one-origin arm also certifies that both orders of the first retained torus value exceed 67,108,863: all odd absolute exponents from 1 to this bound occur among its signed products. These are orders of the particular torus coordinates after the prescribed power. The independent arm gives no corresponding clearance on untested origins.\n')
else:
    for r in H:
        for k in ('independent','one_origin'):
            hit=r.get(k,{}).get('hit')
            if hit:o.append(f'- Official index {r["label"]}, {k}: {hit["factor"]} × {hit["cofactor"]}.')
o.append('## Ordinary controls after accounting for earlier factors\n')
for k,title in [('independent','Independent arm'),('one_origin','One-origin arm')]:
    xs=S['ordinary'][k+'_new_after_own_setup']
    o.append(f'- {title}, after its own setup and singleton checks: {len(xs)}/16. Indices: '+(', '.join(xs) if xs else 'none')+'.')
for k,title in [('independent','Independent arm'),('one_origin','One-origin arm')]:
    xs=S['ordinary'][k+'_exclusive'];o.append(f'- {title} alone, with every setup and the other comparator clear: {len(xs)}/16. Indices: '+(', '.join(xs) if xs else 'none')+'.')
    for label in xs:
        r=next(v for v in C if v['label']==label);h=r[k]['hit']
        o.append(f'  - {label}: {r["n"]} = {h["factor"]} × {h["cofactor"]}, signs {h["signs"]}.')
o.append('\nThe native verifier used the known control factors only after the modulus-only run. It enumerated all 32,768 sign classes per arm on each control, checked the solver\'s existence result, computed both native residual sizes and the first retained local orders, and checked the exact one-origin success criterion. It also recorded the independent probability bound under ideal Haar sampling. A public SHAKE replay supplies a fixed sample and cannot establish a success frequency on other RSA inputs. [Verifier](grade.py)\n')
s=S['hard']
for label in S['ordinary']['independent_exclusive']:
    audit=G[label]
    o.append(f'On {label}, the independently verified residual group sizes were {audit["native_residual_sizes"][0]:,} and {audit["native_residual_sizes"][1]:,}. The first retained element had local orders {audit["first_native_orders"][0]:,} and {audit["first_native_orders"][1]:,}, both above the one-origin threshold 65,535. The independent native enumeration found {audit["classes"]["independent"]["proper"]} proper classes. Under fresh ideal Haar origins on this particular input and the same fixed D, the proved independent-arm success lower bound is {audit["ideal_independent_lower"]:.8f}; the exact one-origin success probability is {audit["ideal_control_exact"]:.8g}. These calculations use the known factors after the blind split.\n')
o.append('## Cost\n')
o.append(f'The official panel used {s["cpu"]:.3f} aggregate process CPU seconds and {s["elapsed"]:.3f} elapsed seconds on one low-priority worker. Independent Cayley sampling, preprocessing and guards used {s["independent_prep_cpu"]:.3f} CPU seconds. The compressed pair tests took {s["arm_cpu"]["independent"]:.3f} seconds on the independent arm and {s["arm_cpu"]["one_origin"]:.3f} on the single-origin arm. These are the charged finite budgets. [Summary and output SHA-256 hashes](summary.json) · [Frozen source hashes](freeze.sha256)\n')
(HERE/'RESULT.md').write_text('\n'.join(o))
