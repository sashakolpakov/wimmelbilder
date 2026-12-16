# Signed 26-curve two-torsion tensor on the 28 public challenges

The complete modulus-only pipeline returned **0/28 verified splits**. The independent tensor used 26 public Cayley origins per input. Its comparison arm used the same first origin and its successive powers of two. Both used identically powered two-torsion coordinates. Each 26-slot arm covered 33,554,432 signed products up to global inversion, with two 4,096-entry half lists before exact deduplication. Across 28 challenges this is 939,524,096 written sign classes per arm. [Fixed protocol](PROTOCOL.md) · [Driver](run_tensor.py) · [Complete proof](THEOREM.md) · [Hard receipts](hard.jsonl)

The abscissas of the two complementary nonzero roots of x(x²−2uᵢ x+1) are zᵢ and zᵢ⁻¹, with zᵢ=uᵢ+vᵢ√D. Their native E-th powers are the eigenvalues of the coordinate multiplication operator on the complementary two-torsion pair. The tensor multiplies these eigenvalues across slots. A one-prime sign-word identity yields a proper gcd. The driver checked raw discriminants, singleton identities and both orientations of every candidate whole-modulus abscissa encountered on the path to a verified result. Every reported word was multiplied out in the quadratic algebra.

| Cohort | Earlier split on either path | Independent tensor-word split | One-origin word split | Unique inputs split anywhere |
| --- | ---: | ---: | ---: | ---: |
| Official RSA (28) | 0 | 0 | 0 | 0 |
| Fresh 44-bit-per-prime controls (16) | 0 | 4 | 3 | 4 |
| Two written controls (2) | 0 | 1 | 1 | 1 |

The word columns include direct word witnesses on any input already split by an earlier stage. The official cohort came solely from its indexed modulus file. The 16 new ordinary inputs were generated from a separate frozen seed. Written known splits entered the experiment only as their products. [Control receipts](controls.jsonl) · [Independent native Gray-code enumeration](controls-grading.json)

All 56 hard product gcds were 1. No tested word reached identity at even one native prime. On every semiprime in the hard panel, the one-origin arm also certifies that both orders of the first retained torus value exceed 67,108,863: all odd absolute exponents from 1 to this bound occur among its signed products. These are orders of the particular torus coordinates after the prescribed power. The independent arm gives no corresponding clearance on untested origins.

## Ordinary controls after accounting for earlier factors

- Independent arm, after its own setup and singleton checks: 4/16. Indices: ordinary-2, ordinary-4, ordinary-7, ordinary-12.
- One-origin arm, after its own setup and singleton checks: 3/16. Indices: ordinary-2, ordinary-4, ordinary-7.
- Independent arm alone, with every setup and the other comparator clear: 1/16. Indices: ordinary-12.
  - ordinary-12: 193280766797949537155004529 = 12576211386559 × 15368759386831, signs +---++++--+-++--.
- One-origin arm alone, with every setup and the other comparator clear: 0/16. Indices: none.

The native verifier used the known control factors only after the modulus-only run. It enumerated all 32,768 sign classes per arm on each control, checked the solver's existence result, computed both native residual sizes and the first retained local orders, and checked the exact one-origin success criterion. It also recorded the independent probability bound under ideal Haar sampling. A public SHAKE replay supplies a fixed sample and cannot establish a success frequency on other RSA inputs. [Verifier](grade.py)

On ordinary-12, the independently verified residual group sizes were 170,763,993,187 and 69,827. The first retained element had local orders 170,763,993,187 and 69,827, both above the one-origin threshold 65,535. The independent native enumeration found 2 proper classes. Under fresh ideal Haar origins on this particular input and the same fixed D, the proved independent-arm success lower bound is 0.31939499; the exact one-origin success probability is 1.4321114e-05. These calculations use the known factors after the blind split.

## Cost

The official panel used 110.463 aggregate process CPU seconds and 1030.083 elapsed seconds on one low-priority worker. Independent Cayley sampling, preprocessing and guards used 47.835 CPU seconds. The compressed pair tests took 31.472 seconds on the independent arm and 30.950 on the single-origin arm. These are the charged finite budgets. [Summary and output SHA-256 hashes](summary.json) · [Frozen source hashes](freeze.sha256)
