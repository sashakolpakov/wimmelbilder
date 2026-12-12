# Independent finite arithmetic audit

2026-12-12. Verdict: PASS. These three independently authored audit files are public-clear. Run `python3 independent_arithmetic_check.py` beside the original JSON/protocol files to reproduce `independent-arithmetic.json`. The checker imports no study implementation and uses only Python's standard library.

I independently rebuilt the prescribed prime pools, factored the five small public moduli as audit truth, and exhaustively enumerated modular squares over every residue of each N. These direct root sets agree with every eligible and ineligible ordered pair. I separately enumerated all primitive reduced forms of each of the ten written discriminants and their ambiguous boundary forms. All class numbers and two-torsion counts agree, including the nonmaximal orders for 43²·1009 and 17²·43·157. The exact raw denominators, thinning coins, pair masses and total acceptance probabilities agree.

| N | Eligible ordered pairs in s=2 | In s=6 | Total acceptance |
|---|---:|---:|---|
| 1022117 | 0 | 2 | 1/356400 |
| 1827299 | 6 | 0 | 1/286910 |
| 1865641 | 0 | 12 | 1/144950 |
| 1951039 | 0 | 2 | 1/355680 |
| 2849191 | 2 | 2 | 1/467852 |

All 70 ordered pairs are included. The first four inputs are the original fixed census. I replayed all 13 prescribed coverage trials for the fifth: j=12 is the first supporting both fields. This fifth input is deliberately selected for that coverage and is not an additional unselected trial. Its unthinned feasible pair masses differ: 1/1719744 in s=2 versus 1/1871408 in s=6. Multiplication by 107484/116963 in s=2 makes both exactly 1/1871408.

The fixed-orientation, identity-key supplement contains 768 signed tickets. Every stored histogram is exactly the exhaustive native root set with equal multiplicities, including zero rows. The chosen-radicand supplement also contains 768 signed tickets. I checked the prescribed least-prime selection A=241,337,337,769,73 on the five fixed inputs, enumerated every native root of A directly, and verified that each stored quotient histogram equals that root set with equal multiplicities. Each quotient multiplied by the recorded public answer squares to A·b·t modulo N. All pair weights remain identical to the original challenge.

Scope: this is an independent check of root lists, reduced-form counts, probabilities and the stored finite histograms. It verifies the arithmetic total of 6,656 tags reported by the first census, but does not independently repeat those 6,656 principalizations or reconstruct their per-transcript row/column arrays. The publisher separately replays the original ideal computation. Exhaustive class enumeration and trial factorization here are finite auditing methods, not the general sampler's polynomial-time acquisition algorithm. No asymptotic success rate is inferred from these cases.

Audit program: 8,761 bytes, SHA-256 `eb4c4ea05e7dc9092a347afcb8ba8ead82287da2e08a95df0a2738a9b1aa2db0`.

Audit output: 5,774 bytes, SHA-256 `d9013f6687171090c3ee3e7877600f89dd7ed19340da34b4975a735cdc78cc84`. It binds every original input JSON/protocol used by SHA-256.
