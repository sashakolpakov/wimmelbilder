# Four elliptic cubics and their proper subsets

At the eight exponents \(N\) through \(N+7\), the solver tests four invariants of the full tensor and all fourteen proper subsets on each modulus. The primary experiment uses four distinct CM curves. All settings were fixed before the two RSA panels and the 96-input ordinary ladder were graded. The 128-input small repeat uses a separate seed. The high balanced holdout was generated independently after the protocol was fixed. CPU time includes the lower-dimensional probes. [Protocol](elliptic-four-curve-protocol.md) · [Solver](elliptic-four-curve.py) · [Stage-attributed grade](elliptic-four-curve-summary.json)

| Panel | Inputs | Split by any probe | Split by four axes | Four axes alone | CPU seconds |
|---|---:|---:|---:|---:|---:|
| 8- and 10-bit prime factors | 128 | 96 | 27 | 5 | 1.62 |
| 12–512 bits per prime, frozen ladder | 96 | 1 | 0 | 0 | 74.38 |
| Historical moduli with supplied splits | 28 | 0 | 0 | 0 | 35.29 |
| Corrected hard challenges | 28 | 0 | 0 | 0 | 178.70 |
| New balanced moduli at the 28 hard sizes | 28 | 0 | 0 | 0 | 175.14 |
| Constructed skew CM progression | 3 | 3 | 3 | 3 | 10.23 |

On all three 28-input panels every one of the 256 gcd tests was a unit on every modulus. Hence all three two-against-two matrices have full rank at every native prime for each of the eight chosen powers. On independent draws with one draw per difficulty stratum, a prespecified method with mean split probability 40% would miss all 28 with probability at most \(0.6^{28}\), by the arithmetic–geometric mean inequality. The one-sided 95% upper bound for the mean success rate in that sampling model is 10.15%. The 28 named hard inputs form a fixed panel. Among the 96 ordinary ladder inputs one modulus split on both a single-axis coefficient and a three-way probe. No four-way probe split any of those 96.

| Small input | N | Offset from N | First four-way witness | Proper gcd |
|---|---:|---:|---|---:|
| c8-56 | 35639 | 2 | flatten-02 | 227 |
| c10-29 | 720667 | 5 | flatten-03 | 761 |
| c10-42 | 650791 | 5 | flatten-01 | 967 |
| c10-44 | 610177 | 3 | flatten-03 | 967 |
| c10-61 | 547531 | 7 | flatten-02 | 983 |

Direct multivariate multiplication in the two native prime fields independently checked 36,720 coefficient residues and 4,608 invariant tests, including all five four-way-only inputs. The literal four-way hyperdeterminant was additionally compared with an independent homogeneous quartic discriminant. The two appearances of the prime 967 in the small input table come from distinct generated inputs in a short prime interval. [Native grades](elliptic-four-curve-grade.json) · [Small-input generation](elliptic-four-curve-small-generate.py)

## How the fourth-order drop was forced

At the fifth power, projection away from the constants leaves only the mixed coefficient layers with zero or one squared variable. Each four-way flattening has rank two and the degree-24 hyperdeterminant vanishes. Direct evaluation certifies all registered lower invariants remain nonzero in characteristic zero for this CM menu throughout the eight effective powers. A congruence on the larger factor makes the fifth power occur locally at a written exponent. All three constructed skew inputs split at 474, 958 and 1,438 bits. The base-two scalar gcd at the same exponent shift split all three. An elementary argument using two prime progressions proves an infinite family of such terminal hits. [Family proof](elliptic-four-curve-family.md) · [Prime certificates and checks](elliptic-four-curve-planted-grade.json)

## Balanced inputs with prescribed incidence

For four rational two-torsion cubics, the modulus-only solver computes the same invariant menu by exact interpolation on a product grid. These curves have the same \(j\)-invariant. For each control, all four full tests found the smaller prime and all fourteen proper subsets missed. The comparator \(\gcd(2^{BN-5}-1,N)\) found the same prime. The size rule writes \(B=2^{2\lfloor\operatorname{bitlength}(N)/8\rfloor}+1\) from the public input. The near and wide families use separate generators and expose only the modulus to their solvers. For the last three controls the final grade computed the smallest \(|bq-ap|\) over all \(1\le b\le2^{32}\) after the primality and size tests. Integer continuants certify each value. [Balanced solver and independent input generation](elliptic-four-balanced-power.py) · [Native factors, comparisons and proper gcds](elliptic-four-balanced-grade.json)

| Modulus bits | q/p | B | Bits in smallest small-multiplier discrepancy | Divisor bits |
|---:|---:|---|---:|---:|
| 466 | 1.500000 | 1 | 3 | 233 |
| 1042 | 1.500000 | 1 | 3 | 521 |
| 2045 | 1.500000 | 1 | 3 | 1023 |
| 465 | 1.372961 | size rule | 198 | 233 |
| 1041 | 1.282644 | size rule | 488 | 521 |
| 2045 | 1.326640 | size rule | 989 | 1023 |

At both written powers, the same rational-curve probes and matched scalar controls split zero of 28 historical, zero of 28 hard, and zero of 28 independently generated balanced products at the hard sizes. Total solver CPU for both powers on each panel was 3.41, 19.61, 19.58 seconds, respectively. For fixed smaller prime \(p\), the congruence that forced the constructed hits permits only \(O(1)\) values of the second prime in a dyadic interval, giving this specific sufficient condition incidence \(O(\log p/p)\). The tested curves therefore exhibit an actual fourth-order rank drop with a divisor, while the scale-matched ordinary benchmark still scores 0/28 toward the 12/28 qualification target. [Sealed high balanced rows](elliptic-four-balanced-power-random.jsonl) · [Sealed hard rows](elliptic-four-balanced-power-hard.jsonl)

For independently sampled balanced primes, the entire tested rational-grid bank has a power-small asymptotic probability of a proper factor. The bound also covers all four rationally split cubics, offsets and centers of subpower height and all positive subpower multipliers at once. This extends the estimate for the particular congruence used to construct the controls. [Incidence proof and exact nonidentity check](elliptic-four-rational-incidence.md)

The 2,045-bit size-rule control occurs at candidate 56,911 of the frozen SHAKE sequence. An independently accelerated FLINT primality scan recorded 8.79 CPU seconds to reach that candidate. PARI separately proved both prime factors. The last field of that generated-key row is the accelerated enumeration time.

The reference SymPy generator independently reached the identical last accepted fixture at trial 56,911 in 204.21 CPU seconds. All three inputs, all six power runs and every recorded gcd agreed with the accelerated replay. The incidence proof now covers the four nonsplit CM cubic models as well. [Splitting-field extension](elliptic-bounded-tensor-incidence.md)
