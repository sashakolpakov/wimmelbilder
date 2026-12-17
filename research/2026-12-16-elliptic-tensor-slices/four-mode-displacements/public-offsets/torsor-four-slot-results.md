# Four independent torsor curves in a single section

Each large input had four live tables of 32 depths. The two scales each gave 1,048,576 checks on the same four torsors. All products of section values had gcd one on the 28 historical RSA controls, 28 independently generated challenge-size controls, and 28 hard challenges. All trajectory guards also cleared on these 84 inputs. The 180-input run took 41.13 seconds elapsed, including the matched square comparisons. [Frozen protocol](torsor-four-slot-protocol.md) · [Per-input results](torsor-four-slot-rows.jsonl)

| Cohort | Inputs | Four-torsor section | Matched square tables | Proper factor in trajectory | Section or trajectory |
|---|---:|---:|---:|---:|---:|
| Historical RSA controls, known factors withheld | 28 | 0 | 0 | 0 | 0 |
| Generated controls matched to challenge sizes | 28 | 0 | 0 | 0 | 0 |
| Hard challenges | 28 | 0 | 0 | 0 | 0 |
| Ordinary controls, 24-bit primes | 32 | 8 | 10 | 5 | 12 |
| Ordinary controls, 29-bit primes | 32 | 0 | 0 | 4 | 4 |
| Ordinary controls, 32-bit primes | 32 | 0 | 0 | 3 | 3 |

All eight section hits passed direct gcd substitution, and replacing any nonempty subset of the four coordinates by one removed the split at the recorded witness. On \(164099891589967\) the depths \((19,9,21,7)\) gave \(10171901\times16132667\) using the first curve's coefficient as scale. The curve guards and both square-control scales cleared on this input.

On the regular slots put \(u_i(j)=x([m(2j+1)]Z_i)/b_i\). At an odd prime of good reduction, the usual 2-isogeny descent sends a finite point with nonzero abscissa to its abscissa modulo squares. Since the initial abscissa is \(4b_ix_i^2\) and the multiplier is odd, every \(u_i(j)\) is a square. Our section tests \(u_0u_1=\lambda u_2u_3\). A Jacobi-negative unit scale permits zeros at only one prime, independently of the depths.

Fix the banks. Let \(S_r\) be the set of all ratios \(u_0u_1/(u_2u_3)\) at a native prime \(r\) over the globally eligible depth tuples. For a fresh uniform Jacobi-negative scale the exact proper-hit probability is \(|S_p|/(p-1)+|S_q|/(q-1)\). The local multiplier is marginally uniform, and the two hit events are disjoint. Summed over the 32 moduli with 24-bit factors, one fresh scale would give 3.028 expected native splits and 4.335 expected splits on the matched square tables. At 29 bits the corresponding expectations are .150 and .159, and at 32 bits .0196 and .0205. Even the largest tuple-count upper bound for any historical RSA input is below \(8.17\times10^{-24}\) per fresh scale. The linked scale was selected from curve data and was evaluated directly.

The separate grade reevaluated both written scales and all witnesses through the affine group law at both primes on 96 ordinary controls and 28 historical controls. The small-input probabilities use exact distinct ratio counts. All 180 discovery rows, including both remaining large panels, are present in the raw file. [Independent grade](torsor-four-slot-grade.json) · [Grading program](torsor-four-slot-grade.py)

## Interruption audit

The 21:11 UTC zero-byte grade was the grader's open output file. A second agent verified the six source and input hashes and the 180 distinct discovery rows in their frozen order. The discovery stream includes its manifest and completion record. Its SHA-256 is `5e23fbd99d225572e76e51d7c2858b8b153e8f34a3383fadc16f3703696b12c0`. The completed 22,356-byte grade pins that stream and has SHA-256 `02f10c53f1173ff6652cef86aa36b24e606be04a114e38204e048a8c8b6be280`. Subsequent grading runs write to a temporary file and rename it after completion. To regenerate the grade, run `python3 torsor-four-slot-grade.py` in this directory with the FLINT and NumPy environment.

## Reproduction

Run the [frozen discovery program](torsor-four-slot-section.py) on the [decimal input file](torsor-four-slot-inputs.jsonl) from this directory using Python with python-flint. Redirect to a fresh output path to preserve the recorded stream. The manifest and all mathematical fields are deterministic. The per-input CPU times and final elapsed time depend on the machine.

The independent grader uses NumPy, python-flint and the archive’s existing historical RSA factor fixture. It reconstructs the 96 smaller ordinary controls from their published generator and checks the recorded stream. The 28 challenge-size generated controls and 28 hard challenges have discovery rows only. The [checksum manifest](torsor-four-slot-SHA256SUMS) covers this benchmark and the runnable shared modules.
