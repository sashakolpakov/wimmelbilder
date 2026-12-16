# End-to-end addition sections on a third and a fifth elliptic power

The solver gets one decimal modulus. It constructs the curve and all marked points, applies the scalar clock, searches the written sections and verifies any proper divisor by division. The three-point scan tests the graph of addition in the third Cartesian power of one curve. The five-point scan compares two sums in its fifth Cartesian power. Both use the same clock, the lcm of the integers through 43. Local field orders and signs enter only in post-run grading.

| Panel | Three points, width 32 | Five points, width 16 |
|---|---:|---:|
| Previously frozen small controls | 2/12 | 5/12 |
| New independent balanced products, 27–37 bits per prime | 4/24 | 13/24 |
| Supplied historical RSA | 0/28 | 0/28 |
| Balanced products at challenge sizes | 0/28 | 0/28 |
| Hard RSA challenges | 0/28 | 0/28 |

On the 24 new controls the five-point first divisors occurred in one single-point scan, three partial sums, one two-point, one three-point, four four-point and three five-point sections. These counts use the restrictions and signs in the frozen protocol. The two full scans took 0.254 and 0.736 process seconds on the 24 inputs, and 15.34 and 30.55 seconds on the 28 unknowns. The separate-curve scalar comparison under the three-point CPU allowance returned 0/24 in 0.255 seconds. The 13/24 includes lower-arity wins. [Three-point protocol](three-point-section-protocol.md) · [Five-point protocol](five-point-section-protocol.md) · [Division receipts, PARI checks and per-panel CPU](five-point-section-grade.json)

For example, the unassisted five-point procedure returned 96,636,603,233 from 10,967,061,267,457,223,434,061 at indices (9,4,6,12,3). PARI independently confirmed the equality with a minus sign at the returned prime. Neither sign held at its cofactor. The native group orders were 96,636,728,884 and 113,487,723,821. Across the old and new small panels, the division receipts and the signed group checks reproduce four full-five-coordinate first hits. [Five-point rows](five-point-section-rows.jsonl)

## Repeat at equal CPU

On a disjoint frozen set of 96 balanced products, both solvers use the same five-point interpolating curves, with the first three points shared. The three-point solver can start another curve after exhausting width 32. The five-point solver can restart after width 16. Each gets an 80 millisecond process-CPU limit with early stopping after division. Each split **57/96**. Both split 48, three points alone split 9, five points alone split 9, and both missed 30. Running both complete budgets covers 66/96 and costs up to twice the budget of either individual solver. The observed equal-cost improvement in total coverage is zero. The two procedures do reach different divisors across instances. The timer makes the number of exhausted seeds machine-dependent; the retained seed index and address permit deterministic positive replay. [Equal-CPU freeze](point-section-equal-cpu-freeze.json) · [Raw outcomes](point-section-equal-cpu-rows.jsonl) · [Paired grade and positive replays](point-section-equal-cpu-grade.json)

## What sets the one-prime hit probability

Increasing only the clock bound to 1,021 gave 12/12 on the old small controls and 19/24 on the new ones. On the 24, five first divisors appeared during clock multiplication, six during partial sums, six in arity two through four, and two at arity five. Each of the three large panels again gave 0/28. The unknown panel cost 106.32 process seconds. Independent post-run PARI counts at the two primes of RSA-100 give residual group sizes of at least 141 and 158 bits even at this larger clock. The RSA-250 and matched-hard-0 point counts reached their 65-second per-prime diagnostic cap. Their actual end-to-end divisor searches finished. [Larger-clock receipts](five-point-clock-grade.json) · [Native point counts and limits](point-section-native-orders.jsonl)

Five uniform affine coordinate pairs determine five coefficients of a long Weierstrass equation by linear interpolation. At an odd native prime r, given a fixed smooth long Weierstrass equation and invertible interpolation matrix, the resulting points have the law of five independent uniform group elements conditioned on being affine and giving full rank. Each admissible ordered tuple has the same preimage weight in the uniform coordinate experiment. The implementation instantiates that experiment with a published SHAKE domain and the decimal input.

Write G for the native group and M for the scalar clock. With five independent uniform points, any signed linear combination with integer coefficients having gcd d is uniform in the subgroup [dM]G after applying the clock. Bézout gives the image, and equal fibres give uniformity. The probability of a zero for one orientation is exactly |G[dM]|/|G|. Interpolation changes the upper bound by at most the reciprocal of the probability of the admissible tuples. At each row an independent outstanding linear form on the evaluations has shape A(x)+B(x)y with degrees at most 2 and 1. Substitution in the cubic gives a nonzero polynomial of degree at most five, since the smooth cubic is irreducible. There are at most ten affine points where it vanishes. Adding the point at infinity and summing five conditional failure probabilities gives an admissible fraction at least 1−55/|G|. [Native group structure and Hasse's bound](https://math.mit.edu/classes/18.783/2013/LectureNotes7.pdf)

For a group over a prime field the smaller invariant factor divides r−1. Thus |G[k]| divides k gcd(k,r−1) and the group order. Let C_d count positive five-tuples of width 16 with gcd d, obtained by descending subtraction from floor(16/d)^5. For the entire five-coordinate interior the local probability of a hit of either orientation is at most the smaller of 1 and

$$
\frac{2}{|G|-55}\sum_{d=1}^{16} C_d\,\gcd\bigl(|G|,dM\gcd(dM,r-1)\bigr).
$$

Hasse's lower bound for the denominator and the inequality gcd(|G|,k gcd(k,r−1))≤k gcd(k,r−1) give a bound using just the grading primes. At B=43 the summed upper bound across all 28 size-matched products is **5.42 × 10⁻¹¹²** in the random-coordinate model. This bounds a zero at either native prime for all 1,048,576 positive index tuples and both orientations. It is an upper bound for the five-coordinate stage; setup and lower-dimensional projections have separate outcomes. The deterministic SHAKE executions have their own observed scores. The analogous historical-panel bound is 0.0226. [Exact rational bound computation](five-point-section-grade.py) · [Numerical grading output](five-point-section-grade.json)

The next construction to prioritize is a public correspondence between curves whose selected section vanishes on a large part of one native fibre. Report its native fraction and the cost of finding the correspondence, then compare against scalar endpoints, the same curves with correspondence permuted, and equal-CPU restarts. The present random five-point equations have too little mass at challenge sizes under the short clock to justify increasing the raw index count alone.
