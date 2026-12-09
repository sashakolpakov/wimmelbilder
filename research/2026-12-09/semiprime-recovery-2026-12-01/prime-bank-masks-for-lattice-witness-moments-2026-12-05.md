# Evaluating polynomial equality masks in lattice witness moments

Suppose the full original record has an explicit bounded fixed-dimensional weighted lattice description, as in the [same-record counting theorem](same-record-counts-from-lattice-projections-2026-12-05.md). Its raw distinct witness relation has the encoding and overlap conditions of that theorem. Let a gate and a witness test each be a conjunction of integer polynomial equalities evaluated on their retained coordinates. The polynomials need not take values in a small numerical interval. The method below computes one-sided bounds for the gated first and second witness moments with error controlled by the bit lengths of the readings and the actual raw witness moments.

## Pointwise error on a retained tuple

Suppose every integer reading has absolute value below \(2^B\) on the supplied bounded sets. For a dense integer polynomial \(f\) and coordinate bound \(R\ge1\), use \(|f|\le\|f\|_1 R^{\deg f}\). A bound on the logarithm from this inequality suffices. Rational polynomial equalities can first be cleared to integer equalities, including the clearing denominators in the cost. The required bit bound includes coefficient size and numerical degree.

For any conjunction \(G\) on a fixed retained tuple, average the indicator that all its readings vanish modulo a prime over a bank of \(m\) distinct primes. Denote the mask by \(K_G\). A true tuple passes every prime. For a false tuple at least one fixed nonzero reading must be divisible by every prime that passes it. The product of those primes divides that reading, so their number is at most \(B\). Consequently
\[
               \mathbf 1_G\le K_G\le\mathbf 1_G+\delta(1-\mathbf1_G),
             \qquad \delta=\min(1,B/m).
\]
This is the existing small-prime mask from morerumor. In the present conjunction test there is no union bound over the number of readings, since one nonzero reading suffices on a false tuple. The new step is evaluating the mask on the projected lattice terms with the same normalized law and witness weights. [Morerumor small-prime mask](../../morerumor/BALANCED_OVERLAP_MOMENTS.md#L25)

The first \(m\) primes can be obtained by sieving to \(2m\lceil\log_2(m+1)\rceil\). This follows from the Rosser–Schoenfeld upper bound for the \(m\)-th prime for \(m\ge6\), and the first five primes give the remaining cases. The sieve therefore has polynomial bit cost in numerical \(m\). For each prime \(\ell\) enumerate the \(\ell^d\) residue tuples of the retained coordinates, where \(d\) is fixed, and test all the polynomial congruences there. For every passing tuple add its affine congruence restrictions to the corresponding lattice projection. Different residue tuples at the same prime are disjoint in the retained coordinates. Contributions across primes are averaged with their literal weights. This is polynomial in numerical \(m\), the written inputs and the numerical degrees, with the same fixed dimension and union conditions as the projection theorem. [Rosser–Schoenfeld, equation (3.13)](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf#page=6)

## First and second gated moments

Write \(x\) for the full record, \(U(x)\) for its raw distinct witness count, \(C(x)\) for the count passing the exact witness equalities, and \(g(x)\) for the exact gate indicator. Set
\[
 L=\mathbb E[gC],\qquad H=\mathbb E[gC^2],\qquad
 A_1=\mathbb EU,\qquad A_2=\mathbb EU^2 .
\]
All four expectations use the stated original law, with its actual normalizer. For the first gated moment attach the combined gate and witness mask to the retained tuple \((x,y)\). For the second use the combined gate and both witness tests on \((x,y,y')\) with **one** shared record. The second sum is over ordered pairs including the diagonal, and the record weight appears just once. A bank prime may be shared by both witness tests because each replica uses a single conjunction. No assertion about a product of independent prime averages is needed. Separate auxiliary certificates for a retained witness or pair are projected away, while all mask readings depend on the retained coordinates.

Let \(\widehat L,\widehat H\) be the resulting exact modular averages, computed by the cell algorithm. The pointwise mask estimates give
\[
 L\le\widehat L\le (1-\delta)L+\delta A_1,\qquad
 H\le\widehat H\le (1-\delta)H+\delta A_2 .
\]
The upper errors charge false tuples with their actual candidate multiplicities. For \(\delta<1\) and \(\widehat H>0\), Cauchy–Schwarz therefore gives
\[
  \Pr(g=1,C>0)\ \ge\
    \frac{1}{\widehat H}\left(\frac{(\widehat L-\delta A_1)_+}{1-\delta}\right)^2 .
\]
If \(\widehat H=0\), then \(H=0\), so there is no positive-count gated event. A nonpositive corrected signal gives zero as a lower bound.

To give the scale explicitly, let \(Q\) grow, and assume the written descriptions and degree, \(B\), and the raw moments are \(\exp(O(Q))\). Suppose \(A_1\le e^{a_1 Q}\) and \(A_2\le e^{a_2 Q}\), for fixed constants. Select a numerical bank size at least \(\max(1,B e^{(a+a_1+1)Q})\) and still \(\exp(O(Q))\), for a fixed target signal constant \(a\). If the computed \(\widehat L\ge e^{-aQ}\), then the corrected lower bound is at least \((1-e^{-Q})^2 e^{-(2a+a_2)Q}\), since \(\delta A_1\le e^{-(a+1)Q}\) and \(\widehat H\le A_2\). The full modular calculation takes \(\exp(O(Q))\) time. The positive signal is a condition on the actual supplied law.

The pointwise error bound applies to a retained tuple with fixed readings. Projecting a modular witness test to record existence before controlling leakage can lose the bound. For example, if a false record has witnesses \(y\) ranging from two to the largest bank prime, the equation \(y=0\) has no true witness. For each prime the record nevertheless has a different modular witness. Tests depending on a discarded auxiliary certificate face the same issue unless that dependence is separately priced. The formulas above keep the actual witnesses in the moment count.

This result removes the small numerical-value-range restriction for polynomial equality tests in the supplied lattice model. The original matching and saved-root problem still needs its actual weighted record description and suitable paid witness and gate tests, or a direct joint lower bound. Neither the masked signal nor an expected exponent improvement on that source is asserted here. [Original probability requirement](interruption-recovery-and-joint-bound-status-2026-12-05.md#what-the-probability-work-still-needs)
