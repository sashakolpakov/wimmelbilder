# Large-prime isolation in short rational lifts of fresh squares

Let \(N=pq\) for distinct odd primes and let \(G=\operatorname{QR}_N\). Put
\[
 n=\log N,\qquad Q=n^{1/4}(\log n)^{3/4},\qquad R=n^{3/4}(\log n)^{1/4}.
\]
Fix constants \(C,D\ge0\). Take at most \(T\le e^{DQ}\) draws \(W_i\) such that each draw has the uniform law on \(G\) conditional on the preceding draws and the state used to start it. A lift of \(W_i\) is a reduced rational \(a/b\), with \(a\ne0\), \(b>0\), \(\max(|a|,b)\le X=\sqrt N e^{CQ}\), and both coordinates units modulo \(N\), whose residue equals \(W_i\). For every fixed \(K>0\), with probability at least \(1-e^{-KQ}\) for all sufficiently large \(N\), every distinct lift in the entire draw sequence has a prime dividing its numerator or denominator exactly once which divides no other distinct lift. Thus no nonempty subset of distinct lifts has square product in \(\mathbb Q\). All lifts may be chosen after the draws are complete.

The analysis is for uniform fresh squares and the rational lifting and square test specified above. It is useful when a receiver proposes to build a prime basis only after seeing the squares, or to use two representations of the same square. It makes no assertion about a procedure that supplies purposefully correlated squares.

## Count for one draw

Set \(Y=e^{cR}\) with a fixed \(c>0\) to be chosen below. The probability that a uniform residue is represented by a lift is bounded by the number of candidate signed pairs divided by \(|G|=(p-1)(q-1)/4\asymp N\). If a set \(P\) of primes is committed before a draw, then
\[
 \Pr(\text{some lift supported on }P)
 \le \frac{4\Psi(X,Y)^2+8X^2\sum_{\ell\in P,\,\ell>Y}1/\ell}{|G|},
 \tag{1}
\]
where \(\Psi(X,Y)\) counts positive integers at most \(X\) with all prime factors at most \(Y\). Indeed, either both coordinates are smooth or a prime above \(Y\) from \(P\) divides one coordinate. The signs and coordinate choices are covered by the constants. If \(\log|P|=o(R)\), the second term of (1) is at most \(e^{-(c+o(1))R+2CQ}\).

Here is the smooth bound needed for the first term. Put \(u=\log X/\log Y\), \(\alpha=\log u/\log Y\), and \(\sigma=1-\alpha\). For large \(N\), Rankin's bound is
\[
 \Psi(X,Y)\le X^\sigma\prod_{\ell\le Y}(1-\ell^{-\sigma})^{-1},
\]
with prime indices. The logarithm of the product is at most \(\sum_{\ell\le Y}\ell^{-1+\alpha}+O(1)\), since \(\sigma=1-o(1)\). Partial summation using \(\pi(t)\ll t/\log t\) bounds this sum by \(O(\log\log Y+u)\). In the integral after the change \(s=\log t\), use \((e^{\alpha s}-1)/s\le\alpha e^{\alpha s}\). The endpoint term costs \(O(u/\log Y)\). Thus
\[
 \log\Psi(X,Y)\le\log X-u\log u+o(Q),
 \qquad 2u\log u=\bigl(1/(4c)+o(1)\bigr)Q.
\]
The smooth probability for a row is at most \(e^{(2C-1/(4c)+o(1))Q}\). Also, for a fixed prime \(\ell\), the chance of a lift with \(\ell\) dividing one coordinate is \(O(X^2/(|G|\ell))\). The chance of any lift with \(\ell^2\) dividing a coordinate for some \(\ell>Y\) is \(O(X^2/(|G|Y))\), by summing over \(\ell\).

## Repeated large primes in different draws

For two draws, conditional uniformity and the preceding divisible-coordinate count bound the probability of lifts sharing a prime \(\ell>Y\) by
\[
 O\left((X^2/|G|)^2\sum_{\ell>Y}\ell^{-2}\right)
   =O\left((X^2/|G|)^2/Y\right).
\]
This counts the existence of any pair of lifts with the repeat. It permits choices based on both draws.

## Repeated large primes within one draw

Two distinct reduced lifts \(a/b,a'/b'\) of the same residue satisfy
\[
 ab'-a'b=sN,\qquad 0<|s|\le 2X^2/N .
\]
If a prime \(\ell>Y\) divides both numerators or both denominators, it divides \(sN\). It is coprime to \(N\) by the unit condition, and exceeds \(|s|\) for all sufficiently large \(N\). Thus the repeat must be across a numerator and a denominator. Interchange the lifts if necessary to get \(a=\ell a_0\) and \(b'=\ell b_0\).

Fix \(s,\ell\), and the sign of \(a_0\). Let \(U=\lfloor(X/\ell)^2\rfloor\) and \(M=\lceil 3X^2\rceil\). For each \(g=|a_0b_0|\le U\) there are at most \(\tau(g)\) choices for \((a_0,b_0)\). There are at most \(\tau(|\pm\ell^2g-sN|)\) choices for \((a',b)\), since their signed product is fixed and \(b>0\). Omit a zero product, which is ineligible. Every pair of representations determines at most one residue. Fix any constant \(0<\delta<1/8\).

For \(\ell\le N^\delta\), Cauchy–Schwarz bounds the sum of the two-divisor products by \(O(U(1+\log N)^3)\). For detail, \(\tau(m)^2\le \tau_4(m)\), where \(\tau_4\) counts ordered positive four-factor decompositions. The first squared moment is \(O(U(1+\log U)^3)\). For the second, in each four-factor decomposition of \(m=|\pm\ell^2g-sN|\le M\), remove a largest factor. The remaining triple product \(d\) is at most \(M^{3/4}\). For each triple there are at most \(U/d+1\) choices of \(g\) satisfying the necessary congruence modulo \(d\). If \(\ell\mid d\), the congruence has no solutions because \(\ell\nmid sN\). Otherwise the coefficient of \(g\) is a unit modulo \(d\). Including the at most four positions for the removed factor, the moment is
\[
 O\left(U(1+\log M)^3+M^{3/4}(1+\log M)^2\right).
\]
These estimates follow by summing over the three factors and bounding the corresponding harmonic sums. The second term is \(o(U)\) uniformly for \(\ell\le N^\delta\), since \(M^{3/4}=N^{3/4+o(1)}\) and \(U\ge N^{1-2\delta+o(1)}\).

For \(\ell>N^\delta\), the standard elementary divisor bound gives \(U N^{o(1)}\) for the sum of products, uniformly since the arguments are at most \(M=N^{1+o(1)}\). Summing the two prime ranges uses \(\sum_{\ell>Y}\ell^{-2}=O(1/Y)\) and \(\sum_{\ell>N^\delta}\ell^{-2}=O(N^{-\delta})\). There are \(O(1+X^2/N)\) choices of \(s\), and each pair of representations accounts for at most one of the \(|G|\) possible residues. The within-row repeat probability is consequently at most
\[
 e^{O(Q)}/Y+N^{-\delta+o(1)}.
\]

## Putting the events together

Choose \(c>0\) small enough that \(1/(4c)>2C+D+K+1\). The union over \(T\) rows of the smooth-lift event is then at most \(e^{-(K+1+o(1))Q}\). The unions over rows for within-row repeats and square large-prime factors, and over row pairs for cross-row repeats, cost \(e^{-\Omega(R)}+N^{-\delta+o(1)}\), since \(Q=o(R)\). On the complement, each lift has a prime above \(Y\) with valuation \(+1\) or \(-1\), absent from all distinct lifts. In any square product its exponent must be even. This excludes every nonempty subset, whether selected before or after seeing the records. Reusing an identical rational value does not create a new parity column.

The bound also applies if the number of started draws is random with expectation at most \(e^{DQ}\). Cap it at \(\lceil e^{(D+K+2)Q}\rceil\). Markov bounds the chance of exceeding the cap by \(e^{-(K+2)Q}\). Apply the fixed-cap bound to the draws, extending them with independent uniform draws if the observed procedure stops early, and use \(K+1\) in the fixed-cap estimate. This covers suppressing draws after seeing them when the number of started draws is charged.

The same conclusion holds when each conditional draw law is pointwise at most \(e^{AQ}\) times uniform on \(G\) for any fixed \(A\). Charge this factor on single-draw events and its square on two-draw events. Decreasing \(c\) absorbs the factor in the smooth bound, and \(R\gg Q\) absorbs it in the other terms.

## Rescaling the draws by small rational squares

Suppose a draw \(W_i=v_i^2\bmod N\) is used for several records. In a record, choose a unit rational \(s_j\) of numerator and denominator height at most \(e^{O(Q)}\), use the residue \(s_j^2W_i\), and use the root \(s_jv_i\bmod N\) in the final root comparison. A bounded lift \(r_j\) of the scaled residue normalizes to the reduced rational \(r_j/s_j^2\), a lift of \(W_i\) of height \(X e^{O(Q)}\). The normalization preserves the valuation of every prime above \(Y\). The height envelope permits applying the isolation result even when the scalars and lifts are chosen from the entire draw sequence.

If a finite product of the \(r_j\) is square in \(\mathbb Q\), each distinct normalized lift must occur with even multiplicity, by its isolated odd valuation. Also, on the same good event such a lift belongs to just one draw. Group the factors by normalized lift \(u\), let \(m_u\) be its multiplicity, and let \(i(u)\) be the associated draw. A rational square root of the product is
\[
 \pm\left(\prod_j s_j\right)\prod_u u^{m_u/2}.
\]
Modulo \(N\) this is globally equal, up to the indicated sign, to \((\prod_j s_j)\prod_u v_{i(u)}^{m_u}\), the product of the given record roots. The usual two gcd comparisons therefore return no proper factor. Known rational squares may thus supply repetitions, including arbitrary postselected repetitions, without supplying a mixed root through this comparison.

This reasoning leaves open whether a different correlated acquisition law, a larger lift, or a non-square-product readout can furnish the target cost.
