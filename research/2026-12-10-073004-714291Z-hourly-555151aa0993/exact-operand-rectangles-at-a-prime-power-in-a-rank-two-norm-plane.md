# Exact operand rectangles at a prime power in a rank-two norm plane

Given two integer intervals and a prescribed nonzero residue class of the first operand, one can sample the **entire ordered pair of odd operands** uniformly subject to \(UV\equiv N\bmod q^a\). For intervals of length comparable to \(X=\sqrt N\), the sampler takes expected polynomial bit work up to prime powers \(M=q^a=X^{4/3-o(1)}\) with even exponent and a polylogarithmic prime \(q\). At \(M\) above an explicit endpoint bound, the associated rank-two field splits exactly when \(UV=N\) over the integers. Consequently its split probability is the actual number of compatible divisor pairs divided by an explicitly estimated count of modular pairs. The half-power construction was developed with ROOT. The endpoint unwrapping argument is due to the independent padding reviewer. [Clean rank-two fields](clean-rank-two-planes-for-fixed-critical-norm-fields.md) · [Earlier smooth windows on the modular product graph](fine-balanced-windows-on-the-modular-product-graph.md) · [Earlier exact sum-window law at powers of two](sampling-a-product-window-by-the-sum-of-its-operands.md)

## The upper digits form a line

Let \(q\) be a supplied odd prime, \(q\nmid N\), \(M=q^a\), \(a\ge2\), and prescribe \(U\equiv r\bmod q\), \(q\nmid r\). Then \(V\equiv t=N/r\bmod q\). Supply intervals \(I,J\) of consecutive integers of cardinalities \(n_U,n_V\le M\). Empty intervals give an empty target. Put
\[
 Q=q^{\lceil a/2\rceil},\qquad R=M/Q,\qquad
 A=\left\lceil n_U/(2Q)\right\rceil,\quad B=\left\lceil n_V/(2Q)\right\rceil,\quad
 L_R=1+\lceil\log_2 R\rceil .
\]
There are \(Q/q\) possible low residues \(c=U\bmod Q\) with \(c\equiv r\bmod q\). Let \(c',d'\in[0,2Q)\) be the unique odd lifts of \(c,N/c\bmod Q\). Write \(U=c'+2Qi,\ V=d'+2Qj\). Their index intervals have lengths \(A_c\in\{A-1,A\}\), \(B_c\in\{B-1,B\}\). Since \(R\mid Q\), the product congruence becomes
\[
 j\equiv \sigma i+\tau\pmod R,\qquad
 \sigma=-N/c^2,\qquad \tau=((N-c'd')/Q)/(2c')\pmod R.                \tag{1}
\]
The quotient before the last inversion is integral. Let \(D_c\) count the solutions of (1) in the two intervals and put \(\overline D=(q/Q)\sum_c D_c\). At a given \(c\), two floor sums compute \(D_c\) in binary time: for each \(i\) the number is the difference between the floors of \((j_{\max}-\sigma i-\tau)/R\) and \((j_{\min}-1-\sigma i-\tau)/R\). The Euclidean algorithm sums either floor over a consecutive \(i\)-interval. Binary search on \(i\)-prefixes and a final progression rank unrank the solutions. Empty index intervals give zero.

For a uniform \(c\), \(\sigma\) is uniform among the \(R/q\) units congruent to \(\sigma_0=-N/r^2\bmod q\). Given such a \(\sigma\), lift the known root \(r\bmod q\) of \(c^2=-N/\sigma\bmod R\) uniquely by Hensel lifting, then choose among its \(Q/R\) lifts modulo \(Q\). The derivative \(2r\) is a unit. The intercept and the index intervals may depend on \(c\).

## Sampling a low residue with a positive Fourier bound

For \(0\ne t'\bmod R\) let \(|t'|_R\) be the magnitude of its centered representative and write
\[
 w_D(t')=\min\bigl(D,\ R/2^{\lfloor\log_2|t'|_R\rfloor}\bigr).
\]
This rational bounds the magnitude of the unnormalized Fourier sum of any interval of at most \(D\) sites at \(t'\), by geometric summation. Fourier orthogonality in (1) gives
\[
 \left|D_c-\frac{A_c B_c}{R}\right|
 \ \le\ T(\sigma):=\frac1R\sum_{t'\ne0}w_B(t')w_A(\sigma t'),
 \qquad E_c:=AB/R+T(\sigma)\ \ge D_c.                               \tag{2}
\]
The zero frequency includes the complete constant term. At every other frequency both interval frequencies are nonzero because \(\sigma\) is a unit. Thus (2) includes the effects of parity, the fixed class and the incomplete low-digit rows without extra axis terms.

Use a finite proposal space with two components. In the first give each of the \(Q/q\) genuine low residues weight \(AB/R\). In the second give each **unit** \(\sigma\bmod R\) weight \((Q/R)T(\sigma)\), including slopes outside the prescribed class. Choose a component in proportion to its total weight.

* In the first component draw \(c\) uniformly in its prescribed class.
* In the second draw \((t',h)\), representing \(h=\sigma t'\bmod R\). The two nonzero frequencies must have the same exact \(q\)-adic valuation \(v<a-\lceil a/2\rceil\). Put \(g=q^v\). For each such pair there are exactly \(g\) unit slopes, since \(\sigma\equiv(h/g)/(t'/g)\bmod R/g\). Give the pair weight \((Q/R)g w_B(t')w_A(h)/R\). Group each coordinate by its sign, dyadic magnitude band and valuation. In each group count the multiples of \(g\) and subtract the multiples of \(qg\). The two counts multiply, and the weights are constant within a pair of groups. Compute all cell weights, draw a cell in proportion to its weight and unrank the two integers independently. Draw a uniform one of the \(g\) slopes. If \(\sigma\not\equiv\sigma_0\bmod q\), restart the whole trial. Otherwise draw the compatible \(c\) as after (1).

Every genuine \(c\) has pre-rejection mass proportional to \(E_c\) under the two components together. For that \(c\), calculate \(T(\sigma)\) exactly by counting \((t',h)\) in each pair of signed dyadic bands subject to \(h\equiv\sigma t'\bmod R\), using the same two floor sums. Accept with probability \(D_c/E_c\). On acceptance unrank a uniform solution of (1) and return \(U,V\). Equal unnormalized mass for every legal ordered pair proves exactness. All sums and rational probabilities in the algorithm have polynomial binary length. The number of valuation and dyadic groups is polynomial in \(\log M\), including when \(q\) is large.

For the cost, the sum of \(w_A(h)\) on nonzero multiples of \(g\mid R\) is at most \(4(R/g)L_R\), by summing the harmonic series. Under a uniform unit slope on the full modulus, \(\sigma t'\) is uniform on residues of valuation \(v_q(t')\), at least \((1-1/q)R/g\) of them. Hence its expected \(w_A\) is at most \(6L_R\), and the full-unit mean of \(T\) is at most \(24L_R^2\). There are \(q-1\) times as many unrestricted slopes as slopes in the prescribed class. Consequently the total proposal weight divided by \(Q/q\) is at most \(AB/R+24qL_R^2\), and (2) gives
\[
   \left|\overline D-\frac{\mathbb E_c[A_cB_c]}{R}\right|\le24qL_R^2.  \tag{3}
\]
In particular \(A,B\ge4,\ AB/R\ge256qL_R^2\) guarantee nonemptiness and constant expected trials. If the guards fail, the algorithm can count all \(Q/q\) low rows, or scan the shorter list of odd integers in either prescribed class, completing the other operand by inversion and an interval test with parity. Each such operand has at most one completion since the other interval has at most \(M\) sites. Choosing the cheapest of these three finite counts gives emptiness detection and exact uniform sampling at its stated numerical cost. This covers a short or empty bin without treating an unbounded rejection loop as a decision procedure.

In the range \(A,B\ge4\), the count \(C=(Q/q)\overline D\) satisfies
\[
 C=\frac{n_U n_V}{4qM}
 \left[1+O\!\left(\frac1A+\frac1B+\frac{q R L_R^2}{AB}\right)\right].       \tag{4}
\]
Indeed each index count differs from \(n_U/(2Q)\) or \(n_V/(2Q)\) by at most one. The factor four in (4) is from requiring both physical operands to be odd.

## An integer split exactly at the original product

Use one of the clean rank-two charts with the same \(q,r,t\), where \(r,t\) are distinct and avoid \(0,1,-1\). For every modular pair put \(u=(U+V)/2,\ v=(V-U)/2\) into that chart's formula (2), keeping the original \(N\) in its field center. Denote the result by \(F\) and its corresponding candidate factor by \(G_{u,v}(\xi)\), with \(Z=\xi(\xi-1)\). Then \(G_{u,v}(0)=U,\ G_{u,v}(1)=V\) and
\[
 F(Z)=G_{u,v}(\xi)G_{u,v}(1-\xi)+(N-UV)S(Z)^2(1+4Z).
\]
Thus the candidate product is exact modulo \(M\); both field reductions and the critical value are preserved. The map from the returned pair to \(F\) is injective because its two independent rational coordinates are \(2u,\ 4u^2-2z_0v\) with \(z_0\ne0\). This specifies a changed field law supported on those pairs. [Explicit plane, orientations and candidate factor](clean-rank-two-planes-for-fixed-critical-norm-fields.md#two-independent-field-directions)

Assume positive intervals and a public guard holding throughout them,
\[
 M>\max(2U,\,2V,\,U+N/V,\,V+N/U).                                  \tag{5}
\]
It suffices to check the corresponding extrema at the interval endpoints. If \(F(Z)\) splits after substitution, its monic integer factors can be oriented as \(G(\xi),G(1-\xi)\) with \(G\bmod q\) the chosen local irreducible. The two local irreducibles are distinct and coprime. Uniqueness of their ordered monic Hensel lift gives \(G\equiv G_{u,v}\bmod M\). Hence \(U'=G(0)\equiv U,\ V'=G(1)\equiv V\bmod M\) and \(U'V'=N\). Every lift of \(V\) has \(|V'|\ge V\) since \(M>2V\). If \(U'\ne U\) then \(|U'|\ge M-U>N/V\), a contradiction. Likewise \(V'\ne V\) would give \(|V'|>N/U\). Therefore the field splits exactly when \(UV=N\). The bit can be tested directly on the sampled pair.

For supplied intervals the split probability is precisely \(D_{\rm box}/C\), where \(D_{\rm box}\) counts the ordered factor pairs of **the original \(N\)** with the interval, parity and class conditions. This includes the case \(D_{\rm box}=0\) when \(C>0\). Equations (4)–(5) give the rate and the readout for the full sampler.

For a public balanced promise, let \(N=p_1p_2\) with distinct odd primes, both in \([c_0X,C_0X]\), \(X=\sqrt N\), for fixed positive rational \(c_0<1<C_0\). Use this same interval, rounded inward, for both operands. Take the polynomial-size oriented clean chart bank at \(q\asymp L^4,\ L=\lceil\log_2(2N)\rceil\). It contains the pair in at least one orientation. For each such \(q\) choose \(M=q^{2b}\) with \(b\) the largest integer satisfying \(q^{3b}q L^4\le X^2\). For large \(N\) this gives \(M=X^{4/3+o(1)}\) and \(Q=R=\sqrt M\). The two widths are \(\Theta(X)\). Inequality (5) holds, \(A,B\to\infty\), and \(qR L_R^2/(AB)=O(L^{-2})\). Thus every chart has a binary polynomial expected-time draw and \(C=X^{2/3+o(1)}\). Cycling through the public charts with fresh draws, one full pass has success probability at least \(X^{-2/3+o(1)}\). The polynomial-size bank and its setup cost yield a verified proper divisor in expected \(N^{1/3+o(1)}\) bit work under this promise. The fixed interval covers both actual primes. The exponent serves as a comparison for the sampling law; faster classical factoring algorithms are already available. [Coverage of the public bank](clean-rank-two-planes-for-fixed-critical-norm-fields.md#coverage-and-factor-readout) · [Short-divisor window benchmark](summing-binary-affine-powers-on-short-factor-windows.md#listing-every-retained-pair-in-a-window)
