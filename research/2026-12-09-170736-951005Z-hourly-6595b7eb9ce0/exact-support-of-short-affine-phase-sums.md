# Exact support of short affine phase sums

Let \(\mathcal P\) be a supplied bounded rational polytope in a binary box in \(\mathbb R^k\), and let
\[
 F(t)=\sum_{i=1}^{K}a_i\chi_i(t),\qquad
 \chi_i(t)=e_M(\ell_i(t)),\qquad
 \ell_i(t)=u_i\cdot t+v_i,\quad t\in\mathcal P\cap\mathbb Z^k, \tag{1}
\]
where \(M\) is binary, the affine forms have integer coefficients, and \(a_i\) are nonzero rational numbers. Zero coefficients are removed. Constant terms are permitted. Different phase moduli are combined using their least common multiple, without factoring them. A Gaussian-rational coefficient is split into its real term and its imaginary term, absorbing \(i\) as an affine phase offset after replacing \(M\) by \(\operatorname{lcm}(M,4)\). Thus at most twice as many rational-coefficient terms suffice. In this note \(K\) counts the resulting terms.

There is an exact algorithm for the counts of \(F=0\) and \(F\ne0\), on the stated domain and any further written linear restrictions, with bit cost
\[
 \exp(O(K^2))\,(2S)^{O(d\log(d+1))}. \tag{2}
\]
Here \(S\ge2\) includes the ordinary input length, and \(d=\max(1,k)\) for unweighted counts. This also gives exact uniform samples from either nonempty set, retaining the canonical parameter \(t\). With an eligible nonnegative pure rational-product mark on \(r\) affine angle axes, the same bound, with \(d=\max(1,k+r)\), gives absolute marked traces and exact marked conditional samples. Numerical degrees, factor occurrences, precision and acquired guard exponents are included in \(S\) in that case. The positive mass guard for the marked statement is proved below.

The operation tests exact equality. It supplies no quantitative lower bound for a nonzero value of \(F\), no fine trace of \(1/(\delta^2+|F|^2)\), and no free pullback through nonlinear modular exponents.

**The torsion input.** Put
\[
 P_K=\prod_{\substack{p\ {\rm prime}\\p\le K}}p,\qquad
 q=\gcd(P_K,M). \tag{3}
\]
The empty product is 1. We use the homogeneous form of [Mann's theorem](https://doi.org/10.1112/S0025579300005210): an irredundant rational-coefficient vanishing sum of at most \(K\) roots of unity has all root ratios in \(\mu_{P_K}\). This exact form is explicitly stated in [Evertse, *The number of solutions of linear equations in roots of unity*, §2, printed page 3](https://pub.math.leidenuniv.nl/~evertsejh/98-roots.pdf#page=3). The coefficient field here is \(\mathbb Q\); the preliminary Gaussian split is necessary for this invocation.

For a fixed actual tuple \(t\), partition its term indices by
\[
 i\sim j\quad\Longleftrightarrow\quad \chi_i(t)^{P_K}=\chi_j(t)^{P_K}.
                                                               \tag{4}
\]
Then
\[
 F(t)=0\quad\Longleftrightarrow\quad
 \sum_{i\in B}a_i\chi_i(t)=0
 \quad\hbox{for every class \(B\) of (4)}.                       \tag{5}
\]
The reverse implication is addition. For the forward implication, repeatedly remove a minimal nonempty vanishing subset from the zero sum. Mann's theorem puts every such subset within one class of (4). Each class is a disjoint union of the removed zero subsets, proving (5). This does not assume that a whole class is irredundant.

**A disjoint list of congruence patterns.** Enumerate all set partitions \(\pi\) of \(\{1,\ldots,K\}\), using the least index \(j_B\) as the representative of each block. For each block enumerate labels \(h_i\in\{0,\ldots,q-1\}\), with \(h_{j_B}=0\), and retain only assignments satisfying the exact cyclotomic test
\[
                 \sum_{i\in B}a_i e_q(h_i)=0.                  \tag{6}
\]
The cyclotomic field is \(\mathbb Q(\zeta_q)\), not a field of degree \(M\). For a retained assignment impose
\[
 \ell_i(t)-\ell_{j_B}(t)\equiv (M/q)h_i\pmod M
       \quad(i\in B),                                        \tag{7}
\]
and, for each pair of distinct blocks, impose
\[
 \ell_{j_B}(t)-\ell_{j_{B'}}(t)\not\equiv0\pmod {M/q}.           \tag{8}
\]
The ratio condition in (7) is exactly membership in \(\mu_{P_K}\cap\mu_M=\mu_q\). Equation (8) makes the blocks precisely the classes in (4), because \(M\mid P_Ka\) is equivalent to \(M/q\mid a\).

These patterns are disjoint as sets of actual parameter tuples. A tuple determines its unique partition (4) and then each unique label \(h_i\). By (5), their union is exactly the zero set. In particular, no inclusion–exclusion over the entire list of patterns is needed.

Within a pattern, expand the at most \(K(K-1)/2\) exclusions (8) by inclusion–exclusion. Every resulting term is an ordinary intersection of affine congruences, still with the original bounded domain. Modulus 1 is allowed: a noncongruence modulo 1 makes that pattern empty and may be rejected immediately.

**Uniform cost and lattice dimension.** The elementary binomial-coefficient bound on products of primes in \((n,2n]\), summed over dyadic intervals, gives \(\log P_K=O(K)\). Consequently there are at most
\[
 \operatorname{Bell}(K)\,q^K=\exp(O(K^2))                      \tag{9}
\]
partition-and-label assignments, and at most \(2^{O(K^2)}\) inclusion–exclusion terms per assignment. Their product is still \(\exp(O(K^2))\). The primes in (3) are found only up to the numerical input \(K\); no factor of \(M\) is requested.

Since \(q\le\exp(O(K))\) and its complete factorization is known from (3), construct \(\Phi_q\) and test (6) by exact polynomial reduction after clearing rational coefficient denominators. The auxiliary cyclotomic coefficient bit lengths are bounded by \(\exp(O(K))\operatorname{poly}(S)\); even elementary polynomial arithmetic in degree \(q\) therefore has that same type of cost. Only the Boolean result of (6) is passed onward. All actual congruence descriptors have bit length polynomial in \(S\).

For each intersection of congruences, use Smith normal form on the integer equations with their modulus columns. Either it has no solution, or its projection onto the \(t\)-coordinates is an affine lattice
\[
                       t=t_0+Bz,\qquad z\in\mathbb Z^k,        \tag{10}
\]
with a full-rank integer basis \(B\), obtained by Hermite normal form of projected kernel generators. Full rank holds because the homogeneous congruence lattice contains a scalar multiple of \(\mathbb Z^k\). All data in (10) have polynomial bit length. Substituting (10) in the original polytope gives a bounded rational polytope with a computable binary bounding box and polynomial bit height. Thus the equality congruences do not add \(K\) permanent quotient dimensions. Apply [the uniform lattice terminal](growing-dimension-traces-and-sampling-of-affine-rational-products.md) to this transformed domain. Additional marked angle axes remain affine after (10).

Exact counts have polynomial bit length, including the \(O(K^2)\) bits needed for intermediate signed accumulation. Summing over (9) proves (2). The nonzero count is the full-domain count minus the zero count. If the original expression has no terms, its zero set is the entire domain; the one-term case is handled by the same class test or directly.

Coordinate bisection using these exact counts finds a witness and samples uniformly. Specifically choose a uniform integer rank below the exact total count, then split consecutive coordinate intervals, subtracting the count of a skipped prefix. The number of tests is polynomial in the binary box length, and no rare-event rejection is involved.

**Positive marks and conditional laws.** Let \(w(t)\) be a nonnegative pure product of reduced univariate rational factors on affine angle axes, with the promises and pole handling of [the positive affine-product sampler](exact-sampling-of-rational-products-on-affine-cyclic-grids.md). Its numerator zeros are a finite list of affine phase congruences. Combine their per-axis inclusion–exclusion with (7)–(8) to count the sites where \(w>0\) and either \(F=0\) or \(F\ne0\). The additional inventory is at most \(\prod_i(1+\deg U_i)\le S^{O(r)}\), and the same Smith-form elimination applies. If the intersection is nonempty, coordinate bisection produces an actual positive-weight witness.

The acquired univariate numerator gaps and denominator coefficient bounds give \(w(t_*)\ge2^{-\operatorname{poly}(S)}\) at that witness. Positivity therefore supplies this lower bound for the conditional total mass. It comes from the mark, not from the value of \(F\). If the positive support is empty, report that fact exactly.

For marked trace values, invoke the uniform affine-product contractor on each signed congruence intersection. Giving each call an extra \(O(K^2+r\log(2S))\) absolute accuracy bits pays the entire signed sum. These are polynomially many extra bits relative to the charged input, so (2) is preserved. The single-uniform-number cumulative comparison from that source, with the acquired witness guard, yields an exact conditional sample of
\[
 \frac{w(t)\mathbf1_{\{F(t)=0\}}}{\sum_s w(s)\mathbf1_{\{F(s)=0\}}}
 \quad\hbox{or}\quad
 \frac{w(t)\mathbf1_{\{F(t)\ne0\}}}{\sum_s w(s)\mathbf1_{\{F(s)\ne0\}}}.
                                                               \tag{11}
\]
The growing-dimension lazy-precision bound remains valid: the additional \(\exp(O(K^2))\) call inventory is fixed during refinements, while each precision-\(p\) terminal has polynomial base \(S+p\) raised to \(O(d\log(d+1))\). Starting precision includes the witness guard, total box length and this exponent, exactly as in the uniform source. No signed-sum amplitude or conditional mass bound is silently assumed.

The zero set may be rare, but this operation is still an actual conditioned sampler because the rare set is explicitly compiled into paid congruence cases. Its essential premise is that every exponent \(\ell_i\) is affine in the sampled parameters. For example, applying the same torsion reasoning to \(e_M(x^2)-e_M(1)\) leaves \(x^2\equiv1\pmod M\); the Smith-form step no longer applies and does not solve that equation over an unfactored modulus. No divisor visibility or all-input \(L_N[1/4,O(1)]\) factorization is inferred.
