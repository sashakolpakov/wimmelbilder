# Unweighted polynomial surrogates for bounded rational exponential contrasts

## Theorem 1: the actual-site approximation contract

Work in the supplied integer coordinates of an affine lattice of rank at most two. Let E be a bounded convex set contained in [-R,R]², with R≥2 an integer, and S=E∩Z². Integer feasibility and linear support on E and its line sections are paid, with polynomial-bit output. All sections are complete. Supply V≥max(1,|S|). There are k≥1 real rational polynomial phases h_j of degree at most D, and κ≥1 written feature columns
\[
 F_i(z)=P_i(z)e^{h_{\gamma(i)}(z)},\quad 1\le i\le\kappa,
 \qquad\deg P_i\le d,\quad\gamma(i)\in\{1,\ldots,k\}.       \tag{1}
\]
The P_i have rational real and imaginary coefficients. Every coefficient numerator and denominator is bounded by 2^H in absolute value, with positive denominators. Assume |h_j|≤A on the REAL set E, with A≥0 supplied. The phases need not be convex. Numerical A and degrees are charged. In particular all ordinary numerator polynomials of degree d are represented by taking κ=k binom(d+2,2) monomial columns; k still denotes phase count.

For every integer b≥0, put ε=2^(−b). In polynomial work in A,κ,k,d,D,H,b,log R,log V and the paid support invoices, the algorithm below returns disjoint pieces covering S and a linear piecewise polynomial surrogate \(\widetilde F\) such that for EVERY c∈C^κ,
\[
 \sum_{z\in S}|(F(z)-\widetilde F(z))c|^2
 \le\varepsilon^2\sum_{z\in S}|F(z)c|^2.                         \tag{2}
\]
The output on each piece uses rational polynomials, rational coefficient maps, and exact compact scalars exp(r) with rational r. It is not one global ordinary-rational polynomial bank. Equation (2) preserves exact finite-domain zero directions. Independently rounding the compact scalars before cancellation is not allowed by this contract.

A two-dimensional piece may retain the original curved cap as its domain. The theorem does not sum its polynomial surrogate there. Common-energy weighted norms, global analytic-frame conditioning, and curved-cap moment acquisition remain outside this statement.

## A finite rational jet space

Put
\[
 J=kd+(D-1)_+k(k-1)/2+k-1.                                  \tag{3}
\]
At a rational center o the normalized functions p_i=P_i exp(h_{γ(i)}−h_{γ(i)}(o)) have rational-complex Taylor coefficients. Their full multivariate Taylor coefficients of total order at most J distinguish the analytic span.

For the order proof, r independent univariate functions p_j(t)e^{h_j(t)}, with deg p_j≤d, have Wronskian exp(Σh_j) times a nonzero polynomial of degree at most rd+(D−1)_+r(r−1)/2. A derivative of order a has multiplier degree at most d+a(D−1)_+. Analytic independence makes the Wronskian nonzero: Taylor-echelon basis functions have distinct initial orders, whose falling-factorial determinant is a nonzero Vandermonde determinant. If a nonzero combination has order s, replace a column by it using a nonzero coefficient. Every determinant term has order at least s−r+1 when s≥r−1. Thus s is at most the polynomial degree plus r−1; smaller s is immediate.

For any nonzero multivariate direction, group its columns by phase, obtaining at most k polynomial amplitudes of degree d. Choose a real rational line on which its first nonzero homogeneous Taylor polynomial does not vanish, and select an independent restricted subfamily. The preceding argument bounds its order by J. The detecting line may depend on the direction: one fixed line does not preserve every multivariate span, as {x,y} shows. The FULL multivariate jet matrix is what is injective.

Form that rational-complex jet matrix, select r independent columns and r pivot Taylor coefficients, and invert the r by r pivot matrix exactly. This gives basis functions ψ_1,...,ψ_r whose pivot Taylor coefficients are the identity. The same jets give a rational matrix T expressing every normalized original column in this basis. The order bound proves the exact analytic identity, not merely agreement of finitely many coefficients. Rank zero means the entire restricted bank vanishes identically. This exact reconstruction precedes truncation.

## Uniform heights and degree fixed before cap selection

Here are explicit loose bounds valid for EVERY possible support triangle or normalized line interval in the original box. Set G=max(1,d,D), N0=(G+2)², and
\[
 Z=\lceil\log_2(2N0)\rceil+(2N0+1)H
       +G\lceil\log_2(64R)\rceil+2,
\]
\[
 H_{\rm jet}=4(J+1)[Z+\lceil\log_2(J+2)\rceil+1],
\]
\[
 B_*=4\kappa[H_{\rm jet}+\lceil\log_2(\kappa+1)\rceil+1]
             +4(Z+G+1).                                    \tag{4}
\]
A triangle substitution is z=a+[b−a,c−a]v, with integer entries bounded by 2R. At v=(1/3,1/3)+u its coordinate denominators divide 3 and cleared affine coefficient sums are at most 21R. A normalized line substitution uses the midpoint and half-difference of two actual endpoint sites, with denominators dividing 2 and the same loose bound. Clearing input coefficient denominators costs at most 2^(2N0H). After substitution, each polynomial has a common denominator and cleared numerator coefficient sum at most 2^Z. Removing a phase's constant coefficient preserves this bound. Since |u_i|≤3 on the normalized cap, each P_i has supremum at most 2^(Z+2G).

For J-jets, a column denominator divides the numerator denominator times the phase denominator to power J times J!. Both the denominator and cleared coefficient sums are at most 2^Hjet. Clear column denominators in a nonzero pivot minor. Its determinant is a nonzero Gaussian integer, hence has modulus at least one. Cofactor bounds give inverse entries of modulus at most 2^[κ Hjet+κ log₂(κ+1)]. Therefore every jet-normalized basis column, with rational coefficients C_ij, satisfies
\[
 \sum_i|C_{ij}|\sup|P_i|\le2^{B_*}.                         \tag{5}
\]
The exact dependence map T also has polynomial rational bit height. These bounds apply to every nonzero pivot minor, without selecting any favored unknown cap or triangle.

Define, BEFORE the geometry is acquired,
\[
 T_*=\lceil A\rceil+B_*+b+\lceil\log_2 V\rceil+J+d+D+\kappa+k+10,
 \quad n=64T_*^2,\quad M=d+nD,\quad\overline M=\max(1,M).    \tag{6}
\]
In particular n≥J. This one degree works uniformly for all possible triangle and line substitutions in the original box. No later energy threshold enters it.

## Exact jets, remainder, and a polynomial norm lower bound

At a piece's center replace each exp(h_j−h_j(o)) by its degree-n exponential series, then apply C to obtain polynomials g_1,...,g_r of degree at most M. Since h_j−h_j(o) has zero constant coefficient, ALL Taylor coefficients through order n are unchanged. The pivot jets of g remain the identity. The normalized original-column surrogate is gT, using the exact reconstruction above.

For a basis coefficient vector a, write ψ_a=Σa_jψ_j and g_a=Σa_jg_j. On the real piece |h_j−h_j(o)|≤2A. The exponential remainder and (5) give
\[
 \|\psi_a-g_a\|_\infty\le e_n\|a\|_2,\qquad
 e_n=\sqrt r\,2^{B_*}e^{2A}[2eA/(n+1)]^{n+1}.              \tag{7}
\]
At A=0 the remainder is zero. A normalized planar integer hull K below contains I=(1/3,1/3)+[-1/12,1/12]². Some pivot Taylor coefficient of g_a has magnitude at least ||a||₂/√r. Iterated univariate Markov inequalities on I therefore yield
\[
 \sup_K|g_a|\ge c_M\|a\|_2,
 \qquad c_M=[\sqrt r(12\overline M^2)^J]^{-1}.              \tag{8}
\]
The Taylor coefficient's factorial only improves this inequality. The same loose bound holds on a normalized interval [-1,1]. Complex coefficients cause no loss: rotate the derivative to be bounded and apply the real inequality to that real part.

The explicit choice (6) ensures
\[
 \sqrt V e_n\le\varepsilon c_M/4.                          \tag{9}
\]
Indeed n+1≥4eA makes the power in (7) at most 2^(−n−1), and e^(2A)≤2^(3A). Also Mbar≤128T_*³, hence log₂(12Mbar²)≤5T_* for T_*≥10. In binary logarithms the required right-hand exponent is at most 5T_*²+3T_*, less than n=64T_*². Every polynomial coefficient has polynomial bit height: its common denominator divides the relevant rational denominators to power n times n!, followed by the rational basis maps. Fixed physical dimension keeps dense coefficient expansion polynomial in the numerical degree.

## Thick lattice norming and thin complete sections

Acquire a support triangle from actual sites, or use the empty/point/line branch. In the full-dimensional case choose a,b at first-coordinate extrema and c at maximal absolute determinant from their segment. Coordinates v=A0^(−1)(z−a), A0=[b−a,c−a], give an integer hull K containing the unit triangle and a ball of radius 1/5 about o=(1/3,1/3), and lying within radius 3 of o. Its lattice Λ=A0^(−1)Z² is explicit. These are the bounds in the [polynomial-band cap operation](polynomial-bands-on-convex-lattice-caps.md).

Let λ be the shortest dual-lattice length, found by planar Gauss reduction. Reduced-primal coefficient rounding moves any real point by at most 2/λ. For any degree-M polynomial g on K, segment Markov inequalities toward o±(1/5)e_i give |∂_i g|≤10Mbar² sup_K|g|, hence |∇g|≤15Mbar² sup_K|g|. If λ≥1024Mbar², contract a maximizer toward o by 10/λ and round. Convexity places the contraction ball of radius 2/λ inside K. The rounded site is at distance at most 32/λ from the maximizer, so
\[
 \max_{z\in S}|g(z)|\ge\tfrac12\sup_K|g|.                 \tag{10}
\]
The real cap may have lattice-free protrusions; only K is used. Its lattice sites belong to the original cap by convexity.

Equations (8)–(10) give ||g_a||_(ℓ²(S))≥c_M||a||₂/2 and ||ψ_a−g_a||_(ℓ²(S))≤ε c_M||a||₂/4. The error is therefore at most (ε/2)||g_a||₂ and at most ε||ψ_a||₂, because ε≤1. This proves (2) on a thick piece.

If λ<1024Mbar², the corresponding dual normal has integer width less than 6144Mbar². Two supports acquire at most 1+6144Mbar² parallel integer levels covering S. Each full lattice section has exact endpoint sites obtained by support queries. Recenter and rescale each nontrivial interval to [-1,1], redo its rational jet pivots and exact dependence reconstruction, and use the SAME (4)–(6). If it contains at least 2Mbar²+2 sites, nearest-site distance at most 1/(|S_line|−1) and the univariate Markov inequality prove (10) on that interval. The relative error proof repeats unchanged.

A shorter interval is split into its at most 2Mbar²+1 singleton sites. At each singleton z, retain exactly the rational P_i(z) and compact scalar exp(h_{γ(i)}(z)); its surrogate is exact and degree zero. Identically zero restricted banks receive the zero surrogate. An initially one-dimensional or zero-dimensional domain follows the same interval or singleton rule. There are at most (1+6144Mbar²)(2Mbar²+1) pieces, apart from the trivial empty case. Distinct dual levels and disjoint singleton ownership make the pieces disjoint.

## Exact compact maps and limits

On a nonsingleton piece set D_o=diag(exp(h_{γ(i)}(o))). The original bank and its surrogate are
\[
 F(z)=\psi(z)T D_o,\qquad\widetilde F(z)=g(z)T D_o.         \tag{11}
\]
The local coordinate substitution, T and g are rational-complex data. D_o is retained exactly through its rational exponents. For each original vector c use a=T D_oc in the local inequality, then sum the disjoint pieces. This proves (2), including every finite-domain zero direction. No equality test for an arbitrary transcendental scalar sum is required to output these compact maps.

All jets, coefficient expansions and rational elimination have polynomial size in fixed physical dimension. The support and line inventories are polynomial in M. There is no numerical coordinate-extent or lattice-period scan. The hypotheses include the real contrast bound and the paid cap-support operations; point evaluation alone does not acquire them.

Three guards are essential: use all multivariate jets rather than one fixed detecting line; reconstruct analytic dependencies exactly before truncation; and retain piece-specific exact exponential center diagonals. The result supplies UNWEIGHTED relative ℓ² approximation on complete convex lattice sections. It does not acquire one uniformly conditioned global analytic frame, a general weighted relative bound, or moments on a curved cap. Later Gram use must retain the exact compact congruences unless rounding is separately justified.

The order argument refines [exact rank of polynomial-exponential banks](exact-rank-of-polynomial-exponential-banks.md). Integer supports and complete sections have the contract in [fine moments of quasiconvex polynomial energies](../fine-moments-of-quasiconvex-polynomial-energies.md). This lemma does not supply a successful factoring menu or an all-input factoring bound.
