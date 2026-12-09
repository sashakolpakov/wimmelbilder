# Factor recovery from bounded contrasts of rational-coefficient polynomial energies

## The supplied-bank theorem

Let N>1 be an odd composite after ordinary preprocessing. A bounded convex rational polygon D in the physical (x,y)-plane, together with a written affine lattice coset, defines a complete set Ω of integer sites. Intersect D with 2≤x,y≤N−1; this can only increase proper-factor visibility. Lower-rank domains are handled by direct point or line tests. Supply real rational polynomial energies q_1,...,q_k, all quasiconvex on D, of numerical degree at most D_0, and a verified bound
\[
 |q_i(z)-q_1(z)|\le A\quad(z\in D,\ 1\le i\le k).             \tag{1}
\]
The real bound holds on the WHOLE original domain, not merely on a later energy cap. Numerical A, written degrees and coefficient heights, lattice and polygon data, and any cost of certifying quasiconvexity and (1) are charged. A supplied valid certificate suffices; point values do not verify these hypotheses.

For arbitrary unknown complex polynomials P_i of total degree at most d, set
\[
 H(z)=\sum_{i=1}^kP_i(z)e^{-q_i(z)/2},\qquad
 G=\sum_{z\in\Omega}|H(z)|^2,
 \qquad T=\{z\in\Omega:xy=N\}.                               \tag{2}
\]
Given rational 0<η≤1, there is a deterministic, verified factor search with cost polynomial in the preceding numerical inputs, log N, log(1/η), and 1/η, which returns a proper factor whenever
\[
 G>0,\qquad \sum_{z\in T}|H(z)|^2\ge\eta G                    \tag{3}
\]
holds for ANY such unknown tuple. Its search does not need the P_i, their coefficient heights, or a conditioned coherent Gram. A list of domains is charged by its written size. The cost statements include the fixed-dimensional exact minimum/support calls described below.

This is a conditional receiver for a supplied bank. It does not construct an all-input visible bank. In particular, the polynomial dependence on the numerical contrast A and on η^−1 is substantive. If all charged numerical inputs, certification invoices and η^−1 are exp(O(Q_N)), where Q_N=(log N)^(1/4)(log log N)^(3/4), the resulting receiver has that cost. No claim here supplies those bounds or visibility on every N.

## Uniform degree before any energy threshold

Pull the actual affine coset, including all parity conditions, back to Z². Fix an integer R≥2 bounding the pulled-back polygon in [−R,R]², and V≥max(1,|Ω|), for example (2R+1)². Their binary lengths are polynomial in the written data. Coordinate changes preserve quasiconvexity and ordinary total degree. Write
\[
 h_i=-(q_i-q_1)/2,\qquad
 H=e^{-q_1/2}F,\qquad F=\sum_iP_i e^{h_i}.                  \tag{4}
\]
Use all κ=k binom(d+2,2) phase/monomial columns, with phase count k, in [bounded-contrast rational jet approximations](bounded-contrast-rational-jet-approximations.md). The source uses the full multivariate jet order
\[
 J=kd+(D_h-1)_+k(k-1)/2+k-1,                                  \tag{5}
\]
where D_h bounds the degrees of the h_i. The phase count k, not κ, belongs in (5): a directional restriction of any one combination has at most k polynomial-amplitude exponential terms. Exact rational jet reconstruction is done before truncation; a single chosen line would not suffice to detect all multivariate directions.

Apply the uniform height bounds (4)–(6) of that source with the global box R, the transformed coefficient-height bound, contrast bound A (a harmless overestimate for |h_i|), and
\[
 b=\lceil\log_2(64/\eta)\rceil,\quad \varepsilon=2^{-b}.
\]
They give an explicit polynomial-bit bound B_*. Enlarge it to B_global=B_*+10(d+1)ceil(log₂(R+2))+10, use B_global in their T_*, and then take n=64T_*² and surrogate degree m=d+nD_h. Put m_+=max(1,m), and only AFTER this set
\[
 M=\lceil2^{16}(m_++1)^2\rceil,\qquad s_M=\binom{M+2}{2}.    \tag{6}
\]
Thus the dependency is original box and coefficient data → B_global → n,m → M → energy cap. No cap, cap minimum, or subsequently selected support triangle is used to choose m.

One global-tail detail is useful. For every possible support triangle in the original box, the jet source bounds the inverse pivot matrix uniformly. The original monomials are also uniformly bounded on the entire original box by max(1,R)^d. The enlarged bound B_global therefore bounds the sum of absolute basis coefficients times these global monomial suprema, just as it bounds them on the normalized cap. Consequently its exponential-series remainder estimate applies on all of D, using |h_i(z)−h_i(o)|≤2A. We use this global estimate below, not only the source's unweighted approximation on one cap.

## The first full-rank common-energy cap

Greedily acquire evaluation rows of the degree-M monomials. At each stage form a rational basis R_j of the polynomials annihilating all earlier rows, and minimize q_1 on the nonzero support of the ordinary polynomial mark Σ_j|R_j|². The [quasiconvex-energy source](../fine-moments-of-quasiconvex-polynomial-energies.md) acquires the exact rational minimum and an attaining integer word, or certifies that this support is empty. There are at most s_M calls. Rational row elimination and the annihilator heights are polynomial in M and log R.

If the support becomes empty before full rank, a nonzero degree-M polynomial vanishes on all of Ω. The polynomial-zero cap operation below covers Ω by O(M+1) acquired complete lattice lines. Solve xy=N on each and verify every candidate. Under (3), this branch returns a factor. An empty Ω is incompatible with (3).

Otherwise let μ be q_1 at the final pivot. Immediately before that pivot, any nonzero degree-M annihilator R_0 of the earlier rows vanishes at every integer word with q_1<μ: a smaller-valued word outside the row span would contradict the last minimum. Clear the coefficient denominators of the pulled-back q_1 by a positive integer D_q. Its integer-site values lie in D_q^−1 Z, so the closed convex cap
\[
 E_-=D\cap\{q_1\le\mu-D_q^{-1}\}                            \tag{7}
\]
contains exactly the integer sites with q_1<μ. It is covered by O(M+1) lines on which we perform the same direct factor tests. The lines are tested as complete sections, not only at the original low-energy sites. After a failed line test there is no proper true point anywhere on that line.

For completeness, the line operation is the polynomial-zero cap argument in [integer-phase exponential frames](fine-frames-for-integer-phase-exponential-banks.md). A nonzero degree-g polynomial vanishes at every lattice site of a convex cap. Empty, point and collinear caps are immediate. Otherwise acquire a triangle a,b,c of actual sites using a bounded number of integer supports. In coordinates z=a+[b−a,c−a]v, its integer hull K contains the unit triangle and the radius-1/5 disk at o=(1/3,1/3), and lies in the radius-3 disk about o. Let λ be the shortest length of the dual of the transformed lattice, computed by planar Gauss reduction. If λ>16(g+1), reduced-primal rounding places an entire (g+1) by (g+1) grid inside that disk. A degree-g polynomial vanishing there is identically zero, a contradiction. Thus λ≤16(g+1), and the corresponding integer normal has width at most 96(g+1). Two supports acquire at most 97(g+1) complete parallel lattice sections. This uses no enumeration of a nonlinear zero set and no full integer-hull listing. All affine substitutions and line coefficients have polynomial bit height.

The final closed cap E=D∩{q_1≤μ} has full degree-M evaluation rank. Every nonzero primitive integer normal therefore has at least M+1 occupied integer levels: otherwise the product of its occupied affine levels, of degree at most M, would vanish on E's lattice sites. In the preceding support-triangle coordinates, shortest-dual width is at most 6λ. Consequently
\[
 \lambda\ge M/6\ge1024m_+^2.                                \tag{8}
\]
The cap is two-dimensional and is thick enough for the jet source's actual-site norming theorem. No numerical value of μ is charged; it is retained as a rational binary quantity with polynomial bit length.

## One witness controls all weighted cancellation

Acquire that cap's support triangle, center o, full multivariate rational jet basis and exact reconstruction. The latter includes the exact exponential center scalars exp(h_i(o)). For any unknown original tuple, write its resulting effective coefficient vector as β, so F=ψ_β in this frame. There is a polynomial surrogate P=g_β of degree at most m. We never round the center scalars before forming a difference. The algorithm does not need β or the coefficients of P; only the proved degree and norm estimates are used.

Let r≤κ be the analytic rank. Rank zero is incompatible with (3). The jet source gives, with c_m=[√r(12m_+²)^J]^−1,
\[
 \sup_K|P|\ge c_m\|\beta\|_2,
 \quad \max_{E\cap\mathbb Z^2}|P|\ge\tfrac12c_m\|\beta\|_2,
 \quad \sqrt V\sup_D|F-P|\le\varepsilon c_m\|\beta\|_2/4.    \tag{9}
\]
The second inequality uses (8). The third is the GLOBAL remainder discussed above; the source's explicit n satisfies it. Some actual cap site consequently has |F|≥c_m||β||₂/4. Its energy is at most μ, giving the full original-energy lower bound
\[
 G\ge e^{-\mu}c_m^2\|\beta\|_2^2/16.                        \tag{10}
\]
The norming site is allowed to be a false point on a line that will be removed. Equation (10) concerns the FULL original G, so this does not damage the argument.

Let Ω_out be Ω minus every tested low-cap line. If none of the line tests returned a factor, all true sites survive and q_1≥μ on Ω_out. Equations (9)–(10) now imply
\[
 \big\|e^{-q_1/2}(F-P)\big\|_{\ell^2(\Omega_{\rm out})}
 \le\varepsilon\sqrt G.                                    \tag{11}
\]
There is no division by an extremely small signed sum. The factor e^−μ cancels between the tail and the witnessed lower bound. Since ε≤η/64≤√η/8, triangle inequalities on T and Ω_out show that the surrogate has true fraction at least
\[
 \frac{(\sqrt\eta-\varepsilon)^2}{(1+\varepsilon)^2}
 \ge\frac{49}{81}\eta>\eta/2.                               \tag{12}
\]
In particular its total norm is nonzero. This transfers visibility despite arbitrary cancellation among the original profiles and arbitrary unknown complex coefficients.

## The actual factor-window terminal

Make the full arrangement of the O(M+1) tested lines inside the original polygon. Remove those lines, assign every remaining integer site to its unique open cell, and replace strict inequalities in primitive lattice coordinates by the corresponding one-unit-shifted weak inequalities. Each resulting lattice set is a complete section of a convex rational polygon. There are O((M+1)²) cells, with polynomial-bit facets; empty cells can be discarded. This is an explicit arrangement invoice, not an assumption that a punctured cap is convex.

Returning to physical coordinates preserves the degree of P and restores the original q_1. By (12), at least one cell has true fraction at least η/2 for the common weight e^−q_1 and one ordinary degree-m numerator P. This uses weighted averaging of cell energies and loses no cell-count factor in the promised fraction. Run the [individual-divisor mass and downhill-curve receiver](../individual-divisor-mass-and-downhill-curve-windows.md) on EVERY cell with that degree and visibility threshold. The receiver does not need P or its coefficient heights. Quasiconvexity of q_1 makes all superlevels of e^−q_1 convex. On the true hyperbola its written trace q_1(x,N/x) is rational; its derivative has a polynomial numerator of numerical degree O(D_0). Exact univariate root isolation, including the identically constant case, acquires all monotonicity endpoints. Polygon-facet intersections with xy=N are quadratic. Both factor orientations are charged.

More explicitly, the downhill source first extracts one true-site mass fraction γ=(η/2)²/[2^21(m+1)^4], then uses K_0=ceil(128(m+1)²/γ). With J_c trace/facet endpoints on a cell, it tests O((J_c+1)L(1+K_0+√K_0)) known-residue windows, L=bitlen N. Its mixed affine-lattice blocks charge the actual HNF data without a numerical period scan. All candidates are checked by division. Applying this finite procedure on the whole cell list proves the theorem.

The complete invoice is polynomial: s_M exact marked minima, rational monomial elimination, boundedly many supports per cap, O(M+1) complete-line tests, the explicit planar line arrangement, one jet reconstruction, and the indicated finite list of downhill-window searches. The scalar energy source supplies the marked minima on the original domain and the supports on its quasiconvex caps. The energy threshold μ can be binary-huge; only its bit height enters the calls. Coefficients of the unprovided coherent amplitudes never enter the work bound. The exact center scalars and the unknown surrogate appear only in the simultaneous mathematical certificate; they are not approximated to infer a factor.

If the advertised visibility is absent, the same capped search still terminates and outputs only verified factors or failure. Under the certified geometry and contrast hypotheses, a failure certifies that no degree-d tuple in this supplied bank has visibility at least η. This is a simultaneous conditional receiver, not a numerical experiment or a claim that an all-input bank has been found.

The phases here are rational-COEFFICIENT POLYNOMIALS. The argument does not extend just by wording to rational functions, even bounded quasiconvex ones: the finite jet/order, polynomial annihilator, and polynomial-moment/minimum contracts used above must then be supplied separately. Likewise a contrast bound only near a selected minimum does not suffice for (11). The bounded-contrast result is a polynomial-cost special case; no general rational-phase clustering theorem is asserted here.
