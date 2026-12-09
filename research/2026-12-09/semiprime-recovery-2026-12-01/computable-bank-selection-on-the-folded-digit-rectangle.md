# A computable bank-selection objective on the folded digit rectangle

This memo assembles existing moment, signed-score and Gram machinery into an explicit test for a supplied global bank. It does not claim a new signed receiver or an all-input successful bank. The sources are the [fine polygon Gram construction](../fine-relative-grams-for-real-affine-powers-on-lattice-polygons.md) and the [fine moments of quasiconvex polynomial energies](../fine-moments-of-quasiconvex-polynomial-energies.md); the signed arithmetic tests and prefix argument are already in [product Gram acquisition](../product-gram-histograms-and-visible-factor-pairs.md) and [marked operators](../finding-factor-pairs-with-implicit-marked-operators.md). The [product-residual moment certificate](../product-residual-moments-and-certified-prefix-counts.md) is the earlier residual-based optimization.

## The actual domain and supplied data

Let \(N>1\) be an odd composite; ordinary primality and evenness checks handle the other cases. Put \(b=\operatorname{bitlen}N\), \(B=2^b>N\), \(M=4B^2\), and \(L=b+2\). The even-slope coordinate
\[
 c=[x+By]_M=a+Bh,\qquad
 a\in\{1,3,\ldots,B-1\},\quad 0\le h<4B                 \tag{1}
\]
is a bijection from the complete canonical inverse graph \(xy=N\bmod M\) to the displayed full integer rectangle. Its inverse is the unique odd root of \(x^2-cx+BN=0\bmod M\), found by one-bit lifting, followed by \(y=[N/x]_M\). Every proper exact pair occurs at \((a,h)=(x,y)\), and conversely \(ah=N\) recovers that pair. The supplier may therefore work on this ordinary two-dimensional rectangle and its odd-\(a\) coset. [Digit rectangle and exact-pair correspondence](quasiconvex-weights-on-folded-digit-rectangles.md)

Supply a common nonnegative weight \(W(a,h)\) in an actually proved fine polygon input class, together with its required positivity, shape, pole exclusions and regularity data. Its polynomial marks, residue-coset restrictions and rectangular prefixes must be covered by that source. Real-affine reciprocal powers provide one example. Another, proved below from the fine energy-moment source, is \(W=\exp(-q_{\rm en})\) for a supplied rational quasiconvex polynomial energy. Thus the eligible class includes peaked weights; it is not confined to quasiconvex weights. This statement does not supply arbitrary rational weights or an unproved shape certificate. Charge every written piece, degree, coefficient height, exponent bit length and accuracy request. Let \(u(a,h)\) be a row of written complex-rational ordinary polynomials. Use the feature row
\[
                 v(a,h)=(a-1)(h-1)u(a,h).                    \tag{2}
\]
The degree increase is charged. This keeps the full rectangle, but makes both trivial exact pairs have zero energy. Empty or zero-rank support is detected by the source. Write \(G=\sum Wv^*v\), and restrict all generalized quotients below to its actual row-space quotient.

Set \(r(a,h)=ah-N\). On (1), \(|r|<2^{2L}\). A site with \(r=0\) and nonzero feature row is necessarily a proper factor pair. There is no unknown proper-pair indicator in any matrix acquired below.

## The residual objective

Acquire
\[
             G=\sum Wv^*v,\qquad R=\sum Wr^2v^*v.             \tag{3}
\]
The second is the Gram of the features \(rv\), or equivalently the ordinary degree-four mark \(r^2\) in the first bank. All sums are over the full displayed rectangle. The generalized minimum
\[
                   \lambda_*=\inf_{q^*Gq>0}\frac{q^*Rq}{q^*Gq}
                                                                    \tag{4}
\]
optimizes every coherent numerator coefficient in the written span. If a direction has quotient at most \(1-\eta\), then its normalized energy law gives \(r=0\) probability at least \(\eta\): at every other integer residual, \(r^2\ge1\). Equivalently \(G-R\) has a positive direction. A positive direction can also be used directly in the signed-prefix descent below, with score \(1-r^2\).

Fine values let one certify any specified positive gap, with precision costs charged below. They do not decide the exact boundary \(\lambda_*=1\) in bounded work merely from successive approximations. For rational weights of affordable expanded height, exact rational matrix arithmetic is also available when the underlying sum source supplies it.

## A less restrictive small-prime score

Choose \(t>2L\) distinct numerical primes \(\ell\), with their acquisition and bit costs charged. First compute \(\gcd(\ell,N)\); a nontrivial gcd is already a verified factor. If no such exit occurs, each prime is a unit modulus for \(N\). Acquire
\[
 G_\ell=\sum_{ah=N\bmod\ell}Wv^*v,\qquad
 C=\frac1t\sum_\ell G_\ell,\qquad
 D=C-\frac{2L}{t}G.                                         \tag{5}
\]
The congruence is exactly the disjoint union of the \(\ell-1\) affine residue cosets
\[
 a=j\bmod\ell,\qquad h=Nj^{-1}\bmod\ell,
                      \qquad 1\le j<\ell.                   \tag{6}
\]
Intersect each with the original odd-\(a\) lattice and the rectangle. No numerical inverse-graph loop modulo \(M\) occurs. A first panel of \(t\) primes has \(\sum(\ell-1)=O(t^2\log(t+2))\); this numerical chart count remains in the invoice.

For \(r\ne0\), at most \(2L\) distinct primes divide \(r\), because their product is at least \(2^{\#\text{primes}}\) and \(|r|<2^{2L}\). Hence the site's agreement fraction is at most \(2L/t\). At \(r=0\) it is one. The scalar score underlying \(D\) is therefore nonpositive at every false site and positive at a true site; (2) removes the trivial true sites. Its absolute value is at most one.

Thus any certified positive direction of \(D\) gives a factor by the descent below. This is a measurable test, rather than a query to a true-factor Gram. For comparison only, if some supplied-bank direction gives the proper pairs energy fraction \(\eta\), then
\[
               \frac{q^*Dq}{q^*Gq}\ge\eta-\frac{2L}{t}.       \tag{7}
\]
Taking \(t\ge4L/\eta\) would make this gap at least \(\eta/2\). Equation (7) is a sufficient completeness argument for the test; the algorithm can form and test (5) without being told \(\eta\) or the successful direction. A capped test may instead fail to certify positivity.

## Automatic margin for the original prime-panel threshold

A refinement from the companion discussion gives a known positive margin for a specific nonnegative target. If \(k\ge1\) distinct primes divide a nonzero residual, then
\[
 2\,3^{k-1}\le |r|<2^{2L}.
\]
Since \(\log_2 3>3/2\), this implies
\[
 k<\frac{4L+1}{3}\le\frac{3L}{2}\qquad(L\ge2),
\]
so certainly \(k\le\lfloor3L/2\rfloor\); the case \(k=0\) is immediate. The sharper signed matrix
\[
 D'=C-\frac{3L}{2t}G=D+\frac{L}{2t}G                 \tag{7a}
\]
therefore still has nonpositive score at every false site, and positive score at a true site. The proper mask (2) continues to exclude the trivial pairs. Its scalar score has absolute value at most one.

On the nonzero row space the identity shift in (7a) gives
\[
 \lambda_{\max}(D,G)\ge0
 \quad\Longrightarrow\quad
 \lambda_{\max}(D',G)\ge\frac{L}{2t}.                 \tag{7b}
\]
The generalized maximum is attained in this finite-dimensional quotient. In the acquired frame (8), (7b) implies an ordinary positive eigenvalue of \(D'_f\) at least \(L/(8t)\). Thus the finite-precision test below can use the known gap \(\gamma=L/(2t)\) and be capped in advance, without receiving a separate margin. It need not decide whether the original maximum is exactly zero: it computes \(D'\), certifies a positive direction and descends with that score. Under the premise in (7b), this cap succeeds; outside that premise it may succeed or remain inconclusive. Merely knowing that an arbitrary \(D',G\) has some positive eigenvalue does not supply the gap in (7b). The residual threshold \(\lambda_*=1\) likewise receives no automatic margin from this argument.

## A peaked common-weight source and its acquired frame

Let \(z=(a,h)\), and supply a real rational polynomial \(q_{\rm en}(z)\) of numerical degree \(d_{\rm en}\), quasiconvex on the real rectangle. Set \(W(z)=\exp[-q_{\rm en}(z)]\). Quasiconvexity may be supplied as a valid premise or checked by the fixed-dimensional test in the cited energy source; it is preserved under every convex restriction and affine lattice substitution used here. The source finds the exact rational minimum of \(q_{\rm en}\) on the nonzero lattice support of any written complex-rational polynomial mark \(p\), or proves that support empty. Its cap test also exhibits a minimizing site. At that minimum \(\mu_p\), it acquires
\[
       A_p=\sum_z p(z)\exp[-(q_{\rm en}(z)-\mu_p)]
\]
to absolute error \(2^{-b_{\rm out}}\) in polynomial bit work, charging \(b_{\rm out}\), both numerical degrees, coefficients, polygon and lattice data. This signed, support-dependent normalization is the needed contract; no unnormalized exponentially large or tiny output is expanded.

Apply the existing greedy evaluation-row frame construction with an exact energy minimum in place of its approximate maximum-weight hull vertex. If the earlier pivot rows span \(V_i\), take a rational basis \(c_l\) of their right nullspace and use the real polynomial mark \(p_i(z)=\sum_l|v(z)c_l|^2\). Its nonzero sites are exactly those outside \(V_i\). If any exist, select a minimizing site \(z_i\), put \(\mu_i=q_{\rm en}(z_i)\), \(W_i=e^{-\mu_i}\), and append its independent row. Stop when the support is empty. At most the written bank size many selections occur. The original evaluation rows have polynomial bit heights, so exact nullspaces and cardinal-polynomial coefficients do also; one can compute each from the original rows and their minors.

For the resulting rank \(r_0\), write \(v(z)=\ell(z)B_{\rm piv}\) on all admitted sites, with \(\ell(z_i)\) the \(i\)-th unit row. If \(\ell_i(z)\ne0\), then \(v(z)\) was outside the span before pivot \(i\); consequently \(q_{\rm en}(z)\ge\mu_i\). Choose compact dyadic scales \(s_i=2^{e_i}\) with
\[
       \tfrac12\le s_i/e^{-\mu_i/2}\le2,\qquad f_i=\ell_i/s_i.
\]
The integers \(e_i\) are stored in signed binary. Pivot contributions give \(G_f\succeq I/4\). For the cross mark \(p_{ij}=\overline{\ell_i}\ell_j\), its minimum energy, when the support is nonempty, satisfies
\[
 \mu_{ij}\ge\max(\mu_i,\mu_j),\qquad
 \frac{e^{-\mu_{ij}}}{s_i s_j}\le
       4e^{-\mu_{ij}+(\mu_i+\mu_j)/2}\le4.             \tag{8a}
\]
Thus the \(ij\) entry is the fine signed moment \(A_{p_{ij}}\) multiplied by a positive compact scalar at most four. The same inequality holds on any subsequently clipped polygon or affine coset, using the original \(B_{\rm piv},s_i\) and the new support minimum. No clipped pivot frame is needed. If the mark is \(r^2p_{ij}\), its support is a subset of that of \(p_{ij}\), so (8a) still holds; its numerical degree and logarithmic size increase by four and at most \(4L\).

A bounding box and the rational cardinal coefficients give \(|A_p|\le |S|\max_S|p|\le2^{A_p^{\rm bd}}\), with computable polynomial-size \(A_p^{\rm bd}\). Approximate the multiplier in (8a) to absolute accuracy paying this bound. Compute its logarithm \(-\mu_p-(e_i+e_j)\log2\) with guard bits for the written lengths of the exact rational \(\mu_p\) and signed binary \(e_i,e_j\). If the multiplier is certified negligible, return zero for that entry contribution; otherwise evaluate its exponential on the retained logarithmic range. This costs polynomially many bits in the input and requested accuracy, rather than time proportional to \(|\mu_p|\) or \(|e_i|\). Since every normalized summand is at most \(4|\ell_i\ell_j|\), the global norm bound in (8) also follows. Entrywise errors smaller than \(2^{-b_{\rm out}}/(16r_0)\), followed by symmetrization, give a spectral relative approximation to the global Gram because \(G_f\succeq I/4\). For clipped Grams the guarantee is additive in this fixed frame.

This proves the exact common-frame contract required below for \(G,R\), every small-prime coset and every MSB prefix. All calls remain in at most two integer coordinates; affine substitutions preserve quasiconvexity and charge their coefficient heights. Neither a new Gram receiver nor an optimization over unknown energy parameters is being assumed. In particular
\[
 q_{\rm en}(a,h)=T\big[(a-a_0)^2+(h-h_0)^2\big],\qquad T>0,
\]
with supplied rational center and a binary-written positive rational \(T\), is an eligible peaked Gaussian energy. Its fixed degree and coefficient bit lengths are charged, including the heights of the center and \(T\). The present construction acquires its bank and signed certificate even for very sharp peaks. It does not acquire a useful center, prove that a supplied center has positive score, or optimize over all centers at no cost.

## Common-frame accuracy and deterministic prefix recovery

Acquire one global pivot frame for \(W,v\) on the original rectangle, as in the cited fine affine-power Gram theorem or the energy construction above. In the resulting coordinates \(f\),
\[
                  G_f\succeq I/4,\qquad \|G_f\|\le2^{A_0},    \tag{8}
\]
where \(A_0\) is a computable polynomial-size integer in the source input \(I\). Rational cardinal-polynomial coefficients and compact dyadic scales describe the frame. At every pairwise support intersection the normalized weight has the established constant bound. The affine-power support-hull argument, or the energy source at its support minimum in (8a), therefore supplies absolute normalized entries on each coset (6) and each later rectangular prefix in this same frame. Do not replace it by separately normalized coset Grams. A clipped Gram can have new small eigenvalues; no clipped-relative assertion is required. For the residual test, the pointwise bound also gives \(0\preceq R_f\preceq2^{4L}G_f\).

Put \(Q=\sum_\ell(\ell-1)\). To assemble (5), (7a), or one of their prefix restrictions with operator error at most \(\zeta\), it suffices to request each root or coset entry to absolute error \(\zeta/[16r_0(Q+1)]\) in this frame, where \(r_0\) is the nonzero bank rank. Sum all the coset entries, apply the written coefficients, and symmetrize. This costs at most \(Q+1\) times the actual fixed-frame entry invoice, with \(O(\log(Q+1)+\log(r_0+1))\) additional bits. For (3), the mark \(r^2\) adds four to the ordinary mark degree and at most \(4L\) to its logarithmic size bound. Its nonzero support is a subset of the corresponding cross-entry support. Thus either the affine-power support hull remains within that hull, or the energy support minimum can only increase; the same global scales remain valid in both cases. No numerical binary-power denominator is expanded.

The bounded normalized matrices and (8) permit finite-precision Hermitian generalized-eigenvalue calculations. If \(D\), or \(G-R\), has a generalized positive gap at least a specified \(\gamma>0\), polynomially many guard bits in \(I\) and \(\log(1/\gamma)\) suffice to find a rational vector \(q\), of polynomial bit height and \(\|q\|_2\le2\), together with a certified bound
\[
                  q^*D_fq\ge\rho>0.                         \tag{9}
\]
For example a generalized gap \(\gamma\) implies an ordinary positive eigenvalue at least \(\gamma/4\) by (8); an accurate eigenvector and a final direct quadratic-form interval check suffice. The lower bound \(\rho\) can have \(\log(1/\rho)=\operatorname{poly}(I)+O(\log(1/\gamma))\). Computing the quotient (4) to a specified slack uses the same lower eigenvalue bound and the known matrix norm bounds. An undecided zero-gap case may be left inconclusive at the precision cap.

For the automatic-margin variant, replace \(D\) by \(D'\) in (9) and the following descent, and use the known gap in (7b). In the residual variant replace \(D\) by \(G-R\). Keep this one vector and frame throughout descent. The score of any prefix rectangle \(J\) is
\[
 S_J=q^*D_f(J)q=\sum_{(a,h)\in J}\sigma(a,h)W(a,h)|f(a,h)q|^2,
                                                                    \tag{10}
\]
where \(\sigma\) is the agreement score from (5) or (7a), or \(1-r^2\) for (3). Child scores add exactly to their parent's score. Resolve the binary digits of \(a,h\) by MSB-first interval bisection, for at most \(2L\) stages. At each stage approximate the two child scores to absolute error
\(\epsilon=\rho2^{-2L}/16\), and take the larger approximation. Its actual score is at least half the parent's minus \(2\epsilon\). After \(d\le2L\) steps it is at least \(2^{-d}\rho-4\epsilon>0\). This uses only \(O(L)\) prefix queries, each at \(\operatorname{poly}(I)+O(L+\log(1/\rho)+\log(Q+1))\) bits. At the final site the score cannot be positive unless \(ah=N\) is a proper pair. Verify the product and properness by integer arithmetic and return the divisor.

Thus the small-prime test has a fully charged deterministic positive-certificate receiver. Its work includes the numerical prime panel, the \(Q\) residue charts, the written bank, all source certificates and their actual per-chart cost, and the positive-margin precision. It does not use rejection with an unpriced acceptance probability or a true-product counting oracle.

## Eliminating polynomial numerator parameters

A useful finite reduction applies to a written parameterized family
\[
 W_\theta(z)=W_0(z)\sum_{l=1}^{s}|P_l(\theta,z)|^2,
 \qquad P_l(\theta,z)=\sum_{\alpha\in A_l}\theta^\alpha P_{l\alpha}(z),
                                                                    \tag{11}
\]
where every \(P_{l\alpha}\) is a written ordinary polynomial and \(W_0\) has the paid common-weight source. The candidate reading is \(v(z)c\), with the proper mask in (2). Replace nonlinear parameter fitting by the single explicit polynomial bank
\[
                         \{P_{l\alpha}(z)v_j(z)\}_{l,\alpha,j}.\tag{12}
\]
If some unknown \(\theta,c\) makes the signed root score positive, its value is the sum over \(l\) of the signed scores of \(P_l(\theta,z)v(z)c\). At least one summand is positive, and that amplitude lies in (12). The acquired matrix test therefore finds a positive direction in the enlarged bank, with its actual positive-margin precision charged as above. The selected direction need not correspond to a parameter \(\theta\) in the original family: it still produces a verified factor, which is the required output.

Charge the full expanded bank and its numerical ordinary degrees and coefficient heights. There is no dependence on the height of the unknown successful parameter, because it is not recovered or evaluated. Ordinary polynomial numerator parameterizations are a special case. This closure does not absorb slope selection, parameters inside a reciprocal denominator, binary-degree expansion, or arbitrary mixtures of common weights into a free linear space. It is a consequence of the existing coherent Gram receiver, not an assertion that every useful analytic parameter family has an affordable polynomial expansion.

## The precise remaining all-input theorem

For every required odd composite \(N\), construct from the full input an eligible common \(W_N\), a written properly masked polynomial bank \(v_N\) of nonzero rank, and a numerical prime panel of size \(t_N>2L\), such that
\[
 \lambda_{\max}\!\left(C_N-\frac{2L}{t_N}G_N,\ G_N\right)
                              \ge0.                         \tag{13}
\]
The desired construction, every source and chart, all numerical degrees and bank sizes, and the panel cost must together fit \(\exp(O(Q_N))\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). There is no separate unknown positive-margin premise in (13): apply the shifted score (7a), whose gap is at least \(L/(2t_N)\). The required precision is therefore polynomial in the written source input and \(\log(t_N/L)\), and is charged in the same total bound. A randomized construction also needs its per-input success probability and all failed trials charged. With this theorem, the known-gap test, positive-prefix descent and recursive verified splitting give the intended complete factoring bound.

Equation (13) concerns matrices that the present suppliers actually acquire. It is a condition on computably acquired matrices with a fully specified receiver, but its all-input existence and affordable construction have not been established. The capped shifted test is guaranteed to produce a certified positive direction under (13); for arbitrary banks it may remain inconclusive. The general precision statements for an arbitrary positive direction of \(D\), \(D'\), or \(G-R\) still charge its actual margin. No parameter averaging, denominator optimization, or new target run is used.
