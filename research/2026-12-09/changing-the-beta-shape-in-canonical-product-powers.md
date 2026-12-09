# Changing the beta shape in canonical product powers

Fix integers \(E\ge1,\ 0\le F\le2E\). Use a supplied rational polygon intersected with the ordered integer cap \(2\le x\le y<N,\ xy\ge N\), and write \(z=(x,y)\), \(v=x\) or \(y\). For any binary integer \(A>E\) one can change the grade weights and integrate back to the same word law. For \(A\ge2E\) each rational-parameter query has a deterministic relative approximation scheme and an exact conditional word sampler. Increasing \(A\) makes the ideal word Gibbs update retain more dependence on the old word, in a precise quadratic-form sense.

## Summing all reweighted grades

Let \(r=1-x/y,\ \ell_t=tx+(1-t)y\) and \(c_j(a)=(a)_j/j!\), with \((a)_j\) the rising factorial. Multiply grade \(c_j(E)v^F y^{-2E}r^j\) by \(c_j(A)t^j/c_j(E)\). The binomial series at \(0\le t\le1\) sums all grades, including their interior modes, to

\[
 W_{A,t}(z)=v^F y^{-2E}(1-rt)^{-A}
            =v^F y^{A-2E}\ell_t^{-A}.
\]

The beta probability measure \(b_A=\mathrm{Beta}(E,A-E)\) has moment \(\int t^j\,db_A=(E)_j/(A)_j\). Integrating the positive grade expansion restores each original coefficient and gives \(\int W_{A,t}(z)\,db_A=v^F(xy)^{-E}\). In particular the joint law on \(z,t\), proportional to \(W_{A,t}(z)\,db_A(t)\) with counting measure on words, has the same normalization and the same word marginal \(\pi\) for every \(A\). Its latent marginal includes the factor \(\sum_z W_{A,t}(z)\). [Original beta integral and grade expansion](semiprime-recovery-2026-12-01/beta-mixture-of-convex-affine-queries.md)

For \(A\ge2E\), each upper level is specified by \(\ell_t\le c\,v^{F/A}y^{(A-2E)/A}\) for a positive constant \(c\). The right side is concave by the weighted geometric mean inequality, adding the constant argument one for the unused exponent \((2E-F)/A\). Therefore the convex-level evaluator gives a relative \(\varepsilon\) estimate of \(\sum_z W_{A,t}(z)\) in polynomial bit work in the domain encoding, \(\log N,\log A\), the rational \(t\) encoding, and \(1/\varepsilon\). The vertical sampler gives an exact conditional word in expected polynomial work on a nonempty domain. A feasibility test returns zero on an empty domain. These bounds accept binary exponents and scientific output scales. [Convex-level evaluator](convex-levels-of-products-with-binary-powers.md) · [Vertical sampler](exact-sampling-from-convex-lattice-levels.md)

## A common coupling compares the Gibbs updates

Suppose the word domain is nonempty. For \(A_2>A_1>E\), draw independent \(T_1\sim b_{A_1}\) and \(U\sim\mathrm{Beta}(A_1,A_2-A_1)\) and set \(T_2=T_1U\). Then \(T_2\sim b_{A_2}\), since multiplication of the moments gives \((E)_j/(A_2)_j\) and moments determine a probability law on \([0,1]\). On this base coupling times counting measure on words, give \((z,T_1,U)\) density proportional to \(W_{A_2,T_2}(z)\). This gives the prescribed \((z,T_2)\) law. Under the base expectation conditional on \(T_1=t\), integrating the binomial series in \(U\) multiplies its grade \(j\) by \((A_1)_j/(A_2)_j\). Hence the density integrated over \(U\) is exactly \(W_{A_1,t}(z)\), giving the prescribed \((z,T_1)\) law as well. Under the tilted law \(z\) and \(T_1\) are conditionally independent given \(T_2\), since the weight depends only on \(z,T_2\).

Write \(K_A\) for the word kernel of one ideal update, drawing \(t\) given the old word and then a fresh word given \(t\). This is a positive semidefinite self-adjoint operator on \(L^2(\pi)\). At stationarity old and new words are conditionally independent with the same law, so for every \(f\)

\[
 \langle f,K_A f\rangle_\pi=\mathbb E|\mathbb E[f(z)\mid T_A]|^2 .
\]

Conditional independence in the common coupling gives \(\mathbb E[f\mid T_1]=\mathbb E[\mathbb E[f\mid T_2]\mid T_1]\). Conditional expectation contracts the \(L^2\) norm. Consequently \(K_{A_1}\preceq K_{A_2}\), and the Dirichlet energy of every word observable is at least as large for \(A_1\). In particular \(A=2E\) maximizes all these energies and the spectral gap among \(A\ge2E\), allowing equality. This comparison concerns stationary quadratic forms of the continuous-latent kernels. The computational result above prices the word query at a supplied rational parameter.

## Smaller shapes

When \(E<A<2E,\ F=0,\ t>0\), the log weight is \(-(2E-A)\log y-A\log\ell_t\). Its Hessian is positive definite because \(y\) and \(\ell_t\) have independent gradients and both coefficients multiplying the negative logs are positive. At any interior point of a two-dimensional domain choose a nonzero tangent perpendicular to the log gradient. The point is a strict minimum along that tangent, so two sufficiently close neighboring points have larger weights than their midpoint. This rules out a general convex-upper-level guarantee for that unmarked reading. At \(t=0\) the reading reduces to \(v^F y^{-2E}\) and has convex upper levels.

There is a direct relative-sum algorithm in the smaller-shape range with a numerical cost for the distance to an endpoint power. Put \(s=\ell_t/y\), \(\beta=\min(A,2E-A)\). Use either

\[
 W_{A,t}=v^F y^{-2E}s^{-A}
 \quad\text{or}\quad
 W_{A,t}=v^F\ell_t^{-2E}s^{2E-A},
\]

choosing the exponent of magnitude \(\beta\). Each baseline has convex upper levels. Given rational bounds \(0<s_-\le s\le s_+\le1\) (the full range \([2/N,1]\) always suffices), partition by consecutive ratios \(1+\varepsilon/(16\beta)\) starting at \(s_-\), clipping the last endpoint. Use disjoint half-open bins with the maximum included. Each bin imposes rational affine comparisons on \(\ell_t,y\), and the multiplier varies by at most \(e^{\varepsilon/16}\) within it. Evaluating the baseline sum there to relative error \(\varepsilon/16\), multiplying by the multiplier at one endpoint and adding positive terms with guard bits gives relative error below \(\varepsilon\), for \(0<\varepsilon\le1/2\). A constant supplied range needs only one evaluation. There are \(O(1+\beta\log(s_+/s_-)/\varepsilon)\) bins; the rational endpoint bit lengths and total work are polynomial in this inventory, the written inputs and \(1/\varepsilon\). This procedure may carry a numerical power cost even though a single grade and every rational query at \(A\ge2E\) cost only polynomially in the binary power lengths. Efficient aggregation over the latent parameter for the full original sum remains a separate question.

## One shape query per ratio wedge

Put \(k=A-E>0\) and \(p=x/y\). On a wedge \(p_0\le p\le p_0 e^\delta\) with rational \(p_0>0,\ 0\le\delta\le1\), choose rational \(t\) by \(t/(1-t)=E/(kp_0)\). The ratio of the shape-query weight to the canonical word weight is

\[
 R(p)=\frac{W_{A,t}}{v^F(xy)^{-E}}=p^E(1-t+tp)^{-A}.
\]

Writing \(b(p)=tp/(1-t+tp)\), the first two derivatives of \(\log R\) in \(\log p\) are \(E-Ab(p)\) and \(-Ab(p)(1-b(p))\). At \(p_0\) the first vanishes and the curvature magnitude is \(Ek/A\). At \(p=p_0e^u\) its ratio to that magnitude is \(e^u/(1+b(p_0)(e^u-1))^2\le e^{|u|}\). Thus \(e^{-e\min(E,k)\delta^2/2}\le R(p)/R(p_0)\le1\). Dividing one shape sum on this affine wedge by \(R(p_0)\) estimates its canonical sum with relative error at most \(e\min(E,k)\delta^2/2\) before query and rounding errors.

For \(0<\varepsilon\le1/2\), start at \(2/N\) and use successive rational endpoints in ratio \(1+1/m\), with \(m=\lceil\sqrt{16\min(E,k)/\varepsilon}\rceil\), stopping at 1. Use disjoint bins and include 1 in the last. The number of shape queries is \(O(1+\sqrt{\min(E,k)/\varepsilon}\log N)\). Evaluating each to relative \(\varepsilon/8\), computing \(\log R(p_0)\) with guard bits for \(A\) and the written endpoints, and adding the positive scaled results with relative rounding budget \(\varepsilon/8\) gives relative error below \(\varepsilon\). Endpoint encodings and scale computations are polynomial in the bin inventory and input bit lengths. When \(k=1\) the query count is polynomial in the input length and \(1/\varepsilon\), but the smaller-shape conditional sums above can themselves have a numerical exponent cost. For \(k\) of order \(E\) or larger this construction uses a numerical square-root factor in \(E\) at fixed tolerance.

For \(k=1\) there is also a constant minorization of the ideal Gibbs kernel **restricted to a single dyadic band** \(p_0\le p\le2p_0\). Under the tilted joint law the conditional density of \(t\) given a word is
\[
 h_p(t)= E p^E t^{E-1}(1-t+tp)^{-(E+1)} .
\]
On \(1-t\in[p_0/(4E),p_0/(2E)]\), one has \(t^{E-1}\ge1/2\) and \(p\le1-t+tp\le p(1+1/(2E))\). Hence \(E/(4e p_0)\le h_p(t)\le E/p_0\). On this interval the conditional word law is at least \(\pi/(4e)\) by Bayes' rule, and from every word the probability of drawing in the interval is at least \(1/(16e)\). Therefore \(K_{E+1}(z,\cdot)\ge\pi(\cdot)/(64e^2)\) for the band-restricted word law. The comparison does not price the conditional word draw or combine separate bands.
