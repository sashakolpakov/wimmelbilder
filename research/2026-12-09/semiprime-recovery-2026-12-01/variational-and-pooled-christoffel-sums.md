# Variational certificates and pooled-prefix Christoffel sums

Two operations on regularized residue moments are acquired by the existing Fourier sources: a finite variational optimization with a computable error certificate, and inversion after pooling into shallow operand prefixes. Neither operation interchanges a sum with a local inverse. The regularized Christoffel formula and its endpoint-mass application belong to the companion's [regularized moment note](../endpoint-mass-from-regularized-residue-moments.md); this note supplies only the two joint operations below.

Let \(M=3^m\), \(m\ge1\), and \((N,M)=1\). For each unit \(a\bmod M\), let \(G_a\) be an \(r\times r\) positive semidefinite moment matrix whose entries are supplied compact profiles under the [full-residue polynomial source](polynomial-operations-on-full-residue-profiles.md). In particular ordinary moment Hankel matrices are allowed. Their number, numerical moment orders and the complete compact-source invoices are charged. Put
\[
 v=(1,\ldots,1)^T,\qquad A_a=G_a+\lambda I,\qquad
 0<\lambda\le1,\qquad
 W_a=(v^*A_a^{-1}v)^{-1}.
 \tag{1}
\]
The positive rational \(\lambda\) is written in binary. Acquire a rational bound \(U\ge1\) with \(A_a\preceq U I\) for every class, for example from the supplied entry suprema and physical site-count bounds. Its logarithm, not its numerical magnitude, enters precision. Write \(Z=\sum_{a\in U(M)}W_a\). The elementary constrained minimum gives
\[
 W_a=\min_{v^*c=1}c^*A_ac,\qquad
 \frac{\varphi(M)\lambda}{r}\le Z\le\frac{\varphi(M)U}{r}.
 \tag{2}
\]
The case \(r=1\) is already a linear profile sum. Below assume \(r\ge2\). All approximations have certified absolute errors; no exact rank decision is required.

## A finite Fourier variational problem

Let \(B\) have columns \(e_j-e_0\), \(1\le j<r\), and set
\[
 \Pi=I-vv^*/r,\qquad
 \chi_{uv}(a)=e_M(ua+Nv/a).
\]
Then \(v^*B=0\), \(B^*B=I+\mathbf1\mathbf1^T\succeq I\), and every field
\[
 c_\xi(a)=e_0+B\sum_{|u|,|v|\le D}\xi_{uv}\chi_{uv}(a)
 \tag{3}
\]
is exactly feasible in (2). Here the coefficients \(\xi_{uv}\) lie in \(\mathbb C^{r-1}\). Choose a numerical \(D\ge1\) with
\[
             D^2\le\sqrt M/256;
 \tag{4}
\]
the constant field \(D=0\) is also allowed. There are \(T=(2D+1)^2\) characters and \((r-1)T\) scalar unknowns.

Minimize the single quadratic objective
\[
 {\cal E}(\xi)=\sum_a c_\xi(a)^*A_ac_\xi(a)
             =e+2\operatorname{Re}(\xi^*h)+\xi^*{\cal H}\xi .
 \tag{5}
\]
Every entry of \({\cal H}\), \(h\) and \(e\) is a linear combination of moment-profile sums times written characters. Substituting their common Laurent approximations and adding the character exponents contracts these entries by complete ternary Kloosterman sums. The Fourier radius is at most the input cutoff plus \(2D\). This is the same finite arithmetic as the polynomial source, not enumeration of residues.

The character Gram estimate proved in that source gives \(\sum_a|\sum \alpha_{uv}\chi_{uv}(a)|^2\ge(M/3)\|\alpha\|_2^2\) under (4). Consequently
\[
                 {\cal H}\succeq(\lambda M/3)I .
 \tag{6}
\]
For \(D=0\), use the exact character norm \(\varphi(M)=2M/3\). Each component of \(h\) has absolute value at most \(\sqrt2 MU\), so the minimizer satisfies, with a deliberately loose rational bound,
\[
                    \|\xi_*\|_2\le 8UrT/\lambda .
 \tag{7}
\]
Thus a finite rational linear solve acquires a dyadic \(\widehat\xi\) whose objective is within any prescribed \(\tau>0\) of the minimum, at polynomial bit cost in the dimension, the source invoices and written rational data, \(\log U,m,\log(1/\lambda)\) and \(\log^+(1/\tau)\). For explicit guards, replace \(\tau\) by \(\min(\tau,1)\), which only strengthens the requested guarantee, and let \(L_\xi=8UrT/\lambda\). Acquire the matrix and vector finely enough that the matrix error is at most \(\lambda M/12\), and that their quadratic-form errors on \(\|\xi\|\le2L_\xi+1\) are at most \(\tau/16\). This needs only logarithms of \(L_\xi\) and \(1/\tau\). The approximate matrix is positive definite; exact rational elimination followed by sufficiently fine dyadic rounding gives the stated objective guarantee. Form (3) keeps feasibility exact after rounding.

## A paid a posteriori error certificate

For any acquired feasible field \(c\), not necessarily the optimizer, put
\[
 E=\sum_a c(a)^*A_ac(a),\qquad
 S=\sum_a\|\Pi A_ac(a)\|_2^2 .
 \tag{8}
\]
For the field (3), both sums are paid polynomial operations: \(E\) has degree one and \(S\) degree two in the moment profiles, with written Laurent marks. The coefficients of \(c\) are now supplied dyadics. Their heights and the Fourier radius \(2F_0+2D\) in the squared residual are charged. Source errors and cancellation require only the corresponding logarithmic norm guards.

The exact certificate is
\[
                         E-S/\lambda\le Z\le E .
 \tag{9}
\]
Indeed let \(c_*(a)\) be the true pointwise minimizer and \(d=c-c_*\in v^\perp\). On \(v^\perp\), let \(A^\perp=\Pi A_a\Pi|_{v^\perp}\succeq\lambda I\). The stationarity equation is \(\Pi A_ac_*=0\). Hence
\[
 c^*A_ac-W_a=d^*A_ad
  =(\Pi A_ac)^*(A^\perp)^{-1}(\Pi A_ac)
  \le\|\Pi A_ac\|_2^2/\lambda .
 \tag{10}
\]
This identity uses the pointwise inverse only in the proof; its upper bound is the acquired scalar \(S/\lambda\).

If \(|\widehat E-E|\le\eta\) and \(|\widehat S-S|\le\eta\), a rigorous output interval is
\[
 \left[
 \max\!\left\{\frac{\varphi(M)\lambda}{r},
 \widehat E-\eta-\frac{\max(0,\widehat S+\eta)}{\lambda}\right\},
 \widehat E+\eta\right].
 \tag{11}
\]
Taking \(\eta\) smaller than the requested absolute tolerance times \(\lambda/4\) pays the numerical uncertainty in this interval. There is no numerical \(1/\lambda\) iteration in this operation. The width \(S/\lambda\), however, is an actual certificate value: no affordable \(D\) making it small is asserted.

## Inverting the pooled shallow-prefix matrices

Let \(J=3^j\), \(1\le j\le\lceil m/2\rceil\). Each unit prefix \(b\bmod J\) contains \(n=M/J\) full unit classes. Define
\[
 K_b=\sum_{a\equiv b\ (J)}G_a,\qquad
 \overline A_b=K_b+n\lambda I,\qquad
 P_J=\sum_{b\in U(J)}(v^*\overline A_b^{-1}v)^{-1}.
 \tag{12}
\]
The [compact-prefix source](compact-vectors-of-operand-prefix-masses.md) approximates every entry of \(K_b\), jointly over all \(b\), by a common background plus \(O(F_0^2)\) exceptions. Union the at most \(O(r^2F_0^2)\) exceptional prefixes across entries. Outside this union there is just one represented matrix. In its numerical fallback branch the total number of prefixes is already polynomial in the charged cutoff. Hermitian symmetrization does not increase the joint entry error.

This gives an actual fine absolute source for \(P_J\): invert the finitely many represented positive definite matrices, and add the common background value with its exact multiplicity. The following perturbation bound prices the step without expanding a reciprocal into a polynomial. For any \(\Lambda I\preceq A\preceq V I\) and Hermitian error \(E_0\) of norm at most \(\Lambda/2\), the two feasible minimizers in (2) have squared norms at most \(2(V+\Lambda/2)/(\Lambda r)\). Therefore
\[
 |W(A+E_0)-W(A)|
       \le \frac{2(V+\Lambda/2)}{\Lambda r}\|E_0\| .
 \tag{13}
\]
Here take \(\Lambda=n\lambda\), \(V=nU\). If the total joint entry error is at most \(\delta\le n\lambda/2\), its sum over the matrices bounds the sum of their operator-norm errors. Equation (13) gives total value error at most \(3U\delta/(\lambda r)\). Request \(\delta\) accordingly. If there are no nonexceptional prefixes, omit the unused background matrix. Otherwise its closeness to an actual matrix proves its positive definiteness. The same argument applies to each exception.

Rational linear algebra evaluates each represented value to the remaining budget, dividing the background allowance by its known multiplicity. The bit cost is polynomial in \(r,F_0,b,m,\log U,\log(1/\lambda)\) and the actual compact-source invoices. The actual \(P_J\) is at least \(\varphi(M)\lambda/r\); request a total value error below one quarter of this bound, so the represented total is also positive. Consequently their normalized approximate prefix law is also acquired: use this known lower bound, clip any harmless final scalar rounding errors, and sample the exceptional masses or their uniform unit-prefix complement. Counting and indexing that complement takes polynomial work in the written exception list and \(\log J\). This is an approximate law with certified total variation error, not an exact-law claim. The single-prefix case \(J=1\) is one ordinary pooled matrix, with \(n=\varphi(M)\), and is handled directly.

## What pooling and the certificate do not replace

The exact inequalities are
\[
 Z\le P_{J'}\le P_J\qquad(J\mid J'\mid M).
 \tag{14}
\]
They follow because allowing a different feasible coefficient vector on each child can only decrease a constrained quadratic minimum. At \(J=M\), \(P_M=Z\), but the compact-prefix inversion operation above is supplied only up to its stated half-depth or its paid numerical fallback. It does not continue to all leaves for free.

Already in a basis with \(v=e_1\), writing \(A_a=\begin{pmatrix}\alpha_a&\beta_a\\\overline{\beta_a}&\gamma_a\end{pmatrix}\), the local sum is
\[
 \sum_a W_a=\sum_a\alpha_a-\sum_a|\beta_a|^2/\gamma_a,
\]
whereas one Schur complement of the summed matrix subtracts
\[
              |\sum_a\beta_a|^2/\sum_a\gamma_a .
\]
The difference is a nonnegative weighted variance. A small number of physical lifts in each residue does not make the direct sum of all residue matrices a small-rank matrix.

There is also a useful restriction on the Fourier certificate. Its nonnegative energy field \(E_a=c(a)^*A_ac(a)\) has a fine Laurent approximation of radius \(F_0+2D\). The origin-band density bound in the polynomial source therefore applies. If \(Z\) is bounded above and below by positive constants and \(W_a\) has a constant fraction of its mass on a subpower-size target set, a subpower-band field cannot satisfy \(\sum_a(E_a-W_a)=o(1)\) when \(M\asymp\sqrt N\). Otherwise \(E_a\) would itself have constant target fraction, contradicting that bound. The fine-source errors can be made \(o(1)\) with their stated guards. This is a limitation of this particular approximation certificate; it does not bound general signed aggregate algorithms.

Thus (9) and (12) are acquired joint operations with explicit precision and inventory. Neither supplies the remaining full-residue inverse trace on every input, nor an all-input factor-selection theorem.


## A hierarchy certificate without leaf enumeration

The pooled calculation also supplies a full-residue certificate. Fix a paid depth \(J\), choose the joint matrix accuracy \(\delta\le n\lambda/2\), and let \(\widehat A_b\) be the resulting rational positive definite matrices. Define exactly, using rational linear algebra,
\[
 c_b=\frac{\widehat A_b^{-1}v}{v^*\widehat A_b^{-1}v},\qquad
 c_J(a)=c_b\quad(a\equiv b\pmod J).
 \tag{15}
\]
These vectors satisfy \(v^*c_b=1\) exactly. They consist of a common background vector \(c_0\) and the written exceptional-prefix vectors. If the complement is empty, take \(c_0=v/r\). Equation (13) gives \(\|c_b\|^2\le3U/(\lambda r)\). Let \(c_b^{\mathrm{opt}}\) denote the true pooled minimizer; its squared norm is at most \(U/(\lambda r)\). Comparing the two objectives at their respective minimizers proves
\[
 0\le E_J-P_J\le\frac{4U\delta}{\lambda r},\qquad
 E_J=\sum_a c_J(a)^*A_ac_J(a).
 \tag{16}
\]
Here the sum of the matrix operator errors is at most the joint entry error \(\delta\). This is a perturbation bound for the actual energy of the exact field (15), not an assumption that approximated pooled values are exact.

Put \(T_a=A_a\Pi A_a\). For either \(Q_a=A_a\) or \(Q_a=T_a\), acquire the global matrix sum and its restrictions to the exceptional prefixes. If \(\mathcal E_J\) is that exception list, the identity
\[
 \sum_a c_J(a)^*Q_ac_J(a)
 =c_0^*\Big(\sum_aQ_a\Big)c_0
 +\sum_{b\in\mathcal E_J}
 \left[
 c_b^*\Big(\sum_{a\equiv b\ (J)}Q_a\Big)c_b
 -c_0^*\Big(\sum_{a\equiv b\ (J)}Q_a\Big)c_0
 \right]
 \tag{17}
\]
is exact. The two choices yield \(E_J\) and
\(S_J=\sum_a\|\Pi A_ac_J(a)\|^2\), respectively. Matrix entries of \(T_a\) are polynomial expressions of degree two in the original moment profiles. Thus the polynomial/subtree source prices every term in (17), with polynomial dependence on the written exception count, matrix dimension and cutoff. Cancellation among the corrections is handled by absolute precision; the coefficient norms in (15) add only logarithmic \(U/\lambda\) guards. No enumeration of the full residues inside a prefix occurs.

Consequently
\[
                         E_J-S_J/\lambda\le Z\le E_J
 \tag{18}
\]
has the certified rounded form (11). All \(O(m)\) supplied depths through half-depth can be checked, paying their actual lists and source accuracies. A measured small residual therefore certifies contraction to the full-residue target, independently of whether such contraction was promised.

There is a definite fine-source subcase. If the true pointwise minimizing field is constant on the chosen \(J\)-prefixes, then \(P_J=Z\). On \(v^\perp\), \((A_a^\perp)^2\preceq U A_a^\perp\), so always \(S_J\le U(E_J-Z)\). Equations (16) and (18), with sufficiently small \(\delta=O(\epsilon\lambda^2r/U^2)\), therefore acquire \(Z\) to absolute error \(\epsilon\) using only the displayed bit guards. A common minimizing vector is an example. The condition is not asserted on arbitrary inputs; the residual certificate does not need an exact-zero test.

Finally let \(J_{\max}\) be the deepest paid prefix. Every field assembled solely from vectors constant on prefixes at depths dividing \(J_{\max}\) is still constant on the \(J_{\max}\)-classes. The exact value \(P_{J_{\max}}\) already minimizes over all such feasible fields. Combining those coarse spaces or solving their optimization again cannot improve that exact variational value. Within-prefix variation or additional deeper acquisition is a different operation. This containment does not exclude other multilevel methods, and no bound on the number of their required refinement or iteration steps is inferred here.
