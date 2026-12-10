# Partial zeta residues and the native theta summation scale

The supplied native units do not turn a single ideal-lattice theta integral into the class-number scalar. Its residue is already fixed by their regulator. A full Dirichlet-coefficient theta formula has a different input: the ideal counts of the entire field. This note gives the exact distinction, the scale in the displayed coefficient sums, and a native discriminant divisibility statement. It does not rule out a compressed arithmetic evaluator of those sums, and it does not acquire the missing scalar.

## 1. The scalar and its precision

Let \(K\) have degree \(d\), signature \((r_1,r_2)\), absolute maximal discriminant \(D\), class number \(h_K\), and \(w\) roots of unity. Let \(E_0\subset O_K^\times\) contain all roots of unity and have full rank, regulator \(R_0\), and index \(I\). Put
\[
 c_\infty=\frac{2^{r_1}(2\pi)^{r_2}}w,\qquad
 \kappa=\operatorname{Res}_{s=1}\zeta_K(s),\qquad
 q=\frac{\sqrt D\,\kappa}{c_\infty R_0}=\frac{h_K}{I}.             \tag{1}
\]
The [scalar-to-annihilator source](regulator-bounds-and-class-number-annihilators-from-scalar-intervals.md) prices the conversion of a certified width-one interval for \(q\). It does not price its acquisition. If the other factors in (1) are held exact, an absolute error at most
\[
                     \frac{c_\infty R_0}{4\sqrt D}              \tag{2}
\]
in \(\kappa\) contributes at most \(1/4\) to the error in \(q\). With interval arithmetic one allocates the remaining error to the elementary factors and the known-unit determinant. A sufficient small relative residue error is \(O(1/q)\), not a fixed relative constant. Using the known equation-order discriminant in place of \(D\) gives the alternative scalar \(j h_K/I\) and the analogous tolerance, where \(j=[O_K:O]\).

Thus polynomially many accuracy bits are enough to *describe* a sufficient tolerance. They do not by themselves give an algorithm polynomial in that number of bits.

## 2. One ideal lattice gives one partial zeta function

For a nonzero fractional \(O_K\)-ideal \(\mathfrak a\), define, initially for \(\Re s>1\),
\[
 Z_{\mathfrak a,E_0}(s)=N(\mathfrak a)^s
       \sum_{\alpha\in(\mathfrak a\setminus\{0\})/E_0}
                              |N_{K/\mathbb Q}\alpha|^{-s}.     \tag{3}
\]
Each orbit under the full unit group splits into exactly \(I\) orbits under \(E_0\): the action on a nonzero element is free. The ideal \((\alpha)\mathfrak a^{-1}\) is integral and belongs to the wide class \([\mathfrak a^{-1}]\). Conversely every integral ideal in that class arises this way, with a unique full-unit orbit. Hence
\[
 Z_{\mathfrak a,E_0}(s)
      =I\,\zeta_K(s,[\mathfrak a^{-1}]).                         \tag{4}
\]
[Yamamoto, Definition 2.4.1, Remark 2.4.2 and Proposition 2.4.3, printed pages 146–147](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/53D503FEB88D2DFB70B05BAF5E722492/S0027763000009521a.pdf/heckes-integral-formula-for-relative-quadratic-extensions-of-algebraic-number-fields.pdf#page=8), identify this partial zeta function and its unit-quotient theta integral. The residue formula in the proof of Theorem 2.5.1, printed page 149, is independent of the ideal class. Consequently
\[
 \operatorname{Res}_{s=1}Z_{\mathfrak a,E_0}(s)
   =I\frac{c_\infty R_K}{\sqrt D}
   =\frac{c_\infty R_0}{\sqrt D}.                               \tag{5}
\]
In particular the unknown \(h_K\) cancels.

This is an exact statement about the proposed source. Even an arbitrarily fast evaluation of the residue of (3) supplies the right-hand side of (5), rather than (1). Summing (4) over every ideal class would restore the full zeta function, but that class sum is an additional operation. Averaging the residues over a normalized class distribution does not restore the omitted number of classes.

Multiplication by a unit acts on Minkowski space with absolute real determinant one. It changes the shape of a Gaussian and the unit fundamental region, while retaining this ideal-class label. Poisson summation replaces a lattice by its dual; it does not replace the displayed one-class sum by an all-class sum. The same scope applies to the native quadratic extension of its odd-degree totally real subfield: Yamamoto's relative formula, Theorem 1.0.1, is explicitly for one wide class.

## 3. The full coefficient formula and the numerical cutoff it uses

Write
\[
 \zeta_K(s)=\sum_{n\ge1}a_n n^{-s},\qquad
 a_n=\#\{\mathfrak b\subset O_K:N\mathfrak b=n\}.
\]
Set
\[
 A=\frac{\sqrt D}{\pi^{d/2}},\quad
 \gamma(s)=\Gamma(s/2)^{r_1+r_2}\Gamma((s+1)/2)^{r_2},\quad
 \Lambda(s)=A^s\gamma(s)\zeta_K(s).
\]
If \(\phi\) is the inverse Mellin transform of \(\gamma\), then
\[
                      \Theta(t)=\sum_{n\ge1}a_n\phi(nt/A).       \tag{6}
\]
This is [Dokchitser, Example 2.4 and equations (3)–(5), printed pages 3–4](https://wstein.org/Tables/dokchitser_computel/Dokchitser-Computing_special_values_of_motivic_L-functions.pdf#page=3). Put \(r=\operatorname{Res}_{s=1}\Lambda(s)>0\). The other residue is \(-r\). Shifting the Mellin contour and using \(\Lambda(s)=\Lambda(1-s)\) gives
\[
 \Theta(1/t)=t\Theta(t)+r(t-1),\qquad
 r=\frac{\Theta(1/t)-t\Theta(t)}{t-1}\quad(t\ne1).                \tag{7}
\]
The sign in (7) follows from these stated residues. It also agrees with the ordinary Jacobi theta transformation; no residue-sign convention from the example in the cited preprint is needed.

Equation (7) is a genuine algebraic way to recover an unknown residue if the two sums are acquired. It does not remove their input. For a common kernel-argument truncation threshold \(\tau>0\), literal evaluation of (6) and its dual uses coefficient positions through
\[
                \left\lceil A\tau/t\right\rceil
          \quad\hbox{and}\quad
                \left\lceil A\tau t\right\rceil.                \tag{8}
\]
Their maximum is at least \(A\tau\), with the balanced scale at \(t=1\). The residue formula itself needs \(t\ne1\); a fixed choice such as \(t=2\) changes the larger scale only by a constant.

This is the invoice for these explicitly truncated coefficient sums. It is not a proof that every valid tail certificate needs a common \(\tau\), nor a lower bound for algorithms that sum a long coefficient block without listing it. Computing only nonzero coefficients would also require a priced procedure for finding and aggregating them.

An asymptotic expansion of the kernel is not a certified truncation. Dokchitser's Section 6 and Remark 6.3, printed pages 14–15, explicitly require roundoff control and analytic tail estimates for a rigorous implementation, and point to Tollis's Dedekind-specific exponential estimates. Such estimates choose the threshold and its precision dependence; the factor \(A\) in the argument \(nt/A\) remains present. No target-cost coefficient aggregation follows from this analytic identity alone.

## 4. A native discriminant divisor

Take an acquired field from the [native absolute-unit source](all-absolute-unit-residues-at-a-ramified-nonmonic-parameter.md):
\[
 \Phi(y)=1+N(y+k)\prod_{i=1}^{h-1}(y-b_i^2),\quad
 b_i=2i-1,\quad d=2h,
\]
and
\[
 \mu(U)=(U-1)^d
        \Phi\!\left(\frac{(U+1)^2}{(U-1)^2}\right).
\]
The source guarantees that \(\mu\) is monic and irreducible. Assume in this paragraph that \(N\) is squarefree and every prime \(p\mid N\) exceeds \(d\). Substitution gives
\[
 \mu(1+T)=T^d+N B_k(T),\qquad B_k(T)\in\mathbb Z[T],
                         \qquad B_k(0)=2^d.                    \tag{9}
\]
Every such \(p\) makes (9) Eisenstein. Thus \(K\otimes\mathbb Q_p\) is one totally ramified degree-\(d\) field, with uniformizer \(T=U-1\) and integer ring \(\mathbb Z_p[T]\). Normalize its valuation by \(v(T)=1\), so \(v(p)=d\). Since \(p>d\),
\[
 v\bigl(dT^{d-1}\bigr)=d-1,\qquad
 v\bigl(NB_k'(T)\bigr)\ge d.
\]
The monogenic different is generated by the derivative; hence its valuation is \(d-1\), and the residue degree is one. Therefore
\[
               v_p(D)=d-1,\qquad N^{d-1}\mid D.                 \tag{10}
\]
This is a maximal-field discriminant statement, not merely an equation-discriminant estimate.

It follows that the scale in (8) satisfies
\[
 A\ge N^{(d-1)/2}\pi^{-d/2},\qquad
 \log A\ge\tfrac{d-1}{2}\log N-\tfrac d2\log\pi.                 \tag{11}
\]
For native \(d\asymp(L/\log L)^{1/4}\), \(L=\log(2N)\), this scale is far larger than \(\exp(O(Q))\), \(Q=L^{1/4}(\log L)^{3/4}\). The supplied unit regulator instead has \(\log R_0=O(d\log s_f)\), with held field data \(s_f=L^{O(1)}\). In the residue normalization (1), (2) consequently asks for \(O(\log D+d\log s_f)\) accuracy bits, while (8) still contains a numerical discriminant scale. Large numerical cutoff and polynomial written precision are different quantities.

## 5. A positive-tail check for literal separate truncation

The following gives a lower bound for a specific implementation of (7): choose \(t=2\), truncate each positive sum separately, and bound each discarded tail in absolute value, without evaluating a tail correction or subtracting an arithmetic subseries. It does not apply to every way of evaluating their difference.

The inverse Mellin transform of \(\Gamma((s+\lambda)/2)\), for \(\lambda\in\{0,1\}\), is
\[
                         f_\lambda(x)=2x^\lambda e^{-x^2}.
\]
Thus \(\phi\) is the multiplicative convolution of \(d\) positive functions of this form. For \(1\le x\le2\), restrict the first \(d-1\) convolution variables to \(0\le\log y_j\le1/d\). Their product lies in \([1,e]\); the final variable \(x/\prod y_j\) lies in \([e^{-1},2]\). The first power factors are at least one, the last at least \(e^{-1}\), and the sum of Gaussian exponents is at most \(e(d-1)+4\). The logarithmic integration box has volume \(d^{-(d-1)}\). For \(d\ge2\) this proves
\[
 \phi(x)\ge 2^d e^{-e(d-1)-5}d^{-(d-1)}
             \ge (2e^{-5})^d d^{-(d-1)}
                       \quad(1\le x\le2).                     \tag{12}
\]

Every rational principal ideal \(mO_K\) has norm \(m^d\), so \(a_{m^d}\ge1\). If \(A^{1/d}\log2/d\ge2\), the interval \([(2A)^{1/d},(4A)^{1/d}]\) contains at least \((\log2)A^{1/d}/(2d)\) integers. For a coefficient cutoff \(Y\le A\), all their terms are omitted from \(\Theta(1/2)\), and their kernel arguments lie in \([1,2]\). Consequently the actual discarded positive tail satisfies
\[
 \sum_{n>Y}a_n\phi(n/(2A))
 \ge \frac{\log2}{2}\,A^{1/d}(2e^{-5})^d d^{-d}
       =A^{1/d}\exp(-O(d\log d)).                              \tag{13}
\]
Only the indicated explicitly known ideals are used in this lower bound.

The completed-residue normalization gives
\[
             \frac rq=
       \frac{2^{r_1+r_2}\pi^{r_2/2}}w\,R_0.                    \tag{14}
\]
An absolute-tail certificate for the separately truncated expression
\(\Theta(1/2)-2\Theta(2)\) therefore needs total error \(O(R_0e^{O(d)})\) to give a width-one interval for \(q\). Under the native assumptions of Section 4, (11) and (13) instead give an omitted mass at least
\[
 N^{(d-1)/(2d)}\exp(-O(d\log d)).
 \]
Its logarithm is \((1/2-o(1))L\), whereas
\(\log(R_0e^{O(d)})=O(d\log s_f)=O(Q)\).
Thus, for sufficiently large native inputs, the specified separate absolute-tail implementation cannot stop at \(Y\le A\). This strengthens the scale calculation for that implementation alone.

There is a concrete reason not to extend (13) to compressed evaluation. The rational-ideal subseries used in its proof is exactly \(\zeta(ds)\). It is regular at \(s=1\) when \(d>1\), and can be separated arithmetically from the full Dirichlet series. The lower-bound contribution in (13) disappears if that subseries is first subtracted. This note does not price the remaining theta evaluation after that subtraction, and it proves no corresponding lower bound for the remainder, cancellation between sums, or an evaluated tail correction.

## 6. What remains to be acquired

The first calculation excludes a specific substitution: a supplied ideal-lattice residue cannot be relabeled as the full residue in (1). The second records the input and scale of the displayed full-coefficient evaluator. The third shows that the native squarefree family does not have a small maximal discriminant that would automatically make that evaluator inexpensive.

A different contractor might aggregate the finite class contribution, a long coefficient sum, or another exact representation without paying the literal cutoff. No such contractor is supplied here. The certified width-one scalar, and therefore the all-input quarter-cost annihilator acquisition through this route, remain open.
