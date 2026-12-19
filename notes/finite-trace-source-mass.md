# Finite elliptic traces and the admission rate

This preserves a completed source audit, not an exponent improvement.
Let \(N=pq\), with distinct primes greater than 14, and fix four integer
nodes independently of the tags, with unit differences modulo \(N\).
Put \(L=\prod_i(X-a_i)\). Suppose a public construction produces a
monic irreducible degree-18 polynomial satisfying
\[
 f(a_i)=N^2,\qquad f\bmod s=L(X)(X^{14}+T_s(X)),\quad
 \deg T_s<4\quad(s=p,q).
\]
At each prime, the four independent unit-square tags give
\(((s-1)/2)^4\) equiprobable cubic coefficient vectors by invertible
affine interpolation. The two CRT components are independent. Integer
coefficient lifts, including \(C\), may be chosen adaptively.

For a fixed rational \(c\) that is a unit at both primes, let
\(E_c:Y^2=cL(X)\) have origin \((a_1,0)\). An admitted point
\(P=(\alpha,y)\in E_c(\mathbb Q(\alpha))\) has rational trace
\(S=\sum_{\sigma}\sigma P\). For any fixed finite set
\(\mathcal S\subset E_c(\mathbb Q)\),
\[
 \Pr(\text{some admitted output with }S\in\mathcal S)
       =O(|\mathcal S|/N). \tag{1}
\]
The constant is absolute for the fixed degrees. The event includes the
existence of any output under the stated residue prescription.

**Reduction.** Monicity makes every conjugate of \(\alpha\) integral
at primes above \(s\); \(y^2=cL(\alpha)\) makes \(y\) integral.
The quartic has good reduction, and addition on its smooth proper model
commutes with specialization. Away from the discriminant of
\(Q_T=X^{14}+T\), the eighteen abscissas remain distinct. Four points
reduce to the four branch points, namely \(E_c[2]\), whose sum is
zero. The remaining fourteen signed points must sum to \(\overline S\).
The tag conditions ensure \(Q_T(a_i)\ne0\).

**A nonzero polynomial condition.** Use \(u=1/(X-a_1)\), followed by
a fixed affine change to a Weierstrass abscissa. Its fourteen elementary
symmetric functions are affine numerators in the coefficients of \(T\)
divided by \(Q_T(a_1)\). The fourteenth summation polynomial detects
trace zero. For nonzero trace, append its fixed projective abscissa to
the fifteenth summation polynomial. Their individual degrees are 4096
and 8192, respectively, and they characterize signed elliptic sums.
[Diem, Propositions 2.1 and 3.2](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/59B877810708C90F6287972486A5BF0C/S0010437X10005075a.pdf/on-the-discrete-logarithm-problem-in-elliptic-curves.pdf#page=6)
Symmetric reduction uses ordinary degree at most the individual-degree
bound in the elementary functions. Clearing the common denominator
therefore gives a condition of degree at most 8192 in four parameters.

It is nonzero for every fixed target. Over algebraically closed constants
of characteristic \(s>14\), consider the generic divisor
\(Q_T(a_2)=0\). Exactly one simple root meets a node; all others avoid
all nodes. The root cover is unramified there. The square roots of
\(L(x_i)\) have tame inertia flipping exactly the one meeting root,
since its value has valuation one and every other value has valuation
zero. An identically fixed signed sum, compared with its image under
this flip, would force that moving point to have order two. Its
nonconstant abscissa makes this impossible.

The discriminant of \(Q_T\) has degree at most 26. Thus at most
\((8192+26)s^3\) coefficient vectors pass for one trace, including
singular fibers. Dividing by \(((s-1)/2)^4\), applying the necessary
condition at both primes, and summing once over the rational traces
proves (1). A reduction of a target to the identity uses the fourteenth
polynomial. No hypothesis about random global squareclasses is used.
[Detailed single-flip argument](constant-multiplier-exceptional-pencil.md)

**Scaled derivatives.** Write \(s_j=-L'(a_j)\). Prescribing
\(f'(a_j)=s_j/R_j\) retains independent interpolation coordinates,
now with \(Q_T(a_j)=-R_j^{-1}\). For a full-product twist, the
trace-dual readout gives
\[
 z_j^2=c\,s_j^2/R_j,\qquad (h_jz_j/s_j)^2=c\pmod N.
\]
One comparison suffices for \(c=1\); for a unit \(c\), two independent
tags give a root of 1 after multiplication and division by \(c\).
This legitimate change removes the old local node restriction, while
leaving (1) applicable. [Specialization](simultaneous-original-anchors.md)

For consecutive nodes \(0,96,192,288\), the two twists \(c=1,-3\)
are isomorphic to
\[
 Y^2=X^3+2X^2-3X,\qquad Y^2=X^3-6X^2-27X.
\]
Independent PARI/GP calls to `ellrank` returned rank bounds `[0,0]`
for both. Calls to `elltors` returned groups `[4,2]` of order 8 and
`[2,2]` of order 4. Inputs were `ellinit([0,2,0,-3,0])` and
`ellinit([0,-6,0,-27,0])`. Consequently (1) gives \(O(1/N)\) for
admission with either twist, even after testing every integer \(C\).
If a separate source certificate proves that these exhaust all allowed
twist classes, this bounds all its full-product admissions. Enumeration
of all coefficients is not a lower bound on successful tag draws.

**Fixed positive rank.** Fix the curve and a finite twist set once and
for all. If candidate coefficients have logarithmic height at most
\(B\ge1\), then \(h(\alpha)=O(B)\). The fixed birational coordinate
and the bounded difference between canonical and abscissa height give
\(\widehat h(P)=O(B+1)\). The quadratic height implies
\[
 \widehat h(S)\le18\sum_\sigma\widehat h(\sigma P)=O(B+1).
\]
A fixed rank-\(r\) Mordell--Weil lattice has
\(O_E((1+B)^{r/2})\) points in this height ball. Applying (1) to
these rational traces yields
\[
 \Pr(\text{any admitted output of coefficient height at most }B)
       =O_{E,c}((1+B)^{r/2}/N).
\]
[Mordell--Weil and the positive height form](https://math.mit.edu/~roed/courses/18.782/LectureNotes33.pdf#page=2)
For quasipolynomial \(B\) and fixed rank, this does not supply an
inverse-quasipolynomial rate. The constants depend on the fixed curves;
no uniform estimate for varying curves is asserted. These are ordinary
proofs, with no new Lean or smaller-\(\alpha\) claim.
