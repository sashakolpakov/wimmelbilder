# Two-reference fractional tilts of cyclic ideal depths

Let \(b\ge3\) be odd, and let \(I_0,I_1\) be supplied cyclic integral left ideals of norm \(b\) in the Hurwitz order. Write
\[
 D_i(I)=\operatorname N(I+I_i),\qquad
 D_{01}=\operatorname N(I_0+I_1)\mid b. \tag{1}
\]
The input includes the ideal bases; \(D_{01}\) is acquired or verified by HNF. For a written rational \(0<\delta<1\), put \(\theta=1-\delta\). We sample the actual cyclic ideal \(I\), with law proportional to
\[
                         (D_0(I)D_1(I))^\theta. \tag{2}
\]
Neither normalizer nor factorization of \(b\) is supplied. The [cyclic-coordinate source](semiprime-recovery-2026-12-01/cyclic-ideal-coordinates-and-prescribed-depths.md) provides the matrix coordinates, exact uniform draw at one prescribed depth, and CRT/HNF reconstruction. The [prime-selection source](exact-selection-of-prime-divisors-from-interval-occupancy-coins.md) supplies actual independent selected prime labels from interval occupancy coins. This note combines them using the geometry of two reference lines; it does not infer a joint marked law from its marginals.

For \(\delta\ne1/2\), define
\[
 \varepsilon=
 \begin{cases}\min(\delta,1-2\delta),&0<\delta<1/2,\\
                2\delta-1,&1/2<\delta<1.
 \end{cases} \tag{3}
\]
If \(S\ge2\) is the total written input length, the expected bit cost is
\[
       \exp\!\bigl(O(\varepsilon^{-2}\log(2/\varepsilon))\bigr)
                    \operatorname{poly}(S). \tag{4}
\]
The constants and polynomial are uniform in the written rational \(\delta\). In particular every fixed noncritical \(\delta\) has polynomial expected cost on all odd moduli, including prime powers. When \(\delta=1/2\) and \(D_{01}=1\), the same construction is polynomial with prime-activation exponent \(1/2\). The critical overlap component is treated precisely at the end.

## 1. Local counts and the common branch

Fix \(p^a\Vert b\), and put \(t=v_p(D_{01})\). Cyclic ideals are the points of \(\mathbf P^1(\mathbb Z/p^a)\). Relative to one reference, the number at depth \(d\) is
\[
 c_a(0)=p^a,\qquad c_a(d)=(p-1)p^{a-d-1}\ (0<d<a),\qquad c_a(a)=1. \tag{5}
\]
For two distinct references agreeing through depth \(t<a\), the complete joint table is as follows. Every displayed count is the number of actual local ideal points, before the factor \(p^{\theta(d_0+d_1)}\) is applied.

| Depth pair | Range | Count |
|---|---|---|
| \((d,d)\) | \(0\le d<t\) | \(c_a(d)\) |
| \((0,0)\) | \(t=0\) | \((p-1)p^{a-1}\) |
| \((t,t)\) | \(0<t<a\) | \((p-2)p^{a-t-1}\) |
| \((t+s,t)\), separately \((t,t+s)\) | \(1\le s\le a-t\) | \(c_{a-t}(s)\) for each arm |

If \(t=a\), the references are equal locally and only the pairs \((d,d)\), with counts (5), occur. Indeed, before the two reference paths separate, leaving their common residue ball gives equal depths. At the separating node, two of its children contain the references. There are \(p+1\) children at depth zero and \(p\) thereafter, accounting for the different central counts. Following either distinguished child gives the ordinary one-reference shells. This also proves the table for arbitrary prime powers, without selecting a local square root or factoring an additional integer.

Every named category has an exact polynomial-cost draw when \(p\) is known. A prescribed depth \(d<t\) relative to \(I_0\) automatically has depth \(d\) relative to \(I_1\). A prescribed depth \(t+s\) relative to one reference automatically has depth \(t\) relative to the other. For \((t,t)\), use a prescribed-depth draw relative to \(I_0\), then reject unless the other depth is \(t\). Its acceptance is \((p-1)/p\) at \(t=0\), and \((p-2)/(p-1)\ge1/2\) at \(0<t<a\). At \(t=a\) there is one point. Thus the \(O(a)\) categories and their physical ideals, rather than just their depth labels, are acquired.

## 2. A factor-free baseline on the unselected component

When \(\delta<1/2\), choose the baseline category \((t,t)\) at every prime, including the single point at \(t=a\). Globally, draw a uniform ideal at the written depth \(D_{01}\) relative to \(I_0\), and reject unless its depth relative to \(I_1\) is also \(D_{01}\). The preceding acceptance factors are all at least \((1-1/p)^2\). Therefore total acceptance is at least
\[
       \prod_{p\mid b}(1-1/p)^2\ge (1+\log_2 b)^{-2}. \tag{6}
\]
For \(\delta>1/2\), choose baseline \((0,0)\), meaning depths \(1,1\) as integers. Draw at depth \(1\) relative to \(I_0\), and reject unless the other depth is \(1\). At a prime with \(t>0\) the second test is automatic; at \(t=0\) its acceptance is \((p-1)/p\). Bound (6) still applies. This same baseline works at \(\delta=1/2,D_{01}=1\).

Both draws use only HNF and gcd operations. In particular no list of primes where the references agree is required. They are uniform on the product of the local baseline categories. On any divisor \(B\mid b\) comprising full prime-power components, the reference ideals reduce to \(I_i+B\mathcal O\), and their mutual depth is \(\gcd(D_{01},B)\). Hence the identical construction remains available after some selected prime powers have been removed.

## 3. Deviations have inverse-power prime envelopes

Let \(Z_p\) be the sum of all locally tilted counts and \(B_p\) the tilted count of the chosen baseline category. Set
\[
                   u_p=(Z_p-B_p)/B_p,\qquad
                   q_p=u_p/(1+u_p). \tag{7}
\]
For a supplied prime \(p\mid b\), its valuations in \(b,D_{01}\), every term of \(Z_p\), and the local draw conditional on a deviation are computable in polynomial bit cost. This evaluation is needed only at a verified prime label.

Here are uniform envelopes. First suppose \(\delta<1/2\), and put \(x=p^{-\delta}\), \(y=p^{-(1-2\delta)}\). At \(t=0\), each positive arm shell has relative weight \(x^s\), except its endpoint which has weight \(p x^{a}/(p-1)\). Thus \(u_p\le3x/(1-x)\). At \(0<t<a\), the common shell \(d=0\) has relative weight \(p y^t/(p-2)\le3y^t\); the other common shells have weights at most \(2y^{t-d}\). Each arm has weights at most \(2x^s\), or \(3x^{a-t}\) at its endpoint. Consequently
\[
       u_p\le \frac{3y}{1-y}+\frac{6x}{1-x}
            \le\frac{9z}{1-z},\qquad z=p^{-\varepsilon}. \tag{8}
\]
At \(t=a\), direct division by the full-depth weight gives \(u_p\le y/(1-y)\).

For \(\delta>1/2\), put \(x=p^{-\delta}\), \(y=p^{-(2\delta-1)}\), so \(x\le y\). If \(t>0\), divide by the zero-depth count \(p^a\). A common positive shell contributes at most \(y^d\), and each arm contributes at most \(y^t x^s\). This gives \(u_p\le3y/(1-y)\); at \(t=a\) the same bound includes the endpoint. When \(t=0\), use the preceding \(3x/(1-x)\) bound. In every noncritical case,
\[
       q_p\le\min(1,9p^{-\varepsilon}),\qquad
       1-q_p\ge(1-p^{-\varepsilon})/9. \tag{9}
\]
At the critical value with \(D_{01}=1\), only the \(t=0\) calculation is needed, and its exponent is \(1/2\).

The lower bound in (9) is also a precision guard: since \(p\ge3\), its negative logarithm is \(O(1+\log(1/\varepsilon))\). A product over at most \(\log_2 b\) primes therefore has a polynomial-bit complement guard. Rational exponents cause no numerical exponent charge: local logarithms have magnitude \(O(S)\), and elementary-function interval arithmetic supplies the absolute enclosures required by lazy exact comparisons. The bit length of \(\varepsilon\), including the logarithmic guard for its approach to zero, is charged through the written \(\delta\).

Apply the prime-selection theorem to the independent indicators with probabilities \(q_p\). It returns the actual selected primes and hence their full powers \(p^a\Vert b\). At each selected prime, draw a nonbaseline category with its exact locally tilted probability and then a uniform point in that category. On the remaining component use Section 2. Intersect the resulting coprime-component ideals by HNF. The local mixtures are exactly \(B_p/Z_p\) on the uniform baseline and the prescribed tilted probabilities elsewhere, so CRT independence proves (2). No normalizer has been evaluated on the unselected cofactor.

For completeness, the uniform cost consequence used in (4) follows directly from the prime-tree invoice. Its band-discovery cost is
\[
 E(P)=\exp\!\left(O\bigl((1+\log(2P))^{2/3}
                         (1+\log\log(3P))^{1/3}\bigr)\right),
\]
and a band has envelope at most \(\min(1,C S P^{-\varepsilon})\). The maximum of
\(C y^{2/3}(1+\log y)^{1/3}-\varepsilon y/2\)
is \(O(\varepsilon^{-2}\log(2/\varepsilon))\). Splitting the band sum at
\(y=C'\varepsilon^{-3}\log(2/\varepsilon)\)
and summing the exponentially decreasing remainder gives (4), with the polynomial factors in \(S\) absorbed. Baseline rejection, finitely many local categories, and HNF reconstruction add polynomial expected work.

## 4. The exact critical overlap component

Set \(\delta=1/2\). Let \(C\mid b\) be the full prime-power support of \(D_{01}\) inside \(b\). It is acquired without factoring: start with \(g=\gcd(D_{01},b)\) and repeatedly replace \(g\) by \(\gcd(g^2,b)\) until stable. Thus \(p\mid C\) exactly when the reference lines agree modulo \(p\).

If the factorization of \(C\) is supplied, the critical law (2) is acquired in polynomial expected work. Its known prime powers use the explicit table; the coprime component \(b/C\) has distinct centers at every prime and is handled by the \(p^{-1/2}\) selection source. This includes \(C=1\).

Conversely, normalized draws from the critical joint law suffice to factor \(C\), with polynomial overhead relative to this supplied-ideal interface. For \(p^a\Vert C\), \(t\ge1\). If \(t<a\), divide local weights by the zero-depth weight \(p^a\). The central \((t,t)\) category alone has weight \(1-2/p\ge1/3\), so
\[
          \Pr(d_0>0)\ge1/4. \tag{10}
\]
The fully saturated category \(d_0=a\) belongs to one arm and has an equal-weight companion on the other arm; positive additional categories imply \(\Pr(d_0=a)<1/2\). If \(t=a\), the zero and full-depth weights are equal, while all other weights are positive. In this case \(\Pr(d_0>0)\ge1/2\) and \(\Pr(d_0=a)\le1/2\).

For two distinct primes \(p,q\mid C\), independence therefore gives probability at least \(1/8\) that \(p\mid D_0(I)\) while \(q^{v_q(C)}\nmid D_0(I)\). Then \(\gcd(D_0(I),C)\) is a verified proper factor. Primality and integer perfect-power tests handle a component with only one prime base. After a split, reduce the two reference ideals to the smaller modulus and repeat; common reduction modulo every remaining prime is preserved. This proves the stated relative equivalence. In particular \(I_0=I_1\) gives \(C=b\) and the familiar critical one-reference depth tilt. It is not acquired by the noncritical theorem.

If \(L=\log b\), the source bound (4) is within \(L_b[1/4,O(1)]\) when \(\varepsilon\) is at least a constant multiple of \((\log L/L)^{1/8}\), with polynomial-size other inputs. This is an invoice for the coupled sampler, not a factoring algorithm. On balanced inputs the factor-revealing deviations can remain exponentially rarer than the target budget permits. The construction uses the supplied two-center geometry; it neither prices arbitrary correlated subset laws nor assumes that exact conditioning on a rare marked event is free.

The local baseline construction and the collision-support distinction were developed in the paired source discussion. The prime-tree correction, its fixed-gap exact coins, and the one-reference prescribed-depth terminal remain separate inputs to this proof. No numerical experiment or target run is used.
