# Native secants in triangles of Hensel complements

Fix an odd integer \(N>1\). A complement edge between positive labels \(A,B\) carries an integer \(r\) with \(AB=r^2+D\), where \(D=uN\) and \(u\) is a positive integer. One can produce a successor \(B=(r^2+D)/A\) by lifting a root of \(-D\) modulo a factored \(A\). Three edges form a classical \(D(-D)\)-triple. Its three roots can give a mixed square root of one modulo \(N\). We determine exactly how a rational secant through a known triangle changes this root. The calculation also gives the probability of each sign after requiring affine coordinates that are units at every prime dividing \(N\).

The regular triple identities are classical. [Dujella and Jurasić, *Some Diophantine triples and quadruples for quadratic polynomials*, §1](https://dujella.github.io/pdf/quadraticpol.pdf). The earlier [primitive secant content calculation](https://github.com/sashakolpakov/wimmelbilder/blob/f1df6955fc2da724e288f6d49d2fdbc4691e7422/research/2026-12-11-235359-683862Z-hourly-928b31dea1f8/primitive-secant-content-and-bounded-height-conic-laws.md) identifies a linear gcd which labels the projective sheets for two auxiliary prime coefficients and a particular right hand side. Here the affine unit requirement matters, the edge coefficients can be composite, and primes dividing \(N\) may also divide \(A-B\). The [adaptive CRT complement walk](https://github.com/sashakolpakov/wimmelbilder/blob/f1df6955fc2da724e288f6d49d2fdbc4691e7422/research/2026-12-11-212623-410241Z-hourly-3b118e7ef05c/adaptive-crt-root-walks-through-factored-half-size-integers.md) treats real adjacent-norm identities and propagated roots. The [shrinking-parent ideal sampler](https://github.com/sashakolpakov/wimmelbilder/blob/f1df6955fc2da724e288f6d49d2fdbc4691e7422/research/2026-12-11-223921-391897Z-hourly-226b9a02b5b2/protected-imaginary-ideal-classes-from-shrinking-rational-parents.md) supplies a different input, an actual ideal with a conditionally uniform private norm root.

## Which directions preserve a native sign

Write \(R_N=\{a/b\in\mathbb Q:\gcd(b,N)=1\}\). Say that a coordinate is a native unit if it belongs to \(R_N^\times\). Let \(A,B\in R_N^\times\) and \(0\ne E\in NR_N\). Suppose \((s_0,t_0)\) is a pair of native units satisfying
\[
                    B s_0^2-A t_0^2=E.                              \tag{1}
\]
For a primitive integer direction \((m,n)\), take the second intersection \((s,t)=(s_0,t_0)+w(m,n)\) with (1), with tangency counted twice. Write
\[
 F=Bm^2-An^2,\qquad K=Bs_0m-At_0n,\qquad J=ns_0-mt_0.
\]
If \(F\ne0\), then \(w=-2K/F\). If \(F=0\), then \(K\ne0\) since \(E\ne0\), and the second intersection is at infinity. Every distinct rational affine point on (1) gives a primitive secant direction by clearing the denominators of its displacement. The tangent \(K=0\) returns the original point.

Assume that the resulting \(s,t\) are native units. Put \(\lambda=t/s\) and \(\lambda_0=t_0/s_0\). For every \(p^h\parallel N\),
\[
 \lambda\equiv
 \begin{cases}
       \lambda_0 \pmod {p^h},&p\mid J,\\
       -\lambda_0\pmod {p^h},&p\nmid J .
 \end{cases}                                                       \tag{2}
\]
Divisibility of a rational element of \(R_N\) is tested on its numerator. Indeed, \(w\) is native-integral by Bézout applied to \(m,n\) and the two coordinates of the displacement. Modulo \(p\), one has \(t-\lambda_0 s=w(n-\lambda_0m)\). If \(n-\lambda_0m\ne0\pmod p\), then \(K=A\lambda_0s_0(\lambda_0m-n)\ne0\pmod p\), using \(B=A\lambda_0^2\pmod p\). The equation \(wF=-2K\) forces \(w\ne0\pmod p\). Thus equality with the old slope holds precisely when \(p\mid J\), even if two points coincide on reduction. Both slopes square to \(B/A\pmod {p^h}\). Since \(p\) is odd and both are units, their relative sign modulo \(p\) determines it modulo the full \(p^h\).

In particular, if the relative sign differs at two prime divisors of \(N\), then \(\gcd(\operatorname{num}J,N)\) is already a proper factor. In fact on this branch the gcd contains exactly the full prime powers at which the slope is preserved, as (3) below will show. Thus a proper gcd is equivalent to a mixed relative sign for arbitrary odd \(N\). A gcd of a reduced denominator or a nonunit coordinate with \(N\) can give a proper factor before this test. A gcd equal to \(N\) alone gives no split, and an undefined or nonunit ratio is excluded from (2).

## Exact unit-branch probabilities

Let \(p\mid N\), \(e=v_p(E)\). The unit \(B/A\) has a \(p\)-adic square root \(\gamma\) congruent to \(\lambda_0\pmod p\), by simple-root lifting. Set
\[
 U=\gamma m-n,\quad V=\gamma m+n,\quad
 u_0=\gamma s_0-t_0,\quad v_0=\gamma s_0+t_0.
\]
Here \(v_p(u_0)=e\) and \(v_p(v_0)=0\), since \(Au_0v_0=E\). For \(F\ne0\) the secant formulas become
\[
              \gamma s-t=-v_0 U/V,\qquad
              \gamma s+t=-u_0 V/U .                                 \tag{3}
\]
Their valuations are \(l=v_p(U)-v_p(V)\) and \(e-l\). Reconstructing \(s,t\) from their sum and difference shows that both are \(p\)-adic units exactly for \(l=0\) or \(l=e\). Values \(0<l<e\) give two nonunit coordinates. Values outside \([0,e]\) give nonintegral coordinates. The \(l=0\) branch has the opposite slope and \(l=e\) has the same slope. In the latter case \(V\) is a unit, since \(m,n\) are primitive and \(p\) is odd. Thus \(p^e\mid U\) and \(p^e\mid J=m u_0-s_0 U\). As \(e\ge v_p(N)\), the linear gcd keeps the full native prime power.

Take the direction uniformly projectively modulo \(p^{e+1}\). Modulo \(p\) the two distinct lines \(U=0\) and \(V=0\) each have probability \(1/(p+1)\). Their complement gives \(l=0\). On the first line \(m\) is a unit and the lift has \(v_p(U)=e\) with conditional probability \(p^{1-e}(1-1/p)\). The two absolute probabilities are therefore
\[
 P_p(\text{opposite, unit})=\frac{p-1}{p+1},\qquad
 P_p(\text{same, unit})=\frac{p-1}{(p+1)p^e}.                        \tag{4}
\]
These are statements about finite residue counts. For example, draw a pair uniformly modulo \(M=N|\operatorname{num}E|\) conditional on \(\gcd(m,n,M)=1\), lift to integers, and divide their ordinary gcd. The reduction is uniform projectively modulo each \(p^{e+1}\), independently by CRT, and that division preserves each direction. A lift with \(F=0\) is in one of the excluded classes. The numerical construction of \(M\) needs no factorization.

For squarefree \(N=pq\), an unfiltered uniform direction in \(\mathbb P^1(\mathbb Z/N)\) has \(J=0\) at exactly one prime with probability \((p+q)/((p+1)(q+1))\). To count actual native-unit affine triangles, use the lift depth in (4). Put \(P=p^{v_p(E)}\), \(Q=q^{v_q(E)}\). Conditional on both primes passing the affine unit tests, the mixed relative-sign probability is
\[
                        \frac{P+Q}{(P+1)(Q+1)}.                        \tag{5}
\]
The unconditional probability that both pass and the sign is mixed is \(\frac{p-1}{p+1}\frac{q-1}{q+1}(P^{-1}+Q^{-1})\). These probabilities count rational affine outputs. Requiring integer coordinates, a bounded height, or a prescribed predecessor changes the selection law.

## The triangle mark and regular completions

Take positive native-unit integer labels \(A,B,C\) and signed integer roots
\[
            AB=r^2+D,\qquad AC=s^2+D,\qquad BC=t^2+D .
\]
The formulas for the mark apply also to a rational native-unit third label and roots. The cycle gives
\[
   Z(C)=\frac{rst}{ABC}\equiv\frac{r s}{A t}\pmod N,\qquad Z(C)^2=1\pmod N.        \tag{6}
\]
Signs chosen for integer square roots change (6) by at most a global minus. With \(A,B,r\) fixed and \(A\ne B\), all third labels come from (1) with \(E=D(A-B)\) and \(C=(s^2+D)/A\). The relative mark of two triangles is \(\lambda_0/\lambda\). Equations (2) and (5) therefore apply to the mark itself. If \(A=B\), the conic instead consists of \(t=\pm s\) and every admissible third label gives \(Z(C)=\pm r/A\). The initial loop may already split \(N\). Reusing it changes only the global sign.

The regular choices \(C=A+B+2\epsilon r\), \(\epsilon\in\{1,-1\}\), give signed roots \(s=A+\epsilon r\), \(t=B+\epsilon r\). Whenever the native-unit tests pass, (6) gives \(Z(C)=\epsilon\), since \(r^2\equiv AB\pmod N\). This remains true over arbitrarily many steps which attach a *new* vertex to both ends of one old edge by a regular completion. For a closed walk take the product of its edge roots divided by the product of its vertex labels, counted cyclically with multiplicity. Replacing the two-edge path across the new vertex by the old edge multiplies this mark by the triangle sign. Backtracking has mark one since the edge root squares to the product of its endpoint labels. Eliminating the new vertices in reverse order thus preserves every old cycle mark modulo global signs. Identifying a new vertex with an already stored equal label adds another comparison and falls outside this attachment argument.

For an integer example, take \(N=D=15\), \(A=1,B=16,r=1\). The regular choice \(C_0=19\) gives \((s_0,t_0)=(2,17)\) and \(Z(C_0)=1\). At \(C=799\), the two edge squares are \(799-15=28^2\) and \(16\cdot799-15=113^2\). The displacement \((26,96)\) gives primitive direction \((13,48)\). Already \(\gcd(48\cdot2-13\cdot17,15)=5\). The new mark is \(11\pmod {15}\), which keeps the sign at five and changes it at three. Here \(E=-225\) has valuation two at both primes, so the distinction between direction incidence and the unit-filtered probability is present even in this example.

Factoring the two starting labels can provide the Hensel choices for their complement walks. For secants through one known triangle, the first mixed relative cycle has an explicit linear gcd test on the chosen direction. This argument gives no upper bound on the success of an arithmetic procedure deliberately supplying such directions, or of a search that joins independently built paths. A quarter-scale factoring reduction would still need to obtain useful directions or another independent closure at its stated cost.
