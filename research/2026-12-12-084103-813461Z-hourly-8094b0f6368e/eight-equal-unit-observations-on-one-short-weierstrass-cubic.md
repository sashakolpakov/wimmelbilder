# Eight equal unit observations on one short Weierstrass cubic

Let \(N>1\) be odd. Choose \(A,B\bmod N\) uniformly, and let \(f(t)=t^3+At+B\). Each of \(k\) observations uses its own uniform address \(t_i\bmod N\) and independent uniform units \(U_i,V_i\). Modulo each \(p^e\parallel N\), its output is \(f(t_i)U_i^2\) when \(p\nmid f(t_i)\), and \(V_i\) otherwise. The forward rule is implemented by the two coprime blocks given by \(\gcd(f(t_i)^L,N)\), with \(L=\lceil\log_2(N+1)\rceil\).

For \(2\le k\le8\) there is an exact sampler, in expected polynomial bit work in \(L\), of all coefficients, physical addresses and scramblers conditional on every output equaling a prescribed unit \(b\). It also applies to targets \(b v_i^2\) when unit multipliers \(v_i\) are supplied: after sampling the common target \(b\), multiply \(U_i\) by \(v_i\) and \(V_i\) by \(v_i^2\). These changes preserve the original uniform priors. The proof includes coincident points, zero ordinates, singular cubics and arbitrary prime powers. Its direct geometric calculation applies on an explicitly tested part of the sample space. Rare local exceptions are sampled with their actual posterior probabilities.

## The local target and its lifts

At a named prime \(p\), write \(\chi_p(0)=0\). For one fixed address the relative likelihood of the observed unit is \(1+\chi_p(b)\chi_p(f(t_i))\). Introduce the short curve
\[
 E:\quad y^2=x^3+\alpha x+\beta,\qquad
              \alpha=b^2A,\quad\beta=b^3B,\quad x_i=b t_i.       \tag{1}
\]
At a nonzero field value, the two choices of \(U_i\) correspond to the two ordinates \(y_i=b^2/U_i\). Each has unit weight. At zero, introduce the single formal field ordinate \(y_i=0\); \(U_i\) is free. Thus on reduction modulo \(p\) the conditioned experiment is uniform on the tuples
\[
          (\alpha,\beta, P_1,\ldots,P_k),\qquad
              P_i=(x_i,y_i)\in E_{\rm aff}(\mathbb F_p).         \tag{2}
\]
The implied marginal on the curve weights it by \(\#E_{\rm aff}^k\). Conditional on its coefficients, the ordered points are independent uniform affine points with replacement. Include two independent uniform nuisance coordinates \(c,y_0\).

For \(p^e\parallel N\), conditional on these field data, the higher digits of \(\alpha,\beta,x_i,c,y_0\) are uniform independently. Each nonzero field ordinate has exactly one lift with the chosen sign satisfying (1), by Hensel's lemma. Then \(U_i=b^2/y_i\) and \(V_i\) is a uniform unit. At a zero field ordinate set \(V_i=b\) and draw a uniform \(U_i\). This last rule needs no lift of a zero ordinate to an actual point on (1). At every prime return \(A=\alpha/b^2,\ B=\beta/b^3,\ t_i=x_i/b\).

At a named prime (2) is affordable even at large \(p\). For \(p\ge5\) and every short cubic, \(p-2\sqrt p\le\#E_{\rm aff}\le p+2\sqrt p\). Hasse's theorem proves the smooth case. A double root and distinct simple root give character sum of absolute value one, and a triple root gives zero, by summing the shifted linear character after removing the double root. Draw field coefficients uniformly and accept with rational probability \(\#E_{\rm aff}^k/(p+2\lceil\sqrt p\rceil)^k\). For fixed \(k\le8\) this has a constant lower bound when \(p\ge17\). Schoof's point count computes the numerator in polynomial bit work in \(\log p\); singular reductions are handled by polynomial arithmetic. For a chosen curve, propose uniform \(x\) and accept with probability \((1+\chi_p(x^3+\alpha x+\beta))/2\). Fill its compatible ordinate uniformly, using an ordinary finite-field square root for a nonzero square. This samples the affine point exactly. Smaller primes can be enumerated. Higher unit roots at named primes use ordinary Hensel lifts. [Schoof's finite-field point-counting theorem](https://pages.cs.wisc.edu/~cs812-1/Schoof85.pdf)

## A plane cubic with two marked points at infinity

The construction below uses any residue ring in which the stated denominators are units. For the local estimates it is enough to read the formulas over a field of characteristic at least five. The plane equation is
\[
 {\cal F}(X,Y)=XY(X-Y)+aX^2+b_1XY+cY^2+dX+eY+g=0.             \tag{3}
\]
Here \(b_1\) is a plane coefficient, distinct from the prescribed output \(b\). The fixed points at infinity are \([0:1:0],[1:0:0],[1:1:0]\). The first represents the short curve's origin. The other two represent the first two observed points. The six free coefficients enter (3) linearly.

Given the coefficients in (3), compute the following quantities whenever \(\delta\) is a unit:
\[
 \begin{aligned}
 \delta&=c^2+b_1c+e,& y_0&=-(ac^2+dc+g)/\delta,\\
 B_0&=y_0+a,& B_1&=2c-2y_0+b_1,\\
 C_0&=2cy_0-y_0^2+2ac+b_1y_0+d,& B(v)&=B_0+B_1v .
 \end{aligned}                                                  \tag{4}
\]
Substituting \(X=c+h,\ Y=y_0+vh\) makes (3) equal to
\[
 h[-v(v-1)h^2+B(v)h+C_0+\delta v].
\]
Hence \(w=v(v-1)h\) satisfies
\[
 w^2-B(v)w=v(v-1)(C_0+\delta v).
\]
Put \(z=w-B(v)/2\), and write
\[
 z^2=\delta v^3+\ell_2v^2+\ell_1v+\ell_0,\qquad
 \ell_2=C_0-\delta+B_1^2/4,\quad
 \ell_1=-C_0+B_0B_1/2,\quad\ell_0=B_0^2/4.
\]
Set \(x=\delta v+\ell_2/3,\ y=\delta z\). The resulting short curve has
\[
 \alpha=\delta\ell_1-\ell_2^2/3,\qquad
 \beta=\delta^2\ell_0-\delta\ell_1\ell_2/3+2\ell_2^3/27.       \tag{5}
\]
The first and second marked points use \(v=0,1\) respectively and \(w=B(v)\). For each additional plane point set \(v=(Y-y_0)/(X-c)\) and \(w=(v-1)(Y-y_0)\).

Here is the inverse with its counting multiplicities made explicit. Start with two signed short-curve points \(P_1,P_2\) with \(\delta=x_2-x_1\) a unit. Put
\[
 B_0=2y_1/\delta,\qquad B_1=2(y_2-y_1)/\delta,\qquad
 C_0=3x_1+\delta-B_1^2/4.
\]
Choose the two nuisance coordinates \(c,y_0\) freely. Then
\[
 \begin{aligned}
 a&=B_0-y_0,& b_1&=B_1-2c+2y_0,\\
 d&=C_0-2cy_0+y_0^2-2ac-b_1y_0,& e&=\delta-c^2-b_1c,\\
 g&=-\delta y_0-ac^2-dc .
 \end{aligned}                                                  \tag{6}
\]
For another short point define
\[
 v=(x-x_1)/\delta,\qquad
 w=[y+y_1+(y_2-y_1)v]/\delta,\qquad
 X=c+\frac{w}{v(v-1)},\qquad Y=y_0+\frac{w}{v-1}.              \tag{7}
\]
The expansion above proves the two maps invert each other when \(v(v-1)w\) is a unit. Equivalently, in the reverse plane calculation one checks \(X-c\), \(v(v-1)\) and \(w\). For the first two points the equations in (5) recover \(x_1,x_2,y_1,y_2\) directly; since two short cubics with these two marked values and unit abscissa difference agree in both free coefficients, (5) also recovers the original \(\alpha,\beta\). This verifies the coordinate change over every prime power without a point-count-dependent multiplicity.

## A bounded local exception probability

Declare a field tuple good when all \(y_i\ne0\), \(\delta\ne0\), every additional point passes (7), and the following matrix minor is invertible. Use the first \(k-2\) entries of the ordered list \(1,X,Y,X^2,XY,Y^2\) and evaluate them at the \(k-2\) additional plane points. For \(k=2\) this is the empty minor with determinant one. Repeated points are permitted in (2); those preventing inversion occur in the exceptional part.

For every fixed short curve, at most three affine points have zero ordinate, and at most two share a given abscissa. For any admissible first pair, each further point has at most four possibilities with \(v=0,1\). Once these are removed, \(w=0\) implies \(v=-C_0/\delta\) and fixes the ordinate, so at most one additional point is lost. For the rank test expose each additional point in order. If the previous rows are independent, choose a nonzero linear combination of the selected monomials vanishing on them. This polynomial has degree at most two. The plane cubic is geometrically integral under the first-pair tests. Indeed its open part with \(X-c\ne0\), \(v\ne0,1\) is identified with an open part of the integral short cubic (the monic cubic in \(x\) has odd degree and cannot be a square over the algebraic closure as a rational function). The specialization at \(X=c\) gives \(\delta(Y-y_0)\). Neither line \(Y=y_0\) nor \(Y-y_0=X-c\) is a component, since the corresponding \(B_0=2y_1/\delta\) and \(B_0+B_1=2y_2/\delta\) are nonzero. These are all excluded lines. By Bézout, the polynomial cuts the cubic in at most six points counted without multiplicity. On the open chart each has at most one short-curve preimage. Independently of previous points and nuisance coordinates, the next point is uniform among at least \(p-2\sqrt p\) affine points.

By the union bound the exceptional probability \(q_p\) under the complete local posterior satisfies
\[
 q_p\le \frac{3k+2+(k-2)(5+6)}{p-2\sqrt p}
       \le \frac{184}{p}\qquad(p\ge17).                        \tag{8}
\]
This bound is uniform in the curve and includes the singular short cubics. CRT makes the exceptional flags at distinct prime bases independent under the posterior.

## Sampling and correcting the exception set

Trial-divide through \(H=2^{14}(L+1)\), and sample the full local law at every such factor by (2), directly enumerating if desired. On the remaining modulus draw 4,096 independent uniform residues and trial-factor the gcd of their product with that modulus. A rough prime \(p\) is proposed with probability \(h_p=1-(1-1/p)^{4096}\ge2048/p\), independently across primes. Factoring this random gcd costs polynomial expected bit work: the number of trial divisors is bounded by \(1+\sum_{p\ {\rm proposed}}p\), with expectation at most \(1+4096\omega(N)\), in addition to the divisions removing repeated powers. Compute rational \(h_p\) only at named proposed primes.

At a proposed prime we can flip a \(q_p\)-coin by drawing the exact known-prime posterior (2) and testing the exception, including the independent nuisance coordinates. An exact linear Bernoulli factory can amplify this to \(q_p/h_p\) without computing \(q_p\), since (8) gives \(q_p/h_p\le1/8\). For the bit-cost detail, first race equally likely branches with success probabilities \(q_p\) and \(h_p\), repeating until one succeeds. Choosing the first branch has probability \(z=q_p/(q_p+h_p)\) at cost \(O(1/h_p)\) expected local tests and rational auxiliary coins. Convert this \(z\)-coin to an odds coin of mean \(z/(1-z)\) by the fixed-gap bounded random walk in the cited construction. At odds at most \(1/8\) it has constant expected input-coin use and constant expected auxiliary bit work. This covers \(q_p=0\). The initial proposal probability \(h_p\) cancels the \(O(1/h_p)\) factor in the unconditional expected work. [Explicit bounded odds walk and bit-cost proof](https://github.com/sashakolpakov/wimmelbilder/blob/c60326839cbfc91fe2156cf0c80143a42c7245b2/research/2026-12-09-175705-421983Z-hourly-5a9c05d6e3d2/exact-sampling-of-one-poisson-marked-difference-without-the-factor-list.md) · [Huber, *Nearly optimal Bernoulli factories for linear functions*](https://arxiv.org/abs/1308.1562)

Retain each proposed prime on success of its odds coin. These are the independent desired exception flags. For a retained \(p\), sample the known-prime local law repeatedly until the actual exception occurs, then fill the higher digits and scramblers as in (1)–(2). Its expected number of local samples conditional on retention is \(1/q_p\). Retention itself has probability \(q_p\), so the unconditional contribution is at most one expected local sample cost per native prime for this rejection stage. Even when individual call costs and the exception are correlated, independence of successive trials gives expected total cost per accepted draw equal to unconditional expected call cost divided by \(q_p\). The same reasoning applies to the initial coin race. No evaluation of a rare cardinality is required.

## Joint sampling on the unknown good component

Remove the full powers of the retained and the small primes, leaving modulus \(C\). On \(C\), draw the \(k-2\) extra plane positions \((X_i,Y_i)\) uniformly and independently. Test the chosen minor by an ordinary gcd. If invertible, draw the other \(6-(k-2)\) plane coefficients uniformly and solve for the coefficients of the selected monomials from the linear equations (3). In this coefficient order they are \(g,d,e,a,b_1,c\). Recover the short curve and all of its points by (4)–(5), testing the listed denominators for units and the recovered ordinates for units. Reject and repeat if any test fails. The empty modulus requires no draw. On success keep \(U_i=b^2/y_i\) and fill \(V_i\) uniformly as in (1).

All good coefficient and point tuples of the augmented incidence space arise from equally likely proposals, exactly once. At a field prime the proposal space has size \(p^{2(k-2)+6-(k-2)}=p^{k+4}\). The augmented local incidence before restricting it has size
\[
                   p^2\sum_{\alpha,\beta}\#E_{\rm aff}^k ,
\]
where the \(p^2\) counts the nuisance coordinates. The field acceptance probability is consequently
\[
       (1-q_p)\,\mathbb E_{\alpha,\beta}
                          \big[(\#E_{\rm aff}/p)^k\big]\ge1-q_p. \tag{9}
\]
Indeed the mean of \(\#E_{\rm aff}\) is \(p\), by summing over the uniform intercept \(\beta\), and the power is convex. Good tests depend on field reductions. At higher powers all tested denominators remain invertible; (4)–(7) are inverse ring maps, and each good affine incidence has a unique ordinate lift for each choice of higher coefficient and address digits. Therefore (9) is also the acceptance bound per prime-power component. The probability of any failed test on \(C\) is at most \(\sum_{p\mid C}184/p\le184L/H<1/2\). This holds after any previous choice of the retained primes. The good-component sampler thus has uniformly bounded expected retries and polynomial work per attempt. CRT completes the full conditional sample.

The repeated target is used to put all eight marked points on one quadratic twist. The first two points supply the two signed infinity marks in (3). The six remaining incidence equations can then be solved over the unknown good component while the exceptional configurations keep their correct probability. The result concerns eight actual free hidden addresses and their witnesses, rather than a sample of curve coefficients alone.

## Finite arithmetic checks

The preregistered exact comparison over \(p=5,7,11\) tested 12,832 admissible ordered first pairs, including 864 on singular curves, and 194,496 further chart round trips. Modulo 5 and 7 the numbers of valid plane coefficient tuples were respectively 8,000 and 74,088, exactly \(p^2\) times the corresponding counts of first pairs. In 300 seeded eight-point trials per prime, the complete interpolation recovered the coefficients on 6, 29 and 172 tuples at \(p=17,29,101\). Deliberately repeating the seventh point at the eighth position caused rank failure; replacing a further point by the negative of the first marked point hit the \(v=0\) test. The zero-replacement example \(t=0,\ f(t)=t^3+5\bmod25\) admits a field zero ordinate and no square root of 5 modulo 25. The original small-ring run used its prespecified three-point fallback. A separately preregistered supplement checked all eight points at \(101^2\) and \(29\cdot101\), including the original observation for each of four unit targets. These tests check finite identities, not the asymptotic cost estimate.

This construction grew from the project's suggestion to interpolate plane cubics through observed elliptic points. Choosing the divisor of the line at infinity from the origin and the first two observations gives the two explicit nuisance coordinates in place of an unknown curve-dependent degree-three embedding count.
