# A symmetric grade moment that recovers the divisor-square sum

One global positive **linear** index moment of an unmarked symmetric grade expansion determines \(\sigma_2(N)\), and hence the complete prime factorization from that one value. The individual grades have acquired convex-level evaluators. Their weighted aggregate at the required accuracy remains a separate operation.

Let \(N\ge4\), \(L=\lfloor\log_2N\rfloor+1\), and \(E=100NL\). Use the full proper operand domain
\[
 \Omega=\{(x,y)\in\mathbb Z^2:2\le x,y\le N-1,\ xy\ge N\}.
\]
Both orientations occur; a diagonal word occurs once. Put
\[
 s=x+y,\quad d=x-y,\quad r=\frac{d^2}{s^2},\quad
 \theta=1-r=\frac{4xy}{s^2},\quad W_{xy}=\left(\frac N{xy}\right)^E,
 \quad c_j(E)=\frac{(E)_j}{j!}.
\]
Every quantity is defined on the actual same pair. No independent sampling or summation of the two operands is substituted.

## The unmarked grades and their acquired queries

Since \(0\le r<1\), the binomial series gives
\[
 W_{xy}=(4N)^E s^{-2E}\sum_{j\ge0}c_j(E)r^j.
\]
Define the scaled grade mass
\[
 B_j=(4N)^E c_j(E)\sum_{\Omega}
             d^{2j}s^{-(2E+2j)}.                               \tag{1}
\]
At \(j=0\), interpret \(d^0=1\), including the diagonal. At \(j>0\), the diagonal has zero weight. Thus
\[
 B_j=\sum_{\Omega}W_{xy}\Pr_\theta(J=j),\qquad
 \Pr_\theta(J=j)=c_j(E)\theta^E(1-\theta)^j.                     \tag{2}
\]
This is the negative-binomial law with \(E\) successes; at \(\theta=1\) it is concentrated at zero. In particular \(\sum_{j\ge0}B_j=\sum_\Omega W_{xy}\).

Every addressed grade has a paid relative evaluator. For \(j>0\), split into the convex integer halves \(x-y\ge1\) and \(y-x\ge1\). On either half the weight, up to its known scalar, is \(u^{2j}s^{-2E-2j}\), where \(u=|x-y|\) is the appropriate positive affine form. Its upper level condition is
\[
 s\le c\,u^{j/(E+j)}\quad(c>0),
\]
a convex set because the right side is concave. At \(j=0\) use the single weight \(s^{-2E}\) on the whole domain, counting the diagonal only once. The hyperbola guard is convex in the positive box. The [convex-level theorem](../convex-levels-of-products-with-binary-powers.md) therefore gives deterministic relative-\(\rho\) evaluation and exact conditional word sampling, with the stated expected bit cost for sampling, in time polynomial in \(L,\log(j+1)\), and \(1/\rho\) for evaluation. For \(j>0\), exchanging the operands bijects the two halves and preserves the weight, so an independent fair orientation bit combines their exact conditional samplers without acquiring an unknown mixture weight. The powers \(2j,2E+2j\) are written in binary. There is no physical operand mark in (1).

The scale \((4N)^E\) is stored by its base and exponent. Its logarithm to \(b\) fractional bits requires polynomial work in \(L+\log(E+1)+b\). The integer coefficient \(c_j(E)\) need not have polynomial *expanded* length. Evaluate its logarithm as
\[
 \log\Gamma(E+j)-\log\Gamma(E)-\log\Gamma(j+1)
\]
with certified guard bits and retain scientific notation. The [compact Gamma and binary-index invoice](beta-mixture-of-convex-affine-queries.md) prices this in polynomial work in \(L+\log(j+1)+b\). Thus the addressed-grade statement does not silently materialize a binomial coefficient of numerical degree \(j\).

## A global linear moment with no square correction

The conditional mean is \(\mathbb E_\theta J=E(1-\theta)/\theta=E d^2/(4xy)\). Consequently
\[
 M_\infty=N\sum_{j\ge0}\left(1+\frac{2j}{E}\right)B_j
   =\sum_{\Omega}W_{xy}\,\frac{N(x^2+y^2)}{2xy}.                \tag{3}
\]
At a true pair \(xy=N\), its contribution is \((x^2+y^2)/2\). The involution exchanging the two operands shows that the total true contribution on the full box is exactly
\[
 D=\sum_{\substack{x\mid N\\2\le x\le N-1}}x^2
   =\sigma_2(N)-1-N^2.                                        \tag{4}
\]
For a square, the sole diagonal pair contributes \(x^2=N\) once, which is precisely its term in (4). No square correction is needed.

Every false site has \(xy\ge N+1\), and hence
\[
 W_{xy}\le e^{-E/(2N)},
\]
using \(\log(1+1/N)\ge1/(2N)\). On the admitted domain the coefficient in (3) is at most \((x^2+y^2)/2<N^2\), because \(xy\ge N\). There are fewer than \(N^2\) sites. Therefore
\[
 0\le M_\infty-D<N^4e^{-E/(2N)}<1/16.                         \tag{5}
\]
For the last inequality, \(L\ge\log N\) and \(E/(2N)=50L\), so the bound is at most \(N^{-46}\) for every \(N\ge4\).

## A binary-written finite cutoff

The exact minimum of \(4xy/(x+y)^2\) on the real proper box is
\[
 \frac{8(N-1)}{(N+1)^2}\ge\frac2N\quad(N\ge4).                 \tag{6}
\]
Indeed it depends only on the operand ratio, decreases away from ratio one, and is minimized at \(2,N-1\) or its transpose. The inequality follows from \(3N^2-6N-1>0\). The additional product guard can only raise this minimum.

Write \(J+E\) as the sum of \(E\) independent positive-integer geometric waiting times with success probability \(\theta\), and put \(V=\theta(J+E)/E\). For a single such waiting time \(G\) and real \(\lambda<1\),
\[
 \mathbb E e^{\lambda\theta G}
   =\frac{\theta}{e^{-\lambda\theta}-1+\theta}
   \le(1-\lambda)^{-1}.
\]
Chernoff's inequality, with \(\lambda=1-1/v\), gives
\(\Pr(V\ge v)\le\exp[-E(v-1-\log v)]\) for \(v>1\). Also \(\mathbb EV^2=1+(1-\theta)/E\le2\). These statements include \(\theta=1\), where the waiting times are constant.

Take the integer cutoff \(J_0=EN\). On \(J\ge J_0\), (6) gives \(V\ge2\), and therefore
\[
 \Pr(J\ge J_0)\le e^{-E(1-\log2)}\le e^{-E/4}.
\]
The positive moment coefficient satisfies
\[
 N\left(1+\frac{2J}{E}\right)
 =N\left(\frac{2V}{\theta}-1\right)\le\frac{2N}{\theta}V,
 \qquad
 \left[\mathbb E\left\{N\left(1+\frac{2J}{E}\right)\right\}^2\right]^{1/2}
 \le2N^2.                                                      \tag{7}
\]
Here the last bound uses (6) and \(\mathbb EV^2\le2\). Since \(W_{xy}\le1\), Cauchy--Schwarz at each site, followed by summation, bounds the omitted moment by
\[
 0\le M_\infty-M_{\rm fin}\le2N^4e^{-E/8}<1/16,
 \qquad
 M_{\rm fin}=N\sum_{0\le j<EN}\left(1+\frac{2j}{E}\right)B_j.    \tag{8}
\]
The final inequality holds for all \(N\ge4\): \(E/8\ge50L\), so the bound is at most \(2N^{-46}\). Equations (5) and (8) imply
\[
 |M_{\rm fin}-D|<1/8.                                          \tag{9}
\]
The endpoint \(EN=100N^2L\) has \(O(L)\) bits. For every included index, the public coefficient \(N(E+2j)/E\) has \(O(L)\)-bit numerator and denominator. These small heights concern the **linear index observable**; the grade coefficient in (1) is handled by compact evaluation, as specified above.

## The single-value factor receiver and its cost

An absolute \(1/4\) estimate of the scaled number \(M_{\rm fin}\) rounds to the integer \(D\) by (9). Add \(1+N^2\) to obtain exactly \(\sigma_2(N)\). There are only \(O(L)\) integer-part output bits, since \(\sigma_2(N)\le N^2\sum_{m\ge1}m^{-2}<2N^2\). For an aggregate using the unscaled grades \(B_j/(4N)^E\), the corresponding required absolute tolerance is \((4N)^{-E}/4\). A fixed tolerance on that unscaled sum is not sufficient.

One supplied value \(M=\sigma_2(N)\), together with \(N\), gives complete verified factorization in expected polynomial additional bit work. This is the fixed-\(k=2\) specialization of Bach--Miller--Shallit's splitting argument and its coprime refinement. On a residual full powered piece \(n\) coprime to \(N/n\), \(\sigma_2(n)\mid M\). For \(p^a\Vert n\), the factor \((p^{2(a+1)}-1)/(p^2-1)\mid M\) makes the field-power step map into \(\mathbb F_{p^2}\). If a remaining prime has \(p-1\mid M\), the ordinary splitting step applies; otherwise the reducible-side power image in the other field is nontrivial, as in the original proof. Coprime refinement retains the **full powered pieces**, so this divisibility persists without further divisor-sum queries. Prime powers are handled separately by integer roots and primality testing. The detailed one-value distinction, including the printed exponent inconsistency in Algorithm C5, is recorded in the [negative-binomial receiver](../divisor-recovery-from-negative-binomial-prefixes-and-moments.md). [Bach, Miller and Shallit, Theorem 6 and §§4--5, pp. 1149--1151](https://www.cs.cmu.edu/~glmiller/Publications/Papers/BMS86.pdf#page=7)

Thus if the finite weighted aggregate (8) is acquired in expected work \(A(L)\) at its specified scaled accuracy, one such acquisition followed by expected \(\operatorname{poly}(L)\) work factors \(N\). Inputs below four are immediate. The cost of constructing all scalar parameters is polynomial in \(L\). Directly adding the addressed grades instead pays their numerical inventory \(EN\), as well as the accuracy costs of those evaluations. The individual-grade theorem is not an acquisition theorem for (8).

For clarity, a further algebraic interface is conditional on an actual written circuit. If a robustly evaluable arithmetic circuit for the finite joint generating polynomial \(G(z)=\sum_{j<EN}B_jz^j\) has already been acquired, then
\[
 M_{\rm fin}=N\left[G(1)+\frac2E G'(1)\right].                  \tag{10}
\]
Forward differentiation adds only a constant factor in scalar arithmetic gates. Its constants, intermediate heights, and the precision required for the differentiated circuit must also be paid to obtain a bit-cost supplier. A point-evaluation oracle, or the separate addressed-grade evaluators, does not provide that circuit or its derivative for free. No such robust joint circuit is supplied here, and no all-input \(\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) aggregate bound is inferred.
