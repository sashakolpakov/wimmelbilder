# Coupled address estimators for an elliptic root test

The [one-address root-test source](elliptic-orders-from-one-address-and-a-polynomial-root-test.md) has a paid conditional address marginal even though retaining its auxiliary root word is stronger. This note supplies explicit shared-randomness and counting operations for that marginal. In particular, a batch pair statistic can be evaluated in near-linear work **or a proper factor is returned**. None of these statements identifies an ordinary sampling oracle with a fine probability oracle.

Fix an odd input \(n\) with a supplied count \(m\in\{2,3\}\) of distinct prime bases, a seed address \(x_0\), and its ordinary address law \(\mu\). The sampler and seed are those of the source. Let
\[
 J(x)=\#\{p\mid n:x=x_0\bmod p\},\qquad
 \lambda=1+c/2,\quad c\in\{0,1,2,4\},\quad
 w_\lambda(x)=\lambda^{J(x)},\quad
 Z_\lambda=\mathbb E_\mu w_\lambda.                         \tag{1}
\]
These weights are computable without a factor list: the saturated gcd \(\gcd(n,(x-x_0)^L\bmod n)\), \(L=\lceil\log_2(2n)\rceil\), determines \(J\) at two bases. At three bases, a proper saturated gcd contains either one or two bases, distinguished by a prime-power test using primality and exact perfect-power reduction. A proper gcd may instead be returned immediately as a verified factor.

Conditional on the address \(x\), the small root test has exactly \(2^m w_\lambda(x)\) auxiliary roots modulo \(n\), including at prime powers. Hence its unconditional hit probability and conditional address law are
\[
 B_c=\frac{2^m}{n}Z_\lambda,\qquad
                   \nu_\lambda(x)=\frac{\mu(x)w_\lambda(x)}{Z_\lambda}.
                                                                    \tag{2}
\]
These identities hold for any ordinary address law, not just a full-uniform seed.

## An exact coupling without the normalizer

Put \(C=\lambda^m\le27\). Draw an independent sequence \((X_i,U_i)\), with \(X_i\sim\mu\) and \(U_i\) uniform on \([0,1]\). The baseline stops at its first index with \(U_i\le1/C\). The tilted stream stops at its first index with \(U_i\le w_\lambda(X_i)/C\). Retain both first accepted addresses, and continue the common sequence until the baseline has stopped.

The baseline address has law \(\mu\), and the tilted address has law \(\nu_\lambda\). This is ordinary rejection sampling on one common proposal stream; it needs no value of \(Z_\lambda\). The expected number of ordinary proposals is \(C\). All gates are rational, with polynomial bit length, and exact uniform comparisons have polynomial expected bit cost.

A proposal can fall in the baseline band \(U\le1/C\), in the bonus band
\[
                        1/C<U\le w_\lambda(X)/C,
\]
or in neither. The respective first two probabilities are \(1/C\) and \((Z_\lambda-1)/C\). Consequently the probability that the tilted stream stops in a bonus band before the baseline is exactly
\[
                              \frac{Z_\lambda-1}{Z_\lambda}.   \tag{3}
\]
If this event does not occur, the two returned addresses are identical. If it occurs, its retained tilted address has \(J\ge1\). Whenever \(0<J<m\), its saturated gcd is already a proper factor. The event (3) is a genuine acquired correction coin, but its parameter need not be bounded below.

Equation (2) also gives the bounded unbiased estimator
\[
                  Y=\frac{2^m}{n}w_\lambda(X),\quad X\sim\mu,   \tag{4}
\]
for the root-hit probability. It integrates out the rare auxiliary residue exactly. Since \(1\le w_\lambda\le C\), independent empirical means estimate \(B_c\) to relative error \(\epsilon\) and fixed confidence using \(O(C^2\epsilon^{-2})\) ordinary draws. This cost has no factor \(n\). For \(c=0\), \(B_0=2^m/n\) is already known exactly.

## Exact variance on a full-uniform seed

Now assume the seed's ordinary law is uniform on all its admissible addresses. At each base \(p\), let \(D_p\) be the number of reduced admissible addresses and put \(\alpha_p=1/D_p\). The reductions at different bases are independent and uniform, with all higher lifts equally represented. Thus the indicators in \(J\) are independent Bernoulli variables and, for every real \(a>0\),
\[
                 Z_a=\prod_{p\mid n}\bigl(1+(a-1)\alpha_p\bigr),
 \qquad
       \operatorname{Var}_\mu(w_\lambda)=Z_{\lambda^2}-Z_\lambda^2.
                                                                    \tag{5}
\]
If \(c>0\), \(m\le3\), and \(\alpha_p\le1/2\), then, with absolute constants for the displayed choices of \(\lambda\),
\[
          Z_\lambda-1=\Theta(s),\qquad
          \operatorname{Var}_\mu(w_\lambda)=\Theta(s),
                    \qquad s=\sum_{p\mid n}\alpha_p.          \tag{6}
\]
For example, the upper variance bound follows from
\((w_\lambda-1)^2\le(C-1)^2\mathbf1_{\{J>0\}}\).
For a lower bound, condition on all indicators except one: its conditional variance is at least \((\lambda-1)^2\alpha_p(1-\alpha_p)\). Choose a base of largest \(\alpha_p\), at least \(s/m\). The bounds for the mean follow by expanding (5).

Conditional-address samples provide normalizer-ratio identities, but they keep this same small-correction scale. For \(\lambda,\gamma\in[1,3]\),
\[
 \mathbb E_{\nu_\lambda}(\gamma/\lambda)^J=\frac{Z_\gamma}{Z_\lambda},
 \quad
 \operatorname{Var}_{\nu_\lambda}((\gamma/\lambda)^J)
   =\frac{Z_{\gamma^2/\lambda}}{Z_\lambda}
                      -\left(\frac{Z_\gamma}{Z_\lambda}\right)^2.       \tag{7}
\]
In particular \(\mathbb E_{\nu_\lambda}\lambda^{-J}=1/Z_\lambda\).
For distinct fixed \(\lambda,\gamma\) the variance in (7) is \(\Theta(s)\); as the two parameters approach, both the correction and its standard deviation shrink proportionally to \(|\gamma-\lambda|\). This follows either by expansion of the finite product or by the same conditional-variance argument. The formulas are actual estimators, not a claim that small absolute error in these means is free.

## Reusing every pair of ordinary addresses

Draw \(T\ge2\) independent ordinary addresses. For two addresses define
\[
 h(x,y)=\lambda^{J(x,y)},\qquad
 J(x,y)=\#\{p\mid n:x=y\bmod p\},\qquad
 U_T=\binom T2^{-1}\sum_{i<j}h(X_i,X_j).                    \tag{8}
\]
On a full-uniform seed, each conditional row mean is constant:
\(\mathbb E[h(x,Y)]=Z_\lambda\) for every admissible \(x\).
Indeed, its reduction at each base is one of the \(D_p\) equally likely values. Consequently
\[
 \mathbb E U_T=Z_\lambda,\qquad
 \operatorname{Var}(U_T)=
                 \frac{Z_{\lambda^2}-Z_\lambda^2}{\binom T2}.           \tag{9}
\]
Disjoint pairs are independent. Two pairs sharing an index have zero covariance after conditioning on that address, precisely because the conditional means are constant. This proves (9), including all repeated-prime lifts. The same assertion is not made for a seed whose address law lacks full uniformity.

The apparent quadratic pair inventory is unnecessary when a verified factor is an acceptable alternate output. There is a deterministic algorithm which, given the \(T\) canonical addresses, returns a proper factor of \(n\) or the exact statistic (8), in \(\widetilde O(T\,\operatorname{poly}(L))\) bit work, where the tilde also hides logarithms of \(T\).

Sort the addresses, retain the multiplicities \(a_1,\ldots,a_q\) of their distinct canonical representatives \(x_1,\ldots,x_q\), and form
\[
                         F(Z)=\prod_{i=1}^q(Z-x_i)
                                      \quad\hbox{in }(\mathbb Z/n)[Z].
\]
A product tree and multipoint remainder tree compute all
\[
                         F'(x_i)=\prod_{j\ne i}(x_i-x_j)\pmod n.
                                                                    \tag{10}
\]
These computations use monic polynomial division. Fast polynomial arithmetic over \(\mathbb Z/n\) therefore needs no inverses of unknown nonunits; integer convolution and monic Newton division give the displayed bit bound on this ring as well.

Compute \(\gcd(F'(x_i),n)\) for each \(i\). If one is a nonunit, scan that one representative against the other distinct representatives. At least one difference is a nonunit, because (10) is a nonunit product. It has
\[
                         0<|x_i-x_j|<n,
\]
so \(\gcd(x_i-x_j,n)\) is strictly between one and \(n\). This is a proper factor even if \(n\) has repeated prime powers, or the gcd of the whole derivative with \(n\) was \(n\). The scan costs only \(O(T\,\operatorname{poly}(L))\), is performed at most once, and terminates with the factor.

If every derivative value is a unit, all differences between distinct representatives are units. Their pair terms in (8) are exactly one. Canonically identical pairs have \(J=m\). Thus the exact answer is simply
\[
                U_T=1+(\lambda^m-1)
                          \frac{\sum_{i=1}^q\binom{a_i}{2}}{\binom T2}.
                                                                    \tag{11}
\]
The algorithm never needs to identify the prime bases in order to compute this answer. A factor exit is an alternate successful output; (9) is the unconditional variance of the mathematical statistic, not a claim that censoring exits preserves an unbiased sample.

## The resulting cost and its scope

For fixed nontrivial \(\lambda\), equation (9) gives standard deviation \(O(\sqrt{s}/T)\). A sample size \(T\) of order \(s^{-1/2}\) therefore estimates the small correction \(Z_\lambda-1\) to a fixed relative error at fixed confidence. A supplied lower bound \(s_0\le s\) permits the sufficient choice \(T=O(s_0^{-1/2})\); the formula does not itself reveal \(s\). The factor-or-statistic algorithm makes their processing nearly linear. This improves the direct single-record empirical mean, whose variance is \(\Theta(s/T)\).

This scale has a concrete factor interpretation. At a full-uniform seed, the probability of no repeated reduction at a particular base \(p\), for \(T\le D_p\), is at most
\(\exp[-T(T-1)/(2D_p)]\).
For another base \(q\), the probability that any sampled pair matches at both bases is at most
\(\binom T2/(D_pD_q)\).
Taking \(T\) a sufficiently large constant times \(\sqrt{D_p}\) gives constant probability of a match at \(p\) that is not a match at \(q\), provided \(D_q\) is sufficiently large. That pair has a proper gcd and is detected by (10). No same-address conditional root draw is being assumed.

Conversely, the union bound for ordinary independent samples gives
\[
          \Pr(\text{some pair matches at any base})
                         \le\binom T2\sum_{p\mid n}D_p^{-1}.    \tag{12}
\]
On balanced squarefree two-base inputs, Hasse's bound and
\(D_p=(\#E_d(\mathbb F_p)/4-c_p)/2\), \(c_p\in\{0,1,2,4\}\),
give \(s=\Theta(n^{-1/2})\). The birthday scale is therefore numerical \(n^{1/4}\), not \(L_n[1/4,O(1)]\). A bank of \(L_n[1/4,O(1)]\) independent records has negligible probability in (12). These statements concern this actual independent-record collision mechanism, not every possible arithmetic coupling of the source.

The fine scalar needed for the root-test decoder remains more demanding. Even granting its unknown address count \(N_0\), rounding \(nN_0B_c\) when \(N_0=\Theta(n)\) asks for error \(O(1/n)\) in \(Z_\lambda\). The root-mean-square cost furnished by (9) is then \(T\) of order \(n\sqrt{s}\), which is \(n^{3/4}\) in the balanced case. A proper factor is normally found much earlier by the same batch operation. This calculation is an invoice for the displayed estimators, not an impossibility theorem for other estimators.

The acquired gains are the exact constant-cost posterior coupling, integration of the auxiliary root word, normalizer-ratio estimators, and the near-linear factor-or-pair-statistic operation. They do not supply a fine normalizer or an all-input quarter-exponent factoring algorithm.
