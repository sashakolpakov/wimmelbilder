# Gaussian cofactor sums for global replica scalars

The five-state scalar of [globally normalized replica differences](five-state-scalars-of-globally-normalized-replica-differences.md) can be replaced, at the precision of its factor receiver, by a fixed list of Gaussian-weighted sums over whole prime-power cofactors. The coefficients of the combination are public. The local prime-base dependence disappears after a larger polynomial trial bound. Evaluating the resulting divisor sums on an unfactored input remains an additional operation; this note does not acquire it.

At each current input remove primes through \((2\lceil\log_2(2n)\rceil)^{128}\), at polynomial bit cost, and apply primality and perfect-power tests. In what follows \(n\) denotes a remaining composite with at least two prime bases, \(L=\lceil\log_2(2n)\rceil\ge8\), and \(X=2L\). Every prime divisor of this residual exceeds \(X^{128}\). Write \(D=p^e\parallel n\) for its whole prime powers and \(D_* =\max D\). These are proof coordinates. At a useful binary power
\[
 4D_*^2\log X\le m\le8D_*^2\log X,                              \tag{1}
\]
define, for \(1\le s\le5\) and \(|\ell|\le s\),
\[
 H_{s,\ell}(n,m,t,k)=
 \sum_{D=p^e\parallel n}
   \exp\!\left(-\frac{s\pi^2m}{2D^2}\right)e_t(\ell k n/D).
                                                                    \tag{2}
\]
Thus there are at most 35 displayed scalars, several with zero coefficient in the combination below. Supplying each to absolute error \(X^{-105}\) determines the actual global replica difference character to error less than \(X^{-95}\). Each call uses the original \(n\), the original binary \(m\), and a numerical polynomial-size recording modulus \(t\).

## Removing the local unit mask

Fix a local \(D=p^e\), put \(\alpha=m/D^2\), and use the ordinary difference \(d=x-y\in\{-2,-1,0,1,2\}\). The five-state source gives its exact unnormalized weight
\[
 C_d=\sum_{z\in\mathbb Z,\ p\nmid z} f_d(z/D),\qquad
 f_d(v)=\cos^{2m}(\pi v/D)\cos^{2m}(\pi(v-d)/D),                 \tag{3}
\]
where \(f_d\) is zero outside \(|v|<D/2\) and \(|v-d|<D/2\). Because \(D\) is odd, the integer sites in this open intersection are exactly the ordinary-difference endpoints in that source. No cyclic correlation is substituted.

On its support \(f_d\) is log-concave and symmetric about \(d/2\). Its maximum \(M_d\) satisfies
\[
 M_d=\cos^{4m}(\pi d/(2D))\le e^{-\pi^2\alpha d^2/2}.
\]
The extension by zero has total variation at most \(2M_d\). Comparing an integral with a grid sum on each grid interval shows that a step-\(h\) sum differs from the integral divided by \(h\) by at most this variation. Apply this to the full grid of step \(1/D\) and to its subgrid of step \(p/D\). With \(I_d=\int_{\mathbb R}f_d(v)\,dv\),
\[
 C_d=(1-1/p)D I_d+E_d,\qquad |E_d|\le4M_d.                     \tag{4}
\]
This bound includes \(e=1\), when the excluded grid has step one and is not a fine quadrature. Its absolute error is small relative to the full grid's mass.

For \(\alpha\ge1,D\ge16\), the Gaussian integral
\[
 J_d=\frac{e^{-\pi^2\alpha d^2/2}}{\sqrt{2\pi\alpha}}
\]
satisfies
\[
 0\le J_d-I_d\le\frac{1024\alpha}{D^2}J_d\quad (|d|\le2).       \tag{5}
\]
Here is an explicit uniform estimate. Write \(v=u+d/2\). On \(|u|\le D/4-1\), both cosine arguments have modulus at most \(\pi/4\), and
\(0\le-\log\cos w-w^2/2\le w^4\). The upper Gaussian is
\(e^{-\pi^2\alpha d^2/2}e^{-2\pi^2\alpha u^2}\). Its relative integrated logarithmic remainder is at most
\[
 \frac{3/(4\alpha)+6\pi^2(d/2)^2+4\pi^4\alpha(d/2)^4}{D^2}
 \le \frac{500\alpha}{D^2}.
\]
Use \(1-e^{-r}\le r\) to bound the difference of weights. The complementary Gaussian integral, where \(|u|>D/8\), contributes less than \(\alpha J_d/D^2\) for \(D\ge16,\alpha\ge1\). This proves (5) with room in its constant. The logarithm estimate follows by integrating \(\tan w-w\), using \(\tan w\le2w\) on \([0,\pi/4]\).

Define the universal probability vector
\[
 q_d^{G}(\alpha)=\frac{u^{d^2}}{1+2u+2u^4},\qquad
 u=e^{-\pi^2\alpha/2},\qquad -2\le d\le2.                     \tag{6}
\]
Combining (4)--(5), then normalizing the five entries, gives
\[
 \sum_{d=-2}^2|q_{D,d}-q_d^G(\alpha)|
 \le \frac{4096\alpha}{D^2}+\frac{64\sqrt\alpha}{D},             \tag{7}
\]
provided the right-hand side is at most one. Indeed the raw Gaussian vector has total
\((1-1/p)D(1+2u+2u^4)/\sqrt{2\pi\alpha}\); its relative total absolute perturbation is at most
\(1024\alpha/D^2+16\sqrt\alpha/D\). Dividing by the perturbed total costs at most a factor four when this latter bound is at most one half. Our application is well inside this range.

For \(\alpha\le200\log X\), the roughness \(D>X^{128}\) makes (7) smaller than \(X^{-120}\). For \(\alpha>200\log X\), use the existing local bound \(\Pr(x\ne y)\le1024e^{-\alpha}\) and the five-state conditioning bound. The actual five-state vector and (6) are each close to the point mass at zero, with combined total absolute error at most \(8192e^{-\alpha}<X^{-196}\). This branch does not require a relative Gaussian approximation at an arbitrarily cold temperature. There are at most \(L\) components. Telescoping products of probability characteristic functions therefore changes the five-state scalar by less than \(X^{-118}\). The earlier five-state truncation separately changes the original global character by at most \(2X^{-109}\).

## A fixed logarithmic expansion

For \(|z|=1\), set \(A=z+z^{-1}\) and \(B=z^2+z^{-2}\). The universal local characteristic function is
\[
 \Phi^G_\alpha(z)=\frac{1+A u+B u^4}{1+2u+2u^4}.                \tag{8}
\]
Under (1), \(u\le X^{-2\pi^2}<X^{-18}\). The numerator and denominator of (8) are positive real numbers. Expanding their logarithms gives
\[
\begin{aligned}
 \log\Phi^G_\alpha(z)={}&(A-2)u-\frac{A^2-4}{2}u^2
       +\frac{A^3-8}{3}u^3\\
 &+\left(B-2-\frac{A^4-16}{4}\right)u^4
       +\left(-AB+4+\frac{A^5-32}{5}\right)u^5+R.              \tag{9}
\end{aligned}
\]
Uniformly in \(|z|=1\), \(|R|\le2^{19}u^6\). For example the difference of the two analytic logarithms has modulus below one on \(|u|=1/8\); the geometric Cauchy remainder through degree five proves this bound for \(|u|\le1/16\). Consequently the sum of all remainders is below
\(2^{19}L X^{-108}<X^{-100}\).

Expand the five displayed coefficients as Laurent polynomials in \(z\), substitute \(z=e_t(kn/D)\), and sum (9) over the whole powers. Every term is a public rational multiple of (2). The sum of the absolute Laurent coefficients over all five powers is less than 64. Thus input errors \(X^{-105}\) change the combined logarithm by less than \(64X^{-105}\). Its exponential differs from the universal product by less than \(4X^{-100}\), including numerical rounding at an additional polynomial number of bits. The true logarithm is nonpositive, so this exponentiation requires no large positive scale. Adding the errors above gives the stated \(X^{-95}\) accuracy for the original global character.

In particular, the finite expansion does not require large-order Newton calculations or numerical degree depending on \(m\). The surviving sums have the public Gaussian weight
\(\exp[-s\pi^2m(n/D)^2/(2n^2)]\) on the cofactor \(n/D\).

## The exact arithmetic rewrite and the source audit

There is a public ordinary-divisor rewrite, but it is not an algorithm for its aggregate. Fix the input parameters of one (2), set
\(F(v)=e^{-s\pi^2m/(2v^2)}e(\ell kn/(tv))\) for integers \(v>1\), and reset \(F(1)=0\). Define
\[
 a_F(d)=
 \begin{cases}
 F(p^a)-F(p^{a-1}),&d=p^a\text{ with }p\text{ prime},\\
 0,&d\text{ is not a prime power},
 \end{cases}
 \qquad a_F(1)=0.
\]
Then telescoping separately at each prime gives the exact identity
\[
 H_{s,\ell}(n,m,t,k)=\sum_{d\mid n}a_F(d).                     \tag{10}
\]
At any written \(d\), integer-root and primality tests recognize its prime-power case, recover the prime base, and compute \(a_F(d)\) to fine absolute accuracy in polynomial bit work. Formula (10) therefore charges no unknown whole-exponent selector at a supplied address. It still requires summing these computable weights over the divisors of one unfactored integer.

The following acquired operations do not perform that sum.

* [Joint hard cusp sums over resonant divisors](joint-hard-cusp-sums-over-divisors-of-a-resonant-integer.md) uses a supplied factored subproduct. Its score/residue dynamic program starts with one transition per supplied prime power. It avoids enumerating divisors after this data is given, and does not acquire those data from an arbitrary integer.
* [Matched local densities of grid-size progressions](matched-local-densities-in-progressions-of-grid-sizes.md) truncates coefficients such as \(J_2(d)/d^{10}\), using their summable absolute tail. In (10), already \(a_F(p)=F(p)\) on prime addresses has no decay as \(p\) grows. Substituting (10) into a summatory identity does not inherit that tail estimate, nor does a matched signed comparison give the absolute level at the fixed \(n\).
* [Fixed-order angle grids](fixed-order-angle-grids-and-cyclotomic-factor-recovery.md) explicitly charges its complete-grid readings. Its Euler product is a receiver for factoring, not a factor-free fine evaluator of arbitrary divisor sums. [Adaptive Fejér evaluation](adaptive-fejer-evaluation-on-uniform-strides.md) supplies a different positive truncation with a uniform-stride mean-work guarantee; its expensive selected arcs are charged separately.
* [Prime-size-gated product sampling](sampling-product-congruences-by-prime-size.md) pays for searches by the probability of opening a prime range. It does not return a fine normalizer or a conditional nonempty hidden-prime sample for free. In particular the active weights in (2) are controlled by \(m/D^2\), rather than by a fixed inverse power of the prime base.

For a prime recording modulus \(t\) coprime to \(n\), finite multiplicative Fourier expansion rewrites \(e_t(\ell kn/D)\) as a numerical \(O(t)\) combination of characters \(\chi(D)\). This is a public change of basis on \(U(t)\). It leaves weighted whole-prime-power character sums on \(n\); it does not evaluate them. A Mellin representation or a polynomial approximation in \(\log D\) likewise leaves additive prime-factor statistics. The identity \(\sum_{D\parallel n}\log D=\log n\) pays that single unweighted first moment, not the modulated Gaussian statistics above. If \(t\) has a nontrivial gcd with the current composite, that gcd is instead a verified split.

With a supplied complete factorization, all the sums in (2) are finely computable in polynomial bit work. The first operation not supplied by these sources is the aggregate (10), or equivalently the whole-power sum (2), on an unfactored \(n\). No impossibility statement about another contractor follows.

## The uniform supplier contract

For a factor-free consequence, require the evaluator for (2) to have a public uniform cost bound on every \(m\) in the \(O(L)\) dyadic menu of the global visibility theorem and on all requested recording primes and frequencies. Accuracy \(X^{-105}\) is required when (1) holds; answers outside that promise may be arbitrary. The correct entry cannot be recognized using hidden factors. The same cap is therefore required at incorrect entries. Every (2) is mathematically defined there, even though the approximation proof applies only at (1).

Use a fixed dyadic output format with polynomially many bits, and reject a menu entry whose returned value has modulus greater than \(L+1\). Accurate valid answers have modulus at most \(L+X^{-105}\). The resulting logarithmic combinations have magnitude \(O(L)\) even at invalid entries, so their exponentials and subsequent capped-list tests also have polynomial bit cost.

The scalar composition above and the list/CRT factor receiver in the five-state source use polynomially many calls and polynomial additional work. Randomized error guarantees must be amplifiable over the full query batch. A merely expected-time guarantee must be uniform on that batch so that public timeouts, Markov's inequality and verified restarts apply as in the five-state source. Under this contract an actual \(L_n[1/4,O(1)]\) evaluator would give complete factorization at the same scale after the larger polynomial trial preprocessing. No such evaluator is established here.
