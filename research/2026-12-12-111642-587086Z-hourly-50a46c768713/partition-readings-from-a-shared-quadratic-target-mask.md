# Partition readings from a shared quadratic target mask

One row of a quadratic-target experiment has an unconditional partition function equal to a filtered sum of reciprocals of squarefree divisors. When the public tags have just one binary relation among their native sign columns, one fine reading gives a factor by integer rounding. Two readings at adjacent larger row counts permit constant absolute errors on both partition functions. This result was developed jointly with the author of the shared-mask construction. Here the observable to be averaged is already a nonnegative rational function of a Haar unit. The cost of evaluating that function on one parent differs from the cost of estimating its mean.

## The one-row partition function

Let \(n>1\) be odd. After ordinary primality and perfect-power tests we may assume \(s=\omega(n)\ge2\). Write \(p\mid n\) for the distinct prime bases and \(\operatorname{rad}(n)\) for their product. Let \(g_1,\ldots,g_d\) be supplied units. For one row a shared Haar unit parent \(U\bmod n\) has two sites \(U,U^2\) in a monic quadratic with independent uniform lower coefficients. The masked targets are \(1\) and \(\prod_j g_j^{b_j}\) with independent fair bits. A unit evaluation at each native prime power is multiplied by a fresh Haar unit square, while a nonunit is replaced by a fresh Haar unit. Bits, masking randomness and coefficients are fresh between rows. All partition values below are likelihoods relative to independent Haar-unit readings, with the tags held fixed. [Shared target masks and a partial totient on arbitrary moduli](https://github.com/sashakolpakov/wimmelbilder/blob/f1c01adb19d18dc3173bfd381af6bada3023893f/research/2026-12-12-111212-256241Z-hourly-b1edace3697f/shared-target-masks-and-a-partial-totient-on-arbitrary-moduli.md)

Define \(C(U)=\{p\mid n:U=1\bmod p\}\), \(M_{jp}\in\mathbb F_2\) by \((-1)^{M_{jp}}=(g_j/p)\), and use a subset \(J\) also for its indicator vector. The conditional one-row likelihood and the unconditional \(h\)-row partition function are
\[
 w(C)=\sum_{\substack{J\subseteq C\\ MJ=0}}\prod_{p\in J}(1-1/p),
 \qquad Z_h=\mathbb E_{U\ {\rm Haar\ unit}} w(C(U))^h .
\]
Indeed distinct field sites give mean likelihood one. At a coincident prime it is \(1+(1-1/p)(-1)^{\sum_j b_jM_{jp}}\). Averaging the product over the bits keeps exactly the subsets with zero column sum. The field calculation applies to every prime power because the native likelihood only uses reduction modulo \(p\).

Each \(p\) lies in \(C\) independently with probability \(1/(p-1)\). Thus, for *every* tag panel, interchange of the finite sum and expectation gives
\[
 \boxed{\displaystyle
 Z_1=\sum_{\substack{D\mid\operatorname{rad}(n)\\
                         (g_j/D)=1\text{ for every }j}}\frac1D .}       \tag{1}
\]
Here the symbols are Jacobi symbols and the \(D=1\) term is one. The cancellation \((1-1/p)/(p-1)=1/p\) accounts for the unit prior.

In particular one may evaluate \(w(C)^h\) exactly on a fresh Haar parent without knowing the factors of \(n\). Generate the unit by gcd rejection, trial-divide \(\gcd(U-1,n)\), and form the sum only on its distinct prime bases. Ordinary trial division on a nontrivial integer tests candidates no larger than its largest prime divisor, up to a constant, using at most \(O(L)\) repeated successful divisions for \(L=\lceil\log_2(2n)\rceil\). The bound also covers \(U=1\), where the gcd is \(n\). The expected sum of the discovered prime bases is \(\sum_{p\mid n}p/(p-1)\le3s/2\). The expected number of subsets is \(\prod_{p\mid n}(1+1/(p-1))\le 1+s\), by ordering the odd primes. Both estimates are independent of the multiplicities of the native primes. Each summand denominator divides \(\operatorname{rad}(n)\), so the power and all local Jacobi computations have polynomial bit length in \(h,L,d\) and the supplied tag lengths. The expected cost per score is polynomial in these parameters.

There are two other interpretations of (1), suggested in the arithmetic-support review. For \(a=\prod_jg_j^{b_j}\) let \(N_a\) count triples satisfying \(x^2+y^2-az^2=1\bmod n\). At \(p\), the binary form \(x^2+y^2=t\) has \(p-\chi_p(-1)\) points when \(t\ne0\), and \(p+(p-1)\chi_p(-1)\) at zero. Summing over \(t=1+az^2\) gives \(p^2+p\chi_p(a)\). Every solution has a unit gradient coordinate modulo \(p\), giving \(p^{2(e-1)}\) lifts modulo \(p^e\). CRT and mask orthogonality therefore give \(N_a=n^2\prod_{p\mid n}(1+\chi_p(a)/p)\) and \(\mathbb E_b N_a=n^2 Z_1\). An actual unbiased score for \(Z_1\) uses one uniform ambient residue \(v\), factors \(\gcd(v,n)\) by expected-polynomial trial division as above, and returns \(2^{\dim\ker M_v}\) for the matrix restricted to those prime columns. This counts the surviving subsets, each included with probability \(1/D\). In the one-relation case below it is exactly \(1+\mathbf1_{D\mid v}\). The ternary identity specifies an ensemble count; the ambient algorithm samples one score.

## One fine reading or two constant-error readings

Suppose the kernel of \(M\) is one-dimensional with a nonempty proper support \(J\). Put
\[
       D=\prod_{p\in J}p,\qquad V=\prod_{p\in J}(p-1),\qquad c=V/D .
\]
Then \(w(C)=1+c\,{\bf1}_{J\subseteq C}\) and
\[
     Z_h=1+\frac{(1+c)^h-1}{V}.                                      \tag{2}
\]
One reading of \(Z_1\) within \(1/(4n)\) yields the proper integer divisor \(n/D\) by rounding \(n(Z_1-1)\), including when \(n\) has repeated prime factors. This conclusion uses no small-prime strip or prior bound on \(c\). It requires \(O(L)\) ordinary fractional bits.

For a constant absolute error threshold, first trial-divide primes up to \(4L\), returning a factor when found. On the remaining composite \(c\ge1-\sum_{p\mid n}1/p\ge3/4\). Take \(h=32L\). From (2) one obtains
\[
    \frac{Z_{h+1}-1}{Z_h-1}
       =1+c+\frac{c}{(1+c)^h-1}.                                    \tag{3}
\]
Let the two readings have arbitrary additive errors of magnitude at most \(1/4\). Write \(H=(1+c)^h\); then \(H\ge(7/4)^{32L}>2^{16L}\), \(Z_h-1=(H-1)/V>1\), and the true ratio in (3) is at most 3. Perturbing its numerator and denominator changes this ratio by at most \(2V/(H-1)\). Hence the measured ratio minus one differs from \(c\) by at most \(3n/(H-1)<1/(4n^2)\). Continued fractions recover \(c\) uniquely among rationals of denominator at most \(n\). Its reduced denominator divides \(D\) and exceeds one because \(0<V<D\). Since \(D\) is proper, this denominator is a verified factor. Both readings use \(O(L)\) total magnitude and fractional bits at this precision on the successful setup. On other setups loose caps such as \(O(hL)\) magnitude bits suffice since \(w(C)\le2^s\); all candidate splits are checked by division.

To obtain the tag setup on an arbitrary remaining composite, take \(d\) uniformly from \(1,\ldots,L\), then take independent uniform unit tags. At \(d=s-1\), CRT gives a uniform binary matrix. With probability at least \(1/2\) it has full row rank; its one-dimensional kernel then has a uniformly random nonzero support, proper with probability at least \(2/3\). A successful setup thus has probability at least \(1/(3L)\). No matrix or kernel certification is needed to try the decoders. Use fresh tags after an unverified output and recurse after a split. The one-row result asks for absolute accuracy \(1/(4n)\); the adjacent-reading result asks for absolute accuracy \(1/4\) at **both** counts with the **same** tags. Given the requested readings, the external work is polynomial per attempt.

## The information in sampled scores

On a successful fixed setup an actual Haar-unit score differs from one only when every prime of \(D\) divides \(U-1\), with probability \(1/V\) at every \(h\ge1\). The variance of one score is precisely \((V-1)(Z_h-1)^2\). Reusing the parent for both scores or changing the row count after looking at previous scores leaves this rare event unchanged. Any \(k\) independent parents miss it throughout with probability \((1-1/V)^k\); at a stopping time the hit probability is bounded by the expected number of fresh parents divided by \(V\). These are bounds for seeing a change in the sampled scores. Other arithmetic performed on a parent or the input can have different information.

For example, on balanced odd semiprimes with a singleton support, \(V\asymp\sqrt n\). For \(h=o(\log n)\), equation (2) gives \(0<Z_h-1\le2^h/V=o(1)\). On every such successful setup a response of one is therefore admissible at the constant \(1/4\) error threshold for all sufficiently large inputs. Low row count prices a single score and can lower the bit length of its partition reading. It does not give an accurate mean from the ordinary sample average at quarter-scale cost. No unconditional contractor of (1) to \(1/(4n)\), or of both means (3) to \(1/4\), is supplied here.

## Finite controls

A frozen standard-library checker tested six odd moduli, including prime powers as native components, over 546 tag panels and 73,340 parent/panel pairs. It computed the native row averages by explicitly summing over every bit mask, and verified (1) against ordinary squarefree divisor enumeration. All 85 proper one-relation panels passed the one-row integer rounding identity and all 340 endpoint error combinations for (3) using exact rational arithmetic. The protocol, checker and output accompany this manuscript.
