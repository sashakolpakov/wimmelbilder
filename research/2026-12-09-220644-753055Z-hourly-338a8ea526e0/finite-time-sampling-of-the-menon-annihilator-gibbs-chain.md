# Finite-time sampling of the Menon annihilator Gibbs chain

Let \(n>1\) be odd, \(L=1+\lceil\log_2n\rceil\), and let \(T\ge0\) be a binary integer. Define
\[
 {\cal R}_n=\{r\bmod n:\gcd(r-1,n)=1\},\qquad
 {\cal A}_n=\{(b,r)\bmod n:br=0,\ r\in{\cal R}_n\}.
 \tag{1}
\]
Start at \(r_0=0\). One sweep first draws \(b_j\) uniformly among the annihilators of \(r_{j-1}\), then draws \(r_j\) uniformly from the admissible values annihilated by \(b_j\). There is an exact sampler of the physical residue \(r_T\), without factors and without generating the intervening path, of expected bit cost
\[
 E(\min\{T,n\}+2)\operatorname{poly}(L,\log(T+1)),\qquad
 E(X)=\exp\!\left(O\!\left((1+\log(2X))^{2/3}
                     (1+\log\log(3X))^{1/3}\right)\right).
 \tag{2}
\]
For \(T=0\) return zero. For \(T\ge1\), the actual last pair \((b_T,r_T)\) has the same invoice: sample \(r_{T-1}\) by the theorem and perform one literal sweep. The construction does not sample the endpoint conditioned on an event, its first hitting time, or the whole path.

The stationary \(r\)-law is the critical unit-action law after the change \(a=t^2(r-1)\) at any supplied unit row \(t\). Its scalar normalization is Menon's identity, but (2) is a finite-time operation, not an exact stationary sampler. In particular the known value \(\tau(n)=4\) on squarefree semiprimes does not remove the time parameter. [Menon's scalar and local critical law](menons-normalizer-for-a-critical-unit-action.md)

## 1. The two elementary conditional draws

Given \(r\), put \(g=\gcd(r,n)\), draw \(u\) uniformly modulo \(g\), and set \(b=(n/g)u\bmod n\). This is uniform on all solutions of \(br=0\).

Given \(b\), put \(h=\gcd(b,n)\), draw \(v\) uniformly modulo \(h\), and set \(r'=(n/h)v\bmod n\). Reject unless \(r'-1\) is a unit. At a prime where \(n/h\) is divisible by that prime every proposal passes; at the other primes the local acceptance is \(1-1/p\). Thus acceptance is at least \(\varphi(n)/n\ge1/(L+1)\), with no need to evaluate that totient. These are exact polynomial-expected-time conditional draws over all prime powers.

The uniform law on \({\cal A}_n\) is stationary for the two-coordinate Gibbs chain. Its \(r\)-marginal is
\[
 \mu_n(r)=\frac{\gcd(r,n)}{\varphi(n)\tau(n)}
                    {\bf1}_{r\in{\cal R}_n}.                    \tag{3}
\]
Indeed \(r\) has exactly \(\gcd(r,n)\) annihilators; Menon's identity gives their total. Neither the elementary sweep nor the finite-time sampler evaluates \(\varphi(n)\) or \(\tau(n)\). At a supplied unit \(t\), returning \(a=t^2(r_T-1)\) gives the corresponding physical finite-time action, while leaving that supplied row unchanged.

## 2. Explicit prime-power transition matrices

For the proof write \(p^e\Vert n\). Let \(j=\min(v_p(r),e)\) and \(k=\min(v_p(b),e)\). Conditional on depth \(j\), the first draw has
\[
 \Pr(k=e-j+s)=(p-1)p^{-s-1}\quad(0\le s<j),\qquad
 \Pr(k=e)=p^{-j}.                                             \tag{4}
\]
The first family is empty at \(j=0\), when \(b=0\). Given \(k<e\), the second draw is uniform on multiples of \(p^{e-k}\), since \(r'-1\) is automatically a unit. Hence
\[
 \Pr(j'=e-k+s)=(p-1)p^{-s-1}\quad(0\le s<k),\qquad
 \Pr(j'=e)=p^{-k}.                                            \tag{5}
\]
At \(k=0\) this says \(r'=0\). Given \(k=e\), the second draw is uniform on \({\cal R}_{p^e}\), so instead
\[
 \Pr(j'=0)=\frac{p-2}{p-1},\qquad
 \Pr(j'=\ell)=p^{-\ell}\ (0<\ell<e),\qquad
 \Pr(j'=e)=\frac{p^{1-e}}{p-1}.                               \tag{6}
\]
These positive rational formulas give a stochastic matrix \(K_p\) of size \(e+1\le L+1\) in polynomial bit work once \(p\) is named. Its stationary depth law is
\[
 \pi_p(0)=\frac{p-2}{(e+1)(p-1)},\quad
 \pi_p(\ell)=\frac1{e+1}\ (0<\ell<e),\quad
 \pi_p(e)=\frac{p}{(e+1)(p-1)}.                               \tag{7}
\]
This also follows directly from (3).

The matrix is reversible and positive semidefinite in \(L^2(\pi_p)\). Under the uniform joint law on the local set \({\cal A}_{p^e}\), the two successive conditional expectations are adjoints. For a function \(f\) of \(r\), the quadratic form of their composition is
\(\mathbb E_b|\mathbb E[f(r)\mid b]|^2\ge0\). Functions depending only on the depth are invariant under this composition by (4)--(6), giving the assertion for \(K_p\). All its eigenvalues therefore lie in \([0,1]\).

After any positive number of sweeps, conditional on its depth the physical \(r\) is uniform in its allowed stratum. At depth zero this means the units with \(r\ne1\bmod p\); at an intermediate depth it means all residues with that exact valuation; at depth \(e\) it means zero. The second conditional draw has this property for each \(b\)-depth, so induction proves it. CRT makes the local chains and their endpoint depths independent.

## 3. Escape bounds and ordinary bit precision

Starting at depth \(e\), a unit \(b\), of probability \(1-1/p\), forces the next \(r\) to be zero. Until the first departure the same statement applies. Consequently
\[
 \eta_p(T):=1-(K_p^T)_{ee}\le\min\{1,T/p\}.                    \tag{8}
\]
This is a bound on the endpoint being different from zero, proved by a first-departure union bound; endpoint equality does not assert that the intervening path stayed at zero.

Positive semidefiniteness gives the complementary guard
\[
 (K_p^T)_{ee}\ge\pi_p(e)\ge\frac1{e+1}.                       \tag{9}
\]
For example, the spectral expansion of this diagonal entry has constant contribution \(\pi_p(e)\) and nonnegative other contributions. Every entry also has the uniform lower bound
\[
 K_p(j,\ell)\ge p^{-2e},\qquad
 (K_p^T)_{j\ell}\ge p^{-2e}\quad(T\ge1).                      \tag{10}
\]
To prove the first inequality, choose \(b=0\) in (4), of probability \(p^{-j}\ge p^{-e}\), and use (6), each of whose probabilities is at least \(p^{-e}\). The powered inequality follows by stochastic averaging against the last step. Thus all positive endpoint and conditional-stratum probabilities have polynomial logarithmic guards.

No rational denominator of \(K_p^T\) is formed. Round nonnegative matrix entries and products downward to a dyadic grid of mesh \(2^{-s}\); the approximants remain substochastic. In maximum row \(\ell_1\) norm the product error is at most the sum of operand errors plus \((e+1)2^{-s}\). Binary powering therefore has error at most \(C T(e+1)2^{-s}\), using \(O(\log(T+1))\) products. Taking
\[
 s=h+\lceil\log_2(T+1)\rceil+\lceil\log_2(e+1)\rceil+O(1)
 \tag{11}
\]
gives certified absolute \(2^{-h}\) enclosures in polynomial bit work. Compute \(\eta_p(T)\) as the sum of the off-diagonal entries in row \(e\), rather than by cancellation against one. The bounds (9)--(10) pay all conditional divisions and categorical draws with \(O(L)\) extra guard bits. Successive enclosures against fresh uniform binary tapes implement the exact coins with geometric ambiguity tails and polynomial expected arithmetic work.

This precision method and the prime-power endpoint decomposition are related to the earlier [primitive-row Gibbs batch](semiprime-recovery-2026-12-01/endpoint-bridges-and-primitive-row-gibbs-updates.md#4-an-acquired-binary-time-endpoint-sampler-on-every-odd-modulus). That chain refreshes a primitive projective row when the annihilator vanishes. Here (6) refreshes \(r-1\) to a unit, producing a different stationary law and transition matrix.

## 4. Exact prime selection and physical completion

Assume \(T\ge1\), and put \(k=\min(T,n)\). The independent endpoint events with probabilities \(\eta_p(T)\) satisfy \(\eta_p(T)\le k/p\): (8) proves this for \(T<n\), and for \(T\ge n\) use \(1\le n/p\). Their complements have the public guard (9). At a named prime division finds \(e\), and (4)--(11) evaluate its event probability with polynomial absolute-precision cost.

Apply the first envelope of the [exact prime-selection theorem](exact-selection-of-prime-divisors-from-interval-occupancy-coins.md#two-envelopes). It samples precisely the independent list of prime bases at which the final \(r\) is nonzero, including each full prime power, in expected work \(E(k+2)\operatorname{poly}(L,\log(T+1))\). All long discovery paths are charged, including paths that discover a prime which is not retained. This is an unconditional exact list, not a free list conditioned on being nonempty.

At a selected \(p\), draw \(\ell<e\) with probabilities \((K_p^T)_{e\ell}/\eta_p(T)\). At \(\ell=0\), draw a uniform unit and reject the class \(r=1\bmod p\); acceptance is \((p-2)/(p-1)\ge1/2\). At \(0<\ell<e\), set \(r=p^\ell u\) with \(u\) uniform in \(U(p^{e-\ell})\). On the unfactored complement of all selected full powers set \(r=0\). CRT returns the actual residue \(r_T\). The stratum-uniformity statement proves the complete endpoint law, not merely its gcd. Every output and all local arithmetic have polynomial bit size.

To return the actual last pair for \(T\ge1\), run this endpoint procedure at time \(T-1\), then perform exactly the two conditionals of Section 1 once and return their \(b,r\). In contrast, sampling \(r_T\) and then a fresh uniform annihilator of that final \(r_T\) need not reproduce the last-pair law of a nonstationary run. The latter replacement is not used. This completes the proof of (2) for both output contracts.

## 5. The exact semiprime time scale

At \(e=1\), order the two depth states as \(r=0\), \(r\ne0\). The off-diagonal transition probabilities are
\[
 A_p=\frac{p-2}{p(p-1)},\qquad B_p=\frac1{p-1}.
 \tag{12}
\]
The stationary zero probability is \(\pi_p(1)=p/[2(p-1)]\), and the other eigenvalue is \(1-A_p-B_p=1-2/p\). Starting at zero gives the exact formula
\[
 \eta_p(T)=\frac{p-2}{2(p-1)}
                    \left[1-(1-2/p)^T\right].                 \tag{13}
\]
For \(n=pq\) with distinct odd primes, the probability that the endpoint has a proper gcd is
\[
 \eta_p(T)+\eta_q(T)-2\eta_p(T)\eta_q(T)
                \le T(1/p+1/q).                              \tag{14}
\]
The stationary proper-gcd probability is
\((pq-p-q)/(2(p-1)(q-1))\), which is bounded below by an absolute positive constant. Thus times small compared with both hidden primes do not give the critical stationary law through this construction, even when its Menon normalizer four is supplied.

Conversely, \(T=\lceil\sqrt n\rceil\) makes (13) bounded below at the smaller prime, and (14)'s left side is at least that prime's \(\eta_p(T)\), since the other \(\eta\) is at most one half. This is only an interpretation of the acquired endpoint invoice: (2) at that time is not \(L_n[1/4,O(1)]\). No faster stationary sampler, useful-output conditioning, or general complexity lower bound follows. The construction and proofs use no arithmetic experiment.

## 6. A coherent bank at written times, including the actual pairs

Supply a finite list of positive binary times. Sort and coalesce it into
\(1\le t_1<\cdots<t_m=T_*\), retaining the original positions. There is an exact joint sampler of
\[
             ((b_{t_1},r_{t_1}),\ldots,(b_{t_m},r_{t_m}))
 \tag{15}
\]
from one run of the chain started at \(r_0=0\), with expected work
\[
 E(\min\{T_*,n\}+2)\operatorname{poly}(L,m,\log(T_*+1)).
 \tag{16}
\]
Repeated times return copies of the same pair. An empty list needs no draw, and a request for \(r_0\) returns zero; no \(b_0\) is defined. The list is supplied before this draw. Formula (16) does not provide adaptive queries to a retained, partially observed run.

Write \(t_0=0\), \(\Delta_i=t_i-t_{i-1}\). At \(p^e\), let \(A_{jk}\) denote (4), and let \(B_{k\ell}\) denote (5)--(6). If the previous observed \(r\)-depth is \(j\), the next observed pair has depth transition
\[
 H_{\Delta_i}(j;k,\ell)
       =\sum_{s=0}^e(K_p^{\Delta_i-1})_{js}A_{sk}B_{k\ell}.
 \tag{17}
\]
The case \(\Delta_i=1\) uses the exact identity matrix. This keeps the actual annihilator drawn just before that observed \(r\), including adjacent requested times.

Use the local baseline event that every observed \(b\) is a unit. A unit \(b\) forces its following \(r\) to be zero, so the baseline pair depths are always \((k,\ell)=(0,e)\). Starting from an observed zero \(r\), the probability of a baseline pair after gap \(\Delta_i\) is
\[
 \beta_i=(1-1/p)(K_p^{\Delta_i-1})_{ee}
                \ge(1-1/p)\pi_p(e)=\frac1{e+1}.
 \tag{18}
\]
For the zero exponent in this formula, the diagonal entry is one and the same bound holds. The probability of the whole baseline bank is \(\prod_i\beta_i\), hence at least \((e+1)^{-m}\). Let
\(\zeta_p=1-\prod_i\beta_i\) be the probability of a nonbaseline bank.

There is still only a \(T_*/p\) activation envelope. Before the first nonunit \(b\) anywhere in the first \(T_*\) sweeps, the state \(r\) remains zero, and each next \(b\) is uniform modulo \(p^e\). Its nonunit probability is \(1/p\). An observed nonunit \(b\) requires such a first event, proving
\[
 \zeta_p\le\min\{1,T_*/p\},\qquad
             1-\zeta_p\ge(e+1)^{-m}.                          \tag{19}
\]
In fact \(\zeta_p\ge1/p\), since the unit probability at even the first observed time is at most \(1-1/p\).

The first prime-selection envelope now acquires the independent list of nonbaseline bases with the invoice (16). At a named prime all the matrices in (17) have polynomial dimension and binary exponent descriptions. Evaluate the activation through the positive first-deviation expansion
\[
          \zeta_p=\sum_{i=1}^m(1-\beta_i)
                                      \prod_{h<i}\beta_h.
 \tag{20}
\]
The complement guard costs only \(O(m\log(L+1))\) bits. Each first-deviation weight is at least \((e+1)^{-(i-1)}/p\). Every positive entry of (17) has an \(O(L)\)-bit logarithmic guard: use (10) when the exponent is positive, and exact zeros or ones when it is zero, then (4)--(6). Thus binary powering, products, all conditional choices, and exact lazy coins cost polynomial work in the parameters of (16).

At a selected base choose its first nonbaseline index \(i\) with the weights in (20). Earlier pair depths are \((0,e)\). At index \(i\), draw \((k,\ell)\) from \(H_{\Delta_i}(e;k,\ell)\) restricted to \(k>0\), dividing by \(1-\beta_i\). Thereafter use the unrestricted transitions (17), carrying forward each observed \(\ell\). This is exactly the local Markov skeleton conditioned on having a nonbaseline observation. At an unselected base all observed pairs have their baseline depths.

It remains to return physical values, not just depth tables. Conditional on the observed depths, the observed \(b\)'s are independent uniform residues in their respective valuation strata, and the observed \(r\)'s are independent uniform residues in their allowed strata from Section 2. This follows because a uniform annihilator depends on the preceding \(r\) only through its depth, while the following \(r\)-conditional depends on \(b\) only through its depth. After conditioning on the two depths, both actual value laws are uniform; the same assertion composes across a positive gap. At adjacent times the previous \(r\) is of course the already returned residue, and its actual value introduces no further dependence once its depth is fixed.

Generate these residues at the selected full prime powers. On their unfactored complement set every observed \(r\) to zero and draw each observed \(b\) independently and uniformly from the units. Conditional on the entire baseline event these unit values remain independent: each forces the next state to zero, and later baseline probabilities depend on no particular unit value. Uniform unit rejection and CRT have polynomial expected cost. Joining the local records proves (15)--(16). Projecting away the \(b\)'s gives the coherent written-time \(r\)-bank as well. No number of intervening steps or unwritten query outcomes is included for free.
