# Sampling a dyadic phase bank from one squared replica lag

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), and let \(m\ge1\) be a binary integer. Assume every prime divisor of \(n\) exceeds \(2m\). At a shared unit low \(u\bmod n\), use the globally normalized replica weight
\[
 |F(u+nJ_1)F(u+nJ_2)|^{2m},\qquad F(z)=\sum_{v^2=1\bmod n^2}e_{n^2}(vz).
\]
Put \(W=2(J_1-J_2)\bmod n\) and \(A=W^2\bmod n\). This note acquires several measurements of the **same** \(A\), without first sampling \(A\). The square and its local Fourier law are those of [the squared-lag source](quadratic-phase-coins-and-interval-bins-of-a-squared-replica-lag.md); its relation to the physical record is in [the conditional square lift](lifting-a-sampled-square-to-a-joint-low-and-physical-lag.md).

Supply a unit \(s\bmod n\), an integer \(q\ge1\) with \(B=2^q<n\), and rational rotations \(\phi_0,\ldots,\phi_{q-1}\). The requested output is one sign vector \(b=(b_0,\ldots,b_{q-1})\in\{-1,1\}^q\). Conditional on the original \(A\), its coordinates are independent with
\[
 \Pr(b_j\mid A)=\frac{1+b_j\cos(2\pi(s2^j A/n+\phi_j))}{2}.                 \tag{1}
\]
Different calls use fresh underlying replicas. No latent square or subsequent conditional query is included in the output.

**Exact supplier.** Write
\[
 h_a=\frac{\binom{2m}{m+a}}{\binom{2m}{m}},\qquad C_m=\sum_{a=-m}^m h_a^2,
 \qquad Z_n=\sum_{d\mid n}d^{-1/2}.
\]
Given any public rational bound \(\kappa\ge2Z_n C_m^{\omega(n)}/\sqrt n\), the bank (1) has an exact sampler with expected bit work
\[
 \bigl[1+\min(1,B\kappa)n^{1/4}\bigr]
 \operatorname{poly}(L,q,\log(2m),\text{rotation bits},\text{bound bits}).       \tag{2}
\]
The bound must be available before factoring; it is not an additional oracle for \(Z_n\). For a supplied upper bound \(\omega(n)\le r\le L\), one may use
\[
 V=(1+\lceil2\sqrt m\rceil)^r,\qquad
 \kappa=2\cdot3^r V/\lfloor\sqrt n\rfloor.                                \tag{3}
\]
The numerical values \(m\) and \(B\) do not occur as inventories in the branch arithmetic. Factorization occurs only on the branch displayed in (2).

## The uniform reference law is exactly fair

For a fixed sign vector define, using the ordinary binary digits of \(0\le x<B\),
\[
 g_b(x)=\prod_{j:\,\operatorname{bit}_j(x)=1} b_j e^{2\pi i\phi_j}.
\]
The conditional pattern probability in (1) is
\[
 P_b(A)=\frac1{B^2}\left|\sum_{0\le x<B}g_b(x)e_n(sxA)\right|^2.             \tag{4}
\]
This follows by multiplying \(q\) identities \((1+b\cos t)/2=|1+be^{it}|^2/4\). Since \(s\) is a unit and \(0<|x-y|<B<n\), averaging (4) over a public uniform \(A\bmod n\) leaves precisely its \(B\) diagonal terms. Every pattern therefore has reference mass \(1/B\). No likelihood evaluation or enumeration of the reference patterns is needed.

Write \(\Phi(k)=\mathbb E e_n(kA)\) for the actual square law. Its correction at a fixed pattern is
\[
 \delta_b=\Pr(b)-1/B
   =\frac1{B^2}\sum_{0\le x\ne y<B}
       \operatorname{Re}\{g_b(x)\overline{g_b(y)}\Phi(s(x-y))\}.             \tag{5}
\]
In particular \(\sum_b\delta_b=0\). Computing (5) term by term would have a numerical inventory; the following randomized scalar operation avoids it.

## One known-factor Gauss observation, with binary labels

Suppose the factorization is available on the opened branch. For each \(D=p^e\parallel n\), put \(P=n/D\), \(g_D=(k,D)\), and \(Q=D/g_D\). Independently draw a label \(a_D\) with probability \(h_a^2/C_m\). If \(g_D\nmid a_D\), return zero. Otherwise, for \(Q>1\), set
\[
 c=kP/g_D\pmod Q,\quad v=a_D/g_D,\quad
 \zeta_D=\epsilon_Q\left(\frac cQ\right)e_Q(-v^2(4c)^{-1}),
 \qquad \epsilon_Q=\begin{cases}1&Q\equiv1\pmod4,\\i&Q\equiv3\pmod4.\end{cases}
\]
For \(Q=1\) use \(\zeta_D=1\). The Jacobi symbol and inverse are well defined because \(c\) is a unit modulo \(Q\). Return
\[
 X_k=C_m^{\omega(n)}\sqrt{(k,n)/n}\prod_D\zeta_D,                           \tag{6}
\]
unless a failed divisibility test has already set it to zero. Completing the local quadratic Gauss sum gives
\[
 \mathbb E X_k=\Phi(k),\qquad |X_k|\le C_m^{\omega(n)}\sqrt{(k,n)/n}.         \tag{7}
\]
Indeed the normalized local Gauss factor is zero unless \(g_D\mid a\), and otherwise equals \(Q^{-1/2}\zeta_D\). Multiplication and the independent label laws give (6)–(7), including \(Q=1\).

The label law is the centered Hypergeometric\((4m,2m,2m)\) distribution. A dyadic Gaussian envelope has constant rejection success; certified factorial logarithms evaluate its comparison weights and
\(C_m=\binom{4m}{2m}/\binom{2m}{m}^2\) in expected work polynomial in the requested precision and \(\log(2m)\). Thus (6) is a bounded unbiased observation, not an \(m\)-term deterministic sum. [Exact compact labels and guards](sampling-two-physical-lags-at-one-hidden-low.md#drawing-the-labels-without-a-numerical-m-inventory)

## One sampled pair contracts the entire correction

With the factors now known, choose \(d\mid n\) with probability \(d^{-1/2}/Z_n\), using independent truncated geometric exponents at the known primes. If \(d>B\), return a null proposal. Otherwise choose \(x\) uniformly in \(\{0,\ldots,B-1\}\), put \(Q_d=\lceil B/d\rceil\), choose \(j\) uniformly in \(\{0,\ldots,Q_d-1\}\), and set \(y=(x\bmod d)+dj\). Return null if \(y\ge B\) or \(y=x\); on the remaining proposals retain the pair with probability \(dQ_d/(2B)\le1\), returning null on rejection.

For any written ordered pair \(x\ne y\), its **unconditional** proposal probability, summed over all latent divisor choices, is exactly
\[
 q_n(x,y)=\frac{\sigma_{1/2}(g)}{2Z_nB^2},\qquad
 g=(x-y,n),\qquad \sigma_{1/2}(g)=\sum_{d\mid g}\sqrt d.                    \tag{8}
\]
Each \(d\mid g\) contributes \(d^{-1/2}Z_n^{-1}B^{-1}Q_d^{-1}dQ_d/(2B)\). Every such divisor is at most \(|x-y|<B\), so the cutoff discards no contribution to (8). Both \(Z_n\) and \(\sigma_{1/2}(g)\) are products of short known local geometric sums. There is no divisor list, pair list, or frequency list.

At a null proposal set \(T_b=0\). Otherwise draw the independent observation (6) at \(k=s(x-y)\) and set
\[
 T_b=\frac{\operatorname{Re}\{g_b(x)\overline{g_b(y)}X_{s(x-y)}\}}
                 {B^2q_n(x,y)}.
\]
Then (5), (7), and (8) prove
\[
 \mathbb E T_b=\delta_b,\qquad
 |T_b|\le\kappa_0:=2Z_n C_m^{\omega(n)}/\sqrt n,                           \tag{9}
\]
because \((s(x-y),n)=g\) and \(\sigma_{1/2}(g)\ge\sqrt g\). Computing the two values of \(g_b\) uses only their \(q\) binary digits. This is the joint contraction used below.

## Exact residual rejection and its work

Put \(\theta=\min(1,B\kappa)\). If \(\theta<1\), open a gate with probability \(\theta\). On closing, output \(q\) independent fair signs. On opening, factor \(n\) once. In each attempt draw a **fresh entire fair sign vector** \(b\), draw its proposal and score above, and accept it with probability
\[
                   \frac{1+B T_b/\theta}{2}.                            \tag{10}
\]
This lies in \([0,1]\) by (9). Averaged over a fresh fair vector and its observation, the attempt succeeds with probability exactly \(1/2\), because \(\sum_b\delta_b=0\). The accepted open-branch probability of \(b\) is therefore \(1/B+\delta_b/\theta\). Mixing with the closed branch gives its exact target probability \(1/B+\delta_b\). On rejection the vector itself must be redrawn; keeping it fixed would produce a different law.

If \(\theta=1\), factor \(n\), draw the actual shared-low pair using the supplied-component cosine envelopes, and perform (1) directly. Those component samplers have polynomial expected cost in \(L,\log(2m)\); their intermediate digits determine \(W\) and \(A\). [Globally normalized draws at supplied components](warm-sampling-of-physical-lags-at-a-common-square-low.md#exact-draws-at-supplied-components)

There is also an exact adaptive-policy version. Supply a deterministic algorithm which, from \(j\) and the preceding signs \(b_0,\ldots,b_{j-1}\), returns a rational rotation \(\phi_j\), with a supplied uniform bound \(R\) on its bit work and output length per call. Replace conditional independence in (1) by its sequential coin rule using these rotations. For each fixed complete path the rotations are fixed numbers, so (4) and the reference mass \(1/B\) still hold. The sequential tree gives \(\sum_bP_b(A)=1\). Each residual attempt generates a fresh fair path and computes its rotations along that path, with no tree inventory; all the preceding arguments apply. Add \(qR\) and a polynomial in \(R\) to the branch arithmetic and precision invoice. The output is one entire transcript for the supplied policy. It does not supply an online continuation after a returned prefix, nor a normalized conditional distribution at an externally selected rare path.

All comparisons can be made by independent lazy uniform tapes and certified interval arithmetic. For example \(Z_n\le n\), \(B<n\), and (8) give \(q_n(x,y)\ge1/(2n^3)\) on every nonnull proposal. The scale \(C_m^{\omega(n)}\) has logarithmic size \(O(L\log(2m))\). In the nontrivial gate, \(\theta\ge B\kappa_0\ge2/\sqrt n\), so dividing by \(\theta\) needs only polynomial guard bits. Known geometric weights, square roots, factorial logs, and rational phases have the same property. After every discrete choice, the probability that an independent comparison tape remains undecided at absolute precision \(2^{-v}\) is \(O(2^{-v})\); summing the polynomial refinement costs gives polynomial expected work. The mean two residual attempts and the factorial-block full-factorization invoice \(n^{1/4}\operatorname{poly}(L)\), charged only on the open gate, prove (2). [Factorial-block search](sampling-product-congruences-by-prime-size.md)

## A logarithmic bank and the scope of the gain

For fixed \(m\) and any fixed rational \(\varepsilon>0\), choose a fixed trial threshold large enough that, for every remaining prime \(p\),
\[
 C_m(1-p^{-1/2})^{-1}\le p^{\varepsilon}.
\]
Then \(Z_n C_m^{\omega(n)}\le n^{\varepsilon}\). The explicit rational upper bound \(\kappa=2\lceil n^{\varepsilon}\rceil/\lfloor\sqrt n\rfloor\) is available without factoring. Consequently every fixed \(c<1/4\) permits \(q\le c\log_2 n\) in polynomial expected bit work, by choosing \(\varepsilon<1/4-c\). This allows polynomially many written output bits while the possible patterns number \(n^c\); no such pattern inventory is generated.

On an arbitrary odd input, remove the whole powers of the primes through that fixed threshold and sample the known components first. Let their product be \(n_0\), let \(N=n/n_0\), and let \(A_0=A\bmod n_0\) be the sampled component. For the rough square \(A_N\) of modulus \(N\), the original \(A\bmod N\) is distributed as \(n_0^2A_N\). Writing \(A=A_0+n_0t\) gives \(t=n_0A_N-n_0^{-1}A_0\pmod N\). Thus the same bank on the original phase is a bank on \(A_N\) with unit stride \(s n_0\bmod N\) and explicitly shifted rotations. The constraint and logarithmic bank length must now use \(N\), not the original \(n\). If \(N=1\), the factors are already known. No fixed original-length guarantee is asserted when the remaining modulus is smaller.

An explicit polynomial trial cutoff nearly reaches a quarter of the remaining bit length. For fixed \(m\), take \(Y=(2L)^a\) with any fixed integer \(a\ge1\), increasing it to exceed \(2m\) if necessary, and remove all bases through \(Y\). For the remaining \(N>1\), let \(u=\lfloor\log_2N\rfloor\), \(v=\lfloor\log_2Y\rfloor\), \(r=\lfloor u/v\rfloor\), and \(K=3(1+\lceil2\sqrt m\rceil)\). Every remaining prime exceeds \(2^v\), so \(r\) is an upper bound on their number. Formula (3) gives \(\kappa=2K^r/\lfloor\sqrt N\rfloor\). Choose
\[
 q=\max\{0,\ \lfloor u/4\rfloor-\lceil\log_2(K^r)\rceil-4\}.
\]
When \(q>0\), \(B\le N^{1/4}/(16K^r)\), so the expected factorization contribution is \(O(1)\) up to polynomial factors. When \(q=0\), return the empty bank. All these quantities are computed by integer arithmetic and short integer powers. In particular \(q=\tfrac14\log_2N-O(\log N/\log L+1)\) for fixed \(m,a\), and the preliminary trial division is polynomial work in the original \(L\). This still measures length against the remaining \(N\).

Finally (9) gives
\[
 d_{\rm TV}(\mathcal L(b),\operatorname{Unif}\{-1,1\}^q)
       \le BZ_n C_m^{\omega(n)}/\sqrt n.                                \tag{11}
\]
The polynomial-work range above is therefore close to the public fair law. The supplier is a genuine common-square joint operation, but it does not acquire a full \(A\), an arbitrary continuation conditional on the returned vector, or a normalized rare-pattern branch. No factoring conclusion is drawn from (2). The pair proposal, binary-label observation, and exact residual mixture were developed and independently checked in joint discussion.
