# Normalized high-order divisor jets on a dyadic residue class

The common-cusp formula in [simultaneous additive twists](../simultaneous-additive-twists-of-broad-product-resolvents.md) has a binary-order extension. Its normalization removes the large factorial and power scales exactly. Combining it with the companion's [binary-order Gamma-kernel evaluator](binary-order-gamma-radial-terminals.md) and the [complete dyadic character source](complete-character-batches-for-a-dyadic-affine-feature.md) gives the finite source below. The numerical dual inventory remains explicit. It is not an all-input factoring algorithm or a joint Chebyshev-filter evaluator.

Let \(q=2^a\), \(a\ge1\), and let \(r\) be an odd integer with \(1\le r<q\). Supply a positive rational \(v\), an integer order \(s\ge3\) in binary, and an accuracy integer \(b\ge1\). Define
\[
 F_{s;q,r}(v)=\sum_{\substack{n\ge1\\n\equiv r\ (q)}}
                   \frac{\sigma_1(n)}{(n+v)^s},\qquad
 T_{s;q,r}(v)=v^sF_{s;q,r}(v),\qquad \nu=s-2.                 \tag{1}
\]
The evaluator returns \(T_{s;q,r}(v)\) to absolute error \(2^{-b}\). It does not expand \(v^s\), \(\Gamma(s)\), or a numerical list of \(s\) derivatives. If \(s=k+3\), this is precisely the normalized jet
\[
 T_{k+3;q,r}(v)=\frac{(-1)^k v^{k+3}}{(3)_k}
                   \frac{d^k}{dv^k}F_{3;q,r}(v).             \tag{2}
\]
Termwise differentiation is justified by absolute convergence on every compact positive interval. The output has a polynomial-size magnitude envelope: since \(0<v/(n+v)<1\),
\(0<T_{s;q,r}(v)\le v^3\sum_n\sigma_1(n)n^{-3}
=\zeta(3)\zeta(2)v^3\).

Write \(H\) for the full bit length of \(v,q,r,s\), including numerator and denominator of \(v\). With sufficiently large absolute constants \(C,C'\), put
\[
 B=b+C[H+\lceil\log_2(b+2)\rceil+1],\qquad
 M_d=\left\lceil C'\frac{d^2}{v}B(\nu+B)\right\rceil
 \quad(d\mid q),\qquad M=M_q.                               \tag{3}
\]
There is a deterministic evaluator with bit cost
\[
                 (1+M)\operatorname{poly}(H,b).             \tag{4}
\]
The polynomial is absolute. Dependence on the order is through its binary input length and the explicitly numerical \(M\), not a hidden numerical-order special-function routine. In particular \(q\) is allowed to be numerically large; no \(q\)-entry array is emitted.

## Common-cusp formula and exact normalization

For a unit residue \(c\bmod d\), write
\(F_{s,c/d}(v)=\sum_n\sigma_1(n)e_d(cn)(n+v)^{-s}\), with the trivial convention at \(d=1\). The linked source gives the weight-two cusp transformation
\[
 A_c(u)=\frac1{24}+\frac1{24d^2u^2}-\frac1{4\pi u}
             -\frac1{d^2u^2}A_{-\bar c}(1/(d^2u)),
 \quad A_c(u)=\sum_n\sigma_1(n)e_d(cn)e^{-2\pi nu}.
\]
Multiply by \((2\pi)^su^{s-1}e^{-2\pi vu}/\Gamma(s)\) and integrate over \(u>0\). Absolute interchange holds for \(s>2\): the cusp growth at zero is \(O(u^{-2})\), and the positive \(v\) supplies exponential decay at infinity. The Bessel integral yields
\[
\begin{split}
 F_{s,c/d}(v)&=\frac{\zeta(2)v^{2-s}}{d^2\nu(\nu+1)}
       -\frac{v^{1-s}}{2(\nu+1)}+\frac{v^{-s}}{24}\\
 &\quad-\frac{2(2\pi)^s}{\Gamma(s)d^s v^{\nu/2}}
       \sum_{n\ge1}\sigma_1(n)e_d(-\bar c n)n^{\nu/2}
                        K_\nu(4\pi\sqrt{nv}/d).              \tag{5}
\end{split}
\]
No complex continuation is needed. The relevant Bessel integral is [DLMF 10.32.10](https://dlmf.nist.gov/10.32.E10), together with [\(K_{-\nu}=K_\nu\)](https://dlmf.nist.gov/10.27.E3).

Use the normalized positive kernel
\[
 \mathcal H_\nu(\xi)
 =\frac1{\Gamma(\nu)}\int_0^\infty t^{\nu-1}e^{-t-\xi/t}\,dt
 =\frac{2\xi^{\nu/2}K_\nu(2\sqrt\xi)}{\Gamma(\nu)},
 \qquad \mathcal H_\nu(0)=1.                                \tag{6}
\]
Substitution into (5), before numerical evaluation, gives
\[
\begin{split}
 v^sF_{s,c/d}(v)
 &=\frac{\zeta(2)v^2}{d^2\nu(\nu+1)}
       -\frac{v}{2(\nu+1)}+\frac1{24}\\
 &\quad-\frac{4\pi^2v^2}{d^2\nu(\nu+1)}
       \sum_{n\ge1}\sigma_1(n)e_d(-\bar c n)
                    \mathcal H_\nu(4\pi^2nv/d^2).            \tag{7}
\end{split}
\]
Thus there is no precision loss of size \(s\log v\) in this normalization.

## The scalar dyadic projection

Apply \(q^{-1}\sum_{j=0}^{q-1}e_q(-jr)\) to the additive twists, grouping the reduced denominators \(d\mid q\). Let
\(\operatorname{Kl}_d(r,n)=\sum_{c\in U(d)}e_d(cr+\bar c n)\), with \(\operatorname{Kl}_1=1\). The phases from (7) give \(\operatorname{Kl}_d(-r,-n)=\operatorname{Kl}_d(r,n)\), by \(c\mapsto-c\). Since \(r\) is odd, the Ramanujan sums are \(1,-1,0\) for \(d=1,d=2,d\ge4\), respectively. Hence the linear and constant elementary terms cancel, and the exact projected formula is
\[
 T_{s;q,r}(v)=\frac{\pi^2v^2}{8q\nu(\nu+1)}
 -\frac{4\pi^2v^2}{q\nu(\nu+1)}
   \sum_{d\mid q}\frac1{d^2}
     \sum_{n\ge1}\sigma_1(n)\operatorname{Kl}_d(r,n)
                     \mathcal H_\nu(4\pi^2nv/d^2).            \tag{8}
\]
The Fourier projection here proves an identity; it is not an instruction to evaluate \(q\) twists. For each retained \((d,n)\), the cited dyadic source evaluates its complete Kloosterman sum as at most 32 roots of unity with power-of-two multiplicities, in polynomial work in \(\log d\) and absolute precision. Take its unguarded complete inverse graph with product one and phase coefficients \(r,n\). This covers even \(n\), vanishing cases and the small dyadic moduli. The term \(d=1\) is direct. No canonical interval cutoff or unpriced modular join is introduced in (8).

## An order-dependent tail, not a fixed-order cutoff

Let \(G\) have the Gamma distribution of integer shape \(\nu\) and rate one. Formula (6) says \(\mathcal H_\nu(\xi)=\mathbb E e^{-\xi/G}\). Split at \(t_0=2(\nu+\sqrt\xi)\). Since \(\mathbb E e^{G/2}=2^\nu\),
\[
 \Pr(G>t_0)\le e^{-(1-\log2)\nu-\sqrt\xi}\le e^{-\sqrt\xi},
 \qquad
 \frac\xi{t_0}\ge\frac14\min(\xi/\nu,\sqrt\xi).
\]
Consequently, uniformly in \(\nu\ge1,\xi\ge0\),
\[
 0\le\mathcal H_\nu(\xi)
 \le2\exp\!\left[-\tfrac14\min(\xi/\nu,\sqrt\xi)\right].       \tag{9}
\]
The right side is at most twice the sum of the corresponding linear-exponential and square-root-exponential envelopes. With \(\xi=4\pi^2nv/d^2\), summing \(n^2\) times either envelope beyond \(M_d\) by an integral gives a polynomial prefactor times \(e^{-cB}\). Its prefactor is polynomial in \(M_d,1+d^2\nu/v,1+d/\sqrt v\); the factor outside the sum in (8) is polynomial in the same written scales. Their logarithms are \(O(H+\log(B+2))\). Here \(\sigma_1(n)\le n^2\) and \(|\operatorname{Kl}_d(r,n)|\le d\) suffice. Increasing the absolute constants in (3) therefore makes the total discarded tail, across every \(d\mid q\), less than \(2^{-b-4}\).

This proves the dependence \(M_d=O(1+(d^2/v)B(\nu+B))\). The numerical order cannot simply be omitted from this particular tail certificate. In contrast, no \(\nu^2\) is needed when the requested guard budget is small relative to \(\nu\). Moreover,
\[
 \sum_{d\mid q}M_d=O(\log q+M),                               \tag{10}
\]
since the squared dyadic denominators form a geometric series. The ceilings contribute only \(1+\log_2q\).

## Kernel, divisor and precision acquisition

The companion binary-order Gamma terminal has the following precise contract: for integer \(\nu\ge1\), rational \(\xi\ge0\) and accuracy \(p\ge1\), it evaluates (6) to absolute error \(2^{-p}\) in \(\operatorname{poly}(p,\operatorname{bitlen}\nu,\operatorname{bits}\xi)\) deterministic bit work. Its large-shape branch uses the Taylor series of \(e^{-(\xi/\nu)/(1+t)}\), exact centered Gamma moments and a whole-polynomial tail bound; its remaining branch has numerical \(\nu=O(p)\) and uses certified positive-real quadrature. This is a supplied finite scalar theorem, not an assumed uniform asymptotic routine for large-order Bessel functions.

The irrational arguments in (8) do not require a uniform derivative bound with respect to \(\xi\) at zero. For \(\xi>0\), dominated differentiation of (6) gives
\[
 \left|\frac{\partial\mathcal H_\nu(\xi)}{\partial\log\xi}\right|
 =\mathbb E\left[(\xi/G)e^{-\xi/G}\right]\le1/e.                \tag{11}
\]
Thus \(|\mathcal H_\nu(\xi')-\mathcal H_\nu(\xi)|\le e^{-1}|\log(\xi'/\xi)|\). A positive rational relative approximation to \(4\pi^2nv/d^2\) with error at most \(2^{-p-2}\) contributes less than \(2^{-p}\) to the kernel error, uniformly in the order, including \(\nu=1\). Ordinary rational multiplication and a polynomial-bit approximation to \(\pi\) pay this precision. The rational argument's written length is polynomial in \(p,H,\log(M+2)\); the zero-argument kernel, if otherwise needed, equals one exactly.

Sieve the exact integers \(\sigma_1(n)\) once for \(1\le n\le M\), for example by adding each divisor to its multiples. This costs \(M\operatorname{poly}(\log(M+2))\) bit operations and needs no supplied factorization. For each \(d\mid q\), retain only \(n\le M_d\), evaluate its complete Kloosterman sum, and call the binary-order scalar terminal. All finite coefficients, sums of absolute values and prefactors in (8) have logarithms polynomial in \(H+\log(M+2)\). Since \(\log(M+2)=O(H+\log(B+2))\), raising the constant \(C\) in (3) pays every such guard bit, all kernel argument errors, and addition errors. The elementary term is computed directly from rational scales and \(\pi^2\). Equations (9)--(11) prove (4). There is no numerical evaluation of the two enormous expressions in (5) followed by their cancellation.

For clarity, the Gamma source is the only newly developed scalar dependency. The cusp identity and dyadic stationary sum are existing, separately priced operations. The result concerns an additive-error normalized positive-real scalar, not relative accuracy for a tiny value and not arbitrary complex centers.

## Several orders and later rescaling

For \(J\) supplied orders, one may use the maximum \(\nu\) and common guard budget in (3). The same sieve and the same Kloosterman coefficients are reused; the scalar kernel and output work costs
\(J(1+M)\operatorname{poly}(\text{whole input},b)\).
This is a genuine shared \(n\)-inventory. A supplied rational linear combination \(\sum_j\alpha_jT_{s_j;q,r}\) is also acquired after increasing the accuracy by
\(O(1+\log_2\max(1,\sum_j|\alpha_j|))\).
The number of written orders and the coefficient norm are charged. A compact high-degree filter circuit is not automatically such a written list or a stably bounded combination.

A different normalization is material. To evaluate
\[
 (v+r)^sF_{s;q,r}(v)=(1+r/v)^sT_{s;q,r}(v)                    \tag{12}
\]
to absolute \(2^{-b}\), this source requests \(b+A+O(1)\) bits, where
\(A=\lceil s\log_2(1+r/v)\rceil\), using a certified upper integer if a ceiling is near an integer. The scale is handled compactly, but the numerical \(A\) precision and its effect on (3) remain paid. In the regime \(q>r\), \(v\ge r\), \(s=O((v+r)\log r/q)\), this extra budget is only \(O(\log r)\). Outside a controlled regime no order-free relative claim is made.

When \(q>N\) and \(r=N\) is odd, the first term of (12) is \(\sigma_1(N)\); the remaining terms are positive contributions from \(N+jq\). A separate filter or tail argument must remove those terms. For example, taking \(s=\lceil C_0(1+(v+N)/q)\log(2q)\rceil\) and \(B\ge\log(2q)\) makes the displayed cutoff (3) at least on the numerical scale \(q\log^2(2q)\), for a sufficiently large fixed \(C_0\). This calculation prices that order choice; it does not itself prove a first-pole filtering guarantee. This is an invoice for the stated choice, not a lower bound on other joint filters or analytic contractions. The all-input \(L_N[1/4,O(1)]\) target remains unproved.
