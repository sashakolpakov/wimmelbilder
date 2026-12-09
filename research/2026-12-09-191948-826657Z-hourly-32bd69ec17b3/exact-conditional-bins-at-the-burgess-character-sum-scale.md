# Exact conditional bins at the Burgess character-sum scale

Let \(n\ge3\) be odd and squarefree, with a supplied fixed count \(r=\omega(n)\) and a written integer lower bound \(1\le P\le\min_{p\mid n}p\). Draw \(Y\) from the raw law
\[
 \Pr(Y=y)=\frac{1}{n}\prod_{p\mid n}(1+\chi_p(y)/2),\qquad \chi_p(0)=0 .
\]
For a written unit \(a\) and offset \(b\), put \(X=[aY+b]_n\). Partition a prescribed nonempty cyclic window into consecutive bins, with an efficient lookup of the bin containing each position and its endpoints. For any fixed \(\varepsilon>0\), suppose every bin has length at least \((n/P)^{1/4+\varepsilon}\). The bin of \(X\) conditional on membership in the window has an exact sampler of expected bit cost
\[
            \exp\!\left((1/2+o(1))\sqrt{\log n\,\log\log n}\right).
\]
The bound uses natural logarithms and allows polynomial overhead in the binary arithmetic and bin lookup. For three primes within a fixed factor of one another this covers widths \(n^{1/6+\delta}\) for every fixed \(\delta>0\), using a valid \(P\asymp n^{1/3}\) and choosing \(\varepsilon\) sufficiently small. At larger widths a separate construction has polynomial expected cost. [Raw scalar law and polynomial-time coarse bins](coarse-conditional-bins-of-a-raw-quadratic-character-law.md)

## A public bound for the remainder in each bin

Write \(L=\lceil\log_2(2n)\rceil\), \(D=n/P\), and \(y=a^{-1}(x-b)\bmod n\). Define
\[
 B(x)=1+2^{-r}\chi_n(y),\qquad
 V(x)=n\Pr(X=x)-B(x)
      =\sum_{\substack{d\mid n\\1<d<n}}2^{-\omega(d)}\chi_d(y).
\]
The Jacobi symbol makes \(B\) computable at a named position and \(1/2\le B\le3/2\). Given the factors one can evaluate \(V\) by the local product. Its absolute value is at most \(C=2^r\) everywhere. For a bin \(I\) of length \(h\), write \(t_I=h^{-1}\sum_{x\in I}V(x)\).

For every fixed integer \(k\ge2\), a primitive quadratic character of squarefree conductor \(d>1\) with at most \(r\) prime factors satisfies
\[
 \left|\sum_{j=A+1}^{A+h}\chi_d(j)\right|
 \le K_{r,k}\,h^{1-1/k}d^{(k+1)/(4k^2)}
                  (\log(2d))^{1/(2k)}
\]
uniformly in the integer start \(A\). An effective integer \(K_{r,k}\) follows from Theorem 1.2 of Hasanalizade et al. Above its explicit conductor cutoff one uses \(\omega(d)\le r\), \(d/\phi(d)\le(3/2)^r\) and \(m_k(d)\le\tau_{2k}(d)=(2k)^{\omega(d)}\) in that theorem. Below the cutoff, complete periods sum to zero and the remaining sum has magnitude at most \(d\), so enlarging \(K_{r,k}\) by the cutoff suffices. Complete periods may also be dropped when \(h>d\). [Burgess, *On character sums and L-series II*](https://doi.org/10.1112/plms/s3-13.1.524) · [Explicit cubefree bound, Theorem 1.2](https://arxiv.org/pdf/2511.17778#page=2)

The shift by \(b\) gives a consecutive integer lift, and \(\chi_d(a^{-1})=\chi_d(a)\) is just a sign. Every proper conductor is at most \(D\). Fix a rational \(0<\varepsilon_0\le\varepsilon\) and take \(k\ge\max(2,1/(2\varepsilon_0))\). The width assumption gives the public bound
\[
 |t_I|\le C K_{r,k}(2L)\,D^{-\varepsilon_0/k+1/(4k^2)}
       \le C K_{r,k}(2L)\,D^{-\varepsilon_0/(2k)}=:\delta_n .
\]
For \(r=1\) the remainder vanishes and one can use \(B\) alone. For \(r\ge2\), \(D\ge\sqrt n\), so \(\delta_n\) decays as a fixed inverse power up to the logarithmic factor.

## An exact bounded correction after factoring

Take a public dyadic \(\theta\) with \(n^{-1}\le\theta\le1/4\) and \(\theta^{-1}=n^{o(1)}\) along the chosen schedule. Use the following construction whenever \(\delta_n\le\theta/4\). This test uses rational powers of rational numbers and a chosen integer upper constant \(K_{r,k}\), so fixed integer powers suffice. In the other cases, including small inputs where the range for \(\theta\) is empty, factor and propose uniform window positions with acceptance \(n\Pr(X=x)/C\). Its mean acceptance is at least \(2^{-r}/C\). This fallback applies to finitely many sizes for the stated schedules.

On a factored input, a draw at a uniform position \(z\) in \(I\), followed by a rational coin of probability \((1+V(z)/C)/2\), gives a sign times \(C\) with mean \(t_I\). Make
\[
                 N=\left\lceil512 C^2(L+r)/\theta^2\right\rceil
\]
independent draws and clip their average to \([-\theta/2,\theta/2]\), obtaining \(T\). Hoeffding's inequality bounds the probability of clipping by \(2\exp(-N\theta^2/(32C^2))\), since \(|t_I|\le\theta/4\). Thus \(|t_I-\mathbb ET|\le2C\exp(-N\theta^2/(32C^2))\le n^{-8}/2\).

Independently open a second gate with probability \(\eta=n^{-4}\). On closure return \(T'=T\). On opening enumerate \(I\) to compute the exact rational \(t_I\), calculate \(e_I=\mathbb ET\) as below, and return \(T'=T+(t_I-e_I)/\eta\). Then
\[
                        \mathbb E T'=t_I,\qquad |T'|\le\theta .
\]
The second inequality uses \(n^{-8}/(2\eta)\le\theta/2\). The rare computation corrects the actual expectation of clipping, including its sign.

For the bit cost, write \((1+t_I/C)/2=c/d_0\) in rational form. Its numerator and denominator have \(O(L+r)\) bits because \(2^r h\,t_I\) is an integer of magnitude at most \(2^r h C\). The exact expectation is
\[
 e_I=d_0^{-N}\sum_{j=0}^N {N\choose j}c^j(d_0-c)^{N-j}
        \operatorname{clip}\!\left(C(2j-N)/N,\,-\theta/2,\theta/2\right).
\]
Powers with exponent zero equal one. For \(\theta=2^{-s}\) the clipped rationals have common denominator \(2^{s+1}N\). All integer terms and partial sums after clearing denominators have \(O(N(L+r)+s+\log(2N))\) bits. Successive integer binomial coefficients, binary powering and schoolbook arithmetic give, for example, an upper bound \(O((N+1)^4(L+r+s+\log(2N))^3)\) for the sum and subsequent rational coin arithmetic. Enumeration costs at most \(n\operatorname{poly}(L)\) at fixed \(r\). Both are paid only on the \(\eta\) opening. Since \(N=n^{o(1)}\) and \(s=O(L)\), their expected contribution on a factored call is bounded. The ordinary \(N\) draws cost \(O(\theta^{-2}\operatorname{poly}(L))\) in expectation, including their rational coins.

## Exact bin selection and choice of gate

Propose a uniform position \(x\) in the window and find its bin \(I\). Open an independent gate of probability \(4\theta\). On closure accept the bin with probability \(B(x)/2\). On opening factor \(n\) with fresh randomness, make the preceding draw \(T'\) independently of the proposed position given \(I\), and accept with probability
\[
                         \frac{B(x)+T'/(4\theta)}2 .
\]
Both probabilities lie in \([1/8,7/8]\). If the window has length \(H\), the probability per trial of accepting \(I\) is \((\sum_{x\in I}B(x)+h t_I)/(2H)=n\Pr(X\in I)/(2H)\). Fresh retries yield the specified conditional law in at most eight expected trials.

For a complete factorization routine with expected time \(F(n)\), the work is bounded by \(\operatorname{poly}(L)(1+\theta^{-1})+O(\theta F(n))\), for polynomial-cost window access. A computable subpower upper scale \(U\ge F(n)\) with a dyadic approximation to \(U^{-1/2}\) available in polynomial time gives \(O(\sqrt U\,\operatorname{poly}(L))\) expected work by using that scale and capping \(\theta\) at \(1/4\).

Specifically, put \(g(n)=\sqrt{\log n\,\log\log n}\) for \(n\ge3\). Choose \(s\) within one of \(g(n)/(2\log 2)\) by rounding a fixed-absolute-precision approximation and put \(\theta=2^{-s}\), with the stated small-input guards. The Lenstra–Pomerance complete factorization algorithm satisfies \(F(n)\le\exp((1+o(1))g(n))\). Both terms in the gate invoice are therefore bounded by \(\exp((1/2+o(1))g(n))\). The schedule uses only \(n\). The Burgess estimate controls the bin-average remainder, while the independent terminal calculation turns its clipped empirical estimate into an exact sampling probability. [Lenstra and Pomerance, §10](https://www.cs.umd.edu/~gasarch/TOPICS/factoring/rigorous.pdf#page=28)
