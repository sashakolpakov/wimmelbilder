# Witt digit sections and inverse carry counts

Truncated Witt vectors specify an exact weighted divisor count without the multiplication-circuit phase. For odd input, unit inversion eliminates one variable, and signed base-five exponents convert the remaining condition into a cyclic correlation of two section arrays. The construction and a specified array entry have polynomial bit cost. The exact aggregate at \(L_N[1/4,O(1)]\) cost remains unresolved.

## The exact section count

Remove the power of two from the input and account for its factor \(2^{a+1}-1\) in the divisor sum when \(2^a\) is that power. If the odd part is one, this factor is the whole sum. Otherwise let \(N>1\) denote the odd part and take \(n=\lceil\log_2(N+1)\rceil\), \(B=2^n\). The canonical isomorphism \(W_{2n}(\mathbb F_2)=\mathbb Z/B^2\mathbb Z\) identifies Witt coordinates with binary digits. Indeed, \([a_0]+V([a_1])+\cdots\) is the Witt coordinate decomposition, and on \(\mathbb F_2\) Verschiebung equals multiplication by two. The section of truncation to \(W_n\) obtained by setting the last \(n\) coordinates to zero therefore consists of the ordinary representatives in \([0,B)\). [Bertapelle–González-Avilés, §2.3 and (2.18)](https://arxiv.org/pdf/1311.0051#page=8)

On two copies of this section impose \(xy=N\) in \(W_{2n}\). For the resulting rational points over \(\mathbb F_2\), \(0\le xy<B^2\) as an ordinary integer, so the condition is exactly \(xy=N\) over the integers. For \(0\le i<n\), let \(C_i\) be the point count with the additional condition that bit \(i\) of \(x\) is one. Then
\[
                             \sigma(N)=\sum_{i=0}^{n-1}2^i C_i.
\]
This is a Greenberg point-count specification of the ring multiplication equation restricted by coordinate equalities. It uses at most \(2n\) free binary coordinates after substituting the zero tails. It is specified by the Witt multiplication operation, the written digits of \(N\), and one digit pin per query. Building these descriptions and testing one point by ordinary arithmetic modulo \(B^2\) take polynomial bit work in \(n\). A uniform finite-field point-count theorem that requires explicit field equations must still charge those equations and its growing dimension. The short ring-operation description does not give that theorem a small fixed presentation.

The unrestricted ring equation has a different count. For a residue field of size \(q\) in characteristic \(p\), take \(R=W_m(\mathbb F_q)\) and \(c\in R\) of valuation \(v<m\). If \(x\) has valuation \(i\le v\), there are \((q-1)q^{m-i-1}\) choices of \(x\) and \(q^i\) solutions for \(y\). No other valuations contribute. Thus the full count is \((v+1)(q-1)q^{m-1}\). For \(c=0\) it is \(m(q-1)q^{m-1}+q^m\), with the final term for \(x=0\). For scalar lifts, extending the residue field at the same Witt length leaves the characteristic \(p^m\) and the scalar congruence unchanged.

## Signed logarithms of the section

For \(m\ge2\), every odd unit modulo \(2^m\) is uniquely \((-1)^\epsilon5^\ell\), with \(\epsilon\in\{0,1\}\) and \(0\le\ell<2^{m-2}\). In fact \(v_2(5^{2^k}-1)=k+2\), by squaring and using \(5^{2^k}+1\equiv2\pmod 4\). Thus \(5\) generates the subgroup congruent to one modulo four. The sign is given modulo four and the exponent can be recovered one bit at a time. If its first \(k\) bits have been set, compare the corresponding power modulo \(2^{k+3}\) to the sign-adjusted target. Multiplication by \(5^{2^k}\equiv1+2^{k+2}\pmod{2^{k+3}}\) flips the required bit. Each full exponent calculation takes polynomial bit work in \(m\).

Set \(T=2^{n-2}\). For \(0\le t<T\), let \(R_\epsilon(t)\) be the ordinary positive representative of \((-1)^\epsilon5^t\bmod B\). Let \(H_\epsilon(t)\in\{0,\ldots,B-1\}\) be the high exponent digit of this same integer considered modulo \(B^2\):
\[
           R_\epsilon(t)\equiv(-1)^\epsilon5^{\,t+T H_\epsilon(t)}
                  \pmod{B^2}.
\]
There is also a direct computation of \(H_\epsilon(t)\). Let \(G_\epsilon(t)\) be the ordinary representative of \((-1)^\epsilon5^t\bmod B^2\), and write \(G_\epsilon(t)=R_\epsilon(t)+B J_\epsilon(t)\). Put \(\eta=(5^T-1)/B\bmod B\), computed from \(5^T\bmod B^2\). Since \(v_2(5^T-1)=n\), \(\eta\) is odd, and \(5^{T H}\equiv1+B\eta H\pmod{B^2}\). Substituting into the defining equation for \(H_\epsilon(t)\) gives
\[
 H_\epsilon(t)\equiv-J_\epsilon(t)(\eta R_\epsilon(t))^{-1}\pmod B.
\]
This uses one modular exponentiation per addressed entry after the fixed setup for \(\eta\). Consecutive values of \(G_\epsilon(t)\) use one modular multiplication each. Also \(G_{1-\epsilon}(t)=B^2-G_\epsilon(t)\), so \(R_{1-\epsilon}(t)=B-R_\epsilon(t)\) and \(J_{1-\epsilon}(t)=B-1-J_\epsilon(t)\). The direct formula therefore gives
\[
 H_{1-\epsilon}(t)\equiv H_\epsilon(t)-(\eta R_\epsilon(t))^{-1}
                        \pmod B.
\]

Write \(N=R_{\epsilon_N}(t_N)\) and \(H_N=H_{\epsilon_N}(t_N)\). For each \(\epsilon,t\) put \(u=(t_N-t)\bmod T\) in \([0,T)\), and \(\kappa=(t+u-t_N)/T\). Then \(\kappa\) is zero or one. The product condition modulo \(B\) determines the sign of \(y\) as \(\epsilon_N-\epsilon\bmod2\) and its low exponent as \(u\). Multiplication modulo \(B^2\) then gives the exact sum
\[
\sigma(N)=\sum_{\epsilon=0}^{1}\sum_{t=0}^{T-1}
R_\epsilon(t)\,
\mathbf1\!\left[H_\epsilon(t)+H_{\epsilon_N-\epsilon\bmod2}(u)
                     +\kappa\equiv H_N\pmod B\right].
\]
Thus the count is a cyclic correlation in \(t\) with a prescribed high-digit sum. Direct evaluation costs \(B\,\operatorname{poly}(n)\). The high section digits are essential. For \(n\ge3\), reduction of units modulo \(B^2\) to units modulo \(B\) has no group-homomorphic section. Any lift of \(5\) is \(5\bmod 8\), so its \(2^k\)-th power minus one has valuation exactly \(k+2\) by the same squaring proof. Its order modulo \(B^2\) is \(2^{2n-2}\), whereas the order of \(5\bmod B\) is \(2^{n-2}\).

## The residual lift condition

Equivalently, for each odd \(x<B\), compute \(z=Nx^{-1}\bmod B^2\) as the least nonnegative representative. The count retains \(x\) with weight \(x\) precisely when \(\lfloor z/B\rfloor=0\). The full ring allows all high digits of \(x\) and of its unique inverse partner. The section asks for a simultaneous zero in those high digits.

At low precision \(2^j\), a pair of unit representatives \(a,b\) with \(ab\equiv N\pmod {2^j}\) has lifts \(x=a+2^j u,\ y=b+2^j v\). The lift condition is
\[
 b u+a v+2^j uv\equiv (N-ab)/2^j\pmod {2^{2n-j}}.
\]
Discarding the cross term for all lifts by modulus divisibility needs \(j\ge n\). At that precision the ordinary section has at most one lift per coordinate, so grouping through these linearized blocks does not compress the section addresses. At \(2^{2j}\le N\) every odd \(a\bmod2^j\) has its unique low \(b\), and their least representatives have product below \(N\). A search checking just this congruence and the minimum product would keep all \(2^{j-1}\) pairs at these depths. This describes the cost of those specific lifting steps. An aggregate over the inverse carry digits or another section-count algorithm could avoid visiting their addresses.
