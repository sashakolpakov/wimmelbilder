# Priced second sinc channels with supplied repeated prime factors

The [compressed first-channel source](compressed-sinc-stencils-for-broad-divisor-readings.md) can also acquire a family of full second channels. The extra input is a supplied prime factorization of the scale, with its repeated-prime part sufficiently large. The finite divisor inventory is charged. This result does not acquire the second channel at a prime scale or provide a useful all-input factorization selector.

Fix integers \(N\ge2\), \(Q\ge2\), and \(b\ge1\), and supply the prime factorization of \(Q\). Put
\[
 L=\operatorname{bitlen}N,\quad \ell=\operatorname{bitlen}Q,\quad
 K=Q/\operatorname{rad}Q,\quad \omega=\omega(Q),\quad
 m=64(b+L+4\ell+25)^2.
\]
Assume \(K\ge12m\). For every positive integer scale \(q\), using this same integer \(m\), define
\[
 a_j^{(q)}=\operatorname{sinc}(\pi j/q)^{2m}\cos(4\pi m j/q),\qquad
 U_q=\sum_{n\ge1}\sigma_1(n)a_{qN-n}^{(q)}.
\]
Let \(\sigma_1(u)=0\) on nonpositive integers. The full second channel is
\[
 B_Q=\sum_{j\in\mathbb Z}a_j^{(Q)}\sigma_1(Q^2N-Qj).              \tag{1}
\]
It can be computed to absolute error \(2^{-b}\) in deterministic bit work
\[
 \left(2^\omega+\frac NQ\prod_{p\mid Q}(1+p)\right)
                 \operatorname{poly}(b,L,\ell).                 \tag{2}
\]
Equivalently the displayed inventory is at most
\[
             2^\omega+\frac NK(1+\log Q).                        \tag{3}
\]
The supplied factorization is not acquired for free. All its prime powers, divisor addresses, coefficients, and the numerical \(2^\omega\) list are included in (2). No arithmetic target runs are used in this derivation.

## Exact scale identity

For positive integers \(Q,u\), the elementary divisor identity is
\[
 \sigma_1(Qu)=\sum_{d\mid\gcd(Q,u)}
       \mu(d)d\,\sigma_1(Q/d)\sigma_1(u/d).                       \tag{4}
\]
It follows multiplicatively from
\[
 \sigma_1(p^{a+b})=\sigma_1(p^a)\sigma_1(p^b)
          -p\sigma_1(p^{a-1})\sigma_1(p^{b-1})
                \qquad(a,b\ge1),
\]
with the case \(b=0\) immediate. In (1), put \(u=QN-j\). Since \(d\mid Q\), the condition \(d\mid u\) is equivalent to \(d\mid j\), and
\[
          a_{dv}^{(Q)}=a_v^{(Q/d)}.
\]
Consequently
\[
 \boxed{B_Q=\sum_{d\mid Q}\mu(d)d\,\sigma_1(Q/d)\,U_{Q/d}.}        \tag{5}
\]
Only the \(2^\omega\) squarefree divisors \(d\mid\operatorname{rad}Q\) contribute. All series used here converge absolutely: the sinc power decays as \(|j|^{-2m}\), whereas the elementary estimate \(\sigma_1(Qu)\le Q^2u^2\) is polynomial. Equation (5) therefore includes every integer address in the second channel, not merely a truncated physical residue list.

## Common-window precision and the full invoice

For each contributing divisor \(d\), set \(q=Q/d\) and request its first-channel value at precision
\[
          b_q=b+4\ell+5-\operatorname{bitlen}q.
\]
This is an integer at least \(b+3\ell+5\). The source's prescribed order is exactly
\[
 64(b_q+L+\operatorname{bitlen}q+20)^2
      =64(b+L+4\ell+25)^2=m.
\]
Thus the published theorem is used verbatim with a common sinc window; no source is silently called with a different filter order. Every child satisfies \(q\ge K\ge12m\). Its complete fixed-square, infinite-divisor-tail, and compressed-stencil invoice is
\((1+N/q)\operatorname{poly}(b,L,\ell)\).

The coefficient absolute sum in (5) is bounded by \(Q^3\): each \(d\sigma_1(Q/d)\le Q^2\), and \(2^\omega\le Q\). Hence the total reading error is at most
\[
       Q^3 2^{-b-3\ell-5}<2^{-b-5}.
\]
The coefficients are exact integers with polynomial bit length, computed from the supplied prime factorization by geometric sums. Ordinary rational additions and a final dyadic rounding pay the remaining error budget. Summing the actual source costs gives
\[
 \sum_{d\mid\operatorname{rad}Q}(1+Nd/Q)
          =2^\omega+\frac NQ\prod_{p\mid Q}(1+p),
\]
which proves (2). Finally,
\[
 \frac1{\operatorname{rad}Q}\prod_{p\mid Q}(1+p)
   =\prod_{p\mid Q}(1+1/p)
   =\sum_{d\mid\operatorname{rad}Q}1/d
   \le 1+\log Q,
\]
so (3) follows without a prime-distribution estimate. All source centers have at most \(L+\ell+O(\log m)\) address bits; their growth is charged rather than changing the original all-input runtime target.

## Prime-power specialization and the remaining scale-one term

For \(Q=p^r\) with prime \(p\), write \(s_r=\sigma_1(p^r)\). Equation (5) becomes
\[
             B_{p^r}=s_rU_{p^r}-p s_{r-1}U_{p^{r-1}}.            \tag{6}
\]
Whenever \(p^{r-1}\ge12m\), both first channels are acquired, with cost \((1+Np/Q)\operatorname{poly}(b,L,\ell)\). This is a positive second-channel operation without an additive-twist or residue-class inventory.

It does not reproduce the prime-scale factor receiver. At scale one, the integer sinc zeros give \(U_1=\sigma_1(N)\). At a prime scale, (6) therefore contains the unacquired term \(pU_1\). More generally, the same common-window sequences satisfy the triangular Möbius identities
\[
 \frac{B_Q}{Q}=\sum_{q\mid Q}\mu(Q/q)\frac{\sigma_1(q)}q U_q,
 \qquad
 \sum_{d\mid Q}\frac{B_d}{d}=\frac{\sigma_1(Q)}Q U_Q.               \tag{7}
\]
For a prime-power chain, telescoping only over acquired levels leaves its first omitted child. Including the level down to \(p\) leaves \(U_1=\sigma_1(N)\). A squarefree \(Q\) has the explicit nonzero term \(\mu(Q)Q U_1\) in (5), and fails the stated \(K\ge12m\) premise. These are exact identities and a scope statement for this supplier, not lower bounds on other joint contractions.

The operation still missing for the prime-scale receiver is a jointly acquired second channel that preserves its scale-one contribution. Neither varying the acquired repeated-prime scales nor applying (7) alone supplies that contribution.
