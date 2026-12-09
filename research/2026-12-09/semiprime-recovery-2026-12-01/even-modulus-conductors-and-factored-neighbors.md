# Even-modulus conductors and factored neighbors

This appendix records the exact total coefficient behind the partial resonant-row source, including the negative-frequency convention. It also gives an optional recursive way to factor both the chosen modulus and its resonant neighbor. The identities do not supply the missing joint conductor sum or the signed complement of the acquired hard rows. [Partial divisor-family contractor](../joint-hard-cusp-sums-over-divisors-of-a-resonant-integer.md) · [Native dyadic coefficient and modular transformation](../a-single-kloosterman-heat-coefficient-for-the-divisor-sum.md)

## The total odd-additive coefficient at a free even modulus

Let \(N>1\) and \(M>0\) be odd integers, set \(Q=N+M\), \(q=2Q\), and take \(t>0\). Thus \(4\mid q\). Write \(e_R(z)=\exp(2\pi iz/R)\), \(\sigma(n)=\sum_{d\mid n}d\), and define
\[
 F_\nu(t)=\sum_{\substack{a\bmod q\\a\ \mathrm{odd}}}e_q(-\nu a)
                    \sum_{n\ge1}\sigma(n)e_q(an)e^{-tn}.
\]
Finite Fourier orthogonality gives, for every integer \(\nu\),
\[
 F_\nu(t)=Q\!\sum_{\substack{j\in\mathbb Z\\\nu+jQ>0}}
       (-1)^j\sigma(\nu+jQ)e^{-t(\nu+jQ)}.                 \tag{1}
\]
In particular, since \(0<N<Q\), the normalized target is
\(e^{tN}F_N(t)/Q=\sum_{j\ge0}(-1)^j\sigma(N+jQ)e^{-tjQ}\).
All these series converge absolutely, for example by \(\sigma(n)\le n^2\).

For a positive integer \(R\), let
\[
 \mathrm{Kl}_R(v,n)=\sum_{a\bmod R}^{*}e_R(va+n\bar a),\qquad
 S_R(v,u)=\sum_{n\ge1}\sigma(n)\mathrm{Kl}_R(v,n)e^{-un}.
\]
The star means units and \(\bar a\) is inversion modulo \(R\). Partition the odd addresses in \(F_\nu\) by \(d=\gcd(a,q)\), so \(d\) is an odd divisor of \(q\), \(R=q/d\), and \(a=da'\) with \(a'\) a unit modulo \(R\). The heat parameter remains \(t\). At each such conductor the weight-two transformation is
\[
 \sum_{n\ge1}\sigma(n)e_R(a'n)e^{-tn}
 =\frac1{24}+\frac{\zeta(2)}{R^2t^2}-\frac1{2t}
 -\frac{4\pi^2}{R^2t^2}
      \sum_{n\ge1}\sigma(n)e_R(-\bar a'n)e^{-4\pi^2n/(R^2t)}.
\]

If \(\nu\) is odd, every elementary term disappears: its unit sum is the Ramanujan sum \(c_R(\nu)=0\), because \(4\mid R\) and the 2-power Ramanujan factor vanishes at an odd argument. This does not require \((\nu,R)=1\) or a factorization of the odd part of \(R\). Simultaneous negation preserves the Kloosterman sum. Consequently the exact all-conductor identity is
\[
 \boxed{\quad
 F_\nu(t)=-\frac{4\pi^2}{t^2}
       \sum_{\substack{d\mid q\\d\ \mathrm{odd}}}
        R^{-2}S_R\!\left(\nu,\frac{4\pi^2}{R^2t}\right),
 \qquad R=q/d,\quad \nu\ \mathrm{odd}.
 \quad}                                                       \tag{2}
\]
Only a finite conductor sum was interchanged with absolutely convergent heat series. For \(\nu=N\), multiplying (2) by \(2e^{tN}/q\) gives the normalization \(-8\pi^2e^{tN}/(qt^2)\) in front of the displayed conductor sum.

This is an exact cancellation of the complete elementary background, not an evaluation of the remaining sum. The modulus was chosen using a factorization of \(M\), whereas (2) ranges over odd divisors of \(q=2(N+M)\). The gcd tests obey
\[
 \gcd(N,q)=\gcd(N,M),\qquad \gcd(M,q)=\gcd(M,N).
\]
They can return a factor of \(N\); if \(N\mid M\), the supplied factorization of \(M\) also factors \(N\). In the remaining coprime case, every known prime of \(M\) is a unit modulo \(q\). Thus the supplied factorization does not furnish the conductor list in (2). A direct list would charge its size and acquisition; a joint contraction avoiding that list remains a separate operation.

## The known neighbor has the wrong frequency sign

On odd addresses, \(F_{\nu+Q}=-F_\nu\). Since \(N=Q-M\),
\[
                       F_N=-F_{-M}.                           \tag{3}
\]
This is not \(F_N=-F_M\). In (1) at \(\nu=-M\), the first permissible index is \(j=1\), with argument \(Q-M=N\) and negative sign. There is no term \(\sigma(M)\) in this alias progression unless \(M=N\), a case already settled by the supplied factorization. The separate positive frequency \(F_M\) starts at \(\sigma(M)\), which the factorization of \(M\) supplies, but reflecting that index is not an acquired transformation of the holomorphic heat table. Equation (3) therefore preserves the unknown target rather than replacing it by its factored neighbor.

## Optional two-smaller-input construction

The factorization metadata can nevertheless be acquired conditionally by two recursive calls. Let \(L=\operatorname{bitlen}(N)\), set \(A=2^{\lfloor L/2\rfloor}\), and choose the least power \(C=3^g\) with \(C^2\ge N\). Then \(A\asymp\sqrt N\) and \(\sqrt N\le C<3\sqrt N\), with \(C\)'s factorization known. If \(3\mid N\), return that factor first. Otherwise \(C^{-1}\bmod 2A\) is acquired by Euclid. Let \(r\) be the odd residue
\[
             r\equiv(A-N)C^{-1}\pmod{2A},\quad 1\le r<2A.
\]
For a fixed ample constant \(K\), for example \(K=1024\), choose \(D=r+2Ak\), \(k\ge0\), minimal with \(CD\ge KNL\). Define
\[
        M=CD,\qquad B=\frac{N+CD}{A},\qquad q=2AB.             \tag{4}
\]
The integer \(B\) is odd. Moreover
\[
 KNL\le CD<KNL+2AC=KNL+O(N),\qquad
 B,D\asymp\sqrt N\,L,
\]
so both \(B,D\) have at most \(L/2+O(\log L)\) bits. Factoring them recursively gives complete factorizations of \(M=CD\) and \(q=2AB\). All construction work before those calls is polynomial in \(L\); small inputs can be handled separately. A fixed \(C=3\) would not have this size property: imposing \(CD\asymp NL\) would make \(D\asymp NL\). The power \(C\asymp\sqrt N\) is essential to this version.

For the native heat regime, take \(m=\lceil\log_2q\rceil\), \(V=2\pi m/\log2\), and \(t=2\pi V/q\). For sufficiently large \(N\), (4) gives \(q\ge64mN\), so \(tN\) is bounded. Also \(z=e^{-tQ}\le q^{-40}\). Equation (1) has alias error at most
\(q^2 z(1+z)/(1-z)^3\), so a fixed sufficiently small absolute error in the normalized coefficient determines \(\sigma(N)\). The exponential and scale arithmetic uses polynomially many bits in \(L\). This describes the required coefficient, not its acquisition.

If an actual full native contractor, together with the applicable factor receiver, were proved at cost \(\exp(O(Q_L))\) on these factored moduli, where \(Q_L=L^{1/4}(\log L)^{3/4}\), the construction would give the conditional recurrence
\[
 T(L)\le2T\bigl(L/2+O(\log L)\bigr)+\exp(O(Q_L)).             \tag{5}
\]
This preserves \(\exp(O(Q_L))\): for large \(L\) every child is at most \(3L/5\), hence the recursion tree has polynomially many nodes, each with no larger exponential budget. The required full contractor is not supplied by (4) or (5).

## What the factored modulus supplies to stationary phase

Given the factorization of any modulus \(q\), put
\[
 S=\prod_{p\mid q}p^{\lceil v_p(q)/2\rceil},\qquad R=q/S.
\]
Then \(S\mid q\), \(q\mid S^2\), and \(S,R\) are acquired in polynomial bit work. Writing a unit address as \(a=w+S\ell\), with \(w\bmod S\) a unit and \(0\le\ell<R\), gives the exact first-order identity
\[
 \mathrm{Kl}_q(N,n)=R
   \sum_{\substack{w\bmod S\\(w,q)=1}}
      {\bf1}_{Nw^2\equiv n\ (R)}
      e_q(Nw+n\bar w).                                     \tag{6}
\]
Indeed \((w+S\ell)^{-1}\equiv\bar w-S\ell\bar w^2\pmod q\), and the inner geometric sum imposes the displayed congruence. No large-prime exponential-sum evaluator was invoked.

The literal outer inventory in (6) is \(\varphi(S)\) potential labels, with \(S\ge\sqrt q\). In the construction (4), if the odd integer \(B\) is squarefree, then
\[
 S=2^{\lceil(\lfloor L/2\rfloor+1)/2\rceil}B
       \asymp\sqrt A\,B\asymp N^{3/4}L.
\]
This is the modulus of this particular first-order splitter, not a lower bound on other algorithms. Solving local congruences at a supplied \(n\) does not sum their labels jointly over the divisor-weighted heat series. Even if \(B\) is prime, so only two odd conductors occur, a generic complete prime-modulus Kloosterman factor remains; the paid prime-square stationary-root formula is not a polynomial-bit evaluator for that prime-modulus factor. Conversely, even the fully dyadic case had a numerical square-root inventory in the existing joint source. Complete factorization therefore supplies useful arithmetic metadata and exact reductions, but no quarter-scale joint contractor follows here. No target arithmetic runs or general factoring lower bound are used.
