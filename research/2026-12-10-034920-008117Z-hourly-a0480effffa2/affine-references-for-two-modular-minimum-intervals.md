# Affine references for two modular intervals beside a minimum

This note supplies an exact joint sampler with explicit residue data; it does not supply the receiver’s growing-modulus joint law without that data.

Let \(n\ge3\) be odd, \(B=\varphi(n)\), and \(L=\lceil\log_2(2n)\rceil\). Sample the first minimum layer of \(n\) independent positive geometric waits of mean \(B\), retaining its level \(M\) and tied indices. Conditional on a usable layer, choose from its indices a tied site \(i\) adjacent to a survivor \(j\). Then
\[
                 G_i=M,\qquad G_j=M+G',
\]
where \(G'\) is a fresh positive geometric wait of mean \(B\). The desired pair is
\[
       \bigl([M+G'-B]_a,\ [2M+G'-2B]_b\bigr),               \tag{1}
\]
for written coprime integers \(a,b\ge2\). Brackets denote least nonnegative residues. The layer, moduli and subsequent reference choice precede the fresh residual \(G'\). If every site ties, use the null-record convention of the receiver; the usable-record retry has constant mean overhead.

The [two-modulus receiver](two-modulus-minimum-intervals-and-totient-recovery.md), 9883 bytes, SHA-256 cc806b2b7bd940876ee62cd8f0c5a6f75427aac0b43cfa54c9d21e0d4bd86640, shows why this joint pair is useful, including a reduced-modulus tradeoff. This companion supplies an exact conditional source and characterizes its required correction data. It does not reproduce that receiver.

## An actual joint source with an affine reference

For any signed integer \(r\), suppose the two correct constants
\[
           A_r=[(r-1)B]_a,\qquad C_r=[(r-2)B]_b             \tag{2}
\]
are supplied. Draw the single exact signed integer \(Z_r=G'-rB\), and return
\[
                \bigl([M+Z_r+A_r]_a,\ [2M+Z_r+C_r]_b\bigr). \tag{3}
\]
Both coordinates use this same draw. Substitution proves (1) pointwise, so the actual joint law, including the retained layer, is obtained. No independent marginal coupling is used.

The signed translated-geometric source in [interval sums and cycle recovery](interval-sums-after-minimum-layers-and-cycle-recovery.md), 12540 bytes, SHA-256 5ba93796b1f2f3a1b6ca744ecae8f915b53a07c8ab1c23a6ba4798e6fabc584b, supplies \(Z_r\). It uses an upper partial-totient anchor for \(r\ge0\), a lower anchor for \(r<0\), and exact held support and likelihood tests. Applied to one pivot, its expected bit work is
\[
       \left(1+\min\{\sqrt{1+|r|},\,n^{1/4}\}\right)
           \operatorname{poly}\bigl(L+\log(2a b)+\log(2+|r|)\bigr). \tag{4}
\]
The cap uses the cited complete small-prime search through \(\sqrt n\), after which \(B\) is known. If that cap is taken initially, draw the known-parameter wait directly; if factors are found during a held comparison, finish that same comparison. The binary length of \(r\) is not being substituted for its numerical charge. Integer correction and reduction in (3) add polynomial bit work. An alternative complete-factorization algorithm can replace the displayed cap if its cost is smaller.

## Exactly which residue the corrections contain

Put
\[
 g_a=\gcd(a,r-1),\quad g_b=\gcd(b,r-2),\qquad
 D_r=\frac a{g_a}\frac b{g_b}.                              \tag{5}
\]
The pair of constants (2) is equivalent to the correct residue \(B\bmod D_r\), with polynomial-time conversions in both directions. Indeed \(g_a\) divides the canonical \(A_r\); divide by \(g_a\) and invert \((r-1)/g_a\) modulo \(a/g_a\). This recovers \(B\bmod a/g_a\). Treat modulus one as carrying no information, rather than attempting an inverse there. The same construction works for \(b\), and the two reduced moduli are coprime. CRT gives \(B\bmod D_r\). Conversely that residue determines both products in (2).

Suppose instead that only a correct residue \(B\equiv\beta\pmod D\) is supplied. The correction data (2) are independent of the integer lift \(B=\beta+Dt\) exactly when
\[
       a\mid D(r-1),\qquad b\mid D(r-2),                    \tag{6}
\]
or equivalently
\[
 \begin{split}
  D_r&\mid D,\\
  r&\equiv1\pmod{a/\gcd(a,D)},\qquad
  r\equiv2\pmod{b/\gcd(b,D)} .
 \end{split}                                               \tag{7}
\]
These equivalences follow by comparing successive lifts and canceling gcds. They describe using the supplied residue alone, uniformly over its lifts; they do not rule out additional arithmetic information about this particular \(n\). The reduced moduli in (7) are coprime, so the allowed \(r\)'s form one CRT class. A least-absolute-value representative minimizes the numerical charge within this correction format.

There are two useful asymmetric cases. With \(r=1\), the first correction is zero and only \(B\bmod b\) is needed. With \(r=2\), the second correction is zero and only \(B\bmod a\) is needed. Thus supplied \(B\bmod a\) is just as sufficient as supplied \(B\bmod b\). More generally, if either reduced modulus in (7) is one, a representative of absolute value at most two is available.

Both sides have an unconditional modulus-four instance. Test primes and prime powers in polynomial bit work; for an odd prime power the totient is known. Every other odd input has at least two distinct odd prime divisors, hence \(4\mid B\). Consequently \(b=4\) permits \(r=1\), and \(a=4\) permits \(r=2\), with any coprime other modulus. These exact joint sources remain polynomial even when \(ab\) is of order \(n\) or larger. Their extra rotation is already public; they do not supply the receiver's unknown phase at two growing moduli. The same known-residue cases also follow from [mixed exact and modular interval observations](mixed-exact-and-modular-intervals-after-minimum-layers.md).

## Numerical charge and information at growing moduli

Write \(a_0=a/\gcd(a,D)\), \(b_0=b/\gcd(b,D)\). If both exceed one, any \(r\) satisfying (7) differs from both one and two. Therefore
\[
       |r|\ge\max\{a_0-1,b_0-2\}\ge\sqrt{a_0b_0}-2.        \tag{8}
\]
For example, if \(a,b\) have size \(\sqrt n/\exp(O(Q_n))\), a supplied \(D\le\exp(O(Q_n))\) leaves both reduced moduli numerical, where
\[
             Q_n=(\log n)^{1/4}(\log\log(3n))^{3/4}.
\]
Then (8) is \(|r|\ge n^{1/2}/\exp(O(Q_n))\). The displayed square-root charge in (4) consequently still has numerical size \(n^{1/4}/\exp(O(Q_n))\), before its factorization cap. This is a statement about that invoice, not a lower bound on other joint samplers. In particular the modulus-four exceptions above show why modulus product alone is insufficient.

There is also a useful information tradeoff without a supplied common \(D\). For \(r\ne1,2\), (5) gives
\[
                 D_r\ge\frac{ab}{|r-1|\,|r-2|}.             \tag{9}
\]
Hence a source for the exact correction pair with
\[
      ab\ge n\exp(-O(Q_n)),\qquad |r|\le\exp(O(Q_n))
\]
already gives \(B\) modulo \(D_r\ge n\exp(-O(Q_n))\). There are at most \(1+n/D_r=\exp(O(Q_n))\) positive lifts below \(n\). This conclusion concerns the supplied corrections themselves, not the noisy pair (1).

For clarity, those boundedly many lifts yield a verified factor receiver. Enumerate their even positive candidates. Give each candidate the same polynomial budget of modular-squaring splitting trials, primality tests and perfect-power handling, as in the linked receiver's totient-multiple verification. The true candidate \(B\) is a multiple of the group exponents of every remaining divisor of \(n\), and completes the verified factorization with constant probability within this budget. Incorrect candidates are abandoned at their budget, unless they too produce a fully verified factorization. Repeating complete scans on failure has expected cost
\[
       (1+n/D_r)\operatorname{poly}\bigl(L+\log(2ab)+\log(2+|r|)\bigr). \tag{10}
\]
For the receiver's polynomial-bit moduli, (10) is \(\exp(O(Q_n))\) in the displayed regime. The prime factors and their product are checked. No test claiming that a failed candidate was the true totient is needed. The cases \(r=1,2\) instead require only one whole modulus residue and are precisely the asymmetric cases above.

Thus (3) is an acquired exact joint operation whenever its correction data are actually supplied. Equations (5)--(9) specify the cost and information tradeoff of this affine-reference route. They neither acquire new totient residues nor assert that every possible joint source must use this route.
