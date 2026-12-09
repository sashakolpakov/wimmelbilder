# Unit-low row bounds and factorization from two independent draws

For odd \(n>1\) and a positive integer \(m\) given in binary, give \((u,J_1,J_2)\) the globally normalized weight \(|F_n(u+nJ_1)F_n(u+nJ_2)|^{2m}\), with \(u\) a unit modulo \(n\) and \(J_1,J_2\bmod n\). Here \(F_n(v)=\sum_{\sigma^2=1\bmod n^2}\exp(2\pi i v\sigma/n^2)\). At the public power \(m=n^2\), two independent returned values of \(u\) give a verified proper factor with probability greater than \(0.49\) on every input with at least two distinct prime bases.

We first bound the row marginal at every power. At \(D=p^e\parallel n\), put \(P=n/D\) and \(r=[2P^{-2}u]_{\rm signed,D}\). The rows \(r\) are independent over the whole powers \(D\). At a single power, on centered signed integers \(|r|\le(D-1)/2,\ p\nmid r\), the mass is proportional to \(Z(r)^2\), where
\[
 w(r,z)=\cos^{2m}\!\left(\pi(z+r/D)/D\right),\qquad
 Z(r)=\sum_{|z|\le(D-1)/2} w(r,z).
\]
These statements follow from the CRT bijection on the common low and both high digits. In particular the row is weighted by the square of its one-replica sum. [Coordinates of the globally normalized unit-low law](heavy-cofactors-in-globally-normalized-same-low-replicas.md#exact-factorization-of-the-globally-tilted-law)

## Uniform bounds on a signed row

Define the real width \(H=\min(D,\max(1,D^2/\sqrt m))\). There are absolute positive constants \(c,C\) such that the row probability \(\mu_D(r)\) satisfies
\[
\begin{aligned}
 \mu_D(r)&\le (C/H)e^{-c r^2/H^2},\\
 \mu_D(r)&\ge c/H &&\text{if \(r\) is allowed and \(|r|\le H/4\)},\\
 \mu_D(1)=\mu_D(-1)&\ge c/H .
\end{aligned}                                                        \tag{1}
\]
Consequently each written integer residue class \(v\bmod Q\), \(Q\ge1\), and each \(A\ge1\) satisfy
\[
       \Pr[r\equiv v\bmod Q]\le C(1/Q+1/H),\qquad
       \Pr[|r|>AH]\le C e^{-c A^2}.                                  \tag{2}
\]
The signed representative is used before reduction modulo \(Q\). In particular \(Q\) need not divide \(D\).

To prove the bounds, set \(K=\max(1,D/\sqrt m)\), \(\alpha=m/D^2\), and \(b(r)=w(r,0)^2\). Uniformly in the allowed row we have
\[
            c_0 K\le Z(r)/w(r,0)\le 4K.                              \tag{3}
\]
For \(z\ne0\), integration of \(\tan v\ge v\) on nonnegative absolute cosine arguments gives \(w(r,z)/w(r,0)\le e^{-\pi^2\alpha |z|(|z|-1)}\), using \(|r|/D\le1/2\). The origin and its two neighbors contribute at most three after division. For \(|z|\ge2\), \(|z|(|z|-1)\ge z^2/2\) and \(\alpha\ge K^{-2}\). Integral comparison bounds the two remaining tails by \(\sqrt{2/\pi}\,K\), proving the upper bound. When \(K\le8\), the origin gives the lower bound with \(c_0\le1/8\). Otherwise there are at least \(K/8\) sites \(|z|\le K/8\) in range. At these sites \(\pi|z+r/D|/D\le\pi/(4\sqrt m)\), so \(\log\cos v\ge-v^2\) on \(|v|\le\pi/3\) gives \(w(r,z)\ge e^{-\pi^2/8}\). This proves (3), for example with \(c_0=e^{-\pi^2/8}/8\). Thus \(\mu_D(r)\) is within absolute multiplicative factors of \(b(r)/\sum_{p\nmid j}b(j)\), with the sum on the centered grid. [Related row and digit envelopes](conditional-and-harmonic-tilts-of-global-replica-lags.md#proposing-two-digit-positions)

Put \(H_0=D^2/\sqrt m\). Comparing the row cosines by the same \(\tan v\) inequality yields
\[
         \frac{b(r)}{b(1)}\le
             \exp\{-2\pi^2(r^2-1)/H_0^2\}.                            \tag{4}
\]
If \(H=D\), the ratio is at most one and the range has \(|r|/H\le1/2\). Otherwise \(H_0\le H\), and \(H\ge1\). In both cases (4) gives \(b(r)/b(1)\le C_1e^{-c_1r^2/H^2}\). Summing the dominating Gaussian on the unrestricted integer grid gives \(O(H)\) as an upper bound on the sum of ratios over the allowed rows.

If \(H\ge8\), then \(H\le H_0\), and at every \(|r|\le H/4\) the lower log-cosine bound gives \(b(r)/b(1)\ge b(r)\ge e^{-4\pi^2r^2/H_0^2}\ge e^{-\pi^2/4}\). This interval lies in range and contains \(\gg H\) allowed rows since \(p\ge3\). If \(H<8\), the two rows \(r=\pm1\) already give a lower bound \(\gg H b(1)\) on the sum. For this latter range, any allowed row with \(|r|\le H/4\) must have \(|r|=1\). Thus \(\sum_{p\nmid j}b(j)\asymp H b(1)\), with all terms in range, proving (1). The exact symmetry follows by replacing \((r,z)\) by \((-r,-z)\) in \(Z\). On either side of zero a residue class has spacing \(Q\), so summing the Gaussian in (1) by integral comparison costs \(O(1+H/Q)\) before the \(1/H\) factor. Beyond \(AH\), remove a factor \(e^{-cA^2/2}\) and sum the Gaussian with half the exponent. This gives (2), with adjusted absolute constants.

## Two draws at \(m=n^2\)

With at least two bases, there is a whole prime power \(D_s\le\sqrt n\). We use it only in the proof. Here \(H_0\le1,\ K=1\). At this component the probability of \(|r|\ne1\) is at most
\[
     16\sum_{j=2}^\infty e^{-2\pi^2(j^2-1)}
      \ \le\ 16e^{-6\pi^2}/(1-e^{-10\pi^2})
      \ <\ \varepsilon,\qquad \varepsilon=2^{-75}.
\]
Indeed, the two modal rows contribute at least \(2b(1)\) to the normalizer, and each other row contributes at most \(16 b(r)\) by (3). Apply (4) and sum both signs. In the series, successive squared exponents \(j^2-1\) increase by at least five.

Draw \(u,u'\) independently. With probability at least \((1-\varepsilon)^2\), both local rows at \(D_s\) have magnitude one. Let \(\tau\in\{1,-1\}\) be the unique sign for which \(r'_s=\tau r_s\) there. Now fix any other whole power \(D'\). At this component a signed unit cannot equal its negative, since \(D'\) is odd. By row symmetry every atom has mass at most \(1/2\). Independence between draws and across components therefore gives
\[
        \Pr[r'_{D'}\ne\tau r_{D'}\bmod D'
               \mid r_s,r'_s]\ \ge\ 1/2
\]
on the magnitude-one event. There is no upper size restriction on \(D'\). Since \(2(n/D)^{-2}\) is a unit modulo its respective \(D\), the difference \(u'-\tau u\) is then zero modulo \(D_s\) and nonzero modulo \(D'\). The algorithm tries both \(\gcd(u'-u,n)\) and \(\gcd(u'+u,n)\); one gives a proper divisor with probability at least \((1-\varepsilon)^2/2>0.49\).

Fresh independent pairs, verification and recursion give full factorization with polynomial overhead over the sampler on smaller moduli. There are fewer than \(2.01\) expected pairs per non-prime-power split, and only \(O(\log n)\) verified splits. Primes and prime powers can be recognized directly. Given the factors, the unit low itself has an exact polynomial-expected-work sampler by the ordinary local triple construction and CRT. [Exact local triple generation](conditional-and-harmonic-tilts-of-global-replica-lags.md#local-weights-and-monotone-row-envelopes)

The two tested gcds also work when each returned low is specified up to one global sign. The proof uses those global residues to compare signs at different prime powers. The squared residue \(u^2\bmod n\) loses the independent local signs. The row estimates and the two-draw receiver were developed in discussion with ROOT.
