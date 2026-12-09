# Exact reduced-form sampling from raw factored integers

9 December 2026.

For every negative integer \(D\equiv0,1\pmod4\), an exact uniform sampler for proper primitive reduced positive binary forms of discriminant \(D\) has expected bit work
\[
 \frac{\sqrt{|D|}}{h(D)}\operatorname{poly}(\log(|D|+2)). \tag{1}
\]
No factorization of \(D\), class-number evaluation, numerical root list, or class-number lower bound enters execution. Dropping primitivity and inserting the automorphism weight gives the Hurwitz distribution, with \(h(D)\) replaced by \(H(|D|)\). The displayed class-number factor is retained; this is not a uniformly polynomial-logarithmic assertion. This draft does not acquire a first three-square embedding or a factoring algorithm.

## Raw products and the exact envelope

Set \(X=\lfloor\sqrt{|D|/3}\rfloor\), \(C_X=\prod_{p\le X}(1-1/p)\). Use [Kalai, *Generating Random Factored Numbers, Easily*](https://link.springer.com/content/pdf/10.1007/s00145-003-0051-5.pdf), before its final size and acceptance tests: the product \(U\) of prime entries in the decreasing random chain has probability \(C_X/u\) at every integer \(u\) supported on primes at most \(X\). Neither \(C_X\) nor that prime list is computed.

Draw three independent raw products \(U,V,W\). Put \(A=UVW^2\) and reject unless \(A\le X\) and \(W^2\mid D\). Stop a path immediately when its accumulated product exceeds \(X\); all retained paths are unchanged and stored integers have polynomial bit length. For
\[
 E_D(a)=\sum_{w^2\mid\gcd(a,|D|)}w\tau(a/w^2)
\]
the exact retained marginal is
\[
 \Pr(A=a,W^2\mid D)=C_X^3E_D(a)/a. \tag{2}
\]
For each eligible \(w\), there are \(\tau(a/w^2)\) ordered pairs \(uv=a/w^2\), each triple having probability \(C_X^3w/a\).

Let \(\delta\in\{0,1\}\) be the parity of \(D\), and define
\[
 F_D(t)=t^2+\delta t+(\delta-D)/4,
 \qquad R_D(a)=\#\{t\bmod a:F_D(t)=0\bmod a\}.
\]
Then \(R_D(a)\le E_D(a)\). Both sides are multiplicative. For odd \(p^e\Vert a\), roots correspond to \(y^2=D\pmod{p^e}\). Writing \(v=v_p(D)\), their number is \(p^{\lfloor e/2\rfloor}\) if \(v\ge e\), zero if \(v<e\) is odd, and at most \(2p^j\) if \(v=2j<e\). Each is dominated by
\[
 E_D(p^e)=\sum_{j\le\min(\lfloor e/2\rfloor,\lfloor v/2\rfloor)}p^j(e-2j+1).
\]
At two, odd \(D\equiv5\pmod8\) has no roots, while \(D\equiv1\pmod8\) has exactly two at every positive depth, each lifted uniquely from depth one. The bound is \(2\le e+1\). For \(D=-4m\), use the square-root valuation argument for \(t^2=-m\); unit-root counts at residual depths \(1,2,\ge3\) are at most \(1,2,4\), respectively. Each is at most residual depth plus one, and its envelope using \(m\) is bounded by \(E_D\).

The sampled factorization of \(a\) and divisions into \(D\) compute \(E_D,R_D\) and an exact uniform root in expected polynomial bit work. Each prime-power root is a constant-size unit-root branch and a uniform free lift. Prime square roots, Hensel lifting and CRT do not enumerate the free lifts.

## Canonical class law and cost

After (2), accept with rational probability
\[
                         aR_D(a)/(XE_D(a))\le1. \tag{3}
\]
Reject if \(R_D(a)=0\); otherwise draw a uniform root. Choose its representative so \(b=2t+\delta\in(-a,a]\), and put \(c=(b^2-D)/(4a)\). Retain only if \(a\le c\), \(b\ge0\) when \(a=c\), and \(\gcd(a,b,c)=1\). The candidate is tested for being already canonical reduced; arbitrary reduction before retention would bias this proof.

Every pair \((a,t)\) reaches these final tests with the same probability \(C_X^3/X\). Every canonical primitive class occurs exactly once. Its bound \(a\le X\) follows from \(4ac-b^2=|D|\), \(c\ge a\), \(|b|\le a\); the half-open interval removes the negative \(|b|=a\) boundary. Thus success is exactly \(C_X^3h(D)/X\). The effective bound \(C_X\gg1/\log(X+2)\) and polynomial expected trial work prove (1). For \(X=1\), use the empty-product convention.

For the Hurwitz law, omit the gcd test and accept additionally with probability \(2/|\operatorname{Aut}_{SL_2(\mathbb Z)}|\). This is one ordinarily, one half for \(a=c,b=0\), and one third for \(a=b=c\), including scaled forms. Success is exactly \(C_X^3H(|D|)/X\), with \(H(3)=1/3,H(4)=1/2\).

## Three-square scope

The all-discriminant sampler covers both class quantities in
\[
 r_3(m)=12H(4m)\ (m\equiv1,2\bmod4),\qquad
 r_3(m)=24H(m)\ (m\equiv3\bmod8),
\]
with \(r_3(4m)=r_3(m)\) and the usual excluded residue class. It does not create a first quaternion embedding. [Voight, *Quaternion Algebras*, Chapter 30](https://link.springer.com/chapter/10.1007/978-3-030-56694-4_30), makes the constructive class action conditional on an initial representation. [Mosunov, Section 3](https://arxiv.org/pdf/1311.3379), likewise starts with a written pure quaternion \(\mu^2=-m\). Hurwitz ideal principalization is subsequent work.

The direct gluing alternative exposes a specific missing root. If \(B=\left(\begin{smallmatrix}a&\beta\\\beta&c\end{smallmatrix}\right)\), \(\det B=m\), and \((a,m)=1\), its discriminant group has a generator of norm \(a/m\). Gluing \(B\oplus[m]\) to a unimodular ternary lattice requires \(at^2\equiv-1\pmod m\). The sampled root \(\beta^2\equiv-m\pmod a\) does not supply it. Some classes fail that genus condition: at \(m=5\), the form \([2,2,3]\) has \(-2\) nonsquare modulo five. This diagnoses this gluing construction, not every possible class-to-embedding map.

Under an actually acquired outer law proportional to \(w_mr_3(m)\), supported on \(1\le m\le M\), a valid conditional cost bounded by \(P(\log(M+2))\sqrt m/r_3(m)\) would average to
\[
 P(\log(M+2))\,
 \frac{\sum_m w_m\sqrt m}{\sum_m w_mr_3(m)}.
\]
This algebraic cancellation neither acquires the outer law nor pays the first embedding or the remaining global ratio.

The envelope, all local cases, canonical law, automorphism weights and all-discriminant extension received an independent mathematical audit before this draft. No arithmetic experiment was used.

The final 5972-byte draft (SHA256
`005835a4a7b2048ebd543d07ba5605228dc35f0e494fd6768fe639c3e24b8c7e`)
received complete author, ROOT, and independent structured-frame reviews.
The publication adds only the date and this receipt.
