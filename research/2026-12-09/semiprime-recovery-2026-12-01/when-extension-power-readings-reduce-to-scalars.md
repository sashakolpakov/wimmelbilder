# Factoring signals from products over roots

For every odd semiprime with distinct factors, the quadratic extension test below has at most **twice** the proper-divisor probability of one scalar test. For cubic extensions, two scalar tests suffice within a factor of **21**, after a trial division by 3. One of those scalar tests can recover a factor even when the ordinary scalar test misses on the same input. These comparisons concern actual gcd discoveries per fresh uniform unit, including the cost of computing each reading.

## Paid experiment and local probabilities

Let \(N=pq\), \(p<q\), and \(f_N(x)=(1+x)^N-1-x^N\). For a fresh uniform unit \(U\), the degree-\(b\) experiment takes the gcd with \(N\) of

\[
 R_b(U)=\operatorname{Res}_Z(Z^b-U, f_N(Z)).
\]

In the free algebra modulo the monic polynomial \(Z^b-U\), binary powering and a division-free determinant of multiplication by the remainder compute this number modulo \(N\) in \(\operatorname{poly}(b,\log N)\) bit work. No root of \(U\) is supplied. This uses the familiar short quotient-ring powering operation; here the determinant asks whether *some* root passes a congruence. [Earlier folded readings](folded-resultants-and-short-local-ratios.md) · [Agrawal, Kayal and Saxena](https://annals.math.princeton.edu/2004/160-2/p12)

For \(\ell\mid N\), write \(r=N/\ell\). At a geometric root, \(f_N=f_r^\ell\) in characteristic \(\ell\). Let \(\delta_{\ell,b}\) be the fraction of units \(U\in\mathbb F_\ell^\times\) such that \(z^b=U\) has at least one solution of \(f_r(z)=0\) in the algebraic closure. This counts distinct images \(U\). Put \(\epsilon_\ell=\delta_{\ell,1}\). CRT makes the two local events independent on a fresh uniform unit. If \(D(x,y)=x+y-2xy\), the proper-divisor rate of the product test is exactly \(K_b=D(\delta_{p,b},\delta_{q,b})\). Uniform unit generation may itself yield a divisor before the test.

## A bound at the larger prime

At \(q\), the function \(F(x)=x^p\) is multiplicative, odd and nonadditive. Additivity on the prime field would imply \(F(x)=xF(1)=x\), which contradicts the polynomial root bound since \(1<p<q\).

For every nonzero increment \(a\), the probability over a uniform \(t\in\mathbb F_q\) that \(F(t+a)=F(t)+F(a)\) is the same number \(A\), by scaling by \(a\). If \(A>2/3\), fix any \(a,c\). The increments \(a\) at \(t\), \(c\) at \(t+a\), and \(a+c\) at \(t\) all succeed together for some \(t\) by a union bound. A zero increment always succeeds. Subtraction forces \(F(a+c)=F(a)+F(c)\), a contradiction. Consequently \(A\le2/3\); removing the automatic success at 0 gives \(\epsilon_q<2/3\).

## Quadratic roots

At a prime \(\ell\), a rational successful root \(z\) contributes \(U=z^2\); each image has at most two such preimages. For a successful nonsplit root, Frobenius exchanges \(z\) and \(-z\). Multiplying their two equations gives \((1-U)^r=1-U^r\), so \(-U\) passes the scalar test. It follows that

\[
 \epsilon_\ell/2\ \le\ \delta_{\ell,2}\ \le\ \min(1,2\epsilon_\ell).
\]

Set \(x=\epsilon_p,y=\epsilon_q\). If both are at most \(1/2\), the maximum of \(D\) on \([0,2x]\times[0,2y]\) is at a corner and is at most \(2D(x,y)\). If they straddle \(1/2\), \(D(x,y)\ge1/2\). If both exceed \(1/2\), put \(m=\min(x,y)\le2/3\). Then \(D(x,y)\ge1-m\), and both extension rates belong to \([m/2,1]\), on which their proper-divisor probability is at most \(1-m/2\) by the same corner check. Since \(1-m/2\le2(1-m)\),

\[
                      K_2\le2D(\epsilon_p,\epsilon_q).
\]

## Cubic roots

Assume \(p,q>3\). Put \(P(t)=t^2-t+1\) and let \(\beta_\ell\) be the unit probability of \(P(t)^r=P(t^r)\) locally. The actual scalar reading for this test is \(P(t)^N-P(t^N)\bmod N\).

If \(\ell\equiv1\bmod3\), cubic fibers have either three rational roots or one Frobenius orbit of length three. A hit of the first type is an image of a rational scalar root. In the second type, multiplying \((1+z)^r=1+z^r\) over the three roots gives \((1+U)^r=1+U^r\), since \(r\) permutes the cube roots of unity. Thus \(\delta_{\ell,3}\le2\epsilon_\ell\).

If \(\ell\equiv2\bmod3\), let \(t^3=U\) be the unique rational cube root, which is locally uniform. The other two roots are \(t\omega,t\omega^2\) with \(\omega^2+\omega+1=0\). A hit there implies a hit at both, and multiplying their equations gives \(P(t)^r=P(t^r)\). Thus \(\delta_{\ell,3}\le\epsilon_\ell+\beta_\ell\). This argument uses \(t\) to count local probabilities. The replacement scalar test draws its own uniform input.

To turn these bounds into proper-gcd rates we also need an upper bound on \(\beta_q\). Write \(B(t)\) for its equality on the full field. Since \(P(t)=P(1-t)\), simultaneous success of \(B(t),B(1-t)\) implies

\[
 F(t)=F(1-t)\quad\text{or}\quad F(t)+F(1-t)=1.
\]

The first has exactly \(g=\gcd(p,q-1)\) solutions by taking the ratio \(t/(1-t)\); neither endpoint is a solution, and \(-1\) is not a \(p\)-th root of unity. The second has at most \(\lfloor2q/3\rfloor\) solutions by the increment argument and oddness. If \(g=1\), inclusion-exclusion gives \(2\#B-q\le1+\lfloor2q/3\rfloor\). Inserting \(q\equiv1,5\bmod6\) and removing the success at zero gives \(\beta_q\le5/6\).

Otherwise \(p\mid q-1\). If \(q-1\ge4p\), the nonzero polynomial \(P(T)^p-P(T^p)\bmod q\) has degree \(2p-1\) with leading coefficient \(-p\). Removing the zero root gives \(\beta_q\le(2p-2)/(q-1)<1/2\). The remaining possibility is \(q=2p+1\). For every nonsquare \(t\), \(F(t)=-1\) and \(P(-1)=3\), whereas \(P(t)^p\in\{0,1,-1\}\). Thus \(\beta_q\le1/2\) there as well.

For \(0\le x\le1\) and \(0\le y\le u<1\), one has \(D(x,y)\ge(1-u)(x+y)/(1+u)\), because \(2xy/(x+y)\) increases in each argument. Combining \(\epsilon_q\le 2/3\), \(\beta_q\le5/6\) and the cubic fiber counts yields

\[
 K_3\le 10D(\epsilon_p,\epsilon_q)+11D(\beta_p,\beta_q).
\]

Run the ordinary defect gcd with probability \(10/21\) and the \(P\)-test gcd with probability \(11/21\). This costs polynomial time in \(\log N\) and succeeds with probability at least \(K_3/21\). The replacement draws fresh scalar inputs, so the guarantee compares aggregate probabilities for each fixed \(N\).

At \(N=943\), \(t=166\), \(U=t^3\bmod N=746\), the ordinary defect is 907, coprime to \(N\). The extra scalar reading is 736 and the cubic resultant is 805, each with gcd 23. The extension hit at 23 comes from the conjugate pair, and both cube maps at \(23,41\) are permutations. Running the verifier with `--self-test` also checks the comparisons by exact unit counts on all 55 distinct pairs from the primes 5 through 41. [Finite replay](check_small_orbit_norms.py)

## Growing the orbit

If \(b\mid\ell-1\) and \(r\nmid b\), any root \(z\) of \(z^b=U\ne0\) has \(z^\ell/z=\zeta\in\mu_b(\mathbb F_\ell)\). Its conjugates run through \(z\mu_t\), where \(t\mid b\) is the order of \(\zeta\). Multiplying their equations shows \(v=(-1)^{t+1}z^t\) is a rational scalar root. For fixed \(t\), \(U\) is a fixed signed \((b/t)\)-th power of \(v\). Hence \(\delta_{\ell,b}\le\tau(b)\epsilon_\ell\) on this branch. If \(b\) divides both group orders, \(K_b\le5\tau(b)D(\epsilon_p,\epsilon_q)\), provided the input primes do not divide \(b\). Checking \(\gcd(b,N)\) is public.

Independently of any splitting assumption, put \(q=p+h\) with \(2\le h\le p-3\). At \(p\), for any successful root put \(\zeta=z^{p-1}\in\mu_b\) in the algebraic closure. Then

\[
 (1+\zeta z)(1+z)^h-1-\zeta z^{h+1}=0 .
\]

This polynomial in \(z\) has degree at most \(h\), has a zero at 0, and is nonzero: its coefficients at degrees 1 and \(h\) are \(h+\zeta\) and \(1+h\zeta\), which cannot both vanish. At \(q\), set \(\zeta=z^{q-1}\). Clearing the denominators for exponent \(q-h\) gives

\[
 (1+\zeta z)z^{h-1}-(z^{h-1}+\zeta)(1+z)^h=0.
\]

Its degree is \(2h-1\) and its leading coefficient is \(-1\). The possible root \(-1\) also satisfies the cleared equation. Counting roots for the at most \(b\) possible \(\zeta\) bounds distinct images, including all extension-field images:

\[
 \delta_{p,b}\le\frac{b(h-1)}{p-1},\qquad
 \delta_{q,b}\le\frac{b(2h-1)}{q-1}.
\]

These bounds apply on an infinite family beyond quarter-time ordinary Fermat scanning. Partition \([X,2X]\) into intervals of length at most \(H=\sqrt X\exp(\sqrt{\log X})\). The prime number theorem gives an interval containing \(\gg H/\log X\) primes. Its extreme primes satisfy \(H/\log X\ll h\le H\). Starting from \(\lceil\sqrt N\rceil\), ordinary Fermat scanning takes \(h^2/[2(\sqrt p+\sqrt q)^2]+O(1)=\exp(\Omega(\sqrt{\log N}))\) increments on those pairs. For every \(b\le L_N[1/4,O(1)]\), the entire random resultant hits with probability at most \(N^{-1/4+o(1)}\). A union bound preserves that exponent over quarter-many trials, even for history-dependent degrees when each \(U\) is freshly uniform. An optional proper gcd when drawing \(U\) adds at most \(1/p+1/q\) per raw draw.

Targeted choices of \(U\) and other numerical readouts remain open. An all-input quarter bound requires a paid source with a sufficient proper-divisor rate on the remaining inputs.
