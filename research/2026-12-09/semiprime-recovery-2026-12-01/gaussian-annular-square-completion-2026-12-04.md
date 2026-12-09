# Uniform primitive Gaussian square completions in a norm interval

Let \(\alpha_0\in\mathbb Z[i]\) be a supplied primitive Gaussian integer of odd norm \(s\), with the rational prime factors of \(s\) given. Here primitive means that the real and imaginary integer coordinates have gcd one. Let \(V,J\) be positive integers satisfying
\[
                 16\sqrt V\le J\le V.
\]
There is an exact uniform sampler for the Gaussian integers
\[
  \bigl\{\,\alpha_0 z^2:\ z\in\mathbb Z[i],\quad
  V<\operatorname{Nm}(z)\le V+J,\quad
  z\text{ primitive and of odd norm},\quad \alpha_0 z^2\text{ primitive}\,\bigr\}.
\]
It supplies \(z\) as well as \(\alpha_0 z^2\), with expected bit work polynomial in the written input length. In particular it supplies the actual generator of the ideal square factor, keeping the given \(\alpha_0\) fixed. No factorization of \(\operatorname{Nm}(z)\) is used.

## An exact uniform primitive annulus law

Let \(\mathcal W\) be the full set of primitive Gaussian integers of odd norm in \((V,V+J]\). The condition on \(J\) implies \(V\ge256\). The eight rotations and reflections act freely on \(\mathcal W\), with one representative \(x+iy\) satisfying \(0<x<y\) in each orbit. Diagonal points have even norm, and a primitive axis point has norm one.

Set \(m=\lfloor\sqrt{\lfloor(V+J)/2\rfloor}\rfloor\). For each sampled \(1\le x\le m\), the allowed \(y\) lie between
\[
 \max\{x+1,1+\lfloor\sqrt{V-x^2}\rfloor\}
 \quad\text{and}\quad \lfloor\sqrt{V+J-x^2}\rfloor,
\]
and must have parity opposite to \(x\). Let \(b_x\) be their exact number, with zero for an empty interval. The upper bound \(x^2\le (V+J)/2\le V\) ensures the square roots are defined. If \(x^2\le V/2\), the real interval from the two radial bounds has width at most \(\sqrt2 J/\sqrt V\) by rationalizing their difference. If \(x^2>V/2\), the width after the condition \(y>x\) is at most
\[
 \sqrt{V+J-x^2}-x=\frac{V+J-2x^2}{\sqrt{V+J-x^2}+x}
          \le \sqrt2 J/\sqrt V.
\]
Thus \(b_x\le 1+\sqrt2 J/\sqrt V\). Take the integer \(B=4+2\lfloor J/\lfloor\sqrt V\rfloor\rfloor\) as a common upper bound. Draw \(x\) uniformly, retain it with probability \(b_x/B\), and draw \(y\) uniformly from the counted set. Reject unless \(\gcd(x,y)=1\). Each accepted positive pair has equal raw probability \(1/(mB)\). Rotate and reflect the retained pair by an independent uniform symmetry to get exact uniform \(w\in\mathcal W\).

Here \(mB=O(J)\). To lower-bound the acceptable pairs, use only prime \(x\) in \([2\sqrt V/3,7\sqrt V/10]\) in the count. Every admissible \(y\) for such an \(x\) satisfies \(x<y<2x\), so it is coprime to \(x\). The real radial interval has width at least \(J/(3\sqrt V)\), giving at least \(J/(12\sqrt V)\) integers of the required parity. The prime number theorem in this fixed-ratio interval gives \(\gg\sqrt V/\log V\) choices of \(x\) for large \(V\). Thus \(|\mathcal W|\gg J/\log V\), and the expected number of proposals is \(O(\log V)\). The algorithm does not test whether \(x\) is prime. The set also has positive support at every feasible finite \(V\), since \(x=1\) allows at least one even \(y>1\) in the stated norm interval, by the same radial width bound. The finite sizes below the prime number theorem threshold can be absorbed in the constants.

## Completing the square with the supplied factor fixed

Every rational prime \(p\mid s\) splits into two nonassociate Gaussian primes. Exactly one orientation, say \(\pi_p\), divides \(\alpha_0\) by primitivity. Compute such a representative as a Gaussian gcd of \(p\) and \(\alpha_0\). Its norm is \(p\), and \(p=\pi_p\overline{\pi_p}\). Given uniform \(w\in\mathcal W\), at each \(p\mid s\) replace every factor \(\overline{\pi_p}\) of \(w\) by \(\pi_p\), using repeated exact division and multiplication. The modified element \(z\) has the same norm and remains odd and primitive. Then \(\alpha_0 z^2\) is primitive: at a split prime a rational divisor would require both Gaussian orientations, which are excluded by this construction and the input primitivity. The norm is odd, and a rational inert prime cannot divide either primitive input factor. The number of successful divisions is bounded by \(\log_2\operatorname{Nm}(w)\), with at most one final failed division for each supplied prime. Gaussian Euclidean gcd and the integer arithmetic take polynomial written work.

Let \(\mathcal Z\) be the compatible set of \(z\) in the displayed theorem, and set \(j(v)=\#\{p:p\mid s,\ p\mid v\}\). Each \(z\in\mathcal Z\) with norm \(v\) has exactly \(2^{j(v)}\) preimages \(w\) in the full annulus. For every shared prime, an input can independently use either the original Gaussian factor or its conjugate, with the entire known exponent at that prime. Distinct choices give distinct Gaussian divisibility patterns, all with the same norm and primitive odd coordinates. These are all the preimages, since the map changes just those orientations and the chosen Gaussian generators fix the multipliers exactly. Accept the proposed \(z\) with probability \(2^{-j(v)}\). Each retained \(z\) now has the same raw mass \(1/|\mathcal W|\), so repetition gives the exact uniform law on \(\mathcal Z\). The map \(z\mapsto\alpha_0 z^2\) is exactly two-to-one, as \(z\) and \(-z\) are both in \(\mathcal Z\), giving the asserted element law.

## Cost of the multiplicity correction

Write \(r_2(v)\) for the number of solutions to \(x^2+y^2=v\) in integers. Gaussian unique factorization gives \(r_2(v)\le4\tau(v)\), where \(\tau(v)\) counts divisors. Also \(2^{\omega(v)}\tau(v)\le\tau_4(v)\) and \(\tau(v)^2\le\tau_4(v)\), where \(\tau_4(v)\) counts ordered factorizations into four positive integers. Both inequalities follow at prime powers from \(\tau_4(p^e)=\binom{e+3}{3}\), and extend by multiplicativity. Shiu's short-sum bound at modulus one applied to \(\tau_4\) gives
\[
            \sum_{V<v\le V+J}\tau_4(v)\ll J(\log V)^3.
\]
Indeed the interval has length greater than \(V^{1/3}\), the divisor function satisfies the growth hypotheses, \(\tau_4(p)=4\), and the prime harmonic sum is \(\log\log V+O(1)\). When \(J=V\), split the interval into two comparable halves to apply the version with length strictly less than the left endpoint. [Shiu's bound as stated by Nair and Tenenbaum, p. 119](https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf#page=1)

Consequently, for uniform \(w\in\mathcal W\),
\[
 \mathbb E_w 2^{j(\operatorname{Nm}w)}
 \le \frac{4\sum_{V<v\le V+J}\tau_4(v)}{|\mathcal W|}
 \ll (\log V)^4.
\]
By Cauchy–Schwarz, \(\mathbb E_w 2^{-j(\operatorname{Nm}w)}\gg(\log V)^{-4}\). This is the correction acceptance irrespective of the size or number of prime factors of \(s\). For any fixed finite \(V\) it is also at least \(1/(2V)\), since \(2^{j(v)}\le v\le2V\). All counts and exact acceptance tests used by the algorithm are on bounded integers, with at most polynomial expected fair-bit work including rejected draws.

As one measure of the difference between the element and integer laws, the norm output \(v\) of uniform \(z\in\mathcal Z\) satisfies
\[
     \sum_v\Pr(\operatorname{Nm}z=v)^2\ll \frac{(\log V)^{13}}{J}.
\]
In fact \(|\mathcal Z|=|\mathcal W|\,\mathbb E_w 2^{-j(\operatorname{Nm}w)}\gg J/(\log V)^5\). The number of elements in any norm fiber is at most \(r_2(v)\), and \(\sum_v r_2(v)^2\ll J(\log V)^3\) by the same divisor estimate. The sampler asserts uniformity over Gaussian elements and allows different sizes of the norm fibers.

## Ordinary integer interval and factoring scope

For an ordinary integer interval \((X,X+H]\), take \(V=\lfloor\sqrt{X/s}\rfloor\) and \(V+J=\lfloor\sqrt{(X+H)/s}\rfloor\), both computed by integer quotients and integer square roots. A sufficient condition for the annulus guard is \(64X^{3/4}s^{1/4}\le H\le X\). The real difference of the two multiplier bounds is at least \(H/(3\sqrt{Xs})\), and taking floors loses at most one. The written condition gives \(V\ge4096\), \(J\ge16\sqrt V\), and \(V+J\le2V\). The returned primitive element then has norm \(s\operatorname{Nm}(z)^2\) in \((X,X+H]\) and its square factor has the explicit principal generator \(z\). The fixed \(\alpha_0\) retains its element squareclass.

This supplies actual ordinary Gaussian norm preimages and a principal square-factor certificate in a fixed field. The width guard and the norm-fiber weights are part of the result. The quarter factoring problem still needs its useful joint incidence under the actual receiving law, including the shared-field and saved-fiber conditions. This annulus result supplies no estimate for that mass. [Existing quarter menu and its joint requirement](variable-gap-positive-word-menu-2026-12-04/README.md)
