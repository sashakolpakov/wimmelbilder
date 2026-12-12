# Recovering prime factors from one canonical collision count

For each odd modulus \(m>1\), fix the observation count to \(L(m)=\lceil\log_2(2m)\rceil\). Let \(T(m)\) be the equal-target collision probability at exactly this count. Absolute accuracy \(O(m^{-1-\epsilon})\) for any fixed \(\epsilon>0\) suffices to recover all prime factors of every input. At the boundary \(O(1/m)\), the same scalar suffices on all inputs having two distinct prime bases, with arbitrary exponents and balance. The query moduli have \(O_\epsilon(\log n)\) bits, and the work outside the scalar calls is polynomial in the bit length of \(n\).

Here \(M_n(h)\) is the following conditional probability. Draw a uniform unit \(U\bmod n\) and \(h\) independent random monic quadratics. Observe the pair of units \((1,1)\) for every quadratic at \(U,U^2\), using independent uniform unit-square multipliers on unit evaluations and independent uniform unit fills at native prime powers where an evaluation is a nonunit. Test whether the difference of the first quadratic's evaluations is divisible by every prime dividing \(n\). We use the parent result's product formula and moment reconstruction. The selection of one canonical count by padding, the two-base boundary argument and the exceptional-input extension arose in joint work. [Equal-target collision probabilities and their moment reconstruction](https://github.com/sashakolpakov/wimmelbilder/blob/5e622e1a6dcd281feaa1aafea4d311f3be5a2502/research/2026-12-12-094723-485049Z-hourly-42854393e0c4/recovering-every-native-prime-from-equal-target-collision-probabilities.md)

## Selecting the count by the modulus

Remove the full powers of \(2,3,5\) first and handle the unit residual directly. Write \(n\) for the remaining odd input and \(L=L(n)\). For every odd prime \(p\), put
\[
 u_p=2-1/p,\qquad \delta_p=(2p-1)/p^2,\qquad a_p=(p-2)(1-\delta_p),
 \qquad C_p(h)=1-\frac{a_p}{u_p^h+p-2}.
\]
Then \(M_n(h)=\prod_{p\mid n}C_p(h)\), with each distinct prime used once, and \(T(m)=M_m(L(m))\). To request height \(h\ge L+4\), inspect the increasing sequence
\[
                 3^k,\quad 5\cdot3^{k-1},\quad 3^{k+1}
                 \qquad(k=1,2,\ldots)
\]
with repeated endpoints taken once. The ratios between neighbours are \(5/3\) and \(9/5\). Take the first filler \(f\) for which \(nf>2^{h-2}\). Its predecessor satisfies \(nf_{\rm prev}\le2^{h-2}\), so \(2^{h-2}<m=nf\le2^{h-1}\), exactly the cell \(L(m)=h\). An \(O(h)\)-step scan with integer comparisons suffices.

The known correction \(K_f(h)=\prod_{q\mid f}C_q(h)\) contains only primes 3 and 5. Since \(C_q(h)\ge\delta_q\), it satisfies \(K_f(h)\ge\delta_3\delta_5=1/5\). It is an exact rational of \(O(h)\) bits. In particular,
\[
  T(m)=K_f(h)M_n(h),\qquad
  \left|2^h\left(1-\frac{\widetilde T(m)}{K_f(h)}\right)
                      -2^h(1-M_n(h))\right|
       \le 5C4^{\,1+\epsilon}2^{-\epsilon h}                         \tag{1}
\]
when \(|\widetilde T(m)-T(m)|\le C m^{-1-\epsilon}\). The case \(\epsilon=0\) bounds the scaled error by \(20C\). One may request rounded binary answers with an additional \(O(h)\) guard-bit allowance.

## Fixed power improvement

Use \(h=H,\ldots,H+2L\) with \(H=\lceil c_\epsilon L\rceil\), where the constant is large in terms of \(\epsilon,C\). The underlying approximation is
\[
 \left|\sum_{p\mid n}a_p\beta_p^h-2^h(1-M_n(h))\right|
 \le 2n^4(18/25)^h,\qquad \beta_p=\frac{2p}{2p-1}.
\]
Taking \(c_\epsilon\) large makes this error and (1) jointly at most \(2^{-220L}\). For completeness, the resulting measurements are power sums with weights \(a_p\beta_p^H\ge4/9\). A Hankel matrix of order \(r\le\omega(n)\) has minimum eigenvalue at least \((4/9)2^{-16L}\) by the inverse Vandermonde bound in the parent proof. Larger orders are rank deficient before perturbation. This lower bound holds at every nonnegative starting height \(H\). The same rank test and recurrence solve recover the coefficients of \(\prod_{p\mid n}(X-\beta_p)\) by continued fractions, since their common denominator divides \(\prod_{p\mid n}(2p-1)\le2^{2L}\). Recover \(p=\beta_p/[2(\beta_p-1)]\) from each rational root, verify primality and division, and remove the full powers. Integer parts, guards and all linear algebra have polynomial bit size for fixed \(\epsilon,C\).

Fresh calls with per-modulus mean absolute error \(O(m^{-1-\epsilon})\) also suffice. Markov's inequality increases the accuracy constant by a fixed factor to give high single-call confidence. Medians of \(O(\log(2L))\) independent calls give simultaneous good accuracy with constant probability. Under an advertised uniform expected work bound, a constant-factor timeout per call can be counted as an error before amplification. Verify the entire factorization and repeat after any failure. Thus a uniformly quarter-scale supplier gives a quarter-scale factoring algorithm. On these deliberately padded inputs the collision bit itself can be generated in polynomial expected work. Generate the known local filler bits, and use the parent proof's exact rare-failure gate on the residual \(n\) at \(h\ge512L\). The required scalar accuracy remains a separate acquisition.

## The \(O(1/m)\) boundary

Use \(h_1=512L,\ h_2=513L\). First divide out primes up through \(C_0L^3\) for a sufficiently large fixed \(C_0\); use the residual bit length after stripping. For each remaining \(p\),
\[
        a_p\beta_p^h=p+\tfrac h2-4+O((h+1)^2/p).
\]
Indeed \(a_p=p-4+5/p-2/p^2\), and \((1+1/(2p-1))^h=1+h/(2p-1)+O(h^2/p^2)\) for \(p>h\). Summing the remainders and including the preceding geometric tail costs less than one. Thus at both canonical queries the scaled readings \(B_i=2^{h_i}(1-\widetilde T(m_i)/K_{f_i}(h_i))\) obey
\[
        |B_i-S-(h_i/2-4)w|\le B,\qquad
        S=\sum_{p\mid n}p,\quad w=\omega(n),\quad B=20C+2.
\]
Rounding is included in the extra constant. For \(L>8B\), the nearest integer to \(2(B_2-B_1)/L\) is \(w\). Then \(B_1-(h_1/2-4)w\) gives an interval of length \(2B\) containing the integer \(S\). Smaller inputs for the fixed accuracy constant can be handled directly. This gives a bounded list of prime sums on every input; multiplicities of known stripped primes can be handled separately.

For the two-base promise, handle the single-base residual by ordinary perfect-power and primality tests. If \(n=p^e q^d\), try each candidate sum \(s\) and exponent guesses \(1\le e',d'\le L\). List the integer roots of the nonzero polynomial
\[
                         X^{e'}(s-X)^{d'}-n.
\]
Its degree and coefficient bit lengths are polynomial in \(L\). The true guesses yield \(p\) and \(s-p=q\), which are verified in the original input. A fixed-confidence pair of estimates works with factor verification and repetition as above. The full support argument for unrestricted numbers of bases uses the power improvement in (1).

## A power-sparse set of inaccurate moduli

Suppose that in each sufficiently large cell \(L(m)=h\), at most \(O(2^{(1-\gamma)h})\) odd moduli may violate the power-saving accuracy contract, for a fixed \(\gamma>0\). Assume a uniform runtime cap, or an advertised per-modulus expectation allowing timeouts, including on these exceptions. Increase \(c_\epsilon\) above to a constant depending also on \(\gamma\). For each repetition at each height draw a fresh uniform prime
\[
                        r\in(2^{h-2}/n,\ 2^{h-1}/n],
             \qquad m=nr .
\]
For sufficiently large \(L\), \(r>n\) and \(r\ge h\). Integer rejection sampling and primality testing produce this prime in polynomial expected work by the prime number theorem on a factor-two interval. The calibration \(C_r(h)\) is computed directly by rational arithmetic of \(O(h\log r)\) bits. Bernoulli's inequality gives \(u_r^h=2^h(1-1/(2r))^h\ge2^{h-1}\), and \(r\le2^{h-1}\), hence \(C_r(h)\ge1/2\).

Different primes give distinct moduli in the required cell. There are \(\gg2^h/(nh)\) candidate primes, so the exceptional fraction is \(O(nh\,2^{-\gamma h})\). For \(H\) sufficiently large compared with \(L/\gamma\) this is below \(1/16\). Take a median of the individually corrected readings \(2^h(1-\widetilde T(nr)/C_r(h))\) using fresh primes and fresh supplier coins. The good readings all estimate the same residual moment. The preceding recovery and verification now apply on every input despite the exceptional moduli. This is the multiplicative density argument used for earlier complete-grid readings. [Prime padding and exceptional moduli](https://github.com/sashakolpakov/wimmelbilder/blob/36870eab39d738d7896ddc854b207df0f7d289d4/research/2026-12-09/power-saving-accuracy-and-prime-padding-for-complete-grids.md)

The deterministic finite check covered 6,536 height cells and 40 signed calibration errors on exact probabilities. With errors of opposite signs of size \(1/(8m)\), the bounded-list test recovered \(65537,65539\) on both their product and \(65537^2\cdot65539\). These two fixtures used heights \(2L,3L\) to check the rounding arithmetic on the specified inputs. The proof uses the larger heights stated above.
