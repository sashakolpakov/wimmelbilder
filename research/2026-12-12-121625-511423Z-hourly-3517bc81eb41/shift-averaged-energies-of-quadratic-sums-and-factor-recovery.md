# Shift-averaged energies of quadratic sums and factor recovery

Alexander Kolpakov — Thanksgiving 2026

For an odd integer \(n>1\) write \([x]_n\) for the representative in \([0,n)\), \(e_n(x)=\exp(2\pi i x/n)\), and \(g_n(x)=(-1)^{[x]_n}\). Given \(a\bmod n\), set
\[
 Q_a(x)=x(x-a),\qquad Z_t(b)=\sum_{x\bmod n}g_n(x+b)e_n(tQ_a(x)).
\]
All expectations over residues below use uniform probability unless conditioned explicitly.

**Theorem.** At each specified multiplier \(t\), the complete mean square over shifts is the additive order \(n/\gcd(t,n)\). An evaluator of the further mean over all multipliers with absolute error at most one suffices for complete integer factorization in expected polynomial additional bit work, using moduli whose bit lengths sum to \(O(\log N)\) on input \(N\). Conversely, supplied factors evaluate the double mean exactly in polynomial bit work. We also give a polynomial-bit algorithm for a weighted average over pairs of unit multipliers with a prescribed difference of their inverses. These computations give different answers because they average different samples.

## One common multiplier

Set \(\rho_n(c)=\mathbb E_b\,g_n(b+c)g_n(b)\). Counting the \([c]_n\) shifts that wrap gives
\[
 \rho_n(c)=(-1)^{[c]_n}(1-2[c]_n/n).
\]
For \(d=\gcd(t,n)\) and \(m=n/d\), the following simultaneous lag formula holds:
\[
 \mathbb E_b Z_t(b+c)\overline{Z_t(b)}=m\rho_m(c). \tag{1}
\]
Indeed, set \(r=x-y\) in the expanded product. The sum over \(y\) has phase \(t r(2y+r-a)\). It vanishes unless \(m\mid r\), and then equals \(n\). Since both \(d,m\) are odd, summing \(g_n(z+jm)\) over \(0\le j<d\) gives \(g_m(z)\) by alternating signs on the lifts. Folding both copies in the correlation therefore gives \(\sum_{j<d}\rho_n(c+jm)=\rho_m(c)/d\), proving (1), including \(t=0\).

In particular the complete two-variable mean is
\[
 S(n)=\mathbb E_{t,b}|Z_t(b)|^2
 =\frac{J(n)}{n},\qquad
 J(n)=\sum_{m\mid n}m\varphi(m),\qquad
 J(p^e)=\frac{p^{2e+1}+1}{p+1}. \tag{2}
\]
The divisor count is the number of elements of order \(m\) in the cyclic additive group. The Euler factor follows by summing a geometric series, and \(J\) and \(S\) are multiplicative. \(J\) is the classical sum of element orders of a cyclic group. [OEIS A057660](https://oeis.org/A057660)

For \(n=pq\) with distinct odd primes and \(s=p+q\), expansion gives
\[
 S(n)=n-s-1+(s^2-s+1)/n. \tag{3}
\]
After trial division through 5, \(s/n\le2/7\). On the whole interval \(0\le s\le2n/7\) the right side has derivative at most \(-3/7\). Thus an absolute error of one leaves only a constant number of candidate integers \(s\), found by binary search and tested by the discriminant \(s^2-4n\). For example \(n=77\) gives \(S(77)=4773/77\) and \(s=18\).

## Constant absolute accuracy for arbitrary integers

First strip 2, 3 and 5 from the input. For any remaining \(w>1\), take \(u=3^h\) with \(8w\le u<24w\). Formula (2) gives \(S(u)\ge 3u/4\) exactly from \(u\). A reading at \(uw\) with absolute error one, multiplied by \(w/S(u)\), rounds uniquely to \(J(w)\). The padded modulus has \(O(\log w)\) bits.

A pair of readings, with \(w=n,n^2\), thus supplies the integer \(K=J(n)J(n^2)\), with \(O(\log n)\) bits. If \(p^e\parallel n\) and \(3\nmid e\), then \(e\) or \(2e\) is \(1\bmod3\). Writing that exponent as \(j\), \(2j+1\) is an odd multiple of 3. Hence \((X^{2j+1}+1)/(X+1)\) is a multiple of \(\Phi_6(X)=X^2-X+1\) over \(\mathbb Z[X]\). In particular \(\Phi_6(p)\mid K\).

Here are details of the split with that multiplier. For a block \(b\mid n\) containing such a \(p\) and another prime, choose independent random monic cubic and quadratic polynomials over \(\mathbb Z/b\). Power a uniform element of the tensor product of their quotient algebras to \(K\), writing the six coordinates as a \(3\times2\) matrix. Take the joint gcd of \(b\) and the three two-row minors. At \(p\), irreducibility of both polynomials makes the tensor \(\mathbb F_{p^6}\). Products of elements from the degree-three and degree-two subfields form a subgroup of index
\[
 \frac{(p^6-1)(p-1)}{(p^3-1)(p^2-1)}=\Phi_6(p).
\]
Every \(K\)-th power there is a simple tensor or zero, so its matrix has rank at most one. Every \(J(w)\) for odd \(w\) is odd, since its only odd summand in (2) is the term at one. Thus \(\ell-1\nmid K\) at every other prime \(\ell\mid b\). At any such prime require both polynomials to split into distinct roots. In evaluation bases the six powered coordinates come from independent field elements. With constant probability four entries in a square are nonzero. Their powers are uniform in a subgroup of size at least two, giving a nonzero minor with probability at least \(1/2\) conditional on those nonzero entries. Invertible changes of bases preserve rank. The polynomial splitting patterns at the two primes each have an absolute positive probability for primes at least seven, by the counts of monic irreducibles and sets of distinct roots. CRT gives their independence. The resulting gcd separates the two primes.

The subfield construction uses the Bach–Shallit cyclotomic method. [Bach and Shallit, pp. 215–216](https://www.ams.org/journals/mcom/1989-52-185/S0025-5718-1989-0947467-1/S0025-5718-1989-0947467-1.pdf#page=15)

Replace each separating gcd \(d\) by \(\gcd(b,d^{\lceil\log_2 n\rceil})\) so that both children retain full prime powers and are coprime. Recognize prime powers by integer roots and primality tests. Set exact cubes aside, and split each remaining composite block using the same \(K\). Each such block has a valuation nonzero modulo three. Multiply the cubes set aside, take their common cube root and repeat with the exponent multiplier tripled. The next input is at most \(n^{1/3}\), hence there are \(O(1+\log\log N)\) layers and the padded bit lengths sum to \(O(\log N)\). Every trial uses polynomially many bits, every split is verified, and the expected number of trials per split is bounded. This specializes the cube-layer organization of the fixed-order angle-grid reduction to the cyclic order sum. [Fixed-order angle grids](https://github.com/sashakolpakov/wimmelbilder/blob/18edd130159f38db9209ae49aec9c2c5f68d192f/research/2026-12-09/fixed-order-angle-grids-and-cyclotomic-factor-recovery.md)

A uniform algorithm supplying \(S\) in \(L_N[1/4,O(1)]\) therefore gives that factoring bound. The remaining computational requirement is an average over multipliers. At unit \(t\), every entry in (1) is the same known function. For a distinct-prime semiprime the probability of seeing a proper gcd in a uniform multiplier is \((p+q-2)/n\), and \(t=0\) has known value one at zero lag. On balanced inputs \(k\) independent draws see a proper gcd with probability at most \(k\,O(n^{-1/2})\). This calculation concerns literal sampling and leaves open other ways to compute the average.

## Two independent multipliers

For \(n=pq\) and \(a\) a unit, remove the contributions of the public roots \(0,a\) by putting \(Y_t(b)=Z_t(b)-g_n(b)-g_n(b+a)\). If \(e\) is a mixed idempotent and \(v=2e-1\), then \(v^2=1\bmod n\) with \(v\ne\pm1\). Orthogonality at two *independent* uniform multipliers \(t,u\) gives
\[
 D(a)=\mathbb E_{t,u,b}Y_t(b)\overline{Y_u(b)}
 =2+2\rho_n(av)
 =4-8\left\|\frac{[(a/2)v]_n}{n}\right\|. \tag{4}
\]
Here \(a/2\) means multiplication by the modular inverse of 2, and double bars mean distance to the nearest integer. The contributing two roots are \(ae,a(1-e)\). For \(a=2\) the average determines the distance of the mixed root to zero with a constant slope over its entire folded range. Absolute error \(\epsilon\) gives an interval of length at most \(n\epsilon/4\) for the smaller representative of \(v,-v\), up to endpoint rounding. It can be searched in \(O((1+\sqrt n\,\epsilon)\operatorname{polylog} n)\) work by the full-modulus monic quadratic root-window theorem, followed by a gcd. [Quadratic root windows](https://github.com/sashakolpakov/wimmelbilder/blob/18edd130159f38db9209ae49aec9c2c5f68d192f/research/2026-12-09/semiprime-recovery-2026-12-01/partial-quadratic-folds-and-small-root-recovery.md)

For every **specified** pair \(t,u\), the spatial mean
\[
 B_c(t,u)=\mathbb E_b Z_t(b+c)\overline{Z_u(b)}
 =\sum_{x,y}\rho_n(x-y+c)e_n(tQ_a(x)-uQ_a(y))
 \tag{5}
\]
has a polynomial-bit procedure at any requested additive precision. Take \(x,y,c\in[0,n)\) in the right side, split the square into a constant number of polygons on which the wrap count of \(x-y+c\) is fixed, and use the affine polynomial mark in \(\rho_n\), absorbing parity into a linear exponential phase. Cross terms involving public roots are obtained by fixing the corresponding coordinates. Here and below this operation uses the archive's marked rational-polygon quadratic-phase theorem, with binary phase coefficients. [Polygon theorem and its cost](https://github.com/sashakolpakov/wimmelbilder/blob/18edd130159f38db9209ae49aec9c2c5f68d192f/research/2026-12-09/semiprime-recovery-2026-12-01/quadratic-phases-at-the-integer-energy-scale.md)

## A family of coupled multipliers that can be averaged

Fix any \(h,c\bmod n\), choose \(t\) uniformly conditional on both \(t\) and \(1+ht\) being units, and put \(u=t/(1+ht)\bmod n\). Let \(\chi\) be the Jacobi symbol modulo \(n\). For odd \(n\), completing each quadratic square gives
\[
 B_c(t,u)=\chi(tu)e_n((u-t)a^2/4)\, n
 \sum_{k\bmod n}|\widehat g_n(k)|^2 e_n(h k^2/4+kc), \tag{6}
\]
where \(\widehat g_n(k)=n^{-1}\sum_xg_n(x)e_n(-kx)\). In detail, the frequency \(k\) in \(g_n(x+b)\) produces the Gaussian with linear coefficient \(k-at\). Its completed-square exponent is \(-k^2/(4t)+ak/2-ta^2/4\). Multiplication by the conjugate coefficient at \(u\) leaves \((u^{-1}-t^{-1})k^2/4+(u-t)a^2/4\). The two primitive Gaussian factors have product \(n\chi(tu)\). The standard identity at odd prime powers follows by stripping two powers from a quadratic Gaussian at a time and applying the prime case, then multiplying by CRT.

Consequently the spatial mean multiplied by \(\chi(tu)e_n((t-u)a^2/4)\) is constant on this entire conditional distribution. One admissible pair and (5) compute its complete expectation. Rejection on the two gcds finds a pair in expected polynomial bit time. Each \(p\mid n\) excludes at most two residue classes. For odd \(p\), \(1-2/p\ge(1-1/p)^3\), while \(\prod_{p\mid n}(1-1/p)^{-1}\le1+\omega(n)\) by ordering the primes and bounding the \(i\)-th from below by \(i+1\). The precision overhead for the phase compensation is \(O(\log n)\) bits since \(|B_c|\le n^2\).

For a unit \(h\), keeping the original phase and Jacobi sign leaves, after the change \(z=1+ht\), a sum over \(z,z-1\) both units with weight
\[
 \chi(z)e_n\!\left(\frac{a^2}{4h}(2-z-z^{-1})\right).
\]
The compensated computation removes exactly this multiplier-dependent weight. A fast evaluation of the uncompensated mean or the independent mean (4) would require an additional summation argument. Formula (1) gives the unconditional spatial answer for a common multiplier without either condition.
