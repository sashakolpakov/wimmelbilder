# The first deviation of a quadratic mean square counts factor pairs

Alexander Kolpakov — Thanksgiving 2026

Let \(m\) be odd, \(e_m(z)=\exp(2\pi i z/m)\), and let \(j\) be a nonnegative integer. Consider
\[
 A_m(j)=\frac1m\sum_{t\bmod m}\left|\sum_{i=-j}^{j}(-1)^i e_m(ti^2)\right|^2.
\]
For \(j^2<m\) we have \(A_m(j)=1+4j\) exactly. For \(j^2<2m\) we give an exact formula for its entire deviation, and an all-input reduction from factoring to readings of \(A_m(j)\) with absolute error one in this latter range. The inner sum at any specified multiplier is a univariate quadratic sum of binary length and can already be approximated to \(b\) absolute bits in time polynomial in \(b+\log(m+j+2)\). [Hiary, Theorem 1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n2-p03-p.pdf#page=2)

## Counting the pairs

For \(u v=m\) use the unordered convention \(1\le u<v\). Orthogonality gives
\[
 A_m(j)=1+4j
 -8\,\#\{u v=m:\ u<v,\ u+v\le2j\}
 -4\,{\bf1}_{m\text{ square},\ \sqrt m\le j},
 \qquad j^2<2m. \tag{1}
\]
To see this, first group indices by their absolute value. Zero occurs once, each nonzero magnitude twice. The pairs with equal magnitudes contribute \(1+4j\). Distinct magnitudes \(i>k\ge0\) collide only if \(i^2-k^2=m\). The factors \(u=i-k\) and \(v=i+k\) have the same parity, and every positive factor pair of the odd \(m\) yields integral \(i,k\). For \(k>0\), the two orders and four sign choices contribute eight terms, each of sign \((-1)^{i-k}=-1\). For \(k=0\), the two orders and two signs give the separate square term. Thus \(j\) first reveals a given unordered pair at \((u+v)/2\).

The polynomial \(x(x-1)\) with the canonical parity mark gives the same statistic at one physical shift. With \(b_*=(m-1)/2\) define \(Z_t(b)=\sum_x(-1)^{[x+b]_m}e_m(tx(x-1))\), where \([x]_m\in[0,m)\). Reflection at \(b_*\) gives \(Z_t(b_*)=e_m(-t/4)\). The identity \(g(z+1)+g(z)=2{\bf1}_{z=-1}\) then gives
\[
 Z_t(b_*+j)=(-1)^j e_m(-t/4)
 \sum_{i=-j}^j(-1)^i e_m(ti^2).
\]
This identifies (1) with the complete multiplier mean at an individual shift. Division by 4 in the exponential is modular. [Central shift and its recurrence](https://github.com/sashakolpakov/wimmelbilder/blob/a11af50602b41e6c58047c10315c2dc3805257ad/research/2026-12-12-121347-284334Z-hourly-57ef8c51965e/spatial-increments-of-parity-traces-on-modular-idempotents.md)

## Computing the near-threshold mean from the modulus

Write \(\delta=(j-\sqrt m)_+\). In the range of (1), set \(V=\sqrt{j^2-m}\) if \(j^2\ge m\). Every contributing smaller divisor lies in
\([j-V,\sqrt m]\), and every divisor in that interval gives a contributing pair, subject to the square-endpoint convention. Its width is at most \(V=O(m^{1/4}\sqrt\delta)\). Integer endpoints can be found by testing the defining quadratic inequality.

On an interval inside \([\sqrt m/(1+\sqrt2),\sqrt m]\), all divisors can be listed in \(O((1+\text{width}/m^{1/4})\operatorname{polylog}(2m))\) bit work using the fixed-divisor small-root window. Indeed \(j-\sqrt{j^2-m}>\sqrt m/(1+\sqrt2)\) for \(j<\sqrt{2m}\). Covering that one interval and applying (1) evaluates the exact mean in \(O((1+\sqrt\delta)\operatorname{polylog}(2m))\) work. In particular the entire multiplier average is accessible at the target cost when \(\delta\le L_m[1/4,O(1)]\), including every window below the first possible collision. [Coppersmith, §6](https://doi.org/10.1007/s001459900030) and the [all-divisors listing argument](https://github.com/sashakolpakov/wimmelbilder/blob/a302cb02c7e437cdde2f5eb308d692037a6153f7/research/2026-12-09/sharp-divisor-heat-sums-in-supplied-operand-residues.md)

## Recovery for arbitrary integers

Assume a reading of \(A_m(j)\) with absolute error at most one is available at each requested odd nonsquare modulus and \(\sqrt m\le j<\sqrt{2m}\). Formula (1) and nearest-integer rounding after subtracting the baseline and dividing by eight give the exact count. For smaller \(j\) the count is zero. Strip 2 and 3 from the integer to be factored, test primality, and take exact square roots whenever the remaining block is a square, preserving multiplicity. Let \(n\) be a remaining composite nonsquare block.

For each \(s=0,\ldots,\lfloor\log_3 n\rfloor\) take \(m=3^s n\). It is nonsquare because \(3\nmid n\) and \(n\) contains an odd prime valuation. Remove from the count in (1) the known pairs
\(\{3^\ell,3^{s-\ell}n\}\), \(0\le\ell\le s\), meeting the cutoff. They are precisely the pairs with no operand having a proper nontrivial gcd with \(n\). Indeed an operand coprime to \(n\) must be a power of 3, and if it contains all of \(n\) its partner is coprime to \(n\). All other pairs split \(n\). The remainder is nonnegative and nondecreasing in \(j\).

Take \(J=\lfloor\sqrt{2m-1}\rfloor\). Test the remainder at \(J\). A positive value gives a first positive index \(j\) by binary search, and at that index the pair is \(j\pm\sqrt{j^2-m}\). Check integrality, product and gcd directly. To see that one trial succeeds, let \(p\le\sqrt n\) be a prime divisor, and \(q=n/p\). Choose \(s=\lfloor\log_3(q/p)\rfloor\). The pair \(3^s p,q\) has ratio \(r=q/(3^sp)\in[1,3)\). Its squared half-sum divided by \(m\) is \((r+2+r^{-1})/4\le4/3<2\), and \(\gcd(3^sp,n)=p\). This argument also holds when \(p\mid q\). Repeat recursively on the verified factors. There are polynomially many readings on moduli at most \(N^2\) and polynomial additional bit work. The reduction uses counts only as inputs. Evaluating restricted divisor counts from a supplied list of prime powers can itself involve many divisors.

For a balanced semiprime with \(1\le q/p<3\), no padding is needed. The logarithmic search for \((p+q)/2\) uses the single-step count in (1). The padding proof can require \(j-\sqrt m\) of order \(\sqrt m\). Extending the near-threshold computation to all the requested upper endpoints at \(L_m[1/4,O(1)]\) cost would give the all-input bound.

There are balanced inputs on which every power-of-three padding misses the inexpensive region. Take primes in \(X<p<1.01X\) and \(1.9X<q<2X\), available for all sufficiently large \(X\) by the prime number theorem. Every pair for \(3^s p q\) giving a proper gcd with \(pq\) has its two operands in ratio \(3^k q/p\) for some signed integer \(k\), up to inversion. Since \(1.88<q/p<2\), the larger-to-smaller ratio is at least \(3/2\) for every \(k\). Its half-sum thus exceeds \(\sqrt{3^s p q}\) by at least \((\tfrac12(\sqrt{3/2}+\sqrt{2/3})-1)\sqrt{3^s p q}\). In particular searching all the inexpensive near-threshold ranges for \(s\le\log_3 n\) finds no such pair on these inputs. The wider mean-square readings in the reduction remain a distinct requirement.
