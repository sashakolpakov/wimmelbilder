# Two ideal coordinates with one random square multiplier

Let \(m=pq\) be a product of two distinct odd primes, \(a\ge1\), and \(b=m^a\). The factorization of \(m\) is unknown. The integers \(m,a\) can be supplied, or recovered on this promise by exact integer root tests for the largest power of \(b\). Over \(R=\mathbb Z/b\mathbb Z\), fix primitive generators \(v_0,v_1\) for two reference lines. Draw a line with weight \(\sqrt{D_0D_1}\), where \(D_i=\gcd(b,\det(z,v_i))\), then a uniform primitive generator \(z\) on that line. [Two-reference local law](two-reference-fractional-tilts-of-cyclic-ideal-depths.md)

Let \(l_0,l_1\) be two linear forms with unit determinant modulo \(b\) and unit values on both reference generators. There is an **exact polynomial-expected-time sampler** for the joint output
\[
                    \bigl(l_0(z),\ u^2 l_1(z)\bigr)\pmod b,
             \qquad u\text{ independent uniform in }R^\times .
\]
The square multiplier preserves the local quadratic character wherever the second value is a unit. The algorithm uses the Jacobi symbol modulo the squarefree integer \(m\), including for even \(a\). At coincident references, uniform gcd tickets suffice. The extension to partially agreeing references uses complete prime searches on randomly selected ranges.

## The local law after multiplication by a square

Normalize by setting \(x=l_0(z)\) and \(y=l_1(z)l_0(v_0)/l_1(v_0)\), so \(y/x=1\) at the first reference. Undo this known unit scaling at the end. Repeatedly divide \(D=\gcd(b,\det(v_0,v_1))\) by \(m\) while divisible. If the remainder exceeds one, its gcd with \(m\) identifies one of the primes. In that case use the two known local line tables, uniform primitive generators and an independent unit multiplier. Otherwise \(D=m^t\) for some \(0\le t\le a\). At \(t=0\) the full critical line sampler for everywhere distinct reductions already applies. Consider \(t\ge1\).

At one base \(p\mid m\) divide local line weights by \(p^a\), writing \(Z\) for their sum in these units. The \(p\) nonreference directions modulo \(p\) each have total weight \(1/p\), since all their lifts have depth zero at both references. Two such directions are the coordinate kernels. With probability \(z_p=2/(pZ)\) exactly one coordinate is divisible by \(p\), with each side equally likely. Given which one, it is uniform among multiples of \(p\) modulo \(p^a\), and the other is an independent uniform unit. All primitive vectors in that reduction have equal weight. Multiplying the second coordinate by an independent unit square preserves this conditional law.

When both coordinates are units, \(x\) is uniform among units independently of the slope. Given the slope, the output ratio \(u^2y/x\) is uniform in its square class. At an odd prime power, a unit is a square exactly when it is a square modulo \(p\), by successive root lifting with invertible derivative. All positive-depth reductions have slope one modulo \(p\). The \((p-1)/2\) nonsquare slopes are nonreference directions each of weight \(1/p\). Hence the negative-sign probability conditional on both units is
\[
                        \alpha_p=\frac{1-1/p}{2(Z-2/p)}.                 \tag{1}
\]

For coincident local references, \(t=a\). Depth zero and depth \(a\) contribute one each in these units, and each intermediate depth contributes \(1-1/p\). Consequently
\[
             Z=a+1-(a-1)/p,\qquad
             \alpha_p=\frac1{2(a+1)},\qquad
             z_p=\frac2{p(a+1)-a+1}\le1/p.
\]
One uniform gcd ticket, factored by trial division of its changing remainder, exposes each prime with probability \(1/p\) independently. Thin with probability \(p z_p\) to select the nonunit events. The expected trial charge is polynomial since the sum of prime bases in the ticket gcd has mean at most two. At a prime exposed but unretained the subsequent draw uses the conditional unit law.

For \(1\le t<a\), put \(e=a-t\). The two-reference table gives
\[
 Z=(t+1)(1-1/p)+2A_p,\qquad
 A_p=(1-1/p)\sum_{s=1}^{e-1}p^{-s/2}+p^{-e/2}.
\]
Indeed the zero-depth category contributes one, the intermediate common categories contribute \(1-1/p\) each, and the category leaving both references at depth \(t\) contributes \(1-2/p\). The two arms supply \(A_p\) each. Put \(\alpha=1/[2(t+1)]\). For \(e=1\) one has \(A_p=p^{-1/2}\); otherwise \(A_p\ge(1-1/p)p^{-1/2}>1/p\) since \(p\ge3\). Thus (1) gives \(\alpha_p\le\alpha\).

Independently of the nonunit flags, select each base with probability
\[
        h_p=1-\alpha_p/\alpha
            =\frac{2(A_p-1/p)}{(t+1)(1-1/p)+2(A_p-1/p)}
            \ll p^{-1/2}.                                                 \tag{2}
\]
The bound uses \(A_p\le\sum_{s\ge1}p^{-s/2}\); also \(z_p\le2/p\). At a selected base with both coordinates units, force the ratio to be a uniform square. At other unit bases use the common negative-sign probability \(\alpha\). This recovers exactly \(\alpha_p\) at each base. Ignore (2) on a nonunit event. At \(t=a\) no forced-square flags are needed and \(\alpha=1/[2(a+1)]\).

## Exact sparse flags with a deterministic range search

For either family of flags at \(1\le t<a\), open each dyadic prime range \((P,2P]\) independently with a dyadic probability \(R_P\le1\) dominating the probability of any mark there. One can take \(R_P=\min(1,32\cdot 2^{-\lfloor(\log_2 P)/2\rfloor})\), since there are at most two relevant primes, (2) is bounded by \(8/\sqrt p\), and \(z_p\le2/p\). On opening, list the input primes through \(2P\) by a deterministic factorial-block search in \(O((1+\sqrt P)\operatorname{poly}(\log b))\) bit work and use only the current band. When an upper endpoint exceeds \(m\), truncate it. The product of gate probability and search cost is polynomial on every band. [Prime-range algorithms and exact occupied-band sampling](exact-selection-of-prime-divisors-from-interval-occupancy-coins.md#identifying-every-occupied-site)

For each nonempty subset of the listed primes in that band, give it its independent Bernoulli probability divided by \(R_P\); assign the remainder to the empty subset. There are at most three nonempty subsets. On closure select no flags. The unconditional law is the desired product. Use fresh gates for the two families, even if a prior search exposed both primes. At exposed primes the positive weight sums, (1) and (2) have polynomial-cost absolute enclosures. The total \(Z\ge1\), and \(Z-2/p\ge(t+1)(1-1/p)\). The dyadic gate denominator adds at most \(O(\log b)\) guard bits, giving exact categorical draws by comparison with independent uniform tapes. This construction avoids inverse conditional probabilities for rare flags.

## A Jacobi-symbol mixture on the unexposed units

At a base flagged nonunit, draw an independent uniform multiple of \(p\) and a uniform unit modulo \(p^a\), assigning the coordinates in fair order. At a forced-square unit base draw \(x\) uniformly among units and the ratio uniformly among squares. After deleting the powers of all flagged primes, the remaining unit bases require independent signs with negative probability \(\alpha\) and a uniform ratio within each prescribed local square class. If the remaining component has just one base then that prime is known from \(m\) by division; sample its sign and a uniform unit in that sign class. If neither base remains, there is nothing further to draw.

When both bases remain, draw the ratio directly among units modulo \(b\) by the following mixture.

| Weight | Draw |
|---|---|
| \(1-2\alpha\) | Square of a uniform unit |
| \(2\alpha^2\) | Uniform unit of Jacobi symbol \(+1\) modulo \(m\) |
| \(2\alpha(1-\alpha)\) | Uniform unit of Jacobi symbol \(-1\) modulo \(m\) |

The two Jacobi tests accept with probability one half among units, since the two local signs are independent fair signs for a Haar-uniform unit. Squaring is constant-to-one onto the unit squares. In the display the four sign-pair probabilities, in order \((++,+-,-+,--)\), are \((1-\alpha)^2,\alpha(1-\alpha),\alpha(1-\alpha),\alpha^2\). Each component of the mixture is uniform within every sign pair it supports, including all its higher digits. This proves the product sign law on the unknown bases without choosing their signs by name. Independently draw unit \(x\) on the remaining component; multiply it by the sampled ratio for the second coordinate. CRT combines it with the previously assigned components, and undoing the initial normalization gives both output words. Every step respects the observed flags, including on runs where an unretained ticket revealed a factor.

For example, at \(a=t=1\) the mixture weights are \(1/2,1/8,3/8\). Without the multiplier, two independent forms on one generator reveal its projective line; taking their two squares also preserves a factor readout at these transverse unit rows. Here the shared generator is retained but its observed ratio is averaged over one random square unit. The construction uses the two-prime-base promise and the squarefree modulus for the Jacobi test.
