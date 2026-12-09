# Periodic residues of a central Menon hitting time

Let \(n=pq\) for unknown distinct odd primes \(p<q\). Choose one uniform divisor of \(n\) and draw independent words on its Menon grid. At the four divisors \(1,p,q,n\) the probabilities of a zero are \(1/B\) with \(B=1,p-1,q-1,\varphi(n)\), respectively. Write \(T_k\) for the position of the \(k\)-th zero, counting from one. Given binary integers \(k\ge2\) and \(M\ge1\), put \(s=\lceil\sqrt n\rceil\) and \(J=ks\). There is an exact sampler returning one miss symbol if \(T_k>J\) and the full residue \(T_k\bmod M\) otherwise. Its expected bit work is at most
\[
 \operatorname{poly}(\log(2n),\log(2k),\log(2M))
 \left[1+\min\left\{n^{1/4},
            \frac{s}{k-1}+\sqrt{\frac{M}{\sqrt{k}}}\right\}\right].
\]
The result includes parity and simultaneous tests of any written functions of the returned residue. In particular, at \(k\ge n\) and \(M\le\sqrt{k}\,\operatorname{poly}(\log n,\log k)\) the expected work is polynomial in the written lengths. The construction uses the central hitting-time event and a separate correction for the residue of the same time. [Central hit and fixed-digit receiver](a-fixed-binary-digit-of-a-central-menon-hitting-time.md)

## Sampling the hit and bounding a point mass

Choose the deterministic grid with probability \(1/4\) and return \(k\bmod M\) there. In the remaining experiment the three other grid roles are equally likely, and their common mixture hit probability is denoted by \(h\). Sample the unmarked hit by the [order-statistic construction](a-fixed-binary-digit-of-a-central-menon-hitting-time.md#sampling-the-unmarked-event), restricted to these three roles. A miss is final. The expected number of tested Fermat sums on each singleton role is at most \(2+(s-\sqrt n)^2/s+s/(k-1)\). On the \(\varphi(n)\) role trial division through \(\sqrt n\) is triggered with probability at most \(4J/[n(k-1)]\), which costs polynomial expected work since \(k\ge2\). These estimates apply for every stated \(k\). After a hit we sample the residue conditional on a hit in the three-role mixture using fresh randomness. The internal role used by the unmarked test is discarded. If \(M=1\), the hit residue is zero.

For fixed \(B>1\), \(T_k\) is the sum of \(k\) positive geometric variables of mean \(B\). For \(X=T_k-kB\) and \(\sigma^2=kB(B-1)\), its fourth moment divided by \(\sigma^4\) is \(3+(6+1/[B(B-1)])/k\le25/4\). Interpolation gives \(\mathbb E|X|\ge\sigma^3/(\mathbb E X^4)^{1/2}\ge2\sigma/5\). The negative part has mean at least \(\sigma/5\), so Cauchy–Schwarz gives \(\Pr(X<0)\ge1/25\). The role \(B=p-1\) has \(kB\le J\). Hence \(h\ge1/75\). We use the rational constant \(c=1/256\). [Fourth moment of the geometric sum](a-fixed-binary-digit-of-a-central-menon-hitting-time.md#two-consecutive-possible-integer-labels)

Let \(f_B(t)=\Pr(T_k=t\mid B)\) on \(t\ge k\) and let \(f_B^*\) be its maximum. Fourier inversion and the geometric characteristic function give
\[
 f_B^*\le\frac1{2\pi}\int_{-\pi}^{\pi}
 [1+4B(B-1)\sin^2(x/2)]^{-k/2}\,dx
 \le\frac{\pi}{2\sqrt{2kB(B-1)}}\le\frac{\pi}{2B\sqrt{k}} .
\]
For the middle inequality use \(\sin(|x|/2)\ge|x|/\pi\), \((1+u)^{k/2}\ge1+ku/2\), and integrate the resulting reciprocal quadratic over the real line.

## Whole periods and at most two partial ends

For analysis, choose \(B\) uniformly from the three roles before hit conditioning, and take \(U\) uniform on \((0,1)\). The level set
\[
        I_B(U)=\{k\le t\le J:f_B(t)\ge U f_B^*\}
\]
is an integer interval, possibly empty. Partition the integers into the blocks \([jM,(j+1)M-1]\). The complete blocks inside \(I_B(U)\) contribute equally to each residue. Their removal leaves a set \(E\) of \(R\le2(M-1)\) sites, found from the two interval ends by integer division. This also covers an interval lying inside just one block. For each residue \(z\), set
\[
  r_z=\mathbb E_{B,U}\big[f_B^*\,\#\{t\in E:t\equiv z\pmod M\}\big],
                    \qquad r=\sum_z r_z .
\]
Integrating the level sets recovers every truncated point mass \(f_B(t)\mathbf1_{k\le t\le J}\). It follows that the target mass at \(z\) conditional on a three-role hit is
\[
                     \frac{1-r/h}{M}+\frac{r_z}{h}.                 \tag{1}
\]
Equivalently the minimum of the truncated mass on each aligned block is its part constant across that block. The layer construction samples the positive remainder and works even when it vanishes.

Define \(K=\lfloor\sqrt{k}\rfloor\) and \(\eta=\min(1,1024 M/((p-1)K))\). If \(\eta<1\), every possible role has \(B\ge p-1\), giving \(f_B^*R\le\pi M/((p-1)\sqrt{k})\le c\eta\). We explain below how to open a gate of probability \(\eta\) and have the factors on its open branch.

On a closed gate, draw a uniform residue. On an open gate with \(\eta=1\), draw the three-role experiment conditional on a hit and return its actual time residue. With the factors supplied, a fresh role and a binary-sized binomial count through \(J\) give a hit coin of mean \(h\). On a hit one locates the \(k\)-th success by hypergeometric bisection among the exchangeable positions. Thus the conditional draw costs at most \(1/h\) mean trials. [Completing the retained success positions](factored-menon-grids-conditioned-on-a-binary-zero-quota.md#bounding-the-proposal-sum-by-grid-counts)

On an open gate with \(\eta<1\), draw a fresh uniform role and a level as above. With two independent tests conditional on this layer, keep it with probability
\[
                  \frac{c}{h}\ \frac{f_B^*R}{c\eta}.
\]
The first coin uses fresh known-factor hit trials. Race a \(c\)-coin against an \(h\)-coin by choosing a side fairly and retrying on failure. The odds of a first-side win equal \(c/h\le75/256\); the [fixed-gap odds factory](succinct-interval-labels-of-a-nonzero-semiprime-product.md#correcting-a-verified-search-at-fixed-rank) converts them to the desired coin at constant expected cost. If both tests pass, return the residue of a uniform site of \(E\), by indexing its partial blocks. Otherwise return a uniform residue. Unconditionally over this gate and the layer, the probability of keeping a site of residue \(z\) is exactly \(r_z/h\). The mass routed to a uniform residue is \(1-r/h\), proving (1). This needs no trials conditioned on a rare remainder and no evaluation of the normalizer \(h\).

## Detecting the gate and computing a level

Take a fresh uniform \(V\in(0,1)\). Generate its dyadic band \([2^{-j},2^{1-j})\), \(j\ge1\), with probability \(2^{-j}\). Run a complete deterministic divisor search up to
\[
         \min\{\lfloor\sqrt n\rfloor,\ \lfloor1+2^j\,1024M/K\rfloor\}.
\]
A miss certifies \(V>\eta\), apart from null equalities. A factor reveals both primes and permits the exact rational comparison \(V\le\eta\), reading further bits lazily. The conditional tape is uniform inside its band, so only a constant expected number of further bits beyond the band are needed for comparison. The [factorial-block search](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges) costs the square root of the cutoff times a polynomial in the written lengths and \(j\). Summing with weights \(2^{-j}\) costs \((1+\sqrt{M/K})\operatorname{poly}(\log(2n),\log(2k),\log(2M))\). All subsequent operations on an open gate are polynomial in those bit lengths in expectation.

In detail, \(f_B(t)=\binom{t-1}{k-1}B^{-k}(1-1/B)^{t-k}\). Its consecutive ratio gives a global mode at \(t_*=(k-1)B+1\). Use monotone binary searches on either side of the mode, clipped to \([k,J]\), to find the endpoints of \(I_B(U)\). A clipped exponential of log-factorial differences computes \(f_B(t)/f_B^*\) to absolute precision \(2^{-l}\) with work polynomial in \(l\) and the input bit lengths. The same arithmetic gives the coin \(f_B^*R/(c\eta)\); the potentially large scale \(R/(c\eta)\) requires only its binary length in extra precision. The log-factorials, multiples of logarithms and even a mode lying past \(J\) have polynomial-size integer parts in binary. Among at most \(J+1\) possible comparison thresholds, the chance that the uniform level lies within \(2^{-l}\) of any is at most \(2(J+1)2^{-l}\). This pays polynomial expected precision for the adaptive comparisons, including tied masses and an empty level. [Log-factorial evaluation for exact count draws](binary-count-conditions-on-shared-elliptic-roots.md#sampling-a-binary-sized-binomial-count)

Combining this gate with the initial unmarked test proves the displayed cost, taking a complete factorization first whenever its \(n^{1/4}\) bound is smaller. Every gate and search works without a promise on the ratio of the primes. The block decomposition, its layer sampler and the small-prime gate were developed in discussion and independent review.
