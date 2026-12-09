# Unwrapping a central Menon phase to locate the larger prime

Let \(n=pq\) for unknown distinct odd primes \(p<q\), and put \(s=\lceil\sqrt n\rceil\). Each record uses a fresh uniform divisor of \(n\), with independent words on its Menon grid. The four probabilities of zero are \(1/B\) for \(B=1,p-1,q-1,(p-1)(q-1)\). At a requested quota \(k\), let \(T_k\) be the position of the \(k\)-th zero. We use the residue \(T_k\bmod M\) on a hit \(T_k\le ks\), with one symbol for a miss. Alternatively every record can be drawn conditional on a hit at its own quota. [Central Menon hitting times](a-fixed-binary-digit-of-a-central-menon-hitting-time.md)

For any single integer period \(2\le M\le n\), define \(L=\lceil\log_2(2n)\rceil\) and \(U=\max(1,n^{3/4}/M)\). Either source yields a verified factor in \(O(L\log(2L))\) expected records and \(U\operatorname{poly}(L)\) expected other bit work. The quotas and horizons have \(O(L)\) bits. In particular periods at least \(n^{3/4}/\operatorname{poly}(L)\) give polynomial overhead, and periods at least \(n^{3/4}\exp[-O((\log n)^{1/4}(\log\log n)^{3/4})]\) preserve quarter-scale overhead. These bounds concern the receiver. The [earlier one-period receiver](factor-recovery-from-one-period-of-central-menon-hitting-times.md) reads successive bits directly at larger periods. Here the phase locates an interval for the larger prime.

## Preparing a public range of quotas

We use the complete linear-polynomial divisor search for \(q\ge\sqrt n\). At any integer center of \(O(L)\) bits it returns all such divisors within radius \(V=\lfloor n^{1/4}/32\rfloor\) in polynomial bit time in \(L\), when \(V\ge1\). The cited determinant estimate applies since \(V\le\sqrt q/16\). Tiling a written integer interval of length \(H\) therefore takes \(O(1+H/n^{1/4})\operatorname{poly}(L)\) work; small \(n\) can be handled directly. All candidate divisors are tested by division. [Uniform lattice bound and integer root listing](semiprime-factorization-from-constant-accuracy-long-window-densities.md)

If \(M\le2^{16}s\), factor directly by the deterministic factorial-block search at cost \(n^{1/4}\operatorname{poly}(L)\). Here \(n^{1/4}\le 2^{17}U\). Otherwise set
\[
 K=\left\lfloor\frac{M^2}{128n}\right\rfloor,\qquad
 g=\left\lceil\frac{32s}{\sqrt K}\right\rceil+4 .
\]
Then \(K\ge2^{24}\) and \(4\le g\le s/2\). Test the whole interval \([s,s+2g]\) for \(q\) using the preceding divisor tiles. This costs \(O(1+g/n^{1/4})\operatorname{poly}(L)=U\operatorname{poly}(L)\). A miss implies \(q>s+2g\) and \(p<s-g\): otherwise \(q\le s^2/(s-g)\le s+2g\). This preliminary scan and the final interval search use the same deterministic computation. [Factorial-block search](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

For every \(k\ge K\), the event \(T_k\le ks\) is the upper-tail event at \(k\) of a binomial with mean \(\mu=ks/B\). At \(B=p-1\), a miss has probability at most \(\exp[-k(s-B)^2/(2sB)]\). At either larger grid a hit has probability at most \(\exp[-(k-\mu)^2/(2k)]\). In the latter case \(B\ge s+g/2\), so \((B-s)/B\ge g/(3s)\). All three errors are bounded by \(\xi=\exp(-32^2/18)<10^{-20}\). The deterministic grid hits at \(T_k=k\).

Set \(\theta=2\pi/M\), \(e_M(t)=\exp(\mathrm{i}\theta t)\), and let \(H_k=\Pr(T_k\le ks)\) for all four grids together. Then \(|4H_k-2|\le3\xi\). From ordinary records use the complex score \(Z=e_M(T_k)\) on a hit and zero on a miss. Subtracting the deterministic contribution, \(4\mathbb E Z-e_M(k)\) is within \(3\xi\) of the untruncated characteristic function of \(T_k\) at grid \(B=p-1\). With conditional records, \(2\mathbb E[e_M(T_k)\mid T_k\le ks]-e_M(k)\) is within \(6\xi\) of that same number. In particular, the conditional-record calculation can be made without measuring \(H_k\).

## Comparing phases at dyadically spaced quotas

Write \(B=p-1\) for the rest of the proof. For one geometric waiting time of mean \(B\), the inverse characteristic function at \(\theta\) equals \(1-B(1-\cos\theta)-\mathrm{i}B\sin\theta\). Denote the characteristic function by \(\phi_B\) and its continuous phase by \(\psi(B)\), taking \(\psi(1)=\theta\). On the whole real interval \(1\le B\le s\),
\[
 \psi'(B)=\frac{\sin\theta}{1+2B(B-1)(1-\cos\theta)},\qquad
 \frac2M\le\psi'(B)\le\frac7M,\qquad 0<\psi(B)\le7s/M<1/8 .
\]
These inequalities follow from \(M>2^{16}s\), \(\sin\theta\ge4/M\) and \(1-\cos\theta\le\theta^2/2\). For \(k\) waiting times the characteristic function is \(\phi_B^k\), with
\[
                 |\phi_B|^k\ge\exp(-2\pi^2 kB^2/M^2).
\]

Request records at \(K\) and at \(K+2^j\) for \(0\le j\le\lceil2\log_2 M\rceil\). Using \(O(\log(2L))\) independent samples at each quota, the preceding scores and Hoeffding's inequality give simultaneous complex estimates \(A_k\) within \(1/1000\) of \(\phi_B^k\) with probability at least \(9/10\). Both sampling and numerical errors fit this tolerance by using sufficiently large absolute constants. Define for the proof
\[
          j_* = \left\lfloor\log_2\frac{M^2}{128B^2}\right\rfloor .
\]
It lies in the requested range. For \(j\le j_*\), both \(K\) and \(K+2^j\) are at most \(M^2/(64B^2)\), so both characteristic functions have magnitude greater than \(0.7\).

Compute the argument of \(A_{K+2^j}\overline{A_K}\) at each successive stage. Through \(j_*\) it is within \(1/64\), modulo \(2\pi\), of \(2^j\psi(B)\), including numerical rounding. Indeed, each factor with complex error at most \(1/1000\) and true modulus above \(0.7\) has circular argument error less than \(1/400\). Start at \(j=0\) with the principal representative. At \(j>0\) take the representative nearest twice the previous unwrapped angle. Through \(j_*\) this lifts to the true branch: the previous error doubles to at most \(1/16\), and the new circular error is at most \(1/64\), far short of \(\pi\). The resulting \(y_j\) satisfies \(|y_j-2^j\psi(B)|\le1/32\) at every such stage. An estimate of modulus below \(1/2\) can terminate the scan after processing all preceding stages. Beyond \(j_*\), any tie in choosing representatives can use either choice. The algorithm never uses \(j_*\).

## A capped larger-divisor search at each stage

At each processed stage clip \(y_j/2^j\) to the image of \([1,s]\) under \(\psi\), invert there, and add one to estimate \(p\). Compute a rational result \(p'\in[2,s+1]\) with additional absolute error at most \(1/n\). This precision costs polynomial bit work. For instance, at phase \(x\) the exact inverse is \(\sin x/[\sin\theta\cos x+(1-\cos\theta)\sin x]\), with denominator bounded below by a constant times \(1/M\) on this interval. Ordinary trigonometric evaluations with \(O(L)\) fractional bits also suffice for unwrapping: the largest representative involves at most \(O(M^2)\) turns and the successful stages have constant angular margins.

At \(j_*\), \(2^{j_*}>M^2/(256 B^2)\). The inverse derivative bound and the error on \(y_{j_*}\) give
\[
       |p'-p|\le 4B^2/M+1/n\le 5p^2/M .
\]
In particular \(p'\ge p/2\), since \(p\le s<M/2^{16}\). Even when \(p\) is small, division with this precision gives \(|n/p'-q|\le10n/M\). At **every** stage, center a search at the nearest integer to \(n/p'\) and use radius \(\lceil12n/M\rceil+2\). The same fixed cap is applied to inaccurate estimates. It requires \(O(1+n^{3/4}/M)\) divisor tiles; at the successful stage it contains \(q\). Restart with fresh samples if every check fails. The simultaneous success bound, direct verification of each factor and the uniform cap prove the claimed expected costs. No identification of the smaller prime or its scale is required before this search.

With supplied factors, a binomial count followed by hypergeometric position splits on a hit gives each record in polynomial expected bit work. Conditional records then require at most four mean attempts because the deterministic grid always hits. This converse and the receiver use independent records at the different quotas. [Sampling from the retained success positions](factored-menon-grids-conditioned-on-a-binary-zero-quota.md#bounding-the-proposal-sum-by-grid-counts)

The dyadic phase comparison and its use to estimate the larger divisor were developed in discussion. Independent review supplied the near-square interval search using the same larger-divisor tiles.
