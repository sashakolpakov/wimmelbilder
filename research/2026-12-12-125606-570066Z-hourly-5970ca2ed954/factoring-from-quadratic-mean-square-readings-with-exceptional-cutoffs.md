# Factoring from quadratic mean-square readings with exceptional cutoffs

Alexander Kolpakov — Thanksgiving 2026

Write
\[
 A_w(j)=\frac1w\sum_{t\bmod w}\left|
 \sum_{u=-j}^j(-1)^u\exp(2\pi i t u^2/w)\right|^2 .
\]
For an absolute \(c>0\), fix \(0<\gamma\le1\), and consider integer cutoffs on odd nonsquares in the shell
\[
             1\le j^2/w\le1+\exp(-c\sqrt{\gamma\log w}).              \tag{1}
\]
**Suppose that in every dyadic modulus band \(X\le w<2X\) there are at most \(O_\gamma(X^{3/2-\gamma})\) exceptional pairs \((w,j)\) in this shell.** On every other such pair a routine returns \(A_w(j)\) to absolute error one with probability at least \(2/3\), with fresh independent coins. Impose a uniform bit-time cap \(L_w[1/4,O_\gamma(1)]\), including on exceptional pairs. Every integer \(N\) can then be completely factored, with verified results, in expected \(L_N[1/4,O_\gamma(1)]\) bit work. Thus errors may depend jointly on the modulus and the cutoff. The absolute event-count hypothesis also follows from an \(O_\gamma(X^{-\gamma})\) exceptional fraction among the shell pairs, since there are \(O(X^{3/2})\) such pairs.

The algorithm uses one main modulus per search attempt. It samples cutoffs over intervals, stops before the interval narrows to a single index, and recovers the exact divisor by division by one of two known large primes. The hypothesis supplies a numerical reading; the construction supplies the reduction and the exact auxiliary counts.

## Padding and a guaranteed jump

Strip 2 and 3, test primality, and consider a remaining composite \(n\). We use the following proved rank and balance properties of a structured pad. In polynomial expected bit work one obtains \(M\le n^{1/4}\), \(k=\Theta(\sqrt{\log n})\), with \(\gcd(n,M)=1\) or an immediate verified split. For each \(|v|\le\log3\), some \(DE=M\) has \(|\log(D/E)-v|\le2^{1-k}\). Let \(S\) be the least odd integer at least \(\lceil\log_3(2n)\rceil+1\), put \(K=3^S M\), \(H_0=nK\), and \(\eta=4^{1-k}\). All the divisors of \(K\) up to any integer threshold can be counted in polynomial bit work. Explicitly \(M=B^k\prod_iP_i\), \(B=3^{8k+10}\), with \(P_i/B\) close to \(4^{2^{-i}}\). For fixed total exponent of \(B\) and 3 the prime subsets are numerically ordered by their binary masks; two partial layers and binomial prefix counts suffice. The construction gives \(H_0=O(n^{9/4})\). [Ranked pad and its prime-generation algorithm](https://github.com/sashakolpakov/wimmelbilder/blob/08ddbac9cb4b6eca59621244aef9c1b72ac9c78c/research/2026-12-12-123858-715746Z-hourly-4d467b5b3bf9/ranked-divisors-of-a-prime-pad-for-one-modulus-factor-recovery.md)

Take \(a=\lceil3/\gamma\rceil+2\), \(Y=n^a\). Sample two distinct primes uniformly in \([Y,2Y]\), by uniform integer sampling and certified primality testing, and sort them as \(R_1>R_2\). They exceed the factors of \(H_0\) for large \(n\). Put \(\kappa=KR_1R_2,\ w=H_0R_1R_2=n\kappa\). The modulus is odd and nonsquare. With \(c\) sufficiently small, \(3\eta\le\exp(-c\sqrt{\gamma\log w})\) eventually: \(k\gg\sqrt{\log n}\) and \(\gamma\log w=O(\log n)\) with an absolute implied constant. Bounded initial inputs can be handled directly.

Let \(C_w(j)\) count positive unordered pairs \(d<e,\ de=w,\ d+e\le2j\). Orthogonality gives \(A_w(j)=1+4j-8C_w(j)\) for \(j^2<2w\), since the off-diagonal collisions come from differences of squares equal to \(w\). For \(j^2\ge w\) write \(h=\lfloor\sqrt{j^2-w}\rfloor\). Each nonrevealing pair has exactly one coprime operand, a divisor of \(\kappa\) in the inclusive interval \([j-h,j+h]\). Thus the exact number \(G(j)\) of factor-revealing pairs through \(j\) is
\[
 C_w(j)-R_\kappa(j+h)+R_\kappa(j-h-1),\qquad
 R_\kappa(x)=\sum_{d\in\{1,R_1,R_2,R_1R_2\}}R_K(\lfloor x/d\rfloor).
\]
For \(j^2<w\) set \(G(j)=0\) without calling the routine. Elsewhere a successful reading gives the integer \(C_w(j)\) by rounding.

At \(J_1=\lfloor\sqrt{w(1+\eta)}\rfloor\) the count is positive. In fact, write \(n=pq\) with \(p\le q\) a prime factor and remaining cofactor, respectively. The ratio \(qR_1/(pR_2)\) lies in \([1,2n]\), so some positive odd \(s\le S\) brings the ratio divided by \(3^s\) into \([1/3,3]\). Approximate its logarithm by \(\log(D/E)\). The operands \(pR_2\,3^{(S+s)/2}D,\ qR_1\,3^{(S-s)/2}E\) have gcds revealing \(p\) or its complement, and absolute log ratio at most \(2^{1-k}\). Their half-sum \(i\) has \(i^2/w=1+\sinh^2(\tfrac12\log(d/e))\le1+\eta\). This covers repeated native prime factors as well. [Prime-pair padding for exceptional moduli](https://github.com/sashakolpakov/wimmelbilder/blob/c94c6965ebfab35dd07cd272d78aca1a7893d9dc/research/2026-12-12-124329-508916Z-hourly-2445103ac507/exceptional-moduli-for-the-first-quadratic-mean-square-deviation.md)

## Recovering a divisor from a broad interval of indices

Set \(J_r=\lfloor\sqrt{w(1+r\eta)}\rfloor\) for \(r=2,3\) and
\[
                    T=\left\lfloor\frac{Y^2}{1000\lceil\sqrt w\rceil}\right\rfloor .
\]
Here \(T\asymp Y/\sqrt{H_0}\) tends to infinity. For large \(n\), every operand at an index at most \(J_3\) is less than \(3\sqrt w\), whereas \(R_1R_2\ge Y^2>3\sqrt w\). Consequently each factor pair entering in this range places exactly one of the two known primes on each operand.

Suppose an integer bracket \((l,u]\) of length at most \(T\) contains an index where a revealing pair enters, with \(u\le J_3\). At entry index \(i\) its larger operand is
\[
                        f(i)=i+\sqrt{i^2-w}.
\]
Since \(i\ge\sqrt w\),
\[
          0\le f(u)-f(i)\le T+\sqrt{(u+i)T}
                            \le T+\sqrt{2J_3T}<Y/3.               \tag{2}
\]
This estimate uses \(\sqrt{x}-\sqrt{y}\le\sqrt{x-y}\), so it remains valid at the first integer above \(\sqrt w\). For example \(J_3\le2\sqrt w\) and \(T\le Y^2/(1000\sqrt w)\le Y/1000\) suffice. The integer \(f(i)\) must therefore be the last multiple of \(R_1\) or of \(R_2\) at or below \(\lfloor f(u)\rfloor\). Compute the two candidates, verify each as an exact divisor of \(w\), and test the two operand gcds with \(n\). This costs polynomial bit work, regardless of the number of integers in the bracket.

## Random cutoffs and the exceptional-pair budget

Start at the known sentinel \(l=\lfloor\sqrt w\rfloor\), strictly below threshold. Draw \(u\) uniformly from \([J_2,J_3]\) and read its corrected positive-count bit \(1\{G(u)>0\}\). On a nonpositive response restart. Its true bit is one since \(u\ge J_1\). While the width exceeds \(T\), choose an integer uniformly in the middle third of the current interval. Read its corrected bit, replace the upper endpoint on a positive response, or the lower endpoint otherwise. When all read bits are correct, monotonicity preserves an index with a revealing jump in the bracket. In fact it preserves the very first such index. For large \(T\) the width shrinks by a constant factor on every iteration, including erroneous ones. There are at most \(O(\log w)\) calls and all are in (1); the only below-shell endpoint uses no reading. At termination apply (2), restarting with fresh primes if verification gives no split. A failed or out-of-range numerical response can be assigned the zero bit.

Condition on \(K\). There are \(\gg Y^2/\log^2Y\) equally likely distinct products \(R_1R_2\). Their moduli lie in \([H_0Y^2,4H_0Y^2]\), meeting at most four dyadic bands. If \(B_w\) is the total number of exceptional cutoffs of the selected \(w\), summing the bad-pair budget over these bands gives
\[
  \mathbb E[B_w\mid K]\ll_\gamma
  (H_0Y^2)^{3/2-\gamma}\,\frac{\log^2 Y}{Y^2}.
\]
This estimate counts individual bad cutoffs, even if every sampled modulus has one. Uniformly over the sampled moduli,
\[
 \mathbb E[B_w/T\mid K]\ll_\gamma
                H_0^{2-\gamma}Y^{-2\gamma}\log^2Y.               \tag{3}
\]
The upper interval contains \(\gg\eta\sqrt w\gg T\) integers since \(\eta H_0\to\infty\). Each later sampling interval has \(\gg T\) integers, regardless of prior responses. Conditional on \(w\) and on any past history, the chance that its next fresh uniform cutoff is exceptional is \(O(B_w/T)\). A union bound over the entire search, followed by (3), gives probability \(o(1)\): \(H_0\le O(n^{9/4})\), \(\log w=O_\gamma(\log n)\), and \(2a\gamma\ge6\).

At good cutoffs use independently repeated readings and an odd median so that the failure probability per logical query is at most \(1/(100(1+\lceil\log_2 w\rceil)^2)\). Taking \(O(\log\log(3w))\) raw readings suffices by the binomial tail bound. The combined probabilities of an exceptional query and of an incorrect median are less than \(1/2\) for sufficiently large \(n\). Invalid outcomes cannot certify a wrong divisor. Each attempt therefore has a uniform positive chance of a verified split, at the claimed capped oracle cost per call and polynomial expected extra work. Recursive verified splitting uses \(O(\log N)\) successful blocks with \(\log w=O_\gamma(\log N)\). No good-cutoff or good-modulus test is assumed.

A uniform constant error **in expectation alone** does not imply the stated power-saving count of inaccurate pairs. The result allows rare arbitrary exceptions, a uniform time cap, and constant per-read success on every other pair. It leaves the acquisition of those readings at the target cost open.

## Reproducible checks

Seven finite inputs used a small fixed pad, known native factors to emulate the energy, and two prescribed primes above \(Y=2^{52}\). These choices test the receiver itself; they do not sample the asymptotic distribution of large moduli. Of 202 pairs through the top sampling band, 117 had revealing gcds. All 351 deterministic terminal brackets passed (2) and the final divisor check. The stopping widths \(T\) ranged from 440,619 to 27,759,012 integers. A separate near-square control used \(n=25\) and the twin auxiliary primes 65,537 and 65,539. Its first possible above-threshold integer \(i=327690\) satisfies \(i^2-w=25\); the bracket starting at the sentinel recovered 5 at width 13.

For each input a fixed interval of \(\lfloor T/2\rfloor\) bad cutoffs straddled the first revealing index, and good cutoffs had fresh randomized raw errors before the median. All 896 seeded attempts returned verified divisors. Of them, 662 visited a bad cutoff at least once, with 667 such visits altogether; no good-cutoff median failed. The checker recorded 43,732 logical queries. The half-width stress interval is a finite test of robustness rather than the asymptotic exceptional-count hypothesis. All findings are for the printed fixtures and seeds.
