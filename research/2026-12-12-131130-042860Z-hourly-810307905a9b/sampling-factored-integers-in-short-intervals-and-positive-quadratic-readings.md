# Sampling factored integers in short intervals and positive quadratic readings

Alexander Kolpakov — Thanksgiving 2026

Given an integer interval \([A,A+H]\) with \(1\le H\le A\), the following classical algorithm returns an exactly uniform integer together with its complete prime factorization. It takes polynomial expected bit work in \(\log(2A)\) whenever \(\log(2A/H)\le C\sqrt{\log(2A)}\), for any fixed \(C\). The rare branch in this result uses trial division. As an application, one can generate uniformly from **all** positive first-deviation readings of the alternating quadratic mean in a thin dyadic shell, together with the modulus factorization and a witness. Both endpoints of the interval are supplied numbers. No factorization of either endpoint is required.

## One accepted representation per integer

Put \(Y=\lceil4(A+H)/H\rceil\). If \(A\le 2Y^2\), draw the integer uniformly and factor it directly. Otherwise every target integer \(x\) exceeds \(Y\). Designate a cofactor \(r\) as follows.

* If \(x\) has a prime factor larger than \(Y\), let \(r\) be the largest prime factor.
* Otherwise multiply the prime factors of \(x\) in nondecreasing order, including repetitions, until their product first reaches \(Y\). Call this product \(r\).

In both cases \(m=x/r\le H/4\). In the second case \(Y\le r\le Y^2\). Ties among equal primes specify the same integer \(r\), so the ordered pair \((m,r)\) is unique. The verification uses prime multiplicities, allowing the same prime to divide both \(m\) and \(r\).

Let \(L=1+\lfloor\log_2 H\rfloor\). Choose \(b\) uniformly from \(0,\ldots,L-1\), put \(M=2^b\), and draw \(m\) uniformly from \([M,2M-1]\) with its prime factorization. For \(M=1\), this returns 1 and an empty factor list. In all bands one can use Kalai's uniform factored draw through \(2M-1\) and reject integers below \(M\), with success at least \(1/2\). Bach's dyadic algorithm also applies, replacing its endpoint \(2M\) by \(M\). Both methods run in expected polynomial bit time with certified primality tests. [Kalai](https://doi.org/10.1007/s00145-003-0051-5), [Bach](https://doi.org/10.1137/0217012), [Agrawal, Kayal and Saxena](https://doi.org/10.4007/annals.2004.160.781).

Set \(K_M=1+\lfloor H/M\rfloor\), draw \(u\) uniformly from \(0,\ldots,K_M-1\), and put \(r=\lceil A/m\rceil+u\). Reject unless \(mr\in[A,A+H]\) and \(r\ge Y\). Independently retain the proposal with rational probability \(MK_M/(2H)\), which is at most one since \(M\le H\). Each possible cofactor interval contains at most \(1+\lfloor H/m\rfloor\le K_M\) integers. Hence every eligible pair has the same absolute mass **before** the canonical test:
\[
              \frac{1}{LMK_M}\frac{MK_M}{2H}=\frac{1}{2HL}.       \tag{1}
\]

If \(r>Y\) is prime, accept exactly when every prime in the supplied factorization of \(m\) is at most \(r\). If this branch fails, reject without further factoring whenever \(r>Y^2\) or \(m\) has a prime factor greater than \(Y\). On the remaining proposals factor \(r\), reject if it has a prime factor greater than \(Y\), then test the sorted-prefix rule on the combined known prime factors. Return the verified product and its factors on acceptance. Restart with a fresh band after any rejection.

Every \(x\in[A,A+H]\) has precisely its designated preimage. Each attempt outputs a prescribed \(x\) with the mass in (1). The acceptance probability is \((H+1)/(2HL)\); the expected number of attempts is at most \(2L\).

## Paying for an occasional factorization

The fallback factors only integers at most \(Y^2\) in the main branch, or at most \(4Y^2\) in the direct branch. For general \(H\), the unconditional complete-factorization theorem of Lenstra and Pomerance gives expected work
\[
 \operatorname{polylog}(2A)\exp\!\bigl(O(\sqrt{\log(2Y)\log\log(3Y)})\bigr).
\]
Their Theorem 10.5 bounds the expected cost of complete factorization on each input, and Section 1 expressly measures running time in bit operations. [Lenstra and Pomerance, Theorem 10.5, p. 510](https://www.cs.umd.edu/~gasarch/TOPICS/factoring/rigorous.pdf#page=28).

There is a sharper bound in the stated short-interval regime. Let \(P^+(m)\) be the largest prime factor, with \(P^+(1)=1\). For any fixed \(D>0\) and \(Y\ge e^{2D}\), set \(\sigma=1-D/\log Y\). The fraction of a uniform dyadic band \(M\le m<2M\) with \(P^+(m)\le Y\) satisfies
\[
 \frac{\#\{M\le m<2M:P^+(m)\le Y\}}{M}
 \le 2 M^{-D/\log Y}\prod_{p\le Y}(1-p^{-\sigma})^{-1}
 \ll_D (\log(2Y))^{O_D(1)}
                    \exp\!\left(-D\frac{\log M}{\log Y}\right).       \tag{2}
\]
The first step bounds each indicator by the Dirichlet sum over smooth integers through \(2M\). In the Euler product \(p^{-\sigma}\le e^D/p\) and \(p^{-\sigma}\le2^{-1/2}\). The sum of the reciprocals of the primes through \(Y\) is \(\log\log Y+O(1)\). This is a whole-band estimate on the already factored \(m\), applied **before** imposing any cofactor interval or outcome. [Mertens' estimate, Shoup, Section 5.3](https://www.shoup.net/ntb/ntb-v2_0.pdf#page=134).

If the fallback is reached then \(m\ge A/Y^2\), so its band satisfies \(M>A/(2Y^2)\). If \(\log Y\le C'\sqrt{\log(2A)}\), for large \(A\) we have \(\log M\ge(\log A)/2\). Choose fixed \(D>4(C'+1)^2\). Bound (2) then pays for even \(O(Y\operatorname{polylog}(2A))\) trial division on every fallback. Bounded \(Y<e^{2D}\) has bounded trial-division cost; bounded exceptional \(A\) can likewise be handled directly. Initial inputs with \(A\le2Y^2\) in this regime have bounded \(A\) for fixed \(C'\). Thus the unconditional expected cost **per attempt** is polynomial in the written bit length, and so is the expected cost per accepted sample. The cost bound concerns the complete randomized algorithm. A particular fallback may still require trial division through \(Y\).

Using Lenstra–Pomerance in this same fallback widens the polynomial expected range to
\(\log Y\le C(\log(2A))^{2/3}/(\log\log(3A))^{1/3}\) for every fixed \(C\).
Indeed, writing \(z=\log Y\), the cost in one active band, up to a polynomial in \(\log(2A)\), is at most
\(\exp(O(\sqrt{z\log(2z)})-D\log(A/(2Y^2))/z)\). In the displayed range \(\log(A/(2Y^2))\ge(\log A)/2\) for large \(A\), and \(z^{3/2}\sqrt{\log(2z)}=O_C(\log(2A))\). Choose the constant \(D\) in (2) accordingly. The trial-division implementation below uses the earlier square-root range.

## Conditioning the quadratic reading on positivity

For an odd nonsquare \(w\), let \(C_w(j)\) count positive pairs \(d<e,\ de=w,\ d+e\le2j\). For \(w\le j^2<2w\), orthogonality gives
\[
 \frac1w\sum_{t\bmod w}
 \left|\sum_{i=-j}^j (-1)^i e^{2\pi\mathrm i t i^2/w}\right|^2
                    =1+4j-8C_w(j).
\]
The diagonal includes both signs of each nonzero index. Distinct nonnegative magnitudes can collide only at difference of squares \(w\), with eight ordered signed terms of negative parity per factor pair. Thus the event of a first deviation at or before \(j\) is \(C_w(j)>0\). [Divisor interval encoding](https://github.com/sashakolpakov/wimmelbilder/blob/66296d45113aa73cc1b437d607941f6658d3561a/research/2026-12-12-130038-507529Z-hourly-4cd9f9d7274a/one-bit-quadratic-readings-for-narrow-divisor-intervals.md).

Fix an integer \(X\), put \(P=\lceil\sqrt X\rceil\), and supply a positive rational \(\eta\le1/4\) in binary, with \(\log(1/\eta)\le C\sqrt{\log(2X)}\). We sample uniformly from the nonempty set
\[
  \{(w,j):X\le w<2X,\ w\ {\rm odd,\ nonsquare},\
                   w\le j^2\le(1+\eta)w,\ C_w(j)>0\}.              \tag{3}
\]
For large \(X\) this set is nonempty. Finite small cases can be enumerated, reporting emptiness when applicable. The cost is polynomial in \(\log(2X)\) and the written rational length, in expectation for fixed \(C\).

Draw \(d\) uniformly with its factors in \([\max(1,\lfloor P/2\rfloor),2P]\), by a broad prefactored draw and rejection. Draw \(e\) uniformly with its factors on \([d+1,d+G]\), \(G=\lceil4P\sqrt\eta\rceil\), using the short-interval algorithm. For large \(X\) its length is at most \(d\) when \(\eta\) is small; whenever it is larger than \(d\), use an ordinary broad prefactored draw and reject to the interval, with constant expected trials. Draw \(j=\lfloor\sqrt{de}\rfloor+1+u\) with \(u\) uniform from \(0,\ldots,F-1\), \(F=\lceil2P\eta\rceil+2\). All endpoints, including \(G\), can be computed by integer comparisons and square roots. Reject unless \(de\) and \(j\) satisfy (3) and \(d+e\le2j\). For a legal proposal the witness itself proves positivity.

Every witness has positive proposal mass. Its gap satisfies \(e-d\le2\sqrt{j^2-w}\le2\sqrt{2X\eta}<G\). Also \(d\ge\sqrt w(\sqrt{1+\eta}-\sqrt\eta)\), so \(d\ge\lfloor P/2\rfloor\) for sufficiently large \(X\); and \(d<\sqrt{2X}\). The allowed cutoff offset is below \(F\). All triples \((d,e,j)\) in the sampling rectangle have the same mass. Compute \(C_w(j)\) by enumerating the divisors of \(w\) from the combined factorization of \(d,e\), checking the smaller-operand and sum tests exactly. Accept with rational probability \(1/C_w(j)\). There are exactly \(C_w(j)\) eligible proposals over a given pair in (3). Consequently the resulting pair is exactly uniform, the factorization is correct, and its accompanying smaller-operand witness is conditionally uniform over those eligible.

For the expected enumeration cost, \(\tau(de)\le\tau(d)\tau(e)\). For \(a\asymp P\), \(1\le G=O(P)\),
\[
 \sum_{a<e\le a+G}\tau(e)
 \le 2\sum_{v\le\sqrt{a+G}}(G/v+1)
 \ll G\log(2P)+\sqrt P.
\]
Here \(G\gg\sqrt P\) for all sufficiently large \(X\). The average of \(\tau(e)\) conditioned on each \(d\) is therefore \(O(\log(2P))\), and the broad mean of \(\tau(d)\) is also logarithmic. A trial's full divisor work is polynomial on average.

Finally a fixed positive fraction of proposals are legal. Take \(P\le d\le1.05P\), \(d\equiv1\bmod4\), \(0<e-d\le P\sqrt\eta/4\), \(e-d\equiv2\bmod4\). Then \(w\equiv3\bmod4\) and \(X\le w<2X\) for large \(X\). The first eligible index for this witness lies within \(P\eta/64\) of \(\sqrt w\), since \((d+e)/2-\sqrt w=(e-d)^2/[2(\sqrt d+\sqrt e)^2]\). Every cutoff offset between \(P\eta/4\) and \(P\eta/3\) is legal for large \(X\), as \((\sqrt{1+\eta}-1)\sqrt w\ge P\eta/(1+\sqrt{5/4})\). These restrictions have constant probability when \(P\eta\to\infty\). Cauchy--Schwarz now gives
\[
 \Pr(\text{accept})=\mathbb E[{\bf1}_{\rm legal}/C_w(j)]
       \ \ge\ \frac{\Pr(\rm legal)^2}
                    {\mathbb E[{\bf1}_{\rm legal}\,C_w(j)]}
       \ \gg\ (\log(2X))^{-2},
\]
where the quotient is taken as zero on rejected proposals. Both stages of the sampler therefore have polynomial expected bit cost. It returns a new random positive pair from (3). Computing the bit at a specified incoming pair, including those in the exceptional-cutoff factoring reduction, remains open.

## Reproducible controls

The reference implementation uses Kalai's sampler, FLINT certified primality and trial division only after the stated gates or on direct small inputs. Exact enumeration on forty finite intervals exercised 35 direct cases and five rectangular ones. In the latter, all 2,053 target integers had the predicted absolute proposal mass, including 30 repeated largest-prime cases and 137 ties at the smooth-prefix boundary. Across twelve finite shells, 5,773 eligible witness triples produced 5,622 distinct positive pairs, 151 having multiple witnesses. Exact reciprocal weighting matched the same absolute mass on every pair. The reference support used an independent square test for each successive \(j^2-w\).

The fixed-seed executable check returned and verified 36 factored interval draws and eight factored positive readings. Every sampled factorization and operand witness passed exact division and certified primality; both canonical branches were exercised. These finite controls verify support, normalization and the implementation. The bound on expected work follows from the whole-band smoothness and divisor-average estimates above.
