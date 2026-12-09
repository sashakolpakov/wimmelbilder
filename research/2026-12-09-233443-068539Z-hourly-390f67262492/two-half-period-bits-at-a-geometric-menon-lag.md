# Two half-period bits at a geometric Menon lag

Let \(n=pq\) for unknown distinct odd primes \(p<q\), let \(s=\lceil\sqrt n\rceil\), and let \(M\ge2\) be even. A uniform divisor selects one Menon grid, on which successive words are independently zero with probability \(1/B\). The four equiprobable sizes are \(1,p-1,q-1,(p-1)(q-1)\). Let \(T_j\) be the time of the \(j\)-th zero on one trajectory and set
\[
 X_j=\mathbf1_{\{T_j\le js,\ T_j\bmod M<M/2\}} .
\]
Residues are canonical. Independently choose a positive geometric lag \(G\) of integer mean \(a\ge1\); at \(a=1\) it is identically one. Put \(K=(16nM(a+1))^8\). We sample the physical pair \((X_K,X_{K+G})\), with the grid shared and the lag unreported. [Fixed-lag pair law](joint-half-period-bits-at-two-central-menon-hitting-times.md)

For any supplied \(2\le P\le p\), including the default \(P=2\), put
\[
 d_P=\min\left(1,\max\left\{\frac1{a(P-1)},\left(\frac M{a(P-1)}\right)^2\right\}\right).
\]
The expected bit work is
\[
 \operatorname{poly}(\log(2n),\log(2a),\log(2M))\,
 \left(1+\min\{n^{1/4}d_P,\sqrt{M/a}\}\right).
\]
For example, when \(q\le R p\) with fixed known \(R\), use \(P=\max(2,\lfloor\sqrt{n/R}\rfloor)\). At \(M\asymp n^{3/4}\), geometric mean lags \(a\ge n^{3/8}\) then give polynomial expected work. The improvement uses the distribution of the lag and the fact that the output consists of the two bits.

## The exact flip probability at a uniform starting residue

On a fixed stochastic grid let \(S=T_{K+G}-T_K\). Equivalently give every future zero an independent stop mark of probability \(1/a\). The first marked zero ends the increment, and its rank among future zeros is \(G\). This couples the lag independently of the original zero sequence. Therefore \(S\) is positive geometric of rate \(\alpha=1/(aB)\), independent of \(T_K\). To recover the joint law when the actual horizon is needed, conditional on \(S=t\),
\[
                 G=1+\operatorname{Bin}\left(t-1,\frac{a-1}{aB-1}\right).
\]
Indeed each prior slot has been conditioned only to contain no marked zero; its probability of an unmarked zero is the displayed binomial parameter. Here \(B\ge2\).

For an independent uniform residue \(Z\bmod M\), consider the two half-period bits of \(Z\) and \(Z+S\). The first is fair and independent of whether the bit flips, by translation through \(m=M/2\). At displacement \(j\) the flip probability is \(\|j\|_M/m\), with \(\|j\|_M\) the least absolute residue. Write \(r=1-\alpha\). The geometric law modulo \(M\) gives
\[
 D_B:=\Pr(\text{flip})
 =\frac1m\sum_{j=1}^m\frac{r^{j-1}-r^{M-j}}{1-r^M}
 =\frac{1-r^m}{m\alpha(1+r^m)}.                                    \tag{1}
\]
Each summand before division by \(m\) is the probability that the canonical displacement lies in \([j,M-j]\).

Put \(u=-\log(1-\alpha)\) and \(x=mu/2\). Then \(2D_B=(u/\alpha)\tanh(x)/x\). Since \(\alpha\le1/2\), the logarithm series gives \(1\le u/\alpha\le1+\alpha\), and \(\tanh(x)\le x\). Also \(\tanh(x)\ge x-x^3/3\), by integrating \(1-\tanh^2 x\ge1-x^2\). When the resulting lower bound is positive we may use \(u/\alpha\ge1\); otherwise \(2D_B\ge0\) already suffices. In particular
\[
                 |2D_B-1|\le\min(1,\max\{\alpha,(M\alpha)^2\}).     \tag{2}
\]
The squared term in (2) comes from the two equally likely directions across a half-period boundary.

## Obtaining that bit pair on the smaller grid

Choose one of the four ordered roles by two fair bits. Test \(s,s+1\) for proper divisibility, using direct factored simulation if successful. Otherwise \(B=p-1\le s-2\) on the smaller stochastic role, and \(B\ge s+1\) on the two larger roles. Let \(\nu_B\) denote the uniform-start pair just computed.

One exact sampler for \(\nu_{p-1}\) opens a gate of probability \(d_P\). On closure use a fair first bit and an independent fair flip. On opening factor the semiprime, use a fair first bit and flip with probability \((1+(2D_B-1)/d_P)/2\). Inequality (2) ensures a valid coin; averaging gives (1). Factoring through \(\sqrt n\) costs \(n^{1/4}\operatorname{poly}(\log n)\). Binary powering computes \(r^m\) to the required accuracy. The factors \(1/(m\alpha)\) and \(1/d_P\) are at most \(an\), so clipped enclosures and comparison to a uniform tape have polynomial expected bit cost.

There is a second way to open the same type of gate using the actual bound \(d_p\), without knowing \(p\). Generate the dyadic band \([2^{-j},2^{1-j})\) of a fresh uniform \(V\in(0,1)\), of probability \(2^{-j}\) for \(j\ge1\). Search for a prime divisor through
\[
    \min\left(\lfloor\sqrt n\rfloor,\left\lfloor1+
              \frac{\max(2^j,\,2^{\lceil j/2\rceil} M)}{a}\right\rfloor\right).
\]
A miss certifies \(V>d_p\) up to null equalities. A discovery supplies both primes; then compare the same \(V\) to the exact rational \(d_p\) and use the preceding coin on opening. The complete factorial-block search costs the square root of its cutoff times a bit polynomial. Averaging over the bands gives \((1+\sqrt{M/a})\operatorname{poly}(\log(2n),\log(2M),\log(2a))\), including the cost of the geometric band index. The two public cost bounds select the cheaper implementation. [Deterministic divisor-range searches](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

## Putting the physical hit conditions back

At \(B=1\), sample the public lag and evaluate the two bits directly. On either larger role, conditional on any lag, the probability of a hit at either time is at most \(2(s+1)^2/K\le8n/K\) by Chebyshev for the sum of geometric waiting times. Use the zero pair as the ordinary output and take either hit as the exception.

On the smaller role, apply the [cropped uniform-residue flag](joint-half-period-bits-at-two-central-menon-hitting-times.md#the-first-time-and-the-two-larger-grids) to \(T_K\) on \([K,K(s-1)]\). On a flag the residue is uniform, and the flag fails with probability at most \(n/K+4M/(B\sqrt K)\). Let \(K'=M\lfloor K/M\rfloor\ge K/2\). Keep the event that the flag is raised and \(S\le K'\). Both physical horizons are then met, since \(T_K+S\le Ks\). On every complete positive block \([1+jM,(j+1)M]\), the geometric increment has the same conditional residue law. Consequently conditioning on \(S\le K'\) preserves precisely its residue law in (1), independently of the anchor flag. The physical pair on the kept event has law \(\nu_{p-1}\). The increment crop fails with probability at most \(2aB/K\).

For either kind of stochastic role the exception probability \(e\) is bounded by the public rational
\[
                    \epsilon=16n/K+4M/\sqrt K+2as/K<1/4 .
\]
Use the [positive exception correction for the joint pair](joint-half-period-bits-at-two-central-menon-hitting-times.md#paying-for-the-correction). Open an independent gate of probability \(2\epsilon\) and return the ordinary law on closure. On opening, factor \(n\). From fresh known-factor physical exception indicators, a fixed-gap linear Bernoulli factory produces a coin of mean \(e/(2\epsilon)\le1/2\) with \(O(1/\epsilon)\) expected trials. On a zero use the ordinary law; on a one draw fresh physical trials until an exception and return its pair. The latter loop is reached with probability precisely \(e\), including zero reach at \(e=0\). This replaces exactly the missing probability mass and pays the trials even if the exception is very rare. The extra factoring cost has multiplier \(O(\epsilon)\), with \(n^{1/4}\epsilon=O(1)\).

For a known-factor trial, draw the unbounded geometric \(S\) and then the conditional binomial rank \(G\) above. To draw any positive geometric of known mean \(b\ge1\), inspect independent binomial populations in successive time chunks of lengths \(\lceil b\rceil,2\lceil b\rceil,4\lceil b\rceil,\ldots\) until the first nonempty chunk; locate its first success by hypergeometric bisection. The probability of a time exceeding \(2^j\lceil b\rceil\) is at most \(2^{-j}\) by Markov, so the work and every fixed moment of the generated bit length have polynomial bounds in \(\log(2b)\). Sample the independent \(T_K\) through horizon \((K+G)s\) by a binary-size binomial count and hypergeometric position splits. A symbol exceeding that horizon suffices for both misses and flag failure. With a finite \(T_K\) the two hit conditions, actual residues and the anchor flag are evaluated on these same times. The cited flag uses clipped ratios of log-factorials at the endpoints of a block, with polynomial expected precision. This completes the stated bit cost for the true physical pair. [Binary-sized count draws](binary-count-conditions-on-shared-elliptic-roots.md#sampling-a-binary-sized-binomial-count)

The geometric-lag cancellation and its connection to the physical half-period pair were developed in discussion.
