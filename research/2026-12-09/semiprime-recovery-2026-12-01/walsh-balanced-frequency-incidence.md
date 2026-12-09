# Walsh power at proper-divisor frequencies of balanced semiprimes

Let \(U\) tend to infinity and take all ordered pairs of distinct odd primes \(p,q\in[U,2U)\). Put \(N=pq\) and \(Q_U=(\log U)^{1/4}(\log\log U)^{3/4}\), using natural logarithms. For any fixed \(C>0\), the fraction of pairs for which **some Walsh row at some dyadic length \(M\le N\)** puts at least \(\exp(-C Q_U)\) of its full Fourier power on proper-divisor frequencies is at most \(U^{-1+o(1)}\). The row and length can depend arbitrarily on the entire integer \(N\). The same bound holds for proper-divisor power in a coherent linear combination of at most \(\exp(AQ_U)\) distinct rows of one such length, for fixed \(A\). On these pairs the usual quarter scale \(Q_N\) is asymptotic to \(2^{1/4}Q_U\).

Here a reading returns a numerical frequency \(k\) with probability proportional to the squared Fourier magnitude on the full grid \(k/N\). Success in the estimate means \(1<\gcd(k,N)<N\). The proof bounds that event even with exact power sampling. Other uses of the record or of \(N\) need their own analysis. The earlier spatial-window bound gives information at short lengths. The argument below also treats dyadic windows of length comparable to \(N\). [Spatial-window bound](public-jacobi-power-and-factor-difference.md#what-the-accessible-readings-can-distinguish)

## Factorization of a Walsh row

Write \(M=2^t\), \(e(\theta)=\exp(2\pi i\theta)\), and \(b=(b_0,\ldots,b_{t-1})\in\{0,1\}^t\). On \(0\le x<M\), with binary digits \(x_i\) from least to most significant, the row has values \(w_b(x)=(-1)^{\sum_i b_i x_i}\). Its unnormalized Fourier polynomial is
\[
 F_b(\theta)=\sum_{x<M}w_b(x)e(x\theta)
            =\prod_{i=0}^{t-1}\big(1+(-1)^{b_i}e(2^i\theta)\big).
\]
At \(M\le N\), orthogonality on the \(N\)-grid gives total power \(NM\). The proper-divisor frequencies are two disjoint sets of nonzero reduced fractions, with denominators \(p\) and \(q\). Thus the one-row success probability is
\[
 \delta_b(N)=\frac{E_p(b)+E_q(b)}{NM},
 \qquad E_\ell(b)=\sum_{j=1}^{\ell-1}|F_b(j/\ell)|^2 .
 \tag{1}
\]
The zero frequency contributes to the normalizer but never to \(E_\ell\).

## A pointwise penalty for negative signs

Put \(w=\sum_i b_i\) and \(\rho=4/(3\sqrt3)<1\). In the product \(F_b/M\), each factor has magnitude \(|\cos x|\) or \(|\sin x|\), with \(x\) doubling at each step. If the second sign of a neighboring pair is negative, its product is bounded by
\[
 \max_x\max\big\{|\cos x\sin(2x)|,\ |\sin x\sin(2x)|\big\}=\rho.
\]
For example \(2|\sin x|\cos^2 x\) is largest at \(|\sin x|=1/\sqrt3\). In any block with \(w'\) negative signs, at least \(w'-1\) of these signs have a predecessor inside the block. Taking alternate eligible positions in increasing order gives disjoint pairs. The squared magnitude of the normalized product over the block is at most \(\rho^{w'-1}\), including the harmless bound when \(w'=0\).

Split the digits into two consecutive blocks of sizes \(\lfloor t/2\rfloor,\lceil t/2\rceil\). Use the sup bound on the block with at least \(w/2\) negative signs. Write \(H\) for its sequence length and \(L\) for that of the other block, so \(LH=M\) and both lengths are at most \(\sqrt{2M}\). To bound the other block on the \(\ell\)-grid, let \(G\) be its Fourier polynomial with digits reindexed from zero. Its argument may be multiplied by a power of two, which permutes that grid. Folding its spatial coefficients \(g_x\in\{\pm1\}\) gives
\[
 \sum_{j=0}^{\ell-1}|G(j/\ell)|^2
  =\ell\sum_{a\bmod\ell}\left|\sum_{\substack{x<L\\x\equiv a\bmod\ell}}g_x\right|^2
  \le\ell\lceil L/\ell\rceil L .
\]
Combining the two estimates yields
\[
 \frac{E_\ell(b)}{NM}
   \le \rho^{w/2-1}\frac{H(\ell+L)}{N}
   \ll \rho^{w/2-1}.
 \tag{2}
\]
The last constant is absolute since \(\ell<2U,\ N\ge U^2,\ M\le N<4U^2\). A length-one block uses the empty product. Length \(M=1\) satisfies (2) directly. In particular a row with \(\delta_b(N)\ge\exp(-C Q_U)\) must have \(w=O_C(Q_U)\), uniformly in the input and the row.

## Counting candidate prime denominators

The distinct points \(j/\ell\), for primes \(U\le\ell<2U\) and \(1\le j<\ell\), are separated on the unit circle by at least \(\Delta=1/(4U^2)\). Around each such \(\alpha\) take an arc \(I\) of length \(\Delta\), with disjoint interiors. For any trigonometric polynomial \(F\), the fundamental theorem of calculus gives
\[
 |F(\alpha)|^2\le \Delta^{-1}\int_I|F|^2+2\int_I |F F'|.
\]
Sum over the arcs and use Cauchy–Schwarz. Parseval for \(F=F_b\) gives \(\int_0^1|F|^2=M\) and \(\|F'\|_2\le2\pi M\sqrt M\). Hence for a fixed row and length
\[
 \sum_{U\le\ell<2U,\ \ell\ {\rm prime}} E_\ell(b)
       \le (4U^2+4\pi M)M .
 \tag{3}
\]
If that row satisfies (1) with \(\delta_b(N)\ge\eta=\exp(-C Q_U)\), at least one prime denominator contributes \(E_\ell(b)\ge\eta U^2M/2\). By (3) there are \(O(\eta^{-1})\) such primes for that row. This candidate set is defined before the partner prime is chosen.

By (2) it suffices to take the union over words of weight \(O_C(Q_U)\). There are at most \(O(\log U)\) dyadic lengths. At each length \(t=O(\log U)\), so the number of eligible words is at most \((t+1)^{O_C(Q_U)}\), by listing positions of negative signs. The union of candidate prime denominators therefore has size \(\exp(O_C(Q_U\log\log U))=U^{o(1)}\). Each exceptional ordered prime pair contains at least one member of this union. The prime number theorem gives \(\asymp U/\log U\) primes in the interval, proving the asserted fraction \(U^{-1+o(1)}\).

## Coherent combinations and repeated draws

For a fixed \(M\le N\), the vectors \(v_b=(F_b(k/N)/\sqrt{NM})_{0\le k<N}\) are orthonormal by Walsh and grid orthogonality. Let \(\Pi\) keep only the proper-divisor frequencies. For any set \(B\) of words and any complex coefficients, Cauchy–Schwarz at each retained frequency gives
\[
 \left\|\Pi\sum_{b\in B}\lambda_b v_b\right\|_2^2
 \le \left(\sum_{b\in B}|\lambda_b|^2\right)
       \sum_{b\in B}\|\Pi v_b\|_2^2 .
\]
The unprojected norm squared is exactly \(\sum_b|\lambda_b|^2\). Consequently a nonzero combination of \(|B|\le\exp(AQ_U)\) rows with success probability at least \(\exp(-C Q_U)\) must contain a row of success at least \(\exp(-(A+C)Q_U)\). The preceding count holds even when the set, its coefficients and the common length are chosen after observing \(N\). For positive mixtures the share is the corresponding weighted average. A common cyclic spatial shift or a common invertible dilation also preserves the share, by phase invariance or permutation of each gcd class.

If a protocol makes at most \(\exp(B_0Q_U)\) fresh numerical draws, each conditionally distributed as the full power of such a combination, use the preceding bound with \(C+B_0\) and sum the per-draw probabilities on each nonexceptional input. The resulting direct-hit probability is at most \(\exp(-C Q_U)\). This statement concerns fresh draws with the specified conditional law. A sequence of weights or measurements multiplied at a shared latent frequency has a different normalization.

## The first dyadic length above \(N\)

For a single row with \(N<M<2N\), folding the \(M\) spatial entries modulo \(N\) leaves \(2N-M\) singleton residues. The actual total power \(Z\) is at least \(N(2N-M)\). Equations (2) and (3) still bound the same numerators with absolute constants, because \(M<8U^2\). On any fixed margin \(2N-M\ge cM\) with \(c>0\), the one-row conclusion \(U^{-1+o(1)}\) therefore persists.

Even allowing all \(N<M<2N\), the fraction with a successful single row is at most \(U^{-1/200+o(1)}\). Put \(\alpha=1/200\). On the range \(2N-M\ge M U^{-\alpha}\), a success at \(\eta=\exp(-C Q_U)\) requires
\[
 w\le \frac{2}{|\log\rho|}\big(\alpha\log U+C Q_U+O(1)\big).
\]
For sufficiently large \(U\) this gives \(w\le0.05\log U\), while \(t\le3\log U\). The elementary binomial bound \(\binom{t}{h}\le(et/h)^h\), summed up to that weight, gives at most \(U^{0.26+o(1)}\) words per length. Each such word has \(O(U^\alpha/\eta)\) candidate denominators by (3) and \(Z\ge NM U^{-\alpha}\). Their combined fraction of pairs is at most \(U^{-1+0.26+\alpha+o(1)}\). In the remaining range \(0<2N-M<M U^{-\alpha}\), there are \(O(U^{2-\alpha})\) possible integers \(N\) across the bounded number of dyadic \(M\in[U^2,8U^2]\). Unique factorization gives at most two ordered prime pairs per integer. This range contributes at most \(U^{-\alpha+o(1)}\). The coherent-combination proof above uses orthogonality at \(M\le N\).
