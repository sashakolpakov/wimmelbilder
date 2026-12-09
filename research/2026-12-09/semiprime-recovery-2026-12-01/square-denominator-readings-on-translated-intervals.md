# Reading one local sign on a prescribed interval

Let \(N=pq\) for distinct odd primes and use the [public sampling laws](a-labelled-sample-for-one-mixed-root.md) for the unit group \(G\) and its subgroup \(H=\ker\chi_p\). Let \(I\) consist of \(U\) consecutive integer lifts, reduced modulo \(N\), with \(1\le U\le N/4\). Write \(\phi=|G|\). For a public weight \(|w|\le1\) on \(I\), this procedure estimates
\[
 M_I(w)=\frac1U\sum_{u\in I,\ (u,N)=1}\chi_p(u)w(u).
\]
It may instead return a verified factor. At additive error \(\epsilon\) and failure probability \(\delta\), its expected bit work is
\[
 O\!\left(\sqrt{N/U}\,\epsilon^{-2}\log(2/\delta)\right)
\]
times a polynomial in \(\log N\) and the per-evaluation work of \(w\), for \(0<\epsilon\le1\). When \(|I\cap G|\) is a constant fraction of \(U\), direct interval rejection from the uniform unit group takes order \(N/U\) draws per hit. The improvement here uses several possible square denominators for the same hidden sign. The earlier [continued-fraction predictor](continued-fraction-partial-root-prediction.md) uses squares in both positions to obtain modular roots. Here the numerator is an arbitrary member of the requested interval.

## Acquisition and second moment

Take \(D=\lfloor\sqrt{N/(4U)}\rfloor\). Trial division through \(D\) costs \(D\,\mathrm{poly}(\log N)\). On the remaining inputs all \(s\le D\) are units. For a sampled unit \(X\), enumerate
\[
 C_X=\{(u,s):u\in I,\ 1\le s\le D,\ u\equiv Xs^2\bmod N\}.
\]
The symbol of every listed numerator equals \(\chi_p(X)\). The first moment is \(\sum_X|C_X|=D|I\cap G|\), summing over units \(X\).

Uniformly in the location of the interval,
\[
 \sum_{X\in G}|C_X|^2=O(UD).
\]
For a collision write the two denominators' square roots as \(ga,gb\) with \((a,b)=1\) and \(m=\max(a,b)\). There are at most \(D/m\) choices for \(g\). If \(m\le U\), then \(b^2u-a^2u'\) is a multiple of \(N\) in an interval of length at most \(2UD^2<N\). At its unique possible value the integer solutions occur at steps \(a^2,b^2\) in the two coordinates. This gives at most \(1+U/m^2\) pairs. There are at most \(2m\) reduced directions with given \(m\). Summing gives \(O(UD)\). For \(m>U\), fix the two unit numerators. The residue \(a/b\) is one of at most four square roots of \(u/u'\). Each has at most one positive reduced representation with \(a,b\le D\), since \(D^2<N\). Each representation has at most \(D/U\) scales. The \(U^2\) possible numerator pairs contribute another \(O(UD)\).

## Enumeration and normalization

First list all \(v\le D^2\) for which \(Xv\bmod N\) belongs to \(I\), then test whether \(v\) is an integer square. For \(I=[A+1,A+U]\), the count on any denominator range is the sum there of
\[
 \left\lfloor\frac{A+U-Xv}{N}\right\rfloor-
 \left\lfloor\frac{A-Xv}{N}\right\rfloor .
\]
Bisect ranges of positive count. Each count costs polynomial bit work by Euclidean floor sums. In detail, for \(F(n,M,a,c)=\sum_{i=0}^{n-1}\lfloor(ai+c)/M\rfloor\), divide out the integral quotients of \(a,c\) first. With \(0<a<M,\ 0\le c<M\) and \(j=\lfloor(a(n-1)+c)/M\rfloor>0\), counting the terms above each positive level gives \(F=nj-F(j,a,M,M-c+a-1)\). The moduli follow the Euclidean algorithm. Constant slopes and \(j=0\) are immediate. Reduce \(A\) modulo \(N\) before starting.

For uniform \(X\in G\), each raw pair \((u,v)\) matches with probability at most \((v,N)/\phi\), and \(\sum_{v\le D^2}(v,N)\le4D^2\) by the four divisors of \(N\). Hence the expected number of raw matches is \(O(UD^2/N)=O(1)\). A uniform draw from \(H\) increases this bound by at most a factor two. This pays for raw nonsquare and nonunit hits as well as the retained matches.

Put \(T(X)=\sum_{(u,s)\in C_X} w(u)\). For independent uniform \(X_H\in H,X_G\in G\),
\[
 \mathbb E[T(X_H)-T(X_G)]=\frac D\phi\sum_{u\in I\cap G}\chi_p(u)w(u).
\]
Multiply by \(N/(UD)\) and by an independent Bernoulli variable of mean \(\phi/N\), obtained by testing a uniform residue for coprimality. The resulting estimator is unbiased. The collision bound and \(|T|\le |C_X|\) give second moment \(O(N/(UD))=O(\sqrt{N/U})\). Independent median-of-means groups give the stated cost, with real and imaginary parts treated separately when needed. Returning a factor early is compatible with this proof by coupling to the complete calculation. When \(U>N/4\), direct sampling already has bounded overhead.

For the noisy positive law from the linked subgroup construction, every nonempty list also yields an individually identified integer with conditional sign-error probability exactly \(1/4\), provided selection depends only on \(X\) and fresh randomness. The distribution of the selected integer depends on list multiplicities. When \(|I\cap G|\gg U\), the two moments and Cauchy–Schwarz put the hit probability between constant multiples of \(UD/N\).

In particular intervals of length \(N/L_N[1/4,O(1)]\) can be tested at quarter cost. At length \(N^{3/4}\), this particular acquisition bound is still \(N^{1/8}\) up to polynomial factors in \(\log N\). It supplies local character averages and examples. Sampling the power of a Fourier transform requires a further operation.

## A quadratic measurement on shorter windows

A fixed Fourier bin admits a cheaper **additive** estimate than two independent applications of the single-sign estimator. For any interval \(I\) of \(W\ge\sqrt N\) residues, \(W\le N\), and any prescribed bin \(h\), there is a factor-or-unbiased estimate of
\[
 \left|\frac1W\sum_{a\in I}\chi_p(a)e^{-2\pi iha/W}\right|^2
\]
with second moment \(O(\log N)\) and polynomial expected bit work per observation, apart from the requested precision of arithmetic. Use consistently the integer lifts in the exponential. This is the power of the true character on the chosen window.

Partition \(I\) into consecutive blocks of sizes between \(B/2\) and \(B\), up to integer rounding, where \(B=\lfloor\sqrt N/4\rfloor\); bounded \(N\) is immediate. Choose two blocks independently with probabilities proportional to their sizes. On a fixed block rectangle of area \(S\asymp N\), evaluate the two subgroup laws at independent \(X\). For each \(X\), count the raw matches \(a\equiv Xb\bmod N\) via the same pair of floor sums, now on the actual denominator block. With \(m_X\) matches, select a uniformly random match by a prefix count and binary search, and return \(m_X\) times its weight. Use zero when there is no match or the selected pair is nonunit. For a unit pair the weight is the real part of \(e^{-2\pi ih(a-b)/W}\). Taking the \(H\)-minus-\(G\) difference and multiplying by the independent coprimality coin and \(N/S\) estimates the block mean with weight \(\chi_p(a)\chi_p(b)\) on unit pairs.

Here \(\mathbb E_G m_X^2=O(\log N)\) uniformly over both block locations. Every triangle of matches has determinant divisible by \(N\) and of magnitude at most \(2B^2<N\), so the matches are collinear. If \(m_X\ge j\ge2\), some neighboring pair along the line has a nonzero difference \((v,w)\) with \(|v|,|w|\le B/(j-1)\): pick the smallest spacing on the line, which minimizes both absolute coordinates. Neither coordinate can vanish since \(X\) is a unit and the block widths are smaller than \(N\). For \(g=(w,N)\), \(g\mid v\) and each choice of differences gives at most \(g\) possible \(X\). Hence
\[
 \Pr_G(m_X\ge j)
 \le \frac{4B^2}{\phi(j-1)^2}\sum_{g\mid N}\frac1g
 = O((j-1)^{-2}).
\]
Summing up to \(j\le B\) gives the moment bound; the \(H\) law is dominated by twice the \(G\) law. To account for missing nonunit pairs, draw one independent uniform pair on the block. If either coordinate gives a proper gcd, one may stop with the factor; in the indefinitely continued estimator the missing term is then exactly known. If either coordinate vanishes modulo \(N\), its character is zero. Averaging over the two block choices proves the claim.

For exact unbiasedness at finite expected bit cost, replace a cosine of value \(v\) by a sign with mean \(v\). Compare an independent uniform binary fraction against \((1+v)/2\) using successively finer certified cosine intervals. The chance of needing more than \(j\) bits is \(O(2^{-j})\). This bounded rounding preserves the second-moment estimate. Thus a specific bin can be read to absolute accuracy \(\epsilon\) with \(O(\epsilon^{-2}\log N\log(2/\delta))\) observations. This does not provide relative accuracy for a small bin mass. The companion [denominator decoder](short-window-frequencies-and-common-denominators.md) needs a random bin from the normalized power law.
