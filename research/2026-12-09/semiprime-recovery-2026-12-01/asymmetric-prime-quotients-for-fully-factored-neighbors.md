# Asymmetric prime quotients for fully factored neighbors

Fix a sufficiently large integer \(N\). Put \(Y=\lfloor N^{64/127}\rfloor\) and \(S=N/Y\). Draw a uniformly distributed integer \(d\) with its factorization in \([S/2,S]\), set \(\ell=\operatorname{round}(N/d)\), and keep the record if \(\ell\) is prime in \([5Y/4,3Y/2]\) and \(d\ell\ne N\). Use any fixed rule for rounding ties. The acceptance probability is \(\asymp1/\log N\). Each accepted record gives the complete factorization of \(N-k=d\ell\) and satisfies
\[
                 0<|k|\le d/2\le S/2=O(N^{63/127}).
\]
Both signs occur on \(\gg S/\log N\) distinct proposals. Exact sampling, including rejected proposals, takes expected polynomial bit work in \(\log N\). The same centered construction works with \(Y=\lfloor N^{32/63}\rfloor\) and offset \(O(N^{31/63})\). A classical one-sided prime-reciprocal theorem gives the shorter offset \(O(N^{17/37})\) with a ceiling rule described below.

## Reciprocal discrepancy at the asymmetric scale

Write \(\eta=N/Y^2=S/Y\), and suppose \(Y^{-1/32}\le\eta\le1\). For a prime \(\ell\) uniform in \([5Y/4,3Y/2]\), the fractional part \(\{N/\ell\}\) has interval discrepancy \(o(Y^{-1/32})\), uniformly throughout this range. Here the cutoff retains the small fixed power \(1/32\) of the balanced calculation, with a logarithmic margin for the endpoint. [Balanced reciprocal discrepancy](prime-reciprocal-discrepancy-for-nearby-factored-products.md)

Use \(e(t)=\exp(2\pi it)\) and frequencies \(1\le j\le J=\lfloor Y^{1/32}(\log Y)^2\rfloor\). For any interval \(I\subset[5Y/4,3Y/2]\), we bound \(\sum_{r\in I}\Lambda(r)e(jN/r)\) by \(O(Y^{15/16}(\log Y)^C)\), with an absolute \(C\). With the arithmetic functions truncated at \(U=V=\lfloor Y^{1/6}\rfloor\), Vaughan's identity is
\[
 \Lambda=\Lambda_{\le V}+\mu_{\le U}*\log
  -(\mu_{\le U}*\Lambda_{\le V})*\mathbf1
  +\mu_{>U}*(\Lambda_{>V}*\mathbf1).
\]
It follows from \(\log=\Lambda*\mathbf1\) and \(\mu*\mathbf1=\mathbf1_{r=1}\). The first term vanishes on \(I\). For the next two terms fix \(m\le UV\), with coefficient at most \(1+\log Y\) in absolute value. On the interval \(n\in I/m\), the second derivative of \(jN/(mn)\) in \(n\) has magnitude comparable to \(j\eta m^2/Y\). The second derivative test bounds every partial sum by
\[
 O\!\left(\sqrt{j\eta Y}+\frac{\sqrt{Y/(j\eta)}}{m}+1\right).
\]
Partial summation takes care of the possible \(\log n\) weight. Summing over \(m\) gives \(O(Y^{5/6+1/64}(\log Y)^C)\), using \(j\eta\le J\) and \(j\eta\ge Y^{-1/32}\). [Second derivative estimate, Theorem 2.2](https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf#page=8)

The last term has dyadic sums with \(ML\asymp Y\). Exchange the variables so \(M\gg\sqrt Y\) and \(L\gg Y^{1/6}\). Both sets of coefficients are \(O(\log Y)\). Apply Cauchy–Schwarz to the outer \(m\)-coefficients and difference the inner \(n\)-sum over \(1\le t<D=\lfloor Y^{1/8}\rfloor\), as a vector indexed by \(m\). For fixed \(n,t\), the constraints \(mn,m(n+t)\in I\) intersect the dyadic \(m\)-range in one interval. The difference phase \(jN((n+t)^{-1}-n^{-1})/m\) has second derivative of magnitude comparable to \(j\eta t/M\). Its sum in \(m\) is therefore
\[
 O\!\left(\sqrt{j\eta tM}+\sqrt{M/(j\eta t)}+1\right).
\]
Explicitly, the squared norm of the inner vector sum is at most \(O(L/D)\) times its diagonal sum of squared norms plus the sum of the absolute shifted inner products, with the same \(O(L/D)\) factor. This follows by averaging \(D\) consecutive translates and applying Cauchy–Schwarz. Summing the displayed estimate over \(n,t\) and charging the outer coefficient norm \(O(M(\log Y)^2)\) bounds the squared dyadic sum divided by \(Y^2\) by
\[
 O\!\left((\log Y)^C
    \left[D^{-1}+\sqrt{j\eta D/M}+(j\eta M)^{-1/2}+M^{-1}\right]\right)
       \ll Y^{-1/8}(\log Y)^C .
\]
Indeed the second term in brackets is \(O(Y^{-11/64}\log Y)\) and the third is \(O(Y^{-15/64})\). There are \(O((\log Y)^2)\) dyadic pairs.

Removing prime powers costs \(O(\sqrt Y(\log Y)^2)\). Partial summation with \(1/\log r\) over prefixes and the prime number theorem on the fixed-ratio band give \(|\mathbb E_\ell e(jN/\ell)|\ll Y^{-1/16}(\log Y)^C\). Erdős–Turán thus bounds discrepancy by \(O(1/J+Y^{-1/16}(\log Y)^{C+1})=o(Y^{-1/32})\). [Erdős–Turán inequality](https://matwbn.icm.edu.pl/ksiazki/aa/aa74/aa7415.pdf#page=1)

## Returning a fully factored product

Take primes whose signed distance from \(N/\ell\) to its nearest integer lies in \([\eta/20,\eta/10]\) or in \([-\eta/10,-\eta/20]\), using the sign of \(N/\ell-\operatorname{round}(N/\ell)\). Each arc contains \(\gg \eta Y/\log Y=S/\log Y\) primes by the discrepancy estimate. For any such prime, \(d=\operatorname{round}(N/\ell)\) lies between \(2S/3-1/2\) and \(4S/5+1/2\), within the proposal range for large \(S\). Also
\[
   |N/d-\ell|\le\frac{\ell\eta}{10d}<\frac12 .
\]
The same \(d\) therefore cannot arise from two of these primes. Both signs give nonzero offsets. Conversely, every accepted proposal has \(|N/\ell-d|\le d/(2\ell)\le 2\eta/5<1/2\), so its prime determines \(d\). The union of the two near-integer arcs of total length \(4\eta/5\) contains \(O(S/\log Y)\) primes. This proves the two-sided acceptance estimate by counting the \(\asymp S\) proposed integers. Uniform factored integers on the prescribed interval are obtained by sampling up to \(\lfloor S\rfloor\) and rejecting smaller values. Primality, nearest rounding, and the remaining tests take polynomial bit time. Fixed rational powers used for the integer scales are computable by integer roots. [Kalai's uniform factored integer generator](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

For \(Y=\lfloor N^{64/127}\rfloor\) we have \(\eta\sim Y^{-1/64}\). At \(Y=\lfloor N^{32/63}\rfloor\) one has \(\eta\ge Y^{-1/32}\) and \(S\asymp N^{31/63}\). This endpoint results from the stated discrepancy range. Its proof makes no optimality claim about the exponent.

## A shorter window from a classical prime-reciprocal estimate

A theorem of Baker and Harman supplies the following one-sided count, stated explicitly as Lemma 3.1 by Bordellès, Luca, Moree and Shparlinski. Whenever \(v^{37/20}\le w\le v^2\) with \(v\) sufficiently large, there are \(\gg w/(v\log w)\) primes \(2v<\ell<3v\) such that \(0<\lceil w/\ell\rceil-w/\ell\le w/(16v^2)\). [Baker and Harman, Proposition 2](https://doi.org/10.1216/rmjm/1181072023) · [Explicit prime count, Lemma 3.1](https://archive.mpim-bonn.mpg.de/id/eprint/1213/1/preprint_2017_45.pdf#page=15)

For a product above \(N\), use \(v=\lfloor N^{20/37}\rfloor,\ w=N,\ R=N/v\). Each counted prime gives \(d=\lceil N/\ell\rceil\in[R/3,R/2+1]\) and
\[
    0<d\ell-N<3R/16,\qquad 0<\ell-N/d<9/16.
\]
In particular \(\ell=\lceil N/d\rceil\). Sampling factored \(d\) uniformly in this interval and testing the ceiling, prime band and offset therefore returns a fully factored product in \((N,N+3R/16]\) in \(O(\log N)\) expected proposals.

The same exponent is available with the nearest quotient of the original \(N\). Set \(v=\lfloor(N/2)^{20/37}\rfloor,\ R=N/v,\ \Delta=\lfloor R/8\rfloor\) and invoke the count at \(w=N-\Delta\). These parameters satisfy \(v^{37/20}\le w\le v^2\). For each counted prime set \(d=\lceil w/\ell\rceil\). Then
\[
   \frac{w}{3v}\le d\le\frac{w}{2v}+1,\qquad
   0<d\ell-w<3R/16,\qquad
   -R/16-1<N-d\ell\le R/8 .
\]
Since \(d\ge (1-o(1))R/3\), this offset is strictly smaller than \(d/2\) in absolute value, so \(\ell=\operatorname{round}(N/d)\). At most one counted prime can divide \(N\) for large \(N\), as \(2v>\sqrt N\). Thus \(\gg R/\log N\) distinct \(d\)'s pass after removing zero offsets. Propose a uniform factored integer in \([R/4,2R/3]\) and test the nearest quotient, the indicated prime band, and \(0<|N-d\ell|\le R/8+1\). The expected number of proposals is \(O(\log N)\), giving offset \(O(N^{17/37})\). This statement uses a wider relative prime band than the elementary sampler and gives a count for the two signs combined. For related counts of prime floor quotients, Li's Theorem 1.1 gives an asymptotic over \(d\le N^\theta\) for each fixed \(435/923<\theta<1\). [Li, *On some problems of primes with the floor function*](https://arxiv.org/abs/2308.16301)

## Consequence for the angular scale

The factored neighbor and its nonzero offset are available. The spatial scale matters when interpreting its angular mode. At \(H=Y\) in the elementary sampler, the prime row \(\ell\) has a coefficient of constant magnitude because \(\ell/Y\in[5/4,3/2]\), \(\ell\mid N-k\), and \(|k|/\ell\le 2\eta/5\). At \(H_0=\lceil\sqrt N\rceil\), however, every divisor of \(d\ell\) either divides \(d\le S\) or is at least \(\ell\). In the angular-mode formula the row at \(h\) has magnitude at most \(W(h/H_0)(h,d\ell)/H_0\), since the sinc has magnitude at most one and Ramanujan's sum is bounded by the gcd. For \(h<\ell\) this is \(O(S/H_0)\). For \(h\ge\ell\) it is \(O(e^{-cY/H_0})\) by the exponential weight. In particular the smaller offset does not preserve a constant spatial coefficient at the balanced scale. The same divisor-gap observation applies to the classical sampler with \(S,Y\) replaced by constant multiples of \(R,v\). [Factored-neighbor angular mode](nearby-factored-products-for-the-primitive-angular-spectrum.md)
