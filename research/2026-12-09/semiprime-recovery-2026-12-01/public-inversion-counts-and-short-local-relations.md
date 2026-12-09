# A public shift measurement with an efficient spectral sampler

Let \(N=pq\) be a product of distinct odd primes. For a public unit \(a\), let \(I_a(d)\) count inversions in the list of least residues \(ax+d\bmod N\), in order \(x=0,\ldots,N-1\). The squared Fourier coefficients of the centered function of \(d\) give a probability law from which one can draw in expected polynomial bit work. On comparable primes there is a stronger option. If its probability of returning a proper factor by gcd is at least \(C\log(2N)/\sqrt N\), polynomial work suffices to recover a factor deterministically from \(a\). Here and below the balanced-input constants are absolute for \(\sqrt N/2\le p,q\).

## Computing the shift and sampling its power

When the shift increases from \(d\) to \(d+1\), the maximum of the list wraps to zero. If its position is \(i=[(-1-d)a^{-1}]_N\), then the increment in inversions is \(2i-(N-1)\). Its partial sums are public Euclidean floor sums. The initial value follows from Salié's reciprocity for ordinary inversion numbers. In particular
\[
 4a I_a(d)\equiv -(a-1-2d)^2\pmod N.
\]
Indeed at \(d=0\) the reciprocity gives \(-(a-1)^2\), and the increment agrees on both sides. For squarefree odd \(N\) the gcd of the count with \(N\) is already \(\gcd(a-1-2d,N)\). [Salié's formula, Theorem 2.3 in Tsukerman](https://www.impan.pl/shop/publication/transaction/download/product/83370#page=2)

At \(k\ne0\bmod N\), Fourier transformation of the increment introduces one geometric denominator from the sawtooth \(i\) and one from differencing in \(d\). More explicitly, \(\sum_{i=0}^{N-1} i z^i=N/(z-1)\) when \(z^N=1,\ z\ne1\). Thus the power is proportional to
\[
 w_m(k)=\csc^2(\pi k/m)\csc^2(\pi a k/m),\qquad
 W_m=\sum_{k=1}^{m-1} w_m(k)
\]
at \(m=N\). The two proper-gcd frequency sets have combined probability \(\delta=(W_p+W_q)/W_N\). These sums are used only in the proof.

To draw at the public modulus, put \(|k|_m=\min([k]_m,[-k]_m)\). Split \(|k|_N,|ak|_N\) into signed dyadic intervals with lower endpoints in magnitude \(J,R\). Give each point in such a cell envelope \(N^4/(16J^2R^2)\). Its mass differs from the desired point weight by at most a constant factor by \(2x\le\sin(\pi x)\le\pi x\) for \(0\le x\le1/2\). The number of points in each cell is computed by a difference of two floor sums on an interval of \(k\), as in the [rectangular posterior](zero-bin-distance-and-rectangular-lag-search.md). Choose a cell proportional to its envelope mass and a uniform point by prefix counts. Accept by its true weight divided by the envelope. There are \(O(\log^2 N)\) cells. Exact rational envelope choices and successively refined sine bounds against fresh random bits give expected polynomial bit work. Equivalently one may round to any specified total variation tolerance at polynomial cost in its bit length.

## What an informative slope guarantees

Define \(m_a(s)=\min_{0<j<s}|j|_s\,|aj|_s\) for \(s=p,q,N\). There are absolute constants such that
\[
 \frac{s^4}{\pi^4 m_a(s)^2}\le W_s\le
 C_1\frac{s^4\log(2m_a(s))}{m_a(s)^2}.
\]
The lower bound takes the minimizing term. For the upper bound use the signed dyadic cells above with \(s\) in place of \(N\). For two distinct points in one cell the residues of their differences still lie on the same modular line. Their second coordinates differ by at most \(R\), forcing a spacing of at least \(m_a(s)/R\) in the first coordinate. There are at most \(1+JR/m_a(s)\) points. A populated cell has \(JR\ge m_a(s)/4\). Consequently a cell contributes \(O(s^4/(m_a(s)JR))\). Summing over \(JR=2^t\ge m_a(s)/4\) uses at most \(4(t+1)\) signed cells per \(t\), proving the bound.

Choose a prime \(\ell\mid N\) with \(W_\ell/W_N\ge\delta/2\). The term \(k=1\) shows \(W_N\gg N^2\). Hence on balanced inputs a minimizing local pair \((j,r)\), with \(r\equiv aj\bmod\ell\), obeys
\[
 |jr|\le C_2\sqrt{\log(2N)/\delta}.
\]
If the same congruence held modulo \(N\), the minimizing pair would give \(m_a(N)\le m_a(\ell)\). The two-sided bound would then yield \(W_\ell/W_N=O((\ell/N)^4\log N)=O(\log N/N^2)\). Thus at the stated threshold the pair distinguishes the primes. Take \(C\) sufficiently large that \(|jr|\le N^{1/4}/64\). Cover this hyperbola by \(O(\log^2 N)\) rectangles with strict integer bounds \(X,Y\) powers of two, \(XY\le N^{1/4}/16\). Nonzero coordinates are smaller than either prime, so dividing out their common content preserves the distinction. Apply the [polynomial-time rectangular lattice search](zero-bin-distance-and-rectangular-lag-search.md) to each box, and verify each returned gcd. This procedure does not estimate \(\delta\), know \(\ell\), or sample the rare frequency. It can run on every slope.

## Unequal prime sizes

There is one polynomial-time search, independent of the prime sizes, which succeeds whenever
\[
  \delta\ge C_3\log(2N)\exp\!\left(-2\,\frac{(\log p_*)^2}{\log N}\right),
  \qquad p_*=\min(p,q).
\]
This sufficient condition can exceed one for small \(p_*\). To prove it, let \(l=\log_N\ell\) for the prime contributing at least \(\delta/2\) and \(b_*=\log_N p_*\). The previous bounds before imposing balance give
\[
 m_a(\ell)\ll N^{2l-1}\sqrt{\log(2N)/\delta}
 \ll C_3^{-1/2} N^{2l-1+b_*^2}
 \le C_3^{-1/2} O(N^{l^2}),
\]
since \(b_*\le1-l\). A global minimizing pair would imply \(\delta/2\ll(\ell/N)^4\log(2N)\le p_*^{-4}\log(2N)\), contradicting the threshold for large enough \(C_3\). Thus the pair is proper. Its content is coprime to \(\ell\) by the centered coordinate bounds and to the other prime since that prime does not divide \(aj-r\).

Try the grid \(\beta=i/n\) for \(0\le i\le n\), \(n=\lceil\log_2N\rceil\). The choice \(i=\lfloor nl\rfloor\) ensures \(\ell\ge N^\beta\) and \(N^{l^2}\le4N^{\beta^2}\). For each choice try every strict dyadic rectangle with \(XY\le N^{\beta^2}/4\), comparing integer powers exactly. Rounding the two coordinate bounds costs a further factor of at most four in area, absorbed by \(C_3\). In the lattice argument, divisibility and vanishing at a *primitive* target use only the one prime lower bound \(\ell\ge N^\beta\). Coordinates of such a target may exceed the other prime. The requirement on both primes in the earlier rectangle statement ensured primitive reduction for arbitrary pairs. Here that reduction has already been justified for the separating minimizer. Every root giving a proper gcd is tested. The total number of lattice calculations is polynomial in \(\log N\).

## Paying for slopes from a public distribution

Take \(a\) uniform among units. Conditioning on a global minimum \(m_a(N)>Y=\lfloor N/\lceil\log_2 N\rceil^2\rfloor\) is affordable and retains small local relations. In fact the probability of failing this test is \(O(1/\log N)\) even conditional on **any nonzero** residue of \(a\bmod p\) on balanced inputs. For sufficiently large \(N\), \(Y<\min(p^2,q^2)\). Divide a putative global pair by its content, which is then a unit. Fix a sign of the numerator and take positive denominators. In a dyadic denominator bin \(V\le v<2V\), primitive directions of product at most \(Y\) lie in a rectangle from the origin of area at most \(2Y\). Consecutive distinct directions on the line modulo \(p\) bound disjoint triangles having area at least \(p/2\). There are at most \(1+4Y/p\) directions per box, each compatible with at most one residue of \(a\bmod q\). Summing the probability over boxes gives \(O((1+Y/p)\log(2Y)/q)\). The global condition can be checked exactly by continued fractions. In detail, for \(Y<N/2\), every global witness gives a reduced approximation to \(a/N\) of error less than \(1/(2v^2)\), after dividing out any common factor in the approximate fraction; its reduced pair has no larger product. Thus testing the ordinary convergents, including \(0/1,1/1\) when appropriate, suffices.

For any \(2\le y\le cN^{1/4}\) with a sufficiently small fixed \(c\), count the positive reduced directions \(u/v\) with \(uv\le y\). They are distinct modulo \(p\) because their nonzero cross determinants have absolute value less than \(y^2<p\). Their number is of order \(y\log(2y)\): it equals \(\sum_{k\le y}2^{\omega(k)}\), or equivalently the count of all divisor pairs with common content removed by Möbius inversion. The unrestricted count is \(y\log y+O(y)\) by the harmonic sum; inversion gives \(y\log y/\zeta(2)+O(y)\). A fresh \(a\) attains this positive local event with probability of order \(y\log(2y)/p\). The conditional bound in the previous paragraph retains a \(1-O(1/\log N)\) fraction, and the matching direction cannot be global on the retained event. There \(W_p/W_N\gg1/(y^2(\log N)^5)\), by the two-sided estimate. As an upper comparison, before any conditioning the *average* \(\delta\) is \(O(1/\sqrt N)\): \(W_N\gg N^2\) while \(\mathbb E W_p=O(p^3)\), since a fixed nonzero \(j\) has uniform nonzero \(aj\bmod p\) and \(\sum_j\csc^2(\pi j/p)=O(p^2)\). The same applies at \(q\).

The same order of incidence holds for the [available subgroup slope](a-labelled-sample-for-one-mixed-root.md), uniform among squares at \(p\) and independently among all units at \(q\). A uniform positive proportion of the integers up to \(x\) are quadratic residues modulo \(p\) for sufficiently large \(x<p\). This is the uniform initial-interval conclusion of Granville and Soundararajan. Sum first over square-residue numerators \(u\le\sqrt y\) and then square-residue denominators \(v\le y/u\). Partial summation gives \(\sum 1/u\gg\log(2y)\) on those numerators. Thus there are \(\gg y\log(2y)\) pairs, and their ratios are squares. Pairs with content exceeding a constant \(G\) number \(O(y\log(2y)/G)\) by summing the unrestricted divisor-pair count at \(y/g^2\) over \(g>G\). Among the remainder each reduced direction occurs at most \(G\) times. Taking \(G\) large and fixed therefore gives \(\gg y\log(2y)\) distinct positive primitive directions in the square class; the unconditional divisor-pair count is a matching upper bound. The large-global-minimum test retains the same fraction because its bound was conditional on each local slope. [Granville and Soundararajan, Section 2, uniform residue proportion](https://dms.umontreal.ca/~andrew/PDF/burgess.pdf#page=4)

At \(y\asymp N^{1/4}\) within the rectangle bound this gives a verified factor on at least an order \(N^{-1/4}\log N\) fraction of fresh slopes under either law. Conversely, the entire positive or signed product box \(0<|jr|\le y\) has proper-hit probability \(O(y\log(2y)(1/p+1/q))\) by the divisor-pair count and the local point-mass bounds; the tested coordinates are smaller than both primes. Thus the order of the positive success estimate is sharp for this box and these laws. A source giving such distinguishing relations with inverse-quarter probability on all inputs remains missing.

The [standalone sampler](inversion-frequency-sampler.py) uses integer floor sums, exact envelope weights and python-flint interval arithmetic for the final acceptance test. Its arguments are the modulus, unit slope and number of draws. At \(N=1022117,\ a=96865\), a reproducible run of 1,024 draws gave three outputs of gcd 1,013. Direct summation of all weights gave total factor probability \(0.00344070\). This slope was deliberately chosen congruent to one modulo 1,009 to exercise the signal.

As finite checks, direct inversion counts verified the shift congruence and their centered numerical Fourier transforms verified the power profile to absolute error below \(10^{-12}\) at every unit slope for \(N=15,21,35,55,77\). The public cell counter matched exhaustive enumeration on 16,096 small cells. At a 40-bit modulus, its 6,084 cells partitioned all nonzero indices, and 200 prefix-rank selections returned indices in the specified cells. Two exact integer-lattice runs followed by rational linear-factor extraction recovered \((r,j)=(2,3)\) at modulus \(1000003\cdot1000033\) and \((r,j)=(3,107)\) at modulus \(101\cdot1000003\). In the latter the denominator exceeds the smaller prime. These two runs check the search on supplied test slopes.
