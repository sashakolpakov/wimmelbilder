# Simultaneous averages of a fixed number of low binomial carries

Fix an integer \(d\ge1\) and rational \(R>1\). Let \(n=pq\) with distinct odd primes \(p<q\le Rp\), given without their factors. There is a deterministic algorithm, polynomial in \(\log n\) and \(1/\epsilon\) for fixed \(d,R\), which either finds a proper factor or certifies the following statement for all intervals at once. In every interval of \(H\ge H_0=n^{d/2+1/4}\) nonnegative integers on which \(2x<p^{d+1}\), the fraction with \(n\mid\binom{2x}{x}\) is within \(\epsilon\) of \((1-2^{-d})^2\). The same estimate holds on a wrapped interval comprising at most two such pieces of total length \(H\). A sufficient public site bound on a prefix of length \(W\) is \(2W\le(n/R)^{(d+1)/2}\). For instance the returned density at \(d=2\) is \(9/16\). [Two lowest carries and the elementary multiplier test](coarse-window-averages-of-two-low-binomial-carries.md)

Put \(J(t)=[\{t\}\ge1/2]\). On the specified sites the bit is exactly
\[
 \left(1-\prod_{i=1}^d(1-J(x/p^i))\right)
 \left(1-\prod_{i=1}^d(1-J(x/q^i))\right)
\]
by the factorial valuation formula. Consider integers \(|a_i|,|b_i|<F\) and the frequency \(\xi=\sum_{i=1}^d(a_i/p^i+b_i/q^i)\). Here \(F\ge2,K\ge1\) are accuracy parameters chosen below. We may assume \(\sqrt{n/R}>100dR^d F\) and \(K n^{-1/4}<1/(10R^d)\); otherwise \(\sqrt n\) is polynomial in \(F,K\), so trial division suffices. In particular \(|\xi|<1/2\).

Suppose \(|\xi|\le K/H_0\) for a nonzero coefficient vector. Let \(j\) be its first active level and put \(a=a_j,\ b=b_j\). Bounding the later geometric terms gives
\[
              |a+b(p/q)^j|\le K p^j/H_0+4F/p<1/(2R^d).
\]
Since \(p/q\ge1/R\), both \(a,b\) must be nonzero with opposite signs. For \(\theta=|a/b|\), both \(\theta\) and \((p/q)^j\) lie in \([1/(2R^d),2]\). The derivative of the positive \(2j\)-th root is bounded there. As \(p/q=p^2/n\),
\[
 |p-\sqrt n\,\theta^{1/(2j)}|\le C_{d,R}(F+K n^{1/4}).
\]
Indeed \(\sqrt n=O_R(p)\) and \(p^{j+1}/H_0\le n^{1/4}\). Applying the reciprocal root on the same compact interval gives the same bound for \(q\) about \(\sqrt n\,\theta^{-1/(2j)}\).

Enumerate only \(j\le d\) and the two nonzero integers \(|a|,|b|<F\) that determine the positive ratio. Compute the indicated center for \(q\) within one by integer root bounds. Test its full radius \(C_{d,R}(F+K n^{1/4})+2\) in \(O_{d,R}(1+F+K)\) intervals of width \(\lfloor n^{1/4}/32\rfloor\), using the univariate divisor test. The lattice dimension is \(2(\lceil\log_2(n+1)\rceil+2)\), and the tested width is at most \(\sqrt q/16\); bounded small \(n\) uses trial division. For a tested center this lattice lists the offset of the larger divisor whenever that divisor lies in the interval. Verify all candidates. After a negative result, every nontrivial \(\xi\) has \(\|\xi\|>K/H_0\), where \(\|\cdot\|\) denotes distance to the nearest integer. [Uniform approximate-divisor completion](semiprime-factorization-from-constant-accuracy-long-window-densities.md)

For \(0<\epsilon\le1\), smooth each half-circle indicator by convolution with the normalized Fejér kernel of order \(F\). The resulting function \(J_F\) takes values in \([0,1]\), has constant coefficient \(1/2\), frequencies of magnitude less than \(F\), and coefficient \(\ell^1\)-norm at most \(2(1+\log F)\). On a complete grid of order \(r^i\), the mean absolute smoothing error is at most \((2+\log F)/F+4/r^i\). These bounds follow by integrating the two arcs crossing the endpoints after translation, as in the two-carry proof. On an ordinary interval of length \(h\), every residue occurs at most \(h/r^i+1\) times, so the corresponding error sum is bounded by \(h+r^i\) times this complete-grid bound.

Changing each factor one at a time costs at most the sum of its absolute errors, since the intermediate products and \(1-\prod(1-J)\) belong to \([0,1]\). Summing over both pieces and at most \(2d\) grids, with \(r^i\le R^{d/2} n^{d/2}\le R^{d/2}H\), bounds the *normalized* smoothing cost by \(O_{d,R}((1+\log F)/F+1/p)\). The smoothed polynomial on \(2d\) independent circles has constant term \((1-2^{-d})^2\), because every coordinate appears only once. Its coefficient norm is \(O_d((1+\log F)^{2d})\). On our actual grid each term with a nonzero index vector has a geometric-progression sum of magnitude at most \(1/(2\|\xi\|)\le H_0/(2K)\) per ordinary piece. Thus its total normalized nonconstant contribution is at most \(O_d((1+\log F)^{2d}/K)\). No independence of the actual residue coordinates is assumed.

Take \(F=\lceil(C_{d,R}/\epsilon)^2\rceil\) and \(K=\lceil C_{d,R}(1+\lceil\log_2 F\rceil)^{2d}/\epsilon\rceil\), increasing the fixed constants to make the two errors total at most \(\epsilon\). The initial size test also controls \(1/p\). All computation is polynomial in \(\log n,1/\epsilon\) for fixed \(d,R\), including the positive-root approximations, comparisons of rational powers, and trial divisions on discarded small inputs.

An elementary variant uses \(H_0'=n^{(d+1)/2}/A\), with a supplied integer \(A\ge1\). In the same test for \(|\xi|\le K/H_0'\), the center error becomes \(O_{d,R}(F+KA)\). Enumerate the integers there directly and test divisibility. Enforce \(KA/\sqrt n<1/(10R^d)\) by trial division on the smaller inputs; also handle \(n^{1/4}\le A\) directly so that \(H_0'\ge H_0\) in the remaining case. This version takes polynomial work in \(A,1/\epsilon,\log n\) without lattice reduction. Both algorithms certify actual averages below the displayed upper-site cutoff. Crossing it can introduce an additional carry at an unknown prime power; the proof does not approximate that contribution.
