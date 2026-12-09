# A partial root predictor on fresh square labels

Let \(N=pq\) for distinct odd primes, \(\phi=(p-1)(q-1)\), and \(c(b)=\cos(2\pi b/N)\). The public prediction test draws a uniform \(b\bmod N\), gives \(y=b^2\bmod N\) to the predictor and scores squared error against \(c(b)\). Here a nonlinear predictor attains improvement \(\Theta(\log N/\sqrt N)\) over output zero in expected polynomial bit work per example. A fixed multiplicative dictionary admits an upper bound even if all of its products are tested along a continued-fraction scan. The quarter-cost prediction threshold remains open. [Prediction test](hidden-root-moments-and-quadratic-phase-readings.md)

## Acquiring a reading

Take \(X=\lfloor\sqrt N/2\rfloor\). Return zero for a nonunit input. For a unit square draw a uniform unit \(s\), take the least positive representative \(z=s^2y\bmod N\), and scan the regular continued-fraction convergents \(h/k\) of \(z/N\), including \(0/1\). Select the first one with \(k=d^2\), \(zk-Nh=a^2>0\), \(ad\le X\), \((a,d)=1\), and \((ad,N)=1\). On success the verified root is \(r=as^{-1}d^{-1}\bmod N\). Return \(\lambda c(r)\) on success and zero on a miss. Uniform-unit rejection sampling has constant expected attempts. The scan and all integer tests cost polynomially in \(\log N\). Cosines to error \(N^{-2}\) keep the gain below unchanged to first order. In a factoring algorithm, a proper gcd encountered during the calculation can be returned immediately.

This recognizes exactly the squared residues of the positive reduced fractions \(a/d\) satisfying the tests above. Indeed \(h=(zd^2-a^2)/N\) is a nonnegative integer, \((h,d^2)=1\), and
\[
\left|\frac zN-\frac h{d^2}\right|=\frac{a^2}{Nd^2}\le\frac1{4d^4}.
\]
Legendre's convergent criterion applies. Blinding makes \(z\) uniform on the \(\phi/4\) unit squares for every fixed \(y\). Conditional on \(y,z\) and success, the four choices of \(s\) give the four roots \(r\) with equal probability. The earlier short-fraction descent already uses square blinding and the Euclidean algorithm. The present calculation counts verified rational-square hits and their fresh prediction score. [Prior reconstruction audit](alpha-priority-2026-12-02/evidence/5a281f63df17-public-rational-reconstruction-support-descent-audit.md)

## Hit probability and prediction score

The number \(S\) of eligible fractions as rational numbers is
\[
S=X\log X\,(\phi/N)^2\prod_{\ell\nmid N}(1-\ell^{-2})+O(X),
\]
where the product ranges over primes and the error constant is uniform. Count twice the portion \(d\le\sqrt X\) and subtract its overlap of size \(O(X)\). For a unit \(d\), the count of allowed \(a\le X/d\) is \(X\phi(d)\phi/(d^2N)+O(4\tau(d))\) by inclusion-exclusion. To sum the main term use \(\phi(d)/d=\sum_{j\mid d}\mu(j)/j\) and \(\sum_{t\le Z,(t,N)=1}1/t=(\phi/N)\log Z+O(1)\). The latter follows from the four divisors of \(N\), with uniform error since \(\sum_{c\mid N}(\log c)/c=O(1)\).

Two distinct eligible fractions cannot be equal or negatives modulo \(N\), since both cross products are positive, at most \(X^2\), and their sum is less than \(N\). For equal squares their ratio must be one of the two mixed roots \(w\) of unity. Put \(a_1d_2=gc,\ a_2d_1=ge,\ (c,e)=1\). The nonzero integer \(c^2-e^2\) is divisible by \(N\), so \(ce>\sqrt N\), and \(g^2ce\le X^2\) gives \(g\le N^{1/4}\). For the representative \(1\le w<N\), \(j=(we-c)/N\) is nonnegative and \((j,e)=1\). Since \(ce\le N/4\), \(j/e\) is a convergent of \(w/N\). Thus there are \(O(\log N)\) reduced pairs \((c,e)\) for each \(w\). Given \(g,c,e\), there are at most \(\tau(gc)\tau(ge)=N^{o(1)}\) allocations of the two cross products. This bounds all excess collisions by \(N^{1/4+o(1)}\). Neither mixed root is an input to the procedure.

The common hit probability on every unit-square fiber is therefore
\[
\alpha=\frac{6}{\pi^2}\frac{p}{p+1}\frac{q}{q+1}\frac{\log N}{\sqrt N}
       +O(N^{-1/2}).
\]
For a fixed hidden unit tag \(b\), the returned root on a hit is uniform on \(\{b,-b,wb,-wb\}\). For a uniform unit \(b\), the Ramanujan sums at \(2,1+w,1-w\) give
\[
\mathbb E\,c(b)^2=(\phi+1)/(2\phi),\qquad
\mathbb E\,c(b)c(wb)=-(p+q-2)/(2\phi).
\]
Consequently the reduction in **unconditional** mean squared error is
\[
\Delta_\lambda=\frac{\alpha}{2N}
  \big[\lambda(p-2)(q-2)-\lambda^2(\phi+1)\big].
\]
The fixed choice \(\lambda=1/6\) works for all distinct odd primes. Indeed \(\Delta_\lambda/\alpha\) is one half of
\((\lambda-\lambda^2)-(2\lambda-\lambda^2)(1/p+1/q)+(4\lambda-2\lambda^2)/(pq)\). At this \(\lambda\) it increases as either prime increases, giving \(\Delta_{1/6}\ge\alpha/120\) from \((p,q)=(3,5)\). On inputs with both primes growing, \(\lambda=1/2\) gives \(\Delta_{1/2}\sim\alpha/8\). The direct factor test, which supplies its own \(b\) and compares \(r\) to \(b\), succeeds with probability \(\alpha/2\) conditional on drawing a unit. This draws no inference about faster factor algorithms.

## A fixed multiplicative dictionary

Let \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). Suppose an independent dictionary for this fresh \(z\) contains rational labels of total written bit length \(\exp(O(Q_N))\). Its prime support \(S\) has at most that many members. Even granting available modular roots and arbitrary products of these labels, matching a positive unit-denominator remainder \(r=zk-Nh\) through a rational squareclass identity with the dictionary requires the squarefree part of \(rk\) to be supported on \(S\).

For regular convergents \(0<rk\le N\). Each allowed ordered \((r,k)\) fixes \(z\bmod N\). For any \(H\ge1\), \(3/4\le\sigma<1\), the total number of such pairs with \(rk\le H\) is at most
\[
 H^\sigma
 \prod_{\ell\in S}(1-\ell^{-\sigma})^{-2}
 \prod_{\ell\notin S}\frac{1+\ell^{-2\sigma}}{(1-\ell^{-2\sigma})^2}.
\]
This is Rankin's bound for the divisor function, admitting only even exponents outside \(S\). The second product is absolutely bounded. The first is largest for the smallest \(|S|\) primes. Choose \(Y=\exp(CQ_N)\) large enough to cover those primes, put \(u=\log N/\log Y\), and take \(1-\sigma=(\log u-\log\log u)/\log Y\). Then \(\sum_{\ell\le Y}\ell^{-\sigma}\ll Y^{1-\sigma}\log\log Y=O(u)\). With \(H=N\), dividing by the \(\phi/4\) equally likely unit squares gives probability at most \(\exp[-(1-o(1))u\log u]\).

The entire scan of intermediate convergents also has small admission probability. If any partial quotient exceeds \(T\), the preceding convergent has denominator \(k>0\) and \(0<|zk-Nh|k\le N/T\). Split by \(g=(k,N)\), which divides the remainder. Each pair \(k=gk',\ |zk-Nh|=gr'\) has at most \(2g\) possible \(z\bmod N\). The divisor hyperbola bound and \(\sum_{g\mid N}1/g=O(1)\) give probability \(O((1+\log N)/T)\). Otherwise every intermediate satisfies \(|zk-Nh|k\le (T+1)N\). Indeed let \(\xi\) be the current complete quotient with integer part \(a\le T\), and \(\theta\le1\) the ratio of successive previous denominators. At the intermediate with integer parameter \(1\le j\le a\), the normalized product is \((\xi-j)(j+\theta)/(\xi+\theta)\le a+1\). The initial convergent satisfies the bound directly. Using \(H=(T+1)N\) and \(\log T=(u\log u)/2\) gives the all-intermediate probability bound
\[
 \exp[-(1/2-o(1))u\log u],\qquad
 u\log u\asymp(\log N)^{3/4}(\log\log N)^{1/4}.
\]
These are bounds for the stated rational-squareclass match on fresh input, even with an arbitrary decoder choosing among the admitted fractions. A dictionary learned from independent earlier inputs is covered conditionally on that history. Dependence on the fresh masked value, modular identities beyond rational squareclass identities, and separate factor exits need their own analysis.
