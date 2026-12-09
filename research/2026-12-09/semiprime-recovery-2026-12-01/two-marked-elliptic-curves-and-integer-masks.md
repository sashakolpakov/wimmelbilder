# Two sampled points on one elliptic curve and integer linear measurements

Let \(X\le p<q<2X\) be primes and \(N=pq\). Write
\[
 Q_X=(\log X)^{1/4}(\log\log X)^{3/4},\qquad
 \log T=(c+o(1))Q_X,\qquad u=\log X/\log T,\qquad c>0.
\]
Here \(T\) bounds the **number** of additions, subtractions and group equality tests per trial. The program can use all the bits of \(N\) to choose its integer linear combinations. The probability of a proper factor from the specified source and operations is at most
\[
               \exp[-(1/2-o(1))u\log u].
\]
The upper is uniform in the input pair. It also accounts for branches taken adaptively on earlier group equalities. The acquisition itself uses polynomial bit work and admits two marked points with probability \(1-O(1/p+1/q)\) under exact uniform sampling.

## Sampling the curve and its two points

Choose four independent uniform residues \(x_1,y_1,x_2,y_2\) modulo \(N\). If \(\gcd(x_2-x_1,N)\) is proper, return it. If the gcd is \(N\), discard. Otherwise set
\[
 a=\frac{(y_2^2-x_2^3)-(y_1^2-x_1^3)}{x_2-x_1},\qquad
 b=y_1^2-x_1^3-a x_1\pmod N .
\]
Check \(4a^3+27b^2\) by gcd, returning a proper factor or discarding a globally singular curve. On acceptance both points lie on \(y^2=x^3+ax+b\). A bounded fair-bit version draws four strings of bit length \(\lceil\log_2 N\rceil\) and discards together if any integer exceeds \(N-1\). This multiplies the exact-uniform source mass by a public factor in \([1/16,1]\).

At a prime \(r=p,q\) the construction assigns each ordered affine pair on a nonsingular short Weierstrass model with unequal \(x\)-coordinates raw mass \(r^{-4}\). Fix the model \(E\), put \(G=E(\mathbb F_r)\) and \(m=|G|\). Of the \(m^2\) ordered pairs in \(G^2\), at most \(4m\) involve infinity or have equal finite \(x\)-coordinates. The conditional point law is therefore uniform on a subset of relative size \(1-O(1/r)\). There are \(O(r)\) singular models (at most two \(b\) per \(a\)), each having \(O(r)\) affine points. Hence the probability of singular interpolation or equal input \(x\)'s is \(O(1/r)\). Summing over the two primes proves the admission estimate.

For any set \(D\) of orders in \(I_r=[r+1-2\sqrt r,r+1+2\sqrt r]\), the actual raw law satisfies
\[
 \Pr(\text{good model},m\in D)\ll |D|r^{-1/2}(\log r)(\log\log r)^2. \tag{1}
\]
Each good model contributes \(O(r^2)\) ordered pairs. An isomorphism class has \((r-1)/|\operatorname{Aut}_{\mathbb F_r} E|\) models. Multiply these counts by \(r^{-4}\) and apply the weighted class-count estimate in [Lenstra, Proposition 1.9(a)](https://pages.cs.wisc.edu/~cs812-1/Lenstra1987.pdf#page=10).

There is also a positive comparison with the usual stage-one worker. Each fixed good triple \((a,x_1,y_1)\) has raw mass \(r^{-3}\) in the ordinary source. Here it has mass \(r^{-4}\) times the number of permitted second points, which is \(m-O(1)=r+O(\sqrt r)\). By CRT the two raw laws on triples with good reduction at both primes have ratio \(1+O(p^{-1/2}+q^{-1/2})\) before the bit cap. Original singular reductions have mass \(O(1/X)\). Thus running the ordinary schedule on the first point retains the [balanced-pair average lower bound](ecm-at-quarter-cost-on-balanced-prime-pairs.md) up to an absolute constant. Use two independent two-point draws for the cited two-curve schedule. Taking its smoothness cutoff \(B=\lfloor T/(\log N)^2\rfloor\) allows the \(O(B\log N)\) group operations within the declared budget at large \(N\); it preserves the leading success exponent. In this comparison both sources run at the same cutoff.

## Which integer linear combinations can vanish?

For \((i,j)\ne(0,0)\) let \(g=\gcd(|i|,|j|)\). On independent uniform \(P_1,P_2\in G\), the word \(iP_1+jP_2\) is uniform on \(gG\). Its image is \(gG\) by Bézout, and all fibers have equal cardinality. In particular its zero probability is \(|G[g]|/m\), which is \(1/m\) when \(g=1\). Restricting the pair to the actual allowed subset costs only a factor \(1+O(1/r)\) in an upper bound.

Starting from the two generators, \(T\) additions and subtractions give coordinates of size at most \(2^T\). For a nonzero comparison word the content \(g\) is at most \(2^{T+1}\). Let \(S\) denote the primes dividing \(g\), so \(|S|\le T+1\). Let \(s\) be the largest divisor of \(m\) supported on \(S\). Primary decomposition gives \(|G[g]|\le s\). For \(s<\sqrt r\) the conditional local zero probability is \(O(r^{-1/2})\).

Put \(Y=\exp(\log r/\log u)\). Counting multiples in \(I_r\) by (1), the raw probability that some \(\ell\in S\) larger than \(Y\) divides \(m\) is
\[
  \ll (T+1)(\log r)(\log\log r)^2(Y^{-1}+r^{-1/2}).
\]
This is \(\exp[-\omega(u\log u)]\) since \(\log T/(\log u)^2\to\infty\) and \(\log T=o(u\log u)\). Otherwise, when \(s\ge\sqrt r\), multiply its prime factors until the product first crosses \(\sqrt r/Y\). This gives a divisor \(d\in[\sqrt r/Y,\sqrt r]\) supported on \(S\). The number of multiples of \(d\) in \(I_r\) is \(O(\sqrt r/d)\). By (1) the eligible order mass is at most a polylogarithmic factor times
\[
 \sum_{\substack{d\ge\sqrt r/Y\\\text{prime divisors of }d\text{ in }S}}\frac1d
 \le (\sqrt r/Y)^{-\delta}\prod_{\ell\in S}(1-\ell^{-1+\delta})^{-1}. \tag{2}
\]
Let \(Z=C(T+2)\log(T+2)\) contain the first \(T+1\) primes and take \(\delta=(\log u-\log\log u)/\log Z\). The product is maximized for the first \(|S|\) primes. Its logarithm is \(O(1)+O(Z^\delta\log\log Z)=O(u)\) by the prime harmonic sum, since \(\delta<1/4\) eventually. The exponent from the first factor in (2) is \(-(1/2-o(1))u\log u\), using \(\log Z\sim\log T\) and \(\log(\sqrt r/Y)=(1/2-o(1))\log X\). This bound is uniform even if a different prime support is chosen for each \(N\) and comparison.

## Readout and adaptive branches

Use affine pseudo-addition, negation, and tests of equality or equality up to sign of stored points. The \(y\)-sign gcd is gated by global equality of the two \(x\)-coordinates. A probe can use the same \(x\)-coincidence and \(y\)-sign gcds as addition. A scalar multiplication is charged its actual group additions. Decisions may depend on earlier such comparisons, on \(N\), and on coins independent of the marked pair and curve. The coordinates of the current draw are examined only through these operations. Fresh independent trials may use the full previous history. [Lenstra, §2.2](https://pages.cs.wisc.edu/~cs812-1/Lenstra1987.pdf#page=16)

Fix \(N\) and the independent control coins. Run the formal operations on \(\mathbb Z^2\): a zero vector is infinity, equal finite \(x\)'s mean equal or opposite nonzero vectors, and opposite vectors represent a pair summing to infinity. This fixes one formal path of at most \(T\) operations. At its first discrepancy on either good reduction, a nonzero stored vector, sum, or difference vanishes. For equal formal operands the doubling exception requires that twice their common nonzero vector vanish. Opposite formal operands give global infinity unless there has already been a discrepancy. These cover the proper gcds in the stated affine law. The analysis can charge even a local discrepancy that happens simultaneously at both primes and gives no factor. Thus only \(O(T)\) words on the one formal path are required.

Apply the per-word bound at each prime, then add the acquisition gcd risks. Since \(\log T=o(u\log u)\), the union leaves the displayed exponent unchanged. If all nonzero test words have bounded content, then \(|G[g]|\le g^2\) sharpens the bound to \(O(T(1/p+1/q))\), with constant depending on that bound. Coordinate-dependent arithmetic outside these group comparisons or a different curve distribution requires a separate incidence calculation.

## Direct ordinate comparisons between independent coefficient vectors

One can also allow the program to take \(\gcd(y(V)-y(W),N)\) directly on two affine stored points when their formal coefficient vectors \(v,w\) have nonzero determinant. The same upper bound holds for this additional measurement, even without a preceding \(x\)-coordinate match.

To see this, write \(v=dv_0\) with \(v_0\) primitive and \(d>0\). Extend \(v_0\) to an integral unimodular basis \(v_0,z\), and express \(w=a v_0+bz\). Thus \(|b|=|\det(v,w)|/d\ne0\). In the unrestricted reference law on \(G^2\), the corresponding group elements \(U,Z'\) are independent and uniform. Conditional on \(U\), the second operand is uniform on \(aU+bG\), while the first is the fixed point \(dU\). A prescribed finite ordinate occurs at at most three points because the short Weierstrass equation is cubic in \(x\). Consequently the conditional probability that both operands are finite and have equal ordinates is at most
\[
                         3|G[b]|/m .
\]
For the actual pair apply the same \(1+O(1/r)\) restriction bound to the entire event before conditioning on \(U\). The integer \(b\) has \(O(T)\) bits since it is bounded by a two-by-two determinant of coordinates of magnitude at most \(2^T\). The proof of (2) is unchanged with \(O(T)\) prime factors. Along the formal path take the generic answer to an independent-ordinate collision to be false, and charge the first local exception. For \(|b|=1\) the local chance is \(O(1/r)\) regardless of the lengths of the two coefficient vectors. Collinear ordinate comparisons such as \(y([k]P)=y([l]P)\) for \(k\ne\pm l\) fall outside this calculation.
