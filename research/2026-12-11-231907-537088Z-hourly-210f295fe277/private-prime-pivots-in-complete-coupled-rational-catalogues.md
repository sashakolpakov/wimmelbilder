# Private prime pivots in complete coupled rational catalogues

11 December 2026. The principal collision calculation was supplied by the root research thread and checked here. This theorem concerns a specified random-address source and a complete, deliberately coupled catalogue. It is not a factoring lower bound.

Let \(N=pq\) be an odd squarefree semiprime with \(p,q\asymp\sqrt N\), with fixed balance constants. Put \(L=\log(2N)\), \(Q=L^{1/4}(\log(2L))^{3/4}\), and \(T=\lfloor\sqrt N E\rfloor\), where \(1\le E\le\exp(CQ)\). All asymptotic statements are for sufficiently large \(N\), so \(T<N/2\).

For an address \(U\) with \(U(1-U)\) a unit modulo \(N\), define its **entire positive primitive triangle**
\[
 \mathcal C_U=\{(a,b,c):0<a<b\le T,\quad c=b-a,\quad
                  (a,b)=1,\quad a=Ub\pmod N\}.                \tag{1}
\]
Consider at most \(m\le\exp(CQ)\) successive addresses, each having conditional point probabilities at most \(A/N\), where \(A\le\exp(CQ)\), after the preceding complete catalogues and stopping decisions are revealed. Then, except with probability
\[
                         \exp(-\Omega(\sqrt{L\log L})),       \tag{2}
\]
every coordinate in every catalogue has a prime of odd valuation occurring in no other coordinate in the entire bank. Consequently the joint rational-square kernel of all columns \(a/b,c/b\) is zero modulo two.

For example, an address may be uniform on the set where both \(U\) and \(1-U\) are unit squares. This set has size \(\gg N\): locally its size is \((p-4-\chi_p(-1))/4\), after small primes are removed. Adaptive selection of entries after seeing an address is allowed because (1) includes every entry. Conditioning on a rarer event requires a new bound on \(A\).

## 1. The finite catalogue and readout

The lattice \(a=Ub\pmod N\) has determinant \(N\). Gauss reduction lists all primitive positive pairs in \(a,b\le T\) in \(O((1+T^2/N)\operatorname{poly}(L))\) work, including thin lattices. If a shortest vector has length \(\lambda<N/(\sqrt2T)\), no independent vector lies in the square, and its line contains at most one positive integer-primitive point. Otherwise reduced-basis enumeration costs
\[
       O((1+T/\lambda)(1+T\lambda/N))=O(1+T^2/N).
\]
Intersect with \(a<b\). Factoring all coordinates requires only target-many calls on inputs at most \(N^{1/2}\exp(O(Q))<N^\alpha\), for any fixed \(\alpha>1/2\). The surrounding recursive algorithm must supply these shrinking calls.

Every coordinate of a row is a native unit: a prime dividing \(N,b\) would divide \(a\), contradicting primitivity; and \(c=(1-U)b\pmod N\). Each row also has pairwise coprime coordinates.

The joint parity test is exact. A rational-square word with total incidences \(r,s\) in the two colors gives a known public root of \(U^r(1-U)^s\). When protected independent roots of \(U\) and \(1-U\) are supplied, a nonzero incidence vector modulo two gives a comparison with conditional split probability at least one half. An even vector gives an ordinary involution test. Gaussian elimination prices all words without enumerating subsets. The theorem says the requisite nonzero parity kernel is absent with the stated high probability; availability of the test does not imply useful occurrence probability.

## 2. An odd large prime in each coordinate

Fix \(2E^2\le Y\le\sqrt T\) and \(0<\eta\le1/4\). Integers \(z\le T\) with no odd prime valuation above \(Y\) have Dirichlet series, at \(\sigma=1-\eta\), bounded by
\[
 \prod_{\ell\le Y}(1-\ell^{-\sigma})^{-1}
 \prod_{\ell>Y}(1-\ell^{-2\sigma})^{-1}.
\]
The second product is bounded. The first has logarithm \(O(Y^\eta\log\log(3Y))\): bound its first prime-power term by \(Y^\eta\sum_{\ell\le Y}1/\ell\), and the other terms by an absolute constant. Rankin's inequality gives at most
\[
                T^{1-\eta}\exp(CY^\eta\log\log(3Y))           \tag{3}
\]
such integers. A specified coordinate in any role leaves at most \(T\) rows; a native-unit row determines its address uniquely. The probability of any coordinate in the bank lacking an odd prime above \(Y\) is therefore at most
\[
          CAmE^2T^{-\eta}\exp(CY^\eta\log\log(3Y)).            \tag{4}
\]
This includes the coordinate 1. No lower bound on catalogue size is used.

## 3. Shared primes within a complete catalogue

Two distinct primitive rows \(v=(a,b)\), \(w=(a',b')\) have different rational fractions, so
\[
                  ab'-a'b=kN,\qquad 0<|k|\le E^2.             \tag{5}
\]
Any two different roles among \(a,b,c=b-a\) are a unimodular pair of linear forms. A prime \(\ell>Y\) shared in the same role would divide \(kN\); since it is a native unit it would divide \(k\), which is impossible.

For different roles \(l_1,l_2\), write
\[
 l_1(v)=\ell x,\quad l_2(w)=\ell y,\quad
 l_2(v)=z,\quad l_1(w)=w_0,\qquad X=T/\ell .
\]
Here \(1\le x,y\le X\), all coordinates are native units, and
\[
                       zw_0=\ell^2xy\pm |k|N=:n.             \tag{6}
\]
Valid pairs have \(0<n\le T^2\); negative values are discarded. Zero would force \(\ell^2\mid kN\), impossible since \(\ell>|k|\) and \(\ell\nmid N\). Each positive factorization \(n=zw_0\) determines at most one ordered row pair by unimodularity, so its multiplicity is at most \(\tau(n)\).

For fixed absolute constants \(B,C_0\), every \(1\le n\le2T^2\) satisfies
\[
             \tau(n)\le C_0\sum_{\substack{d\mid n\\d\le T^{1/8}}}
                                      \tau(d)^B.             \tag{7}
\]
Here is a finite proof, for \(T\ge256\). Remove primes above \(T^{1/8}\), with multiplicity; at most 17 occur, and their contribution to \(\tau\) is at most \(2^{17}\). Greedily group all remaining prime factors into products at most \(T^{1/8}\). The product of any two successive groups exceeds this threshold. Since their total product is at most \(2T^2\), there are at most 35 groups. Submultiplicativity gives (7) with \(C_0=2^{17}\), \(B=35\), by taking a group of maximal divisor count. If no group exists, use \(d=1\). Thus the case of exclusively large prime factors is included.

Fix \(y\), a sign, \(k\), and \(\ell\le\sqrt T\). Divisibility by a \(d\) in (7) requires
\[
                         \ell^2yx=\mp kN\pmod d.
\]
For \(g=(\ell^2y,d)\), solvability forces \(g\mid kN\). Native-unit \(y,\ell\) imply \((g,N)=1\), so \(g\mid k\). There are at most \(|k|X/d+1\) solutions \(x\le X\). For a fixed \(K\),
\[
 \sum_{d\le Z}\tau(d)^B/d\ll(\log(2Z))^K,\qquad
 \sum_{d\le Z}\tau(d)^B\ll Z(\log(2Z))^K;
\]
one may use \(\tau(d)^B\le d_{2^B}(d)\) and expand the divisor convolution. Since \(X\ge\sqrt T\), the additive \(T^{1/8}\) term is absorbed. Summing first in \(x\), then in \(y\), yields
\[
 \sum_{\substack{x,y\le X\\(xy,N)=1\\0<n\le T^2}}\tau(n)
                         \ll |k|X^2(\log(2T))^K.             \tag{8}
\]
The native-unit restriction is retained. Dropping other row restrictions only enlarges the count.

Sum (8) over \(Y<\ell\le\sqrt T\), six ordered role choices, both determinant signs, and \(1\le|k|\le E^2\). Since \(\sum_{\ell>Y}\ell^{-2}\ll1/Y\), the address point bound \(A/N\) gives
\[
                             CAE^6(\log(2T))^K/Y.            \tag{9}
\]
For \(\ell>\sqrt T\), the uniform divisor bound \(\tau(n)=T^{o(1)}\) and at most \(X^2\) choices of \(x,y\) give instead
\[
                             AE^4T^{-1/2+o(1)}.             \tag{10}
\]
Here \(X\ge1\) whenever a row exists. These counts cover all valid row pairs over all addresses, without treating entries in one catalogue as independent.

## 4. Shared primes across successive catalogues

For a fixed prime \(\ell\), at most \(O(T^2/\ell)\) rows have a specified coordinate divisible by \(\ell\). This also bounds their number of native-unit addresses. Each earlier catalogue has \(O(E^2)\) rows and hence \(O(E^2L)\) prime divisors across its coordinates.

After revealing earlier catalogues, union over their written primes above \(Y\). The conditional point bound makes the chance that a new catalogue shares one \(O(AmE^4L/Y)\). Summing over the bank gives
\[
                              O(Am^2E^4L/Y).                \tag{11}
\]
Repeated addresses and identical rows are included. This does not cover conditioning a new address on a held numerical denominator without the same point-probability bound.

## 5. Parameters and exact parity consequence

Combining (4), \(m\) times (9)–(10), and (11), the exception probability is
\[
 \begin{split}
 \mathcal E\ll A\big[
 &mE^2T^{-\eta}\exp(CY^\eta\log\log(3Y))\\
 &+mE^6(\log(2T))^K/Y
 +mE^4T^{-1/2+o(1)}
 +m^2E^4L/Y\big].                                         \tag{12}
 \end{split}
\]
Set \(\log Y=\sqrt{L\log L}\) and \(\eta=(\log L)/(4\log Y)\). These obey all ranges for sufficiently large inputs, \(Y^\eta=L^{1/4}\), and the target-sized factors \(A,m,E\) are absorbed. This proves (2). These are proof parameters; the algorithm does not enumerate primes up to \(Y\).

Outside the exception, an odd prime private to \(a\) isolates the column \(a/b\); a prime private to \(c\) isolates \(c/b\). Any rational multiplicative word in all columns which is a square in \(\mathbb Q^*\) therefore has even exponent in every column. Negative integer exponents and arbitrary rational-square multipliers do not change this conclusion. Every protected root incidence is even, and the ordinary rational-square readout supplies no new sign.

The conditional success test remains real. If two distinct rows \(a/b,a'/b'\) have the same rational squareclass, factor their cross-products as
\[
                   ab'=\delta x^2,\qquad ba'=\delta y^2 .
\]
Native-unit \(\delta,x,y\) give \(N\mid(x-y)(x+y)\), while \(0<|x-y|<N\) and \(x+y\le2T<N\). Both gcds are proper factors. Thus the theorem bounds a genuine successful event, rather than making the readout vacuous.

For a concrete example supplied in the discussion, take \(N=703\), \(U=270\), and \(T=112\). The residues \(U\) and \(1-U=434\bmod N\) have roots 458 and 156 respectively. The distinct primitive fractions \(77/81\) and \(11/112\) both represent \(U\), and both have rational squareclass 77. Their cross-products are \(11\cdot28^2\) and \(11\cdot9^2\). The two gcds are
\[
             (28-9,703)=19,\qquad (28+9,703)=37 .
\]
This finite illustration is not rate evidence and uses no private sign for the final readout.

## 6. Prior sources and scope

The earlier “Complete annular catalogues and rational square relations” proof gives the private-prime strategy for Haar ideal classes. Its class-probability hypotheses do not directly apply here. The present proof replaces them by the modular determinant (5), the linear divisor congruence in (8), and the address point bound. The local “Coupled short rational representations and square-root readout” note records the exact conditional readout and prime-only tests; the present theorem also handles the full composite complementary catalogue.

The use of a Dirichlet-series majorant in (3) is the usual Rankin argument. The finite divisor truncation (7) and its congruence application are proved explicitly here; no averaged divisor theorem, unproved prime-pattern conjecture, or independence of catalogue entries is assumed.

The result remains specific to its address law, coordinate range, and rational multiplicative readout. A second independently acquired root, an additive identity, an external class-group principalizer, or a law concentrated on special addresses requires a separate acquisition analysis. No all-input \(L_N[1/4,O(1)]\) factoring algorithm or all-algorithm obstruction is asserted.
