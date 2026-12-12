# Small multipliers in a Pell norm equation on native square classes

For odd distinct primes \(p,q\), put \(N=pq\). A canonical native square means the integer \(1\le Z<N\) representing an element of the unit square subgroup modulo \(N\). Its Haar law is uniform on the \(\varphi(N)/4\) possibilities. Suppose one seeks
\[
                         x^2-Zy^2=kN,\qquad y\ne0,\quad (y,N)=1.
\]
A solution yields the native square root \(x/y\bmod N\). If \(Z\) is generated from a private uniform unit and the proposed procedure depends only on \(N,Z\), a returned root splits \(N\) with conditional probability \(1/2\) by comparison with the private root. The following obstruction excludes every small nonzero \(k\) without any size bound on \(x,y\).

## A public ramified signature

Fix a product \(R=r_1\cdots r_m\) of different odd primes, chosen independently of \(N\). Assume \((N,R)=1\). If \(R\mid Z\), reduction of the equation at each \(r_i\nmid k\) forces
\[
              \left(\frac{N}{r_i}\right)=\left(\frac{k}{r_i}\right).
\]
Write \(\mathcal B(R,K)\) for the signature vectors of \(N\) compatible with at least one signed \(0<|k|\le K\) under these necessary conditions. A given \(k\) leaves at most \(2^{\omega((R,k))}\) vectors. The elementary divisor bound \(\sum_{n\le K}2^{\omega(n)}\le\sum_{d\le K}\lfloor K/d\rfloor\le K(1+\log K)\) gives
\[
                     |\mathcal B(R,K)|\le 2K(1+\log K).
\]
Thus a signature outside \(\mathcal B(R,K)\) excludes the entire multiplier range for every \(Z\) divisible by \(R\), even if rational approximation permits very large operands. Membership is a factor-blind finite test of \(O(mK)\) Legendre symbols at the written primes, with polynomial bit overhead. The size of \(\mathcal B\) is an upper bound. No local-to-global sufficiency is being used.

In the special case \(Z=R\), a primitive solution gives an even stronger local test. If \(r\mid k\) then \(r\mid x\), \(r\nmid y\), and division by \(r\) gives
\[
                     (k/r)N\equiv -(R/r)y^2\pmod r.
\]
Consequently \(r\) divides \(k\) exactly once and its previously free sign is determined. The weaker free-sign bound above has the advantage of applying to arbitrary multiples of \(R\).

## Most balanced moduli and an independent square

Let \(p,q\) be independent uniform primes in \([X,2X]\), conditioned to be distinct. Suppose \(R\le X^{1-\delta}\), where \(\delta>0\) is fixed and \(X\) sufficiently large. All its prime divisors are then smaller than the native primes. For each fixed \(p\), Brun–Titchmarsh bounds the conditional probability of any one unit residue \(q\bmod R\) by \(O_\delta(1/\varphi(R))\), using the ordinary prime number theorem in the denominator. Each Legendre signature of \(pq\) has exactly \(\varphi(R)/2^m\) such residues, independently of \(p\). Thus the proportion of native pairs for which the small-multiplier obstruction could fail is at most
\[
                        O_\delta\bigl(K\log(2K)/2^m\bigr).
\]
The interval form of the required estimate is Theorem 2 of [Montgomery and Vaughan, *The large sieve*](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2).

For each remaining \(N\), draw a native square independently. The probability that \(R\mid Z\) is
\[
                   \frac1R+O\!\left(\frac{\log(2N)}{\sqrt N}\right).
\]
Indeed put \(T=\lfloor(N-1)/R\rfloor\) and expand the product of \((1_{p\nmid Rt}+(Rt/p))/2\) and its \(q\) counterpart for \(1\le t\le T\), using Legendre symbols. The principal term is \(T\varphi(N)/(4N)+O(1)\) by inclusion–exclusion. The two single-character terms are differences of incomplete prime-character sums after excluding multiples of the other prime. All nonprincipal contributions together are \(O(\sqrt N\log(2N))\), by completing the sums: for a primitive character of modulus \(f=p,q,N\) its additive Fourier coefficients have absolute value at most \(\sqrt f\), and the sum of the unnormalized absolute interval coefficients is \(O(f\log(2f))\). Divide by \(\varphi(N)/4\asymp N\). Among the multiples of squarefree \(R\), at most \(\sqrt N/R\) are ordinary integer squares, since their square roots are multiples of \(R\). Removing these also excludes \(k=0\). Whenever \(R\log(2N)=o(\sqrt N)\), the remaining Haar probability is \((1+o(1))/R\).

For instance fix \(m=\lfloor\sqrt{\log X}\rfloor\), let \(R\) be the product of the first \(m\) odd primes, and put \(K=\lfloor2^{m/2}\rfloor\). The prime number theorem gives \(\log R=O(m\log(2m))\). Apart from a proportion \(O(m2^{-m/2})\) of balanced native pairs, a proportion at least \((1+o(1))/R=\exp[-O(\sqrt{\log N}\log\log N)]\) of independent canonical native squares has no solution for any \(|k|\le K\). This \(K\) eventually exceeds \(\exp(C(\log N)^{1/4}(\log\log N)^{3/4})\) for every fixed \(C\). The guaranteed fraction of squares can tend to zero. In particular the bound supplies an exceptional subpopulation, not an upper bound on typical-input success of a sampler permitted to discard these squares.

## A specified native square with the obstruction

For \(R^3=o(N)\), set \(j=\lfloor\sqrt{N/R}\rfloor+1\) and \(Z=(Rj)^2-RN\) using integer square root. Then \(0<Z\le 2R^{3/2}\sqrt N+R^2<N\) for sufficiently large \(N\). Each \(r\mid R\) has valuation exactly one in \(Z\). For distinct \(p,q\) in the indicated dyadic interval and \(R\ge3\), the bound \(j\le\sqrt{N/R}+1<\sqrt{N/2}\le\min(p,q)\) holds for sufficiently large \(N\). Thus \(Z\) is a native unit square, is not an ordinary square, and has the known root \(Rj\). It even has a planted norm multiplier \(k=R\) with \(y=1\). On every native pair whose signature is outside \(\mathcal B(R,K)\), it has no multiplier in the entire range \(|k|\le K\). The construction reads only \(N\) and \(R\). This named example has its own distribution; the independent Haar estimate above was proved separately.

## Finite checks

The companion standard-library script finds test semiprimes and verifies a ramified-prime witness for every signed multiplier tested. At \(N=5003\cdot5009\), \(R=105\), there were 59,643 native square classes divisible by \(R\) among 6,262,504, including 47 ordinary squares. Every one of the remaining 59,596 classes fails for \(k=0,\pm1\). The second example at \(N=600000001\cdot600000007\) excludes every signed multiplier through 8. The native prime factors are used to validate the examples and count Haar classes; the formula producing the displayed native square uses only \(R,N\). [Script](check_ramified_small_norm_obstructions.py) · [JSON](check_ramified_small_norm_obstructions.json)
