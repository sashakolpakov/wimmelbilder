# Balanced-prime coverage of coarsened quadratic grids

Alexander Kolpakov — Thanksgiving 2026

Let \(X<p<q\le2X\) be distinct primes, \(n=pq\), and let \(w=n\kappa\) with \(\kappa\) odd and coprime to \(n\). A known prime power \(P\mid\kappa\) allows a quadratic mean-square reading at index \(j\) to be computed in \(O((1+(j^2-w)/P)\operatorname{polylog} w)\) bit work in the first-alias range. We ask how often the window \(0\le j^2-w\le PF\) contains a factor pair of \(w\) giving a proper gcd with \(n\). Write \(H=\sqrt F\), and assume \(1\le H\le X/8\). This lies within the first-alias range since \(PF/w\le F/n\). [Co-translated prime-power grids](https://github.com/sashakolpakov/wimmelbilder/blob/2f9dfd1eded7c5b0da07daecc103c97d54f98cbf/research/2026-12-12-124024-826847Z-hourly-31ec42d681d7/co-translated-prime-power-grids-for-a-quadratic-mean-square.md)

For each **fixed** \(\kappa\le X^C\) the proportion of these prime pairs covered is \(O_C(H\log^2 X/X)\). A single fixed pad covers \(\gg H/X\) when \(H\ge C_0\log X\) for a sufficiently large absolute \(C_0\). The upper bound allows a choice of \(P\) after seeing \(n\). A separate statement applies to fully input-dependent coprime padding with small cofactor \(\kappa/P\): every successful input of that kind can be factored by a weighted Fermat search from \(n\) and the written size bounds alone.

## A fixed pad or a preset list

A splitting pair has the form \(pd,qe\), with \(de=\kappa\), in either order. Both operands are odd, so their first integer index is \(j=(pd+qe)/2\). The exact coverage test and its ratio consequence are
\[
 (pd-qe)^2\le4PF,\qquad
 \left|\log(q/p)-\log(d/e)\right|
 \le 2\operatorname{arsinh}\sqrt{F/(nR)}
 \le \frac{2H}{X\sqrt R},\qquad R=\kappa/P.                    \tag{1}
\]
The first equivalence uses \(j^2-w=(pd-qe)^2/4\). The logarithmic bound follows on dividing that identity by \(w\). Thus \(1/2\le d/e\le3\) throughout this range. For a fixed \(d/e\), the possible ordinary ratios \(q/p\) occupy an interval of length \(O(H/(X\sqrt R))\), since the logarithmic width is at most an absolute constant.

If any \(P\mid\kappa\) works, the largest prime-power divisor of \(\kappa\) also works by monotonicity of the first test in (1). Use that largest divisor \(P=r^a\) in the population bound; no algorithm for finding it is required. Now \((R,r)=1\). Each possible \(d\) is \(r^b c\) with \(c\mid R\), and \(d/e=r^{2b-a}c^2/R\). For a specified \(c\), at most one \(b\) gives a ratio in \([1/2,3]\): the multiplicative step \(r^2\ge9\) exceeds the interval ratio six. Thus at most \(\tau(R)\) slopes qualify.

Distinct realized \(q/p\) are reduced fractions and differ by at least \(1/(4X^2)\); each determines the prime pair uniquely. Consequently a slope covers \(O(1+XH/\sqrt R)\) prime pairs. The total is
\[
 O\!\left(\tau(R)+XH\,\frac{\tau(R)}{\sqrt R}\right)=O_C(XH).
 \tag{2}
\]
Indeed \(\tau(R)\le2\sqrt R\), while \(\tau(R)=X^{o(1)}\) uniformly for \(R\le X^C\). The latter follows from the elementary bound \(\tau(v)\ll_\epsilon v^\epsilon\), obtained by bounding each \(e+1\) by \(r^{\epsilon e}\) at large primes and using a constant at each of the finitely many small primes. The prime number theorem gives \(\asymp X^2/\log^2 X\) unordered distinct prime pairs in this band, proving the claimed proportion. No distribution of primes in short intervals is needed.

For a preset list of \(M\) pads multiply the upper bound by \(M\), capping at one. This permits selecting from the list using the full input. If a noncoprime pad immediately gives a proper gcd, those exits add \(O_C(M\log X/X)\) to the fraction: each \(\kappa\le X^C\) contains only \(O_C(1)\) prime divisors in the band. The same estimates apply in expectation to a randomly prepared list independent of the sampled prime pair. A fixed pad per input bit length requires only a constant-size union on this band. In particular, if \(F,M\le\exp(O(Q))\) for \(Q=(\log n)^{1/4}(\log\log n)^{3/4}\), the covered fraction is at most \(\exp(O(Q))/X\).

For a lower bound take \(\kappa=P=9\). The pair \(3p,3q\) satisfies (1) whenever \(q-p\le2H\). Partition \((X,2X]\) into \(B=O(X/H)\) intervals of length at most \(H\). Write \(K\asymp X/\log X\) for the total number of primes and \(K_i\) for the occupancies. The number of pairs in the same interval is at least \((K^2/B-K)/2\) by Cauchy–Schwarz. For \(C_0\log X\le H\le X/8\) one has \(K\ge2B\), giving a proportion \(\gg1/B\gg H/X\). This matches the upper bound up to logarithmic factors in that range.

## Input-dependent pads with small cofactor

Now allow both the carrier prime power \(P=r^a\) and \(\kappa\) to depend arbitrarily on \(n\), subject to \((n,\kappa)=1\) and \(R=\kappa/P\le Y\). Enlarging \(P\) to the full power of \(r\) in \(\kappa\) only enlarges the allowed gap and decreases \(R\). A candidate slope is \(r^s u/v\), where \(uv=R\) and \(s\) is a signed integer. In lowest terms \(a'/b'=d/e\), put \(h=\max(a',b')\). If \(s\ge0\), then \(b'\le v\le R\) and \(a'\le3b'\); if \(s<0\), then \(a'\le u\le R\) and \(b'\le2a'\). Hence
\[
                     h\le 3R\le3Y.                              \tag{3}
\]
For height \(h\) there are at most \(2h\) reduced positive fractions, and (1) gives each an interval of width \(O(H/(X\sqrt h))\) since \(R\ge h/3\). The same spacing argument bounds the number of covered prime pairs, simultaneously over all such input-dependent coprime pads, by
\[
 O\!\left(\sum_{h\le3Y}h(1+XH/\sqrt h)\right)
       =O(Y^2+XH Y^{3/2}).                                      \tag{4}
\]
When \(Y,F\le\exp(O(Q))\), (4) still gives fraction at most \(\exp(O(Q))/X\). This statement concerns coprime pads that produce a splitting operand. An input-dependent choice with a nontrivial gcd can itself encode a factor.

There is a constructive test of this restriction. Write \(d=g a'\), \(e=g b'\) with \((a',b')=1\) and \(g^2a'b'=PR\). The integer \(T=a'p+b'q\) satisfies
\[
 0\le T-2\sqrt{a'b'n}
  =\frac{(a'p-b'q)^2}{T+2\sqrt{a'b'n}}
  \le \frac{F\sqrt{a'b'}}{R\sqrt n}
  \le \frac{3F}{\sqrt n}.                                      \tag{5}
\]
Enumerate all coprime \(a',b'\le3Y\). Starting at \(\lceil\sqrt{4a'b'n}\rceil\), try the next \(\lfloor3F/\sqrt n\rfloor+1\) integer values including the starting point. Each square discriminant \(T^2-4a'b'n\) gives two possible numerators for \(2a'p\); check integer divisibility and verify the factor. All endpoints use integer comparisons. The work is \(O(Y^2(1+F/\sqrt n)\operatorname{polylog}(2nFY))\) for integer bounds \(Y,F\). In particular just one sum per slope suffices when \(3F<\sqrt n\). A miss certifies, on the stated balanced semiprime promise, that the entire permitted coprime-pad family supplies no witness. An incidental verified split is already useful even if its slope did not come from a pad. The square-discriminant operation is the classical weighted Fermat test; (3) and (5) provide its height and excess bounds from the coarsened grid. [Lehman, *Factoring Large Integers*](https://doi.org/10.1090/S0025-5718-1974-0340163-2) · [Earlier coverage theorem for dyadic weighted Fermat levels](https://github.com/sashakolpakov/wimmelbilder/blob/18edd130159f38db9209ae49aec9c2c5f68d192f/research/2026-12-09/prime-pair-coverage-of-weighted-fermat-levels.md)

## Finite checks

An integer-only check uses 36 distinct pads, two prime-size bands and three budgets. It verifies (5) on 1,239 useful allocations and recovers a proper divisor on all 429 covered input–budget cases. A separate independent enumeration at \(F=9\) checks 663,390 allocations on 210 balanced semiprimes. It finds 925 useful allocations and recovers a verified divisor on all 122 distinct covered inputs using a short search around the factor estimate from each small rational slope. The finite checks exercise the reductions; the population bounds are asymptotic counting statements.
