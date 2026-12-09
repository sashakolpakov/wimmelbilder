# Success probability of bounded stage-one elliptic curve factorization

Fix \(c>0\). Let \(X\) tend to infinity and \(N=pq\) with distinct primes in
\([X,2X]\). Use natural logarithms and set
\[
 Q_X=(\log X)^{1/4}(\log\log X)^{3/4},\qquad
 B=\lfloor\exp(cQ_X)\rfloor,\qquad u=\log X/\log B.
\]
Apply Lenstra's 1987 algorithm (2.4) with \(n=v=N,\ w=B\). Draw a triple
\((a,x,y)\) uniformly modulo \(N\) and use a monotone binary addition
chain for each individual multiplier \(r\le B\). The probability of
returning a factor in one trial satisfies
\[
 \sup_{p,q}\Pr(\text{factor}\mid p,q)\le \exp[-(1/2-o(1))u\log u].
\]
For a uniformly drawn unordered pair of distinct primes in \([X,2X]\),
\[
 \mathbb E_{p,q}\Pr(\text{factor}\mid p,q)\le\exp[-(1-o(1))u\log u].
\]
Both bounds persist for up to \(\exp(O(Q_X))\) fresh trials by a union
bound. They concern this particular affine stage-one algorithm. Each trial
costs \(O(B(\log N)^{O(1)})\) bit operations including the expected cost
of drawing uniform residues. A hard-capped trial can draw three independent
\(\lceil\log_2 N\rceil\)-bit words and abort if any is at least \(N\).
On acceptance the triple is uniform, and the upper bound also applies
when the abort probability is included. To implement the cutoff from the
public input alone, fix a positive rational \(c\) and choose a power
\(B_N=2^j\) by evaluating \(c Q_{\sqrt N}/\log 2\) within one and
rounding the approximation to an integer. This needs only polynomially
many bit operations in \(\log N\). The logarithm of the largest such
cutoff on the dyadic family is
\((1+o(1))\log B\), which gives the same upper exponents by the smoothness
inclusion used below. [Lenstra, *Factoring integers with elliptic curves*,
§§2.2–2.5 and 2.9](https://pages.cs.wisc.edu/~cs812-1/Lenstra1987.pdf#page=16)

## Gcd exits

Locally at \(p>3\) put \(b=y^2-x^3-ax\). The chance of singular reduction
is at most \(6/p\) by the polynomial zero bound applied to the nonzero
polynomial \(4a^3+27(y^2-x^3-ax)^2\) of degree six. Charge this
separately at both primes. The starting point is affine.

The algorithm multiplies by individual \(2\le r\le B\), including all
repetitions prescribed in (2.4). After the completed multipliers have
product \(K\), the two operands in the current addition have formal
coefficients \(iK,jK\) where \(i,j\ge1\) and \(i+j\le r\).
Pseudo-addition agrees with the group law at each good reduction up
to the first proper gcd. Each stored point is affine on both sides or
is the single global point at infinity. An operand at infinity returns
the other operand immediately.

For two finite operands, a proper \(\gcd(x_1-x_2,N)\) implies equal
local \(x\)-coordinates at one prime. Here \(i\ne j\), since equal
coefficients give the same point in both good reductions and therefore
the same stored point. At the prime furnishing the gcd, either
\((i+j)KP=0\) or \((i-j)KP=0\). Both possible nonzero multipliers
have all prime factors at most \(B\). If \(x_1=x_2\) globally, the
remaining proper gcd can only be \(\gcd(y_1+y_2,N)\).
At its prime divisor the points are negatives and \((i+j)KP=0\),
including for a doubling step. Every proper gcd on good reductions thus
implies that \(P\) has \(B\)-smooth order at one of the primes. This
also treats denominator failures before the final multiplication.
[Lenstra, algorithm (2.2)](https://pages.cs.wisc.edu/~cs812-1/Lenstra1987.pdf#page=16)

## Distribution of the sampled point and group

Write \(m=\#E(\mathbb F_p)\) and \(s=s_B(m)\) for its largest smooth
divisor at cutoff \(B\). Each fixed nonsingular model \((a,b)\) gives
exactly \(m-1\) triples, one per affine point. Exactly \(s-1\) of these
points have smooth order by primary decomposition of the finite abelian
group. Their conditional probability is \((s-1)/(m-1)\le s/m\).

For \(D\) contained in the full Hasse interval
\(I_p=[p+1-2\sqrt p,p+1+2\sqrt p]\), the actual triple law satisfies
\[
 \Pr(\Delta\ne0,\ m\in D)\ll |D|p^{-1/2}(\log p)(\log\log p)^2. \tag{1}
\]
Indeed one isomorphism class has \((p-1)/|\operatorname{Aut}_{\mathbb
F_p}E|\) affine models. Multiply Lenstra's weighted class estimate by
\((p-1)\max_{m\in I_p}(m-1)\) and divide by the \(p^3\) triples.
[Lenstra, Proposition (1.9)(a) and the model count in the proof of
(1.16)](https://pages.cs.wisc.edu/~cs812-1/Lenstra1987.pdf#page=9)

## Smooth divisors in Hasse intervals

Let \(\Psi(Y,B)\) count the \(B\)-smooth integers up to \(Y\) and put
\(\sigma=1-(\log u-\log\log u)/\log B\). For large \(X\), \(\sigma>3/4\)
and
\[
 \Psi(Y,B)\le Y^\sigma D_B,\qquad
 D_B=\prod_{\ell\le B,\ \ell\ \mathrm{prime}}(1-\ell^{-\sigma})^{-1},
 \qquad \log D_B=O(u).
\]
The prime-power terms of degree at least two in \(\log D_B\) contribute
\(O(1)\). The prime terms sum to at most
\(B^{1-\sigma}\sum_{\ell\le B}1/\ell
\ll (u/\log u)\log\log B=O(u)\).

If \(s\ge\sqrt p\), multiply its prime factors successively until the
product first exceeds \(\sqrt p/B\). The smooth divisor obtained lies in
\((\sqrt p/B,\sqrt p]\). At most \(1+4B\) multiples of any such divisor
lie in \(I_p\), so the eligible orders with \(s\ge\sqrt p\) number at
most \((1+4B)\Psi(\sqrt p,B)\). Apply (1). For all remaining orders the
conditional point probability is \(s/m\ll p^{-1/2}\).
Since \(\log B=o(u\log u)\) and \(\log p=\log X+O(1)\), this gives the
local bound \(\exp[-(1/2-o(1))u\log u]\) uniformly. At the other prime
use the same bound. Adding the singular-reduction probabilities proves
the first assertion.

For the average put \(Z=\exp(2u\log u)\). If \(m/s>Z\), the
conditional chance of a smooth-order point is at most \(1/Z\).
Otherwise \(m=rs\) with \(r\le Z\) and \(s\) smooth. Across all the
primes under consideration \(m\le 3X\) for large \(X\). The total number
of distinct eligible orders is bounded by
\[
 \sum_{r\le Z}\Psi(3X/r,B)
 \le (3X)^\sigma D_B Z^{1-\sigma}(1+\log Z)
 \le X\exp[-(1-o(1))u\log u].
\]
Here \((1-\sigma)\log Z=o(u\log u)\). Each integer \(m\) occurs in
\(I_p\) for at most \(O(\sqrt X)\) integer centers in this dyadic range.
Summing (1) over the primes cancels that factor against \(p^{-1/2}\).
Divide by the number \(\asymp X/\log X\) of prime centers. The expected
sum over a distinct prime pair equals twice this single-prime average.
Adding \(O(1/X)\) for singular reductions proves the second assertion.

Lenstra's Corollary (2.8) supplies a lower bound directly for the same
worker through smooth integer orders in the central Hasse interval.
This upper estimate requires no lower bound on smooth numbers in
individual short intervals. It does not cover other curve sampling
laws, other scalar addition schemes, further ECM stages or arbitrary
factoring algorithms.
