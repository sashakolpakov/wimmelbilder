# Small divisor height in supplied APR subgroups

Two additional decoders use the relation between the subgroup and the known integer \(N\). An interpolation lattice can use exact divisibility by \(N^2\) alongside the residue lists. A signed box of actual divisor ratios supports direct rational reconstruction. Neither sufficient condition follows from the APR level on all residual inputs. [Supplied subgroup interface and seeded list decoder](decoding-supplied-apr-tag-subgroups.md)

Use the same conditional interface. Write \(N=\prod_{i=1}^r p_i^{e_i}\) with \(r\ge2\), put \(A=N^2\), and let \(P\) be the product of the public auxiliary primes, coprime to \(N\). The supplied basis tags generate the actual subgroup \(H=\langle p_1^2,\ldots,p_r^2\rangle\pmod P\). The local logarithm tables and linear algebra already used in the seeded decoder give the cardinality of \(H\), a uniform subgroup sampler, and a public coordinate map to residues modulo \(P\). Here \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). The costs below are conditional on the supplied tags.

## Interpolation with exact divisibility

Let \(M_i\) be pairwise coprime block moduli from the grids, and let \(S_i\) be lists with \(D_i=|S_i|\ge1\). They can arise in a single branch of the seeded decoder. Fix integer bounds \(1\le Y\le X\le A\) and define
\[
 \Lambda=\sum_i\frac{\log M_i}{D_i},\qquad \beta=\frac{\log Y}{\log A}.
\]
There is a deterministic algorithm to list all divisors \(x\mid A\) in \([Y,X]\) with \(x\bmod M_i\in S_i\) for every \(i\) whenever
\[
                 \Lambda+\beta^2\log A\ge\log X+2.                 \tag{1}
\]
Its bit cost is polynomial in the combined list size, \(\log P\), and \(\log A\). For factoring, test each integer root for being a square of a proper divisor of \(N\).

Take the smallest integer \(\nu\ge\max(\max_i D_i,4(\lceil\log_2P\rceil+\lceil\log_2 A\rceil),2)\), let \(t_i=\lfloor\nu/D_i\rfloor\), and set \(s=\lfloor\nu\beta\rfloor\). Compute \(s\) by exact comparisons of powers of \(A\) with \(Y^\nu\). On a degree-less-than-\(\nu\) polynomial \(F(T)=\sum_j a_jT^j\), impose the usual divided-derivative constraints at every listed residue \(a\in S_i\),
\[
 \frac{F^{(j)}(a)}{j!}\equiv0\pmod {M_i^{t_i-j}}
 \quad(0\le j<t_i),
\]
and also require \(A^{s-j}\mid a_j\) for \(0\le j<s\). The latter constraints have index \(A^{s(s+1)/2}\). The former have index at most \(\prod_i M_i^{D_i t_i(t_i+1)/2}\). The total index is bounded by the product, by taking the kernel of the map into the product of all constraint rings.

For a listed candidate \(x\mid A\), the coefficient constraints give \(x^s\mid F(x)\) term by term. Taylor expansion gives \(M_i^{t_i}\mid F(x)\) for every \(i\). Coprimality makes \(F(x)\) a multiple of \(x^s\prod_i M_i^{t_i}\), whose logarithm is at least \(s\log Y+\sum_i t_i\log M_i\).

Scale the coefficient lattice by substituting \(XT\) and apply LLL. The logarithm of its bound on \(|F(x)|\) for \(|x|\le X\) is at most
\[
 \frac{\nu-1}{2}\log X+\frac{s(s+1)}{2\nu}\log A
 +\sum_i\frac{D_i t_i(t_i+1)}{2\nu}\log M_i
 +\frac{\nu-1}{4}\log 2+\tfrac12\log\nu.
\]
The scaled determinant gains a factor \(X^{\nu(\nu-1)/2}\), and evaluation costs at most \(\sqrt\nu\) in Euclidean norm. The floor losses satisfy
\[
 \begin{aligned}
 s\beta-\frac{s(s+1)}{2\nu}
 &=\frac{\nu\beta^2}{2}-\frac{(s-\nu\beta)^2}{2\nu}-\frac{s}{2\nu}
   \ge \frac{\nu\beta^2}{2}-1,\\
 t_i-\frac{D_i t_i(t_i+1)}{2\nu}&\ge\frac{\nu}{2D_i}-1.
 \end{aligned}
\]
Thus (1) gives a gap of at least \(\nu-\log A-\log P\ge3\nu/4\) before the last two norm factors. The gap stays strict if the constant in (1) is relaxed to \(3/2\), since the two factors cost less than \(\nu/2\) in logarithms for \(\nu\ge2\). A conservative enclosure of \(\Lambda+\beta^2\log A-\log X\) to absolute error at most \(1/8\) accepts every input satisfying (1), including equality, by testing its lower endpoint against \(3/2\). The nonzero polynomial supplied by LLL vanishes at all candidates. Integer normal forms and rational polynomial factorization give the lattice basis and list the roots in polynomial time in the stated sizes, including the additional constraints with moduli at most \(A^\nu\). Check each root against the exact interval, divisibility, and list constraints.

Dyadic intervals cover the possible \(x=D^2\) with \(O(\log N)\) runs per seed branch. On a slice with \(X\le2Y\), the required mass is \(\beta(1-\beta)\log A+O(1)\). At the height of a least prime near \(N^{1/r}\), the savings are about \(2\log N/r^2\). Full square lists on singleton grids have only \(\Lambda=O(\log m)\), as in the original decoder. Suppose trial division removes every prime through \(\exp(CQ_N)\). For a proper divisor \(D>1\), both \(D\) and \(N/D\) exceed the cutoff. For \(\beta_x=\log_A(D^2)\), the required mass in (1) is at least \(\beta_x(1-\beta_x)\log A+2\), which is at least \(CQ_N+2\). At APR levels with \(\log m=o(Q_N)\), the divisibility gain alone still leaves full square lists below the sufficient condition.

## A signed box of divisor ratios

Fix an integer \(k\ge1\) and require \(P>2N^{4k}\). This is a stronger public CRT-product premise than \(P>N\). Define the integer box and its residue map by
\[
 \mathcal T=\{t\in\mathbb Z^r:|t_i|\le k e_i\},\qquad
 h(t)=\prod_i p_i^{2t_i}\pmod P.
\]
For every \(t\in\mathcal T\), put \(D_+=\prod_{t_i>0}p_i^{t_i}\) and \(D_-=\prod_{t_i<0}p_i^{-t_i}\). The rational \(a/b=D_+^2/D_-^2\) is reduced, with both \(a,b\le H_0=N^{2k}\), and \(b\) is coprime to \(P\). Two bounded rationals with the same residue have a cross-determinant divisible by \(P\) and of absolute value less than \(2H_0^2\). They must be equal. Unique factorization then shows that \(h(t)\) is injective on \(\mathcal T\).

For any \(h\in H\), use its least positive representative and find the bounded positive rational by continued fractions. A candidate satisfies \(hb-jP=a\) for an integer \(j\). The fraction \(j/b\) is reduced since \(\gcd(a,b)=1\), and
\[
 \left|\frac{h}{P}-\frac{j}{b}\right|=\frac{a}{Pb}<\frac1{2b^2}.
\]
It is a convergent of \(h/P\). Enumerate the convergents and verify the bounds, gcd, and congruence. The bit cost is polynomial in \(\log P\) and \(k\log N\). Test the numerator and denominator for exact square roots. For each root, remove whole factors of \(N\) by exact division and test the gcd of the remainder with \(N\). If both \(D_+\) and \(D_-\) exceed one, each has proper prime support and already gives a proper gcd. If only one exceeds one, its remaining exponent vector after removing whole powers of \(N\) has some coordinate below \(e_i\). It gives a proper gcd unless the remaining integer is one. The excluded vectors in the box are exactly \(t=je\) for \(|j|\le k\), where \(e=(e_1,\ldots,e_r)\) is the multiplicity row represented publicly by \(N^2\).

The box therefore guarantees at least
\[
                 \prod_i(2k e_i+1)-(2k+1)                         \tag{2}
\]
successful subgroup residues. Independent uniform subgroup draws give a verified split in expected \(|H|/(\prod_i(2k e_i+1)-(2k+1))\) trials or fewer. In particular
\[
 \frac{|H|}{(2k+1)^r-(2k+1)}\le\exp(O(Q_N))
\]
is a publicly checkable sufficient condition for the expected quarter cost, given quarter-sized grid data and \(k\log N\). The bound holds with arbitrary correlations of prime logarithms across the grids. With only \(P>N\), a weaker count is \(\lceil\tau(N)/2\rceil-1\), where \(\tau(N)=\prod_i(e_i+1)\). In each divisor pair \(D,N/D\) the smaller divisor has \(D^2\le N<P\), and all these squares are distinct ordinary representatives. Exclude the pair containing one and test the remaining representatives by exact square roots and proper division.

The grid product at a fixed level is limited by \(\log P\le\tau(m)\log(m+1)\). This bound alone gives no guarantee of a reconstructible \(k\) that meets the public cardinality test. Interpolation and rational reconstruction address different conditions on the supplied subgroup. Neither supplies the fixed tags or guarantees a quarter-cost split on all residual integers.
