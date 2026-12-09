# Recovering a factor or an order multiple from an unlocated quotient interval

Suppose some interval gives frequent useful values of a written polynomial in \(a\) and the full integer quotient \(z=\lfloor N/a\rfloor\). The interval can be a very small part of the balanced factor band. We show how to exploit this premise without receiving the interval, its midpoint, or even a sampler for it. The construction finds a finite list of blocks using the public curve \(N/x\), computes polynomial coefficients on certain integer lines, and uses those coefficients to recover a factor or an order multiple. The polynomial coefficients may themselves be constructed from all of \(N\), with their actual acquisition and written sizes charged.

The geometric ingredients are the full-tile zero count for a rounded curve and the exact clipping of integer lines under a hyperbola. The choice of tile dimensions here makes the exceptional blocks few enough to find explicitly. [Farey tiles and polynomial zeros](polynomial-exponents-in-a-product-and-its-rounded-square-root.md#polynomial-zeros-along-a-rounded-curve) · [Exact hyperbola-line clipping](rational-lines-for-the-free-carry-correlation.md#a-constant-number-of-integer-lines-per-block)

## Data and recovery claim

Take distinct odd primes \(p,q\in[R,2R)\), \(N=pq\), for an integer scale \(R\). Only \(N,R\) are supplied. Put \(T=\lfloor\sqrt R\rfloor\). Choose an integer \(H\ge2\) with \(T\ge4H^3\). The input includes a written finite catalog of rational expressions \(E=P(a,z)/D(a,z)\) with integer polynomial numerators and denominators. Each output is used only at defined evaluations where it is an integer. Include every candidate expression before selection. The catalog may include the remainder \(N-az\) through substitution. Discard formally zero numerators from nonzero exponent tests; their defined values have gcd \(N\). Charge the aggregate total degree \(d\), the number of polynomials, and the full written coefficients. Arithmetic circuits can be used when their required bivariate coefficient arrays can be acquired at the quoted cost.

An interval \(I\subseteq[R,2R)\) of \(W\) consecutive integers can be unknown to the algorithm. For the success premise allow any law supported there giving each address probability at most \(\kappa/W\). Either of the following events is useful.

- A defined catalog output gives a **proper direct gcd** \(\gcd(N,E)\).
- For a uniform unit \(g\bmod N\), a defined **nonzero** output has \(g^E=1\bmod p\) or \(g^E=1\bmod q\). Replacing the output by a nonzero product of evaluated nonzero outputs, with additional prime factors at most \(H\), is allowed for this event.

There is an absolute \(C_0\) with the following pair of guarantees. If the direct event has probability greater than

\[
 C_0\kappa d\left(\frac{1+T/W}{H}+\frac{H^3}{W}\right),             \tag{1}
\]

the construction returns a proper factor from a coefficient gcd. If the local identity event has probability greater than (1) plus \(2/H\), it returns a proper factor or constructs a positive integer divisible by \(p-1\) or \(q-1\). The identity bound permits dependence between the tested unit and the address provided their stated marginals hold for the fixed interval. Uniform choices of addresses give \(\kappa=1\). The algorithm uses \(H\) and the catalog; all bounds below apply simultaneously to every \(I\).

## Finding the blocks whose slopes have a small denominator

Partition the integer band into blocks of \(T\) consecutive addresses with a final shorter block. Use the real midpoint \(A\) between the first and last address of each block and set \(K=\lfloor T/H\rfloor\). Mark every block satisfying

\[
     |bN/A^2-u|\le 2/K
\]

for some reduced \(u/b\), \(1\le b<H\). It suffices to enumerate \(0\le u\le5b\). The slopes \(N/A^2\) range between \(1/4\) and \(4\). The absolute derivative of that slope in the band lies between \(1/(4R)\) and \(8/R\). The possible midpoints for a given fraction therefore lie in an interval of length \(O(R/(bK))\). Two binary searches on the ordered midpoint indices find its first and last matching indices by exact rational comparisons. This includes the shortened final block, which adds at most a constant to the count per fraction.

For denominator \(b\) there are \(O(b)\) tested numerators and \(O(b+R/(KT))\) matching block occurrences. Since \(KT\asymp R/H\), the total number of fractions and matching occurrences is \(O(H^2)\). Deduplicate block indices and retain one witnessing fraction per marked block. No pass over the full band is needed. All midpoint and slope comparisons use integers of \(O(\log N)\) bits under the stated bounds.

For an unmarked block, take the two adjacent Farey fractions of order \(K\) surrounding \(N/A^2\), using translated fractions for slopes above one. If one denominator \(b\) were smaller than \(H\), the other would exceed \(K-b\ge K/2\). The slope at the midpoint would then satisfy the marking condition. Thus the two denominators are both at least \(H\). Negating the numerators gives two unimodular directions for the tangent to \(f(x)=N/x\). Their horizontal steps are at most \(K\) and each step's discrepancy in the ordinate relative to the tangent is at most \(1/H\). On the block the Taylor error and floor correction total \(O(1)\), since \(T^2/R\le1\).

Accordingly whole \(H\)-by-\(H\) tiles in these directions that meet the rounded graph have combined area \(O(T+HK)=O(T)\), and that same number of integer points. For any prime \(\ell\ge H\), each polynomial of total degree at most \(e\) that is formally nonzero modulo \(\ell\) has at most \(O(eT/H)\) zeros on this block. A nonzero constant has none. This follows by applying the grid zero bound on complete tiles before clipping. At most \(W/T+3\) blocks meet any \(I\). We use these good blocks only in the proof. [Whole-tile argument](polynomial-exponents-in-a-product-and-its-rounded-square-root.md#polynomial-zeros-along-a-rounded-curve)

## Computing all line restrictions on the marked blocks

On a marked block write \(\psi(x)=u x+bN/x\) for its retained fraction. The linear deviation from \(\psi(A)\) is \(O(T/K)\), and the quadratic deviation is \(O(bT^2/R)\). At an integer address \(a\), replacing \(N/a\) with \(z\) adds an error of at most \(b\) to \(\psi(a)\). Thus all possible integer intercepts \(c=u a+b z\) lie among \(O(1+T/K+bT^2/R+b)=O(H)\) consecutive levels around \(\psi(A)\). Explicit endpoints can be obtained using the radius \(2T/K+4bT^2/R+b+1\) and outward rounding.

At level \(c\), the addresses obey

\[
 ua\equiv c\bmod b,\qquad
 ua^2-ca+bN\ge0,\qquad ua^2-(c+b)a+bN<0.
\]

These are exactly the integrality of \(z=(c-u a)/b\) and the two inequalities \(z\le N/a<z+1\). Two quadratic sign tests clip the block to a bounded number of intervals. Intersect with the single congruence class, using \(\gcd(u,b)=1\), to obtain consecutive progression segments. Real roots need only exact integer comparisons or binary search on monotone branches. In each nonempty segment start at \((a_0,z_0)\) and parametrize by

\[
                a=a_0+bt,\qquad z=z_0-ut,\qquad 0\le t<n_{\rm seg}.
\]

Across all marked blocks there are \(O(H^3)\) segments. They partition the actual rounded graph on those blocks, with the strict upper floor inequality fixing contacts. For every catalog polynomial form its univariate restriction to each segment. A formally zero restriction is stored as zero. Every other restriction has numerical degree at most the original degree. The coefficient bit lengths after the affine substitution are polynomial in the original coefficient bits, the numerical degree and \(\log N\), by expanding the two binomials.

## Contents and recovery

For every nonzero raw polynomial and every nonzero univariate restriction compute the positive gcd of its integer coefficients, its content. Let \(C\) be the product of these contents, or one for an empty collection. For a direct gcd test, divide each content by the largest whole power of \(N\) dividing it and take the gcd of the resulting integer with \(N\). Any proper result is returned. Otherwise each content has equal valuations at \(p\) and \(q\), including positive valuations in a common content. The repeated divisions cost polynomial bit work in the written content length.

For either of the two primes \(v=p,q\), consider a raw or restricted polynomial divided by its own content. This primitive polynomial is formally nonzero modulo \(v\). The unmarked blocks contribute at most \(O(d(W+T)/H)\) addresses in \(I\) where a raw primitive polynomial vanishes modulo \(v\). In a marked segment, if \(n_I\) consecutive parameter values lie in \(I\), a nonzero reduction of degree at most \(e\) can vanish at no more than \(e(n_I/v+1)\) values. The parameter lengths over these segments sum to at most \(W\); there are \(O(H^3)\) segments. For \(v\ge H\), summing degrees gives \(O(d(W/H+H^3))\) exceptional addresses in the marked blocks. These same two bounds apply for any prime \(\ell\ge H\) at which the respective polynomials have nonzero reductions.

Outside the direct-gcd exceptions for both primes, a nonzero numerator or denominator value has the valuations of its content, using the raw polynomial on an unmarked block and its restriction elsewhere. A formally zero numerator on a segment gives no proper gcd and a formally zero denominator there is undefined. Hence a defined nonzero integer quotient has equal valuations at \(p,q\) and gives gcd \(1\) or \(N\). Multiplying the exceptional address count by \(\kappa/W\) proves (1).

For local order hits form

\[
                 M_\star=(C\,H!)^{\operatorname{bitlen}(N)} .
\]

If neither \(p-1\) nor \(q-1\) divides \(M_\star\), then for each \(v=p,q\) there is a prime \(\ell_v>H\) dividing \(v-1\) and missing \(C\). Indeed all powers in \(v-1\) of primes present in \(CH!\) are covered by the displayed exponent. Every raw numerator and every nonzero restricted numerator remains a nonzero formal polynomial modulo the corresponding marker. For a defined nonzero integer output, divisibility by \(\ell_v\) requires divisibility of the numerator. The unmarked and marked counts thus bound this event by (1), with the constant chosen to cover both markers. Numerical zeros do not participate in the nonzero exponent event. On the remaining addresses, a local identity would force the image of the tested unit in the quotient of order \(\ell_v\) to be trivial, an event of probability \(1/\ell_v\). A union bound over both primes proves the claim. Given the promised local multiple, fresh unit sampling and the usual gcd scan return a factor in bounded expected repetitions. [Local-multiple extraction](local-order-multiples-and-polynomial-exponent-coverage.md#converting-a-hit-probability-into-a-divisibility-guarantee)

All acquisition beyond the written catalog costs polynomial bit work in \(H,d,\log N\), catalog size and coefficient lengths, including \(O(H^2)\) range searches, \(O(H^3)\) segments, their polynomial restrictions, and the explicit factorial and product. For example let \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). Suppose a hit rate \(\delta\) is promised on an unknown interval of width at least a known \(W_0\), with \(T/W_0,\kappa,(d+1),1/\delta\) and all catalog costs bounded by \(\exp(O(Q_N))\). Choose \(H\) a sufficiently large constant times \((d+1)\kappa(1+T/W_0)/\delta\), rounded up. Then \(T\ge4H^3\) and \(\kappa dH^3/W_0=o(\delta)\) for sufficiently large \(N\). This gives a quarter-scale conditional recovery theorem. Finite exceptional sizes can be treated directly.

For a concrete marked line take \(u=b=1\) and the exponent \(N+1-a-z\). If the computed segment has \(a+z=p+q\), its restriction is the constant \((p-1)(q-1)\). The content list acquires that integer even though the factor sum was not given. The general theorem requires sufficient success on an interval of the indicated width. No bound here shows that a qualifying interval or a qualifying written exponent exists for every balanced semiprime.
