# Local multiples from sequential unlocated quotient intervals

Let \(N=pq\) for distinct odd primes in \([R,2R)\), where \(N\) and the integer \(R\) are known. Write \(T=\lfloor\sqrt R\rfloor\) and \(L_N=\operatorname{bitlen}(N)\). There are \(r\ge1\) address draws. At draw \(i\) the observed pair would be \((a_i,z_i)\), with \(z_i=\lfloor N/a_i\rfloor\). Conditional on the preceding address history, \(a_i\) is supported on an interval of \(W_i\ge W_0\) consecutive integers in the band and each address has probability at most \(\kappa/W_i\), with \(\kappa\ge1\). The interval and its law may depend on the history. A mixture of such conditional laws also suffices. The construction uses no addresses, intervals, or samplers.

The input is a finite written catalog of ratios \(P/D\) of integer polynomials in the \(r\) pairs. The coefficients may depend on all of \(N\). Charge the acquisition of their actual values. Include all candidates before selecting an output. Use a ratio only where its denominator is nonzero and its value is an integer. Omit ratios with formally zero denominator. A formally zero numerator has only zero defined values, so its ratio can be omitted from both events below.

* A **direct hit** means that a defined catalog output has proper gcd with \(N\).
* A **local hit** means that \(g^E=1\bmod p\) or \(\bmod q\), where \(g\) is marginally uniform among the units modulo \(N\) and \(E\) is a defined nonzero output. One may also use a nonzero integer product of such outputs and factors whose prime divisors are at most \(H_{\max}\), defined below. Negative exponents use the unit inverse.

The single-draw receiver supplies the geometric calculation used at every stage. The later coefficient families determine the grid sizes at earlier stages. [Single unlocated interval, including the slope test and exact clipping](recovering-local-multiples-from-unlocated-quotient-intervals.md)

## Compiling the coefficient families backwards

Let \(\mathcal F_r\) contain the nonzero numerator and denominator polynomials of the retained outputs. For \(i=r,r-1,\ldots,1\), the family \(\mathcal F_i\) is already written in the first \(i\) pairs. Write \(n_i=|\mathcal F_i|\) and \(d_i=\sum_{F\in\mathcal F_i}\deg F\), using total degree. Choose an integer \(H_i\ge2\) and require \(T\ge4H_i^3\). If the initial catalog is empty, no individual output can give a hit.

On the band use the single-draw construction with \(H_i\). Partition into length-\(T\) blocks, shortening the last, and put \(K_i=\lfloor T/H_i\rfloor\). A block with midpoint \(A\) is marked if \(|bN/A^2-u|\le2/K_i\) for some reduced fraction \(u/b\) with \(1\le b<H_i\). Binary searches over midpoint indices find all \(O(H_i^2)\) candidate-block occurrences. On each marked block one such fraction suffices. Test the \(O(H_i)\) possible levels \(c=u a+bz\) by the congruence \(u a\equiv c\bmod b\) and the floor inequalities \(z\le N/a<z+1\). The result is \(O(H_i^3)\) disjoint progression segments in all. Each has \(a=a_0+bt,\ z=z_0-ut\) with \(t\) a consecutive integer parameter. The unmarked blocks need no enumeration.

For each \(F\in\mathcal F_i\), write it as a polynomial in its last pair with coefficients in the earlier pairs. Include every formally nonzero coefficient polynomial in \(\mathcal F_{i-1}\). Also, for every marked segment substitute the two affine functions of \(t\) for the last pair in \(F\). Include every formally nonzero coefficient of the resulting polynomial in \(t\) in \(\mathcal F_{i-1}\). An identically zero restriction contributes no coefficients. Keep the association of each coefficient tuple with its polynomial and, where applicable, its segment. Duplicate entries may be shared. All substitutions use the actual quotient graph for the known \(N\).

The family \(\mathcal F_0\) consists of nonzero integers. Form \(C=\prod_{c\in\mathcal F_0}|c|\), taking an empty product as one. For each such \(c\), divide \(|c|\) by whole powers of \(N\) until the quotient is no longer divisible by \(N\), then take its gcd with \(N\). Return any proper divisor. Otherwise every leaf has equal valuations at \(p,q\). Define

\[
 H_{\max}=\max_i H_i,\qquad M=(C\cdot(H_{\max}!))^{L_N}.
\]

## Probability guarantees

There is an absolute constant \(C_0\) such that, with

\[
 \mathcal E=C_0\sum_{i=1}^r \kappa d_i
 \left(\frac{1+T/W_0}{H_i}+\frac{H_i^3}{W_0}\right),
\]

a direct-hit probability greater than \(\mathcal E\) guarantees a proper divisor among the leaf gcds. A local-hit probability greater than \(\mathcal E+2/H_{\max}\) guarantees a proper divisor there or that \(M\) is divisible by \(p-1\) or \(q-1\).

Fix a realized prefix before draw \(i\) and a prime \(v\ge H_i\). On unmarked blocks a formally nonzero reduction of degree at most \(e\) in the last pair has \(O(eT/H_i)\) zeros per block by the whole-tile estimate. An interval of width \(W_i\) meets at most \(W_i/T+3\) blocks. On a marked segment, a formally nonzero reduction in \(t\) of degree at most \(e\) has at most \(e(n/v+1)\) zeros on \(n\) consecutive parameter values. Across the segments meeting the interval the parameter lengths sum to at most \(W_i\). A different normalization may be used on every segment. A nonzero constant contributes zero roots. For the whole family, the conditional probability of any such root, counting raw reductions only on unmarked blocks and segment reductions on their corresponding segments, is at most

\[
 O\left(\kappa d_i
 \left(\frac{1+T/W_i}{H_i}+\frac{H_i^3}{W_i}\right)\right).
\]

A formally zero tuple after prefix specialization is skipped when counting failures of a property of **nonzero** values. We apply the estimate to at most two primes at a time. [Whole-tile and progression counts](recovering-local-multiples-from-unlocated-quotient-intervals.md#contents-and-recovery)

**Direct gcds.** Assume the leaf tests returned no divisor. At depth \(i-1\), suppose every nonzero realized value in \(\mathcal F_{i-1}\) has equal \(p,q\) valuations. Evaluate a raw or segment coefficient tuple for \(F\in\mathcal F_i\) at this prefix. If all entries vanish, the polynomial yields zero throughout its indicated domain. Otherwise let \(m\) be the minimum \(p\)-valuation of its nonzero entries. It is also their minimum \(q\)-valuation, and every entry is divisible by \(N^m\). Divide the tuple by \(N^m\). An entry attaining the minimum is now a unit at both primes, so each reduction is a nonzero formal polynomial. Outside its roots at \(p,q\), the original value has valuation exactly \(m\) at both. This normalization is used only in the proof. The stage estimate bounds the chance of losing the equal-valuation property on any nonzero value.

The base case holds for \(\mathcal F_0\). Sum the probabilities of the first failure at each depth using the conditional estimate on each good prefix. Since \(W_i\ge W_0\), the result is bounded by \(\mathcal E\). At a good final prefix a defined nonzero integer quotient has equal valuations at \(p,q\) by subtraction. Its gcd with \(N\) is either one or \(N\), and zero also gives gcd \(N\). This proves the direct guarantee.

**Local order multiples.** Suppose neither predecessor divides \(M\). For each \(v=p,q\), fix a prime \(\ell_v\mid v-1\) absent from \(C\cdot(H_{\max}!)\). Such a prime exists because raising the base of \(M\) to \(L_N\) covers every multiplicity in \(v-1\) of every prime dividing that base. Hence \(\ell_v>H_{\max}\) and every leaf is nonzero modulo \(\ell_v\).

Induct on the property that every nonzero realized family value remains nonzero at both markers. At a good prefix, a specialized raw or segment coefficient tuple is either identically zero or has an entry nonzero at both markers. In the latter case apply the stage estimate to the unscaled tuple. The conditional first-failure argument again gives total failure probability at most \(\mathcal E\). At the final good prefix, no defined nonzero integer output can be divisible by either marker, since divisibility of the integer quotient would imply divisibility of its numerator. The same holds for the allowed products. For a local hit at \(v\), the image of \(g\) in the quotient of \(\mathbb F_v^\times\) of order \(\ell_v\) must then be the identity. This has probability \(1/\ell_v\) under the stated marginal unit law. A union bound adds at most \(2/H_{\max}\), without conditioning the unit law on the addresses. This proves the local guarantee. With a promised qualifying \(M\), fresh independent unit draws and the modular squaring and gcd scan give a verified proper divisor in bounded expected repetitions. [Extraction from a multiple of one predecessor](local-order-multiples-and-polynomial-exponent-coverage.md#converting-a-hit-probability-into-a-divisibility-guarantee)

## Bit work and scope

Let \(D\) be the largest initial total degree (zero for an empty family) and \(J=n_r\). Taking a coefficient or making one of the affine substitutions preserves the upper bound \(D\). A raw pair has at most \((D+1)^2\) coefficient slots; a segment restriction has at most \(D+1\). Thus

\[
 d_i\le Dn_i,\qquad
 n_{i-1}\le n_i\,O\big((D+1)^2+(D+1)H_i^3\big).
\]

Represent the polynomials by explicit coefficient arrays or sparse lists expanded as needed. At most \((D+1)^{2r}\) monomials are needed in one such array. If the largest initial base-two log of \(\max(1,\|F\|_1)\) is \(B\) (zero for an empty family), the log norm after all restrictions and coefficient extractions is \(O(B+rD\log(2N))\). The two affine substitutions have coefficient sums bounded by a fixed power of \(N\). This bounds intermediate binomial expansions by summing absolute coefficients. The bit work is polynomial in the written input length, \(B+rD\log(2N)\), \((D+1)^{2r}\), and the realized parameters \(r,D,\log N,\sum_i(n_i+1)(H_i+1)^3\). This includes full output of \(M\), whose bit length is at most \(O(L_N(1+n_0(B+rD\log(2N))+H_{\max}\log(2H_{\max})))\), as well as all block searches and gcd tests.

Suppose \(0<\delta\le1\) is a promised lower bound for the pertinent hit event. Put \(A=r\kappa(1+T/W_0)/\delta\). Working backwards, take \(H_i=\lceil c A(d_i+1)\rceil\) for a sufficiently large absolute constant \(c\). These choices make the sum of the \(1/H_i\) terms in \(\mathcal E\) and \(2/H_{\max}\) less than \(\delta/2\). The family recurrence gives

\[
 \log(n_{i-1}+1)\le4\log(n_i+1)+O(\log(2+(D+1)A)).
\]

In particular the logarithms of all family sizes and chosen \(H_i\) are \(O(4^r\log(2+(J+1)(D+1)A))\). The coefficient and input lengths above enter separately.

For fixed \(r\), suppose \(T/W_0,\kappa,D+1,\delta^{-1}\), and the acquisition and written sizes, including the initial catalog, are at most \(\exp(O(Q_N))\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). Then \(d_i,n_i,H_i\) and the stated bit work fit that scale. For all sufficiently large \(N\), \(T\ge4H_i^3\) at every stage and \(\sum_i C_0\kappa d_iH_i^3/W_0=o(\delta)\), since \(W_0\ge T\exp(-O(Q_N))\) and \(\log T\) is of order \(\log N\). Finite exceptional sizes can be handled directly. For growing \(r\), the construction applies when its measured price, tile conditions and summed error bound meet the requested budget and hit probability. Existence of a qualifying catalog and hit law for every balanced semiprime remains a separate requirement.
