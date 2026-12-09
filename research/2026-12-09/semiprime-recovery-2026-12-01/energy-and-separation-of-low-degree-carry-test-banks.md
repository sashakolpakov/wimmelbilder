# Energy and exact separation from low-degree carry-test features

This tests a concrete feature class on the actual endpoint-conditioned carry input. It does not bound arbitrary physical-coordinate banks, other factor algorithms, or all representations of multiplication. No arithmetic target instances are run.

Use the words and Boolean tests \(b_1,\ldots,b_m\) from [Mixed-defect certificates, Sections 1 and 4](mixed-defect-certificates-for-endpoint-carry-counts.md). For odd \(N\) of bit length \(L\), split its public bits into \(m=\lceil L/k\rceil\) blocks of lengths at most \(k\). The word contains an odd address \(a\ge3\) and internal carries \(z_1,\ldots,z_{m-1}\), with both endpoint carries fixed at zero. Selectors are summed inside the tests, not extra free coordinates.

For each admitted address the domain contains every legal tape \(0\le z_i<a\). It may also contain illegal carry words. Address restrictions are allowed; removing legal tapes needs a new argument. Consider a scalar reading whose restriction to these legal tapes is a multilinear polynomial
\[
                         g_a(b_1,\ldots,b_m)
\]
of degree at most \(h\). Real or complex coefficients may depend arbitrarily on \(a,N\). Every linear combination of a bank of such features is therefore covered. The reading on illegal tapes may be arbitrary.

## Actual proper moments

For every proper subset \(J\subsetneq[m]\), the source proves
\[
 \sum_{\text{legal tapes at }a}\prod_{j\in J}b_j
                            =a^{m-1-|J|}.                  \tag{1}
\]
Deleting a check leaves a path forest. Its endpoint components are anchored; every other component has \(a\) starting values, since each retained edge is a permutation of legal carries. Thus moments of degree less than \(m\) agree with \(a^{m-1}\) times independent Bernoulli moments of parameter \(p=1/a\). This is not independence of all \(m\) checks. All checks pass on exactly one tape when \(a\mid N\), and on none otherwise.

## Squared-energy bound

If \(2h<m\), multilinear reduction of \(|g_a|^2\) has degree at most \(2h\). Consequently
\[
 \sum_{\text{legal tapes at }a}|g_a(b)|^2
                  =a^{m-1}\mathbb E_p|g_a(B)|^2.            \tag{2}
\]
The degree-at-most-\(h\) product-Bernoulli space has orthonormal basis
\[
 \psi_S(B)=\prod_{j\in S}\frac{B_j-p}{\sqrt{p(1-p)}},
 \qquad |S|\le h.
\]
At the all-pass word, \(|\psi_S(\mathbf1)|^2=(a-1)^{|S|}\). Cauchy--Schwarz therefore gives
\[
 |g_a(\mathbf1)|^2\le K_h(a)\mathbb E_p|g_a(B)|^2,\qquad
 K_h(a)=\sum_{s=0}^h\binom ms(a-1)^s.                        \tag{3}
\]
There is at most one true tape per address. Dividing (3) by the factor in (2) and summing over divisor addresses bounds the true squared-energy fraction by
\[
                         \sup_{a\ge3}K_h(a)/a^{m-1}.         \tag{4}
\]
Zero readings cause no problem. Illegal tapes only add nonnegative squared energy, so no cheap simultaneous legal-carry guard is assumed.

For \(m\ge2\) and \(s\le h\le(m-1)/2\), each term
\((a-1)^s/a^{m-1}\) is nonincreasing on \(a\ge3\): its logarithmic derivative is \(s/(a-1)-(m-1)/a\le0\). Hence
\[
 \sup_{a\ge3}K_h(a)/a^{m-1}
 \le 3^{-(m-1)}\sum_{s\le h}\binom ms2^s
 \le 3\left(\frac{2\sqrt2}{3}\right)^m.                      \tag{5}
\]
The final bound uses \(\sum_{s\le h}\binom ms\le2^m\) and \(2^s\le2^{m/2}\); it may be replaced by its minimum with one. For \(m=1\) only the trivial bound is relevant.

For a vector bank, let \(A\) be its unnormalized full Gram and \(T\) its true-tape Gram. Every scalar direction satisfies the argument, so
\[
 0\preceq T\preceq\epsilon_m A,\qquad
 \epsilon_m=3(2\sqrt2/3)^m.                                 \tag{6}
\]
Normalized leverage sampling likewise has true probability at most \(\epsilon_m\), since \(\operatorname{tr}(A^+T)\le\epsilon_m\operatorname{rank}A\). Rank zero supplies no nonzero reading. This limits an energy criterion, not every use of the input.

## Exact integer or cyclic separation needs nearly full degree

Fix a true address \(a\mid N\), \(a\ge3\). For a specified failure pattern of size \(f\), the source's multiplicity becomes
\[
                   \frac{(a-1)^f+(a-1)(-1)^f}{a}.            \tag{7}
\]
It is one at \(f=0\), zero at \(f=1\), and positive for every \(f\ge2\). Thus every pattern with two or more failures occurs on false legal tapes at this address.

Suppose a polynomial in the check bits, of degree at most \(h\) with coefficients in an additive abelian group, vanishes on every false tape and is nonzero on the true tape. Integers and all cyclic output groups are included. Write failure bits \(u_j=1-b_j\). On the formal cube its support lies in \(\{0,e_1,\ldots,e_m\}\). Let its values there be \(c_0,c_1,\ldots,c_m\), with \(c_0\ne0\). The single-failure points need not be realized tapes.

Boolean inclusion-exclusion gives its multilinear coefficient at \(S\) as
\[
                    (-1)^{|S|}\left(c_0-\sum_{i\in S}c_i\right).
\]
If \(h\le m-2\), the full-set coefficient and every co-singleton coefficient vanish. Subtracting their equations gives every \(c_j=0\), then \(c_0=0\), a contradiction. Therefore
\[
                               h\ge m-1.                    \tag{8}
\]
No division, field assumption, coefficient-height bound or factoring of an output modulus is used. For \(m=1\) this is the trivial \(h\ge0\).

The bound is sharp on this one true-address fiber: \(\prod_{j\ne i}b_j\) has degree \(m-1\) and separates all-pass from every realized false pattern. This does not acquire the address or supply a global separator; nondivisor fibers have different single-failure behavior.

The cyclic argument also applies when an integer-valued bank is initially expressed using real or rational polynomial coefficients. Under the contradictory hypothesis \(h\le m-2\), take an integer linear lift of its proposed cyclic separator. Its formal values at zero and at every failure pattern of weight at least two are integers. In the vanishing full-set ANF coefficient, all other terms are therefore integers, so the sum of its missing singleton values is an integer. Each co-singleton coefficient similarly makes the sum omitting that singleton an integer. Subtraction shows that every missing value is integral. Boolean inclusion-exclusion now gives integral coefficients on the whole formal cube, so reduction modulo the output modulus is legitimate and preserves degree. This argument is needed only below degree \(m-1\).

An escaping true word for the [integer-span receiver](../finding-factor-pairs-by-the-integer-span-of-false-readings.md) supplies an integer or cyclic linear functional of the bank separating false from that word. Thus (8) is necessary for an integer-valued degree-\(h\) check-feature bank, even with arbitrary address-dependent real or rational expressions.

## A bounded set of physical carry observations

The argument extends beyond pure status features. Let \(S\subseteq\{1,\ldots,m-1\}\) be a common fixed set of \(r\) carry-state positions. Permit the coefficients of the degree-\(h\) status polynomial to be arbitrary functions of \(a,N\) and the full values \((z_i)_{i\in S}\). For a bank, \(S\) must contain the union of the positions used by all its feature rows.

The observed states and endpoints partition the checks into \(r+1\) gaps. Let \(\ell\) be the largest gap length, so \(\ell\ge m/(r+1)\). At a true address, fix every carry outside the interior of this gap to its true-tape value. Every coefficient is now constant, and all outside checks equal one. The gap endpoints are legal and consistent with the true composition of its permutations. All its legal internal fillings remain in the domain. Thus (1)--(8) apply with \(m\) replaced by \(\ell\), even though the two gap endpoints need not be zero.

An exact separator nonzero on the true tape must pass this test on every gap. Consequently
\[
        \max(\text{gap lengths})\le h+1,\qquad
                         m\le(r+1)(h+1).                   \tag{9}
\]
If \(2h<\ell\), the true squared-energy fraction is at most
\[
                           3(2\sqrt2/3)^\ell.               \tag{10}
\]
To obtain the global bound, use the restricted gap domain separately at every divisor address. Those domains are disjoint, and their norms only lower-bound the full squared norm. No algorithm is assumed to know the true tape or acquire these restrictions; they are used solely in the bound.

Here \(r\) counts physical state positions, not output bits or feature coordinates. A single parity or other aggregate depending on all intermediate states is not an \(r=1\) observation. Arbitrarily selected or adaptive locations, and additional guards that remove the gap fillings, are outside this statement without a new argument.

## Requested-scale consequence and scope

Let \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). Short-block compilation has width exponential in \(k\); the proposed quarter-scale use has \(k=O(Q_N)\). Since \(Q_N^2=o(L)\),
\[
                    m/Q_N\ge L/O(Q_N^2)\longrightarrow\infty.
\]
Every bank with \(2h<m\) then has true squared-energy fraction \(\exp(-\omega(Q_N))\), too small for the inverse-\(\exp(O(Q_N))\) visibility premise of an affordable energy receiver. The commonly proposed budget \(hk=O(Q_N)\) implies \(2h<m\) eventually, since \(2h/m\le2hk/L\to0\). Exact integer-span separation additionally needs the degree in (8).

For the physical-observation extension, \(r,h,k=O(Q_N)\) gives \(\ell\ge L/O(Q_N^2)\). Since \(Q_N^3=o(L)\), both \(\ell/h\to\infty\) when \(h>0\) and \(\ell/Q_N\to\infty\). Thus (9) rules out exact separation and (10) again gives \(\exp(-\omega(Q_N))\) visibility.

These bounds grant acquisition of the features for free. A cheaper representation of the same degree/observation class does not change them. They do not cover general physical carry-bit features, a domain that removes legal tapes, stronger joint guards, or other extraction methods. An affordable successful feature source for every input remains open.
