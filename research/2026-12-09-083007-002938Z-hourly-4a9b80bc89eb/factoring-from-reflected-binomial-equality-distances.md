# Factoring from unlabelled reflected binomial equalities on nonempty suffixes

For odd \(n>2\) write \(C_x=\binom{2x}{x}\), \(B(x)=[n\mid C_x]\). For odd \(d\) from \(1\) to \(n-2\) put \(x_\pm(d)=(n\pm d)/2\) and
\[
             \mathcal E_n=\{d:B(x_-(d))=B(x_+(d))\}.
\]
Both zero and one count as agreements. This set is nonempty exactly for composite \(n\). Given a sampler for a uniform member of \(\mathcal E_n\) in any supplied nonempty suffix, one can factor every odd composite with expected polynomial overhead. Each split uses at most \(1+\sum_{j=1}^{|\mathcal E_n|-1}1/j\) expected draws. The sampler returns only \(d\). No query on an empty set occurs in the exact reduction. Acquiring this normalized sampler on unfactored inputs remains open.

## A witness at the center or a prime power

The recurrence \((v+1)C_{v+1}=2(2v+1)C_v\) shows \(B((n+1)/2)=1\), since at \(v=(n-1)/2\) we have \(2v+1=n\) and \(v+1\) coprime to \(n\). If \(B((n-1)/2)=1\), the distance \(d=1\) is an agreement. Otherwise choose a failing prime power \(r^a\parallel n\), meaning \(v_r(C_{(n-1)/2})<a\), and write \(n=r^a m\). First assume \(m>1\). The identity
\[
           \frac{n-1}{2}=r^a\,\frac{m-1}{2}+\frac{r^a-1}{2}
\]
writes the lowest \(a\) base-\(r\) digits as copies of \((r-1)/2\). They send no carries when doubled. Counting carries above these digits gives \(v_r(C_{(m-1)/2})=v_r(C_{(n-1)/2})<a\). The recurrence from \((m-1)/2\) to \((m+1)/2\) has multiplier \(4m/(m+1)\), of nonpositive \(r\)-valuation since \(r\nmid m\). Hence \(v_r(C_{(m+1)/2})<a\) too. Multiplying either index \((m\pm1)/2\) by \(r^a\) inserts zero digits and preserves the valuation. These are exactly the two indices at \(d=r^a\), so both answers there are zero, and \(r^a\le n/3\). Given the factors of \(n\), one can construct a witness by these tests in polynomial bit work. [Binomial valuations and the recurrence](central-binomial-divisibility-and-integer-factorization.md)

For \(n=r^a\) with \(a\ge2\), use the reflected indices \(r,n-r\). Both have zero units digit in base \(r\). On doubling an integer below \(r^a\), there are at most \(a\) outgoing carries including one from the leading digit. Both indices therefore have at most \(a-1\) carries and are negative. For \(n\) prime the sole possible carry on this domain is the lowest one, and exactly one of the two nonzero complementary residues is high. This proves the assertion on nonemptiness.

## Reading an outgoing change

At \(d=n-2\) the indices are \(1\) and \(n-1\). The first bit is zero, the second one since \(C_{n-1}/n\) is an integer Catalan number. Thus \(d_*=\max\mathcal E_n\) is at most \(n-4\) for odd composite \(n\), and in the step \(d_*\to d_*+2\) at least one individual bit changes.

At the increasing upper index the relevant recurrence terms are \(2x_++1\) and \(x_++1\); at the decreasing lower index they are \(2x_--1\) and \(x_-\). If both terms in either recurrence are units modulo odd \(n\), its bit is preserved. Up to signs and factors of the unit 2, these four terms reduce modulo \(n\) to \(d_*+1,d_*+2,d_*+1,d_*\). Therefore one of
\[
               \gcd(n,d_*),\qquad \gcd(n,d_*+1),\qquad \gcd(n,d_*+2)
\]
is a proper factor: each tested integer lies strictly between zero and \(n\). The same check works at any equal-to-unequal edge. With supplied factors, the constructed witness and the known unequal right endpoint allow bisection using pair bits to exhibit one such edge in polynomial time.

## Finding an edge from conditional samples

Start at \(a=1\). Draw \(d\) uniformly from \(\mathcal E_n\cap[a,n-2]\), test the three gcds at \(d,d+1,d+2\), and return any verified proper divisor. Otherwise put \(a=d\) and repeat with fresh randomness. Keeping the sampled point in the new suffix ensures nonemptiness, including when a sample repeats. On a suffix of \(M\) agreement sites, the new suffix size, ignoring an earlier gcd exit, is uniform on \(1,\ldots,M\). Drawing the largest site terminates. For \(M=1\) this takes one draw. For \(M>1\) the expected draws through the first maximum obey \(t_M=1+M^{-1}\sum_{j=2}^M t_j\), giving \(t_M=1+\sum_{j=1}^{M-1}1/j\). Earlier gcd exits only shorten the computation.

Strip powers of two, test primality, and recurse on verified factors. Ordinary arithmetic and the total expected number of draws are polynomial in the original bit length. A uniform expected-work bound on each promised call transfers with polynomial overhead. An alternative decision interface for whether a suffix contains any agreement locates the last one by deterministic bisection.

There is also a version permitting occasional invalid addresses. Suppose calls have a public work cap on every input, with arbitrary replies on empty suffixes. On every nonempty suffix require independent replies at total variation distance at most \(1/8\) from uniform on its agreements. Use the empirical three-quarter quantile of \(O(\log(L+2))\) draws, \(L=\lceil\log_2(n+1)\rceil\), to choose the next \(a\), testing the gcds there. For \(M\) true sites let \(t\) be the site of ascending rank \(\lfloor M/2\rfloor+1\). Each reply is below \(t\) with probability at most \(5/8\), and above the true maximum with probability at most \(1/8\). Clip malformed answers to the allowed odd indices, which preserves the total variation bound. Independent Bernoulli tail bounds place the empirical quantile in \([t,\max]\) with failure probability below \(1/(10(L+2))\) for a suitable absolute batch multiplier. Even when that quantile is not itself an agreement, the suffix remains nonempty and contains at most \(\lceil M/2\rceil\) sites. At \(M=1\) the same interval is a singleton. Cap the pass at \(L+2\) rounds and restart if no factor appears. With all the quantiles in their stated intervals the last site is tested. This gives constant success probability per pass and polynomial expected overhead. The work cap permits a bad pass to terminate.

On the balanced central band certified by a short Fermat scan, the reflected bits agree exactly when the distance is a multiple of the larger prime. There, gcds give an exact individual agreement test, and a single sample from a nonempty central set of agreements would immediately split the input. The suffix operation above addresses all odd composites and its permitted domain always extends to \(n-2\). [Centered-window reflection and its sampling law](central-reflection-and-positive-binomial-window-sampling.md)
