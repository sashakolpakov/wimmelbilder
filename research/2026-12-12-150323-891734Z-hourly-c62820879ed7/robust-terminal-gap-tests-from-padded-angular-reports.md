# Robust terminal-gap tests from padded angular reports

Alexander Kolpakov — Thanksgiving 2026

A fixed-lag angular pair distinguishes the last divisor gap from every earlier gap. This remains a factor receiver when a uniformly capped supplier may fail at a power-saving number of addresses on every input. A large known multiplier separates consecutive possible terminal boundaries more widely than the entire exceptional address set. Random nearby queries then permit ordinary noisy bisection. No average-case promise over the moduli is needed for this first version.

## The terminal bit and the supplier contract

For an odd composite \(N\), let \(p\) be its least prime divisor and \(q=N/p\) its largest proper divisor. At an integer \(1\le t<N\), take consecutive divisors \(d\le t<e\), draw \(X\) uniformly from \([d,e)\), and draw \(A\) independently and uniformly modulo \(N\). Use the same cyclic half interval \(I=[0,\lfloor N/2\rfloor)\) for the two reports at multipliers \(A,A+1\). Their mismatch indicator has conditional mean
\[
                    \Pr(\text{mismatch}\mid X=x)
                             =2\min(x,N-x)/N.                         \tag{1}
\]
Indeed multiplication by \(x\) makes \(Ax\) uniform on the subgroup of spacing \(\gcd(x,N)\). Its odd-size residue circle contains one of the two rounded halves, whose symmetric difference with its translate has twice the shorter cyclic distance in sites.

If \(t<q\), every possible \(X<q\), so the mean in (1) is at most \(2/p\). If \(q\le t<N\), the gap is \([q,N)\). The sum of (1) over the entire residue circle is \((N^2-1)/(2N)\). Removing its first \(q\) sites costs at most \(q\), and consequently the terminal-gap mean exceeds \(2/5\) when \(p>17\). Thus threshold \(1/4\) separates the two types after removing prime factors through 17. These statements include repeated prime factors.

Fix constants \(0<\gamma\le1\) and \(C_0>0\). Suppose that for every sufficiently large odd input \(N\) with no prime divisor at most 17 there is a set
\[
                    \mathcal E_N\subset\{1,\ldots,N-1\},
                  \qquad |\mathcal E_N|\le C_0N^{1-\gamma}.           \tag{2}
\]
Outside this set the supplier returns independent fresh copies of the two-report law, or copies within total variation \(1/64\) of it. The guarantee applies conditionally on previous calls. On exceptional addresses its answers may be arbitrary. Every call, including an exceptional one, has the same public work cap \(T(N)\). The set may depend arbitrarily on \(N\) but is fixed across the queries to that input. Invalid replies are treated as arbitrary bits within the cap.

With the allowed total-variation error, the good-address mismatch mean is still below \(1/8\) before \(q\), and above \(3/8\) at and after \(q\). Averaging \(k\) fresh indicators and comparing with \(1/4\) therefore has error at most \(2e^{-k/32}\). The conclusion needs this conditional sampling guarantee, not merely a marginal accuracy claim for independently chosen isolated calls.

## Prime padding and randomized nearby bisection

Let \(n\) be the current composite after stripping primes through 17 and handling primality. Put \(L=\operatorname{bitlength}(n)\), choose the fixed integer \(a=\lceil3/\gamma\rceil\), and generate a prime
\[
                            n^a\le r\le2n^a,
                     \qquad N=nr,qquad Q=r(n/p).                   \tag{3}
\]
Since \(r>n\), the least prime of \(N\) is the least prime \(p\) of \(n\), and its largest proper divisor is exactly the integer multiple \(Q\) of \(r\). Uniform integer proposals and deterministic primality tests generate such a prime in expected polynomial bit work, by the prime number theorem on a dyadic interval. The bit length of \(N\) is \(O_\gamma(L)\). [Prime density](https://dlmf.nist.gov/27.12.E5) · [Polynomial-time primality](https://annals.math.princeton.edu/2004/160-2/p12)

For the per-input promise (2), prime generation can be omitted entirely: take \(r=n^a\) and \(N=n^{a+1}\). The least prime is still \(p\) and the largest proper divisor is still \(Q=r(n/p)\), so the following proof applies without factoring the multiplier; this version only needs the supplier promise on those fixed integral powers.

For sufficiently large inputs take \(b=\lfloor r/64\rfloor\) and begin with the integer bracket \([l,u]=[r,N-r]\). It contains \(Q\), with room to spare. Since \(r>n\), this entire bracket is above \(\sqrt N\); a supplier promise restricted to upper addresses is enough. While \(u-l>r/4\), choose a fresh uniform integer
\[
                     z\in[-b,b],qquad
                     t=\lfloor(l+u)/2\rfloor+z.                    \tag{4}
\]
Classify this actual address using the repeated mismatch test. On a positive answer replace \(u\) by \(t\); on a negative answer replace \(l\) by \(t+1\). Updating at the queried address, rather than at the unperturbed midpoint, preserves the true bracket whenever the classification is correct.

Every query remains strictly inside the current bracket before stopping. Every answer, including a wrong one, gives a nonempty bracket whose width is at most
\[
                    \lceil(u-l)/2\rceil+b\le\tfrac58(u-l)
\]
when \(r\ge64\) and \(u-l>r/4\). Thus \(J=2L+8\) rounds suffice on every execution. Use \(k=32\lceil\log_2(16J)\rceil\) samples per classification, computed by integer bit lengths. The total probability of a statistical classification error at good addresses is at most \(1/8\).

Conditional on any preceding history, (4) is uniform on \(2b+1\ge r/64\) distinct legal addresses. Its probability of hitting the exceptional set is therefore at most
\[
 \frac{64C_0(nr)^{1-\gamma}}r
       \le64C_0n^{1-\gamma-a\gamma}
       \le64C_0n^{-2-\gamma}.                                   \tag{5}
\]
The union bound over \(J\) rounds is at most \(1/8\) for all sufficiently large \(n\), uniformly in the generated prime \(r\). No distributional assumption on the location of the bad addresses is used. Fresh offsets are essential to this conditional bound.

With probability at least \(3/4\), the final bracket still contains \(Q\) and has width at most \(r/4\). There is at most one integer multiple of \(r\) in it. Compute that candidate by ceiling division, divide it by \(r\), and accept only a proper divisor of \(n\). On the good event this gives exactly \(n/p\); on other events a different verified proper divisor is also useful. If verification fails, restart. Bounded exceptional input sizes, depending on the fixed constants, may be handled by trial division.

The expected work is polynomial in \(L\), in addition to \(O(L\log(2L))\) capped supplier calls at \(O_\gamma(L)\)-bit moduli. Recursion on verified splits gives complete factorization. Consequently a supplier under (2) of uniform cost \(\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) gives the same all-input complexity class for factoring. This theorem is a reduction; it does not acquire that supplier. Under the per-input hypothesis (2), any prime in the stated interval works once supplied. Random generation is then used only to obtain the prime cheaply.

## Pooled exceptions over moduli and addresses

There is a stronger distributional version. Replace (2) by the hypothesis that on each full dyadic modulus band \([X,2X)\), the total number of bad pairs \((M,t)\), with \(\lceil\sqrt M\rceil\le t<M\), is at most \(C_0X^{2-\gamma}\). The uniform call cap and the good-address sampling guarantee remain required. It is enough to count the admissible odd moduli, provided the promise includes all padded inputs used below.

Set \(a=\lceil4/\gamma\rceil\), \(R=n^a\), and choose \(r\) uniformly among primes in \([R,2R]\). Rejection from uniform integers gives exactly this law. Keep this same prime throughout the bisection. Write \(b_M\) for the number of bad upper addresses at modulus \(M\). Conditional on a fixed initial \(r\), every reached query has bad-address probability at most \(\min(1,64b_{nr}/r)\), uniformly over its preceding history. Union the at most \(J\) rounds first, and then average over the initial prime. The \(\gg R/\log R\) prime choices and the at most two dyadic bands meeting \([nR,2nR]\) give
\[
 \Pr(\hbox{some bad query})
   \ll_\gamma C_0 J\frac{(nR)^{2-\gamma}\log R}{R^2}
   =O_\gamma\!\left(C_0J\log R\,n^{2-\gamma-a\gamma}\right)=o(1).          \tag{6}
\]
Different primes give different padded moduli, so their bad-address counts form a sub-sum of the pooled inventory. The argument does not assert that the hidden choice of \(r\) stays uniform after observing a transcript. The conditioning and averaging order above handles that issue.

The same bound applies if each pair has a weight in \([0,1]\) that bounds the conditional probability of an incorrect fresh comparison, and the sum of these weights obeys the pooled bound. One uses weighted window sums in place of bad-address counts. If the weights instead refer to raw-call corruption probabilities, unioning the \(k\) calls adds an \(O(\log L)\) factor to (6), still tending to zero. Statistical amplification errors can be budgeted separately as before. With constants enlarged, (6) and the same rounding step again give a constant-success verified split at the stated complexity. A mean runtime bound over the whole modulus-address population would not supply the uniform cap needed for this restricted, adaptive execution.

## What a cheap positive classifier already achieves

There is a useful contrast with much weaker address coverage. Given a numerical cutoff \(B\ge1\), trial-divide \(N\) through \(B\), in increasing order. If its least prime is found, the terminal threshold \(N/p\) is known exactly. Otherwise \(p>B\), so the classifier that always answers terminal is correct except possibly at fewer than \(N/B\) addresses. This takes \(O(B\operatorname{poly}(\log N))\) work. Independently, at any supplied \(t\ge N/B\), the exact terminal predicate is obtained by testing whether there is a divisor
\[
                                  2\le v<N/t.
\]
There is none precisely when \(t\ge N/p\). The strict upper bound handles equality correctly, and the test costs \(O(B\operatorname{poly}(\log N))\).

Taking \(B=\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) therefore supplies a correct coarse classifier at almost all addresses, but its possible exceptional set has size \(N/B\), not the fixed-power saving (2). In the padding argument this weaker bound gives a contamination estimate proportional to \(n/B(N)\). When \(\log N=O(\log n)\), that quantity does not become small at the quarter budget. The difference in coverage is material; the easy positive classifier does not establish the robust supplier hypothesis.

At the padded transition itself, \(N/Q=p\). Increasing the known prime multiplier separates the possible integer boundaries but leaves this unknown native reciprocal scale unchanged. Queries restricted to \(N/t<B<p\) are already terminal and can be supplied by the public test above. The reduction needs correct comparisons across the native transition, not only in that known positive region.

## Exact finite controls

A preregistered standard-library check verified 1,054 half-arc mismatch identities by enumerating every multiplier on the stated small moduli, with 1,116 independent triangular-prefix checks. On 14 small padded fixtures, 42 exact-classifier paths made 288 updates, all preserving the boundary; the largest contraction ratio was \(23/42<5/8\). All 558 final-bracket tests recovered the unique multiple of the known padding prime. Further exact checks covered 12 native divisor gaps, 534 public positive-classifier cases and 55,364 strict reciprocal tests. A separately registered extension checked nine pooled inventories over 13 auxiliary primes, including concentration on just two moduli. The small padding primes exercise the integer boundary rules rather than the asymptotic exceptional-density regime. No exceptional-address supplier or random noisy factor search is implemented, and the controls make no empirical claim about its availability.
