# Variable quadratic unit counts factor every input

An exact quadratic unit count, or its residue modulo the input, gives a classical randomized splitter with success probability at least one half on every odd composite. The count uses ordinary addresses and a gcd test. A uniform target-cost evaluator for this count would therefore meet the full all-input factoring target, with only a polynomial logarithmic overhead. The evaluator remains to be supplied. [Fixed-shift count and its four-bit receiver](gaussian-line-moments-and-a-principal-character-count.md)

For odd \(N>1\) and a unit \(a\bmod N\), define
\[
 K_a(N)=\#\{x\bmod N:\gcd(x^2-a,N)=1\}.
\]
This integer lies in \([1,N]\). Consequently its residue modulo \(N\) specifies it exactly, with residue zero representing \(N\). The reduction below can work directly with that residue when taking the gcd.

## The count and its surviving prime

For the proof, write \(N=\prod p^{e_p}\) and let \(S=\{p\mid N:(a/p)=1\}\). A selected prime has two roots of \(x^2-a\) modulo \(p\). Unit status depends only on reduction modulo \(p\), so exactly \(2p^{e_p-1}\) addresses modulo \(p^{e_p}\) are excluded. An unselected prime excludes none. CRT therefore gives
\[
 K_a(N)=\prod_{p\in S}p^{e_p-1}(p-2)
              \prod_{p\notin S}p^{e_p}
        =N\prod_{p\in S}(1-2/p).                              \tag{1}
\]
These factors are positive. This formula is used to prove the reduction; the algorithm need not know the primes or \(S\).

If \(S\ne\varnothing\), let \(P\) be its largest prime. Its own term contributes exactly \(P^{e_P-1}\) to (1). For every other selected \(q\), the factor \(q-2\) is positive and smaller than \(P\), and \(q\ne P\). Unselected prime powers have different prime bases. Hence
\[
                     v_P(K_a(N))=e_P-1.                      \tag{2}
\]
This explicitly accounts for possible cross-cancellation: a smaller selected prime can divide another term \(q-2\), but the largest selected prime cannot be restored that way. It follows that \(\gcd(K_a(N),N)<N\).

If \(S\) is also proper, any unselected prime power divides \(K_a(N)\) in full. Thus
\[
            1<\gcd(K_a(N),N)<N\qquad
            (\varnothing\ne S\ne\{p:p\mid N\}).              \tag{3}
\]
If instead \(N=p^e\) with \(e\ge2\), selecting that one prime gives \(\gcd(K_a(N),N)=p^{e-1}\), also a proper divisor. No prior recognition of prime powers is required.

## The splitter and its expected cost

At an odd composite node, repeat the following trial:

1. Draw \(a\) uniformly from \(1,\ldots,N-1\) and compute \(d=\gcd(a,N)\). If \(d>1\), return it; the chosen range ensures \(d<N\).
2. Otherwise obtain \(K_a(N)\bmod N\) and compute \(g=\gcd(K_a(N),N)\). Return \(g\) when \(1<g<N\); otherwise repeat.

Conditioned on \(a\) being a unit, the local Legendre signs are independent fair signs. This follows from the uniform CRT distribution on the unit groups modulo the prime powers and the surjective reduction to each prime's unit group. For \(r=\omega(N)\ge2\), the mixed event in (3) has probability \(1-2^{1-r}\ge1/2\). For a composite prime power, selection of its sole prime has probability \(1/2\). Nonunit draws already split in step one. Thus the unconditional success probability is at least
\[
 1-\frac{\varphi(N)}{N-1}
     +\frac12\frac{\varphi(N)}{N-1}\ge\frac12.                 \tag{4}
\]
Independent trials terminate in at most two trials on average. Uniform integer sampling, modular squaring, gcds and primality testing all have polynomial bit cost in the written input length. A single summand in \(K_a\) therefore has that cost, but obtaining the sum is a separate operation.

Suppose the exact count evaluator has expected bit cost at most \(C(N)\), uniformly over unit \(a\), and always returns the correct residue. Even if its runtime depends on the chosen parameter, the expected trial cost is at most \(C(N)+\operatorname{poly}(\log N)\). The renewal equation and (4) bound the expected splitting cost by twice this quantity.

For full factorization, remove powers of two, use a classical polynomial-time primality test at each remaining node, and recurse on each returned divisor and quotient. They need not be coprime. The number of odd prime leaves with multiplicity is at most \(\log_3 N\), so the full binary recursion has \(O(\log N)\) nodes. Its expected cost is bounded by
\[
 O\!\left(\log N\max_{3\le M\le N,\ M\ \mathrm{odd}}C(M)
                    +\operatorname{poly}(\log N)\right).      \tag{5}
\]
In particular a uniform classical expected \(C(M)=L_M[1/4,O(1)]\) bound would give the requested all-input bound. The source has one public unit parameter and one ordinary-address quadratic gcd predicate. Direct evaluation still visits \(N\) addresses; the reduction provides no target-cost evaluator for it.
