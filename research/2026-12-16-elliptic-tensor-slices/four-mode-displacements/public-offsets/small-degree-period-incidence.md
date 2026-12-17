# Prime arms with two short local periods

Let \(p,q\) be independently uniform primes in \([Y,2Y]\), with \(0<\varepsilon<1\) fixed. At each prime \(\ell\le Y^{1-\varepsilon}\) put \(a_\ell=\operatorname{ord}_\ell(p)\) and \(b_\ell=\operatorname{ord}_\ell(q)\). For any integers \(E,F\ge1\),
\[
 \mathbb E\sum_{\substack{\ell:\ a_\ell\le E\\ b_\ell\le F}}\log\ell
 \ll_\varepsilon \sqrt{EF}.
\]
The bound also holds conditional on distinct primes. The order of the common subgroup \(\langle p,q\rangle\) is \(\operatorname{lcm}(a_\ell,b_\ell)\), so an upper bound \(E\) on the subgroup order imposes both local caps \(E\). Selecting arms after inspecting the input can only reduce their total available prime-log mass. For equal caps \(E\), Markov's inequality bounds the probability that their product exceeds \((pq)^{1/4}\) by \(O_\varepsilon(E/\log Y)\).

**Proof.** Brun–Titchmarsh on the dyadic interval and the prime number theorem bound the mass of any unit class modulo \(\ell\) by \(C_\varepsilon/(\ell-1)\). A cyclic group has \(\varphi(s)\) elements of each order \(s\) dividing its order. Put \(L_E(\ell)=(\ell-1)^{-1}\sum_{s\mid\ell-1,\ s\le E}\varphi(s)\). Independence reduces the problem to bounding the sum of \(L_E(\ell)L_F(\ell)\log\ell\). Cauchy–Schwarz with weight \(\log\ell\) reduces this to equal caps. [Montgomery and Vaughan, *Multiplicative Number Theory I*, Theorem 3.9](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/07.0_pp_76_107_Principles_and_first_examples_of_sieve_methods.pdf#page=15)

In the expansion for equal caps use \(\varphi(s)\le s,\ \varphi(t)\le t\). Write \(s=gu,\ t=gv\) with \(u,v\) coprime. Then \(\ell=kguv+1\) and \(st/(\ell-1)^2=1/(k^2uv)\). Put \(f=kuv,\ G=E/\max(u,v)\). For \(G\ge2\) another Brun–Titchmarsh estimate at \(fG+1\) gives
\[
 \sum_{\substack{g\le G\\fg+1\ {\rm prime}}}\log(fg+1)
 \ll G\,\frac f{\varphi(f)}(1+\log(2f)).
\]
For \(1\le G<2\) the single candidate satisfies the same bound. For any fixed \(0<\delta<1/2\), the last two factors are \(O_\delta(f^\delta)\). Indeed every sufficiently large prime \(r\mid f\) satisfies \((1-1/r)^{-1}\le r^{\delta/2}\), and the logarithm costs the other half power. Extending the positive sums to all \(k,u,v\), the contribution from \(u\le v\) is bounded by a constant times
\[
 E\sum_k k^{-2+\delta}\sum_v v^{-2+\delta}\sum_{u\le v}u^{-1+\delta}
 \ll E .
\]
Interchanging \(u,v\) gives the same bound on the other half. Conditioning on \(p\ne q\) costs at most a constant for large \(Y\). When the full group is allowed, equal caps attain the linear order in \(E\) as \(E\to\infty\) with \(E+1\le Y^{1-\varepsilon}\), since every prime through \(E+1\) qualifies.

## Actual periods on the known controls

The [modulus-only census](small-degree-period-arm-census.jsonl) records primes with \(\operatorname{ord}_\ell(pq)\le E\) and \(\operatorname{ord}_\ell(pq)<\ell-1\). The [grading program](small-degree-period-known-grade.py) checks the sealed stream digest before using the historical and size-matched control factors. It checks all 82,022 primes in the original interval \(5<\ell\le2^{20}\) for the separate-period condition, including arms omitted by the public filter. For every public candidate it verifies both actual orders by division of \(\ell-1\) and compares the public order to the order of \(pq\). Exceedance means that the fourth power of the exact product of eligible primes exceeds the modulus. Challenge rows have public order data only.

| Cohort and cap \(E\) | True common proper subgroup | Common subgroup including the full group | Both local orders at most \(E\) |
|---|---:|---:|---:|
| Historical RSA, 8 | 0/28 | 0/28 | 0/28 |
| Historical RSA, 16 | 0/28 | 0/28 | 0/28 |
| Historical RSA, 32 | 1/28 | 1/28 | 1/28 |
| Historical RSA, 64 | 2/28 | 10/28 | 15/28 |
| Size-matched controls, each cap 8, 16, 32, 64 | 0/28 | 0/28 | 0/28 |

At cap 64 the necessary public condition exceeds the threshold on every large input. On the size-matched controls the actual common proper subgroup gives 45.77–106.73 bits of prime product and the separate local caps give 116.88–208.40 bits. The largest ratios to \(\log n\) are respectively 0.1003 and 0.2139. Across both known cohorts, extending the horizon from \(2^{16}\) to \(2^{20}\) leaves every actual product unchanged at all four caps. These are measurements of eligible prime products. A splitting procedure would also need to acquire and use the corresponding observations. [Per-input grade for all three horizons](small-degree-period-known-grade.json)

A second calculation generated the primes independently with SymPy. At each of the 112 known prime inputs \(r\), it began with a vector of ones and multiplied each entry by \(r\bmod\ell\) modulo its corresponding prime for 64 steps. Recording each first return to one gave an independent order table up to the cap. All 2,016 count, product and threshold triples agreed across 56 moduli, three horizons, four caps and three period conditions. The sealed grade SHA-256 is ddd00152b8d0f9e9e0dd80905669104d306278bebd7ffd51e84f48e7128bdcbb.
