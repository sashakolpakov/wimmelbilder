# Rough inputs with aligned composite cusp rows

At every sufficiently large native bit length, the aligned-row construction admits an odd composite input \(N\) whose every prime factor exceeds \(\exp(\sqrt m)\). It retains all \(m^4\) prescribed rows, with their supplied factorizations and their shared interval \([3/4,1]\). A random input from an explicit progression has this extra property with probability \(\gg1/\sqrt m\). The progression and its distribution can be produced in expected polynomial bit work in \(m\). Certifying this property on an individual draw has a separate cost.

## The progression

Use the native length \(L\), \(m=L+\lceil\log_2(L+1)\rceil+9\), \(q=2^m\), and \(X=\sqrt{q/m}\). The companion constructs an odd common multiple \(M=q^{1/2+o(1)}\) of all the selected denominators \(c\), with prime factors of size \(\operatorname{poly}(m)\). Its lower bound for the real parts of the full and elementary row sums applies to every odd \(N\equiv q/2\bmod M\) in the middle half of \(2^{L-2}<N\le2^{L-1}\). The width of this interval after taking its middle half is \(\Theta(q/m)\). [Construction and row bound](rough-denominators-and-aligned-composite-cusp-rows.md#many-composite-rows-at-one-frequency)

Take a written integer \(B\) between \(\exp(\sqrt m)\) and \(2\exp(\sqrt m)\). Constant relative precision in the exponential suffices to choose an integer strictly inside these bounds. Fix any prime \(2B<p'<4B\), which is coprime to \(2M\) for large \(m\). Set \(N=p'k\), requiring \(k\) odd and \(k\equiv(q/2)(p')^{-1}\bmod M\). Restricting \(N\) to the specified interval gives \(J\) consecutive indices \(j\) with \(k=k_0+2Mj\), where
\[
 J=\Theta\!\left(\frac{q}{m\,p'M}\right)=q^{1/2-o(1)}\ge q^{0.49}.
\]
All such \(N\) are composite since \(1<p'<N\). They realize the same row resonance. Every prime dividing \(2M\) is already absent from \(k\).

## Counting the rough cofactors

Let \(\mathcal P\) be the primes \(p\le B\) coprime to \(2M\). For each such prime, exactly one class of \(j\bmod p\) gives \(p\mid k\). Thus for any product \(d\) of distinct primes in \(\mathcal P\) the joint count is \(J/d+O(1)\), with absolute error at most one. Write
\[
 \mu=\sum_{p\in\mathcal P}1/p,\qquad V=\prod_{p\in\mathcal P}(1-1/p).
\]
Uniformly in \(M\), \(V\gg1/\log B\) and \(\mu\le\log\log B+O(1)\). For a short proof, put \(s=1+1/\log B\). The logarithms of the full finite reciprocal Euler products over \(p\le B\) at 1 and at \(s\) differ by at most \((s-1)\sum_{p\le B}(\log p)/(p-1)=O(1)\). The sum bound follows by partial summation from \(\sum_{p\le x}\log p=O(x)\), itself implied by the ordinary prime number theorem. The product at \(s\) is at most \(\zeta(s)\le1+\log B\). Dropping primes only increases \(V\), and \(\mu\le-\log V\). [Prime number theorem](https://dlmf.nist.gov/27.2.E3)

Take \(t\) the smallest odd integer at least \(20(\log\log B+C)\) with \(C\) fixed sufficiently large that \(t\ge20\mu\). Bonferroni's inequalities bracket the surviving count by the alternating inclusion-exclusion sums through orders \(t\) and \(t+1\). In the model with independent deletions of probabilities \(1/p\) these sums bracket \(V\) and differ by at most \(\mu^{t+1}/(t+1)!\le(e\mu/(t+1))^{t+1}\ll(\log B)^{-3}\). Replacing the actual joint counts by \(J/d\) in both sums incurs at most \((B+1)^{t+1}\) total error in each, by counting the subsets of orders through \(t+1\). The fraction of qualifying indices is therefore
\[
 V+O\!\left((\log B)^{-3}+(B+1)^{t+1}/J\right)\ \gg\ 1/\log B.
\]
Indeed \((t+1)\log(B+1)=O(\sqrt m\log m)\), while \(\log J\ge0.49m\log2\). Each qualifying cofactor gives an \(N\) with all prime factors greater than \(B\), uniformly over the chosen \(p'\).

The same argument permits \(B\) between \(\exp(m/(200\log m))\) and twice that value. Then \(p'=q^{o(1)}\) again and \((t+1)\log(B+1)\le0.11m\) for all sufficiently large \(m\). This still leaves an exponentially small rounding error relative to \(J\). In this range a qualifying \(N\) has \(O(\log m)\) prime factors counted with multiplicity, by taking logarithms of their product.

## Sampling and verification costs

Choose \(p'\) by independent uniform integer trials in \((2B,4B)\) and a deterministic polynomial-time primality test. The ordinary prime number theorem gives success probability \(\gg1/\log B\) per trial. Then sample \(j\) uniformly by integer rejection sampling in the explicitly computed progression range. The progression indices have \(O(m)\) bits. The complete expected cost per draw is polynomial in \(m\), including the earlier row construction. Conditional on any accepted \(p'\), independent draws of \(j\) have the density proved above. In particular a list of \(O(\log B\log(2/\delta))\) draws contains a qualifying example with probability at least \(1-\delta\), with a sufficiently large constant. Membership in that list by itself gives no certificate for a particular draw. [Prime density](https://dlmf.nist.gov/27.2.E3) · [Agrawal, Kayal and Saxena, deterministic primality testing](https://annals.math.princeton.edu/2004/160-2/p12)

For a verified example, sieve the primes through \(B\) once and check divisibility of each candidate cofactor. Retaining the first passing draw produces the uniform conditional distribution over qualifying indices for the fixed \(p'\). With \(O(\log B)\) expected draws, this direct verification costs \(B\,\operatorname{poly}(m)\) expected bit operations. This sieve lists \(\gg B/\log B\) primes. At the first cutoff its expected bit cost is \(\exp(\Theta(\sqrt m))\), beyond the \(\exp(O(m^{1/4}(\log m)^{3/4}))\) budget for this particular verification procedure. The unconditional density argument uses the Bonferroni bounds without requiring the sampler to enumerate their subsets. The construction supplies a factor \(p'\) by design and makes no inference about finding a factor of a separately supplied input.
