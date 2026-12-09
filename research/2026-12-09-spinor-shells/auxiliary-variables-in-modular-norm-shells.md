# Sampling auxiliary variables in modular norm shells

Let \(R=\mathbb Z/d\mathbb Z\) with \(d>1\) odd, and let \(G\) be a written symmetric matrix of size \(r\). Assume \(G\bmod p\) has rank at least three for every prime \(p\mid d\). For every target \(m\in R\), one can sample exactly uniformly from all solutions of \(v^tGv=m\) in expected bit work polynomial in \(r\) and \(\log d\). The same holds for the uniform law on primitive solutions, where the coordinates of \(v\) generate \(R\). No factorization of \(d\) is supplied.

More generally, suppose three variables \(x\in R^3\) have a regular Gram matrix \(B\), meaning \(\det B\) is a unit. Let \(y\) have a supplied exact prior which can be sampled, and let \(t(y)\in R\) be computable. On pairs satisfying \(x^tBx=t(y)\), give each possible \(x\) the joint weight \(\Pr_{\rm prior}(y)\). The construction samples this law after normalization. In particular the marginal probability of \(y\) is proportional to its prior probability times the number of its ternary completions. The algorithm uses one exact sampler for a regular ternary shell once the auxiliary value is accepted. [Regular modular norm shells](regular-modular-norm-shells-without-factoring.md)

## Splitting three variables

A unit-norm vector splits off over \(R\). At each of the first three steps the remaining Gram matrix is nonzero at every \(p\mid d\), since a unit pivot lowers the local rank by exactly one. Its quadratic polynomial modulo \(p\) is nonzero in odd characteristic. The degree-two zero bound and CRT give a uniformly drawn vector a unit norm with probability at least
\[
       \prod_{p\mid d}(1-2/p)\ge
       \prod_{i=1}^{\omega(d)}\frac{2i-1}{2i+1}
          =\frac1{2\omega(d)+1},
\]
since the \(i\)-th smallest odd prime is at least \(2i+1\). Test by gcd. The pairing row of a successful vector takes a unit value. Unimodular column reduction of an integral lift of this row gives a free kernel basis modulo \(d\). That basis and the original vector give an invertible coordinate change. Repeating yields \(G=B\perp G'\), where \(B\) is a diagonal three-by-three matrix of units. The full-shell problem now uses uniform \(y\) in the complement and \(t(y)=m-y^tG'y\). Uniformity and primitivity are invariant under the invertible basis change. [Unit pivots and complement bases](special-orthogonal-sampling-modulo-unfactored-integers.md)

If auxiliary coordinates with a specified prior are supplied in advance, it suffices that the block on the three designated completing coordinates be regular. For a written cross term \(2x^tCy\), complete the square by \(x'=x+B^{-1}Cy\), retaining \(y\) and using \(G'-C^tB^{-1}C\) for the auxiliary form. This triangular linear change also preserves primitivity. An arbitrary basis change made to locate the pivots in the first theorem gives a prior in the new coordinates only when that is the intended prior.

## Exact local density with a uniform envelope

Let \(p^e\parallel d\), and write \(F_e(t)\) for the number of ternary completions modulo \(p^e\). Normalize by \(\alpha_e(t)=p^{-2e}F_e(t)\), setting \(\alpha_0=1\). At an odd prime, a regular ternary form has \(p^2\) zeros modulo \(p\), and it takes a nonzero value \(u\) at \(p^2+p\chi(-\det B\,u)\) vectors, where \(\chi\) is the Legendre symbol. Every nonzero solution modulo \(p\) lifts with \(p^2\) choices per further digit, since its pairing row has a unit entry. These counts give the following complete recursion. [Local counts and primitive lifting](regular-modular-norm-shells-without-factoring.md)

- If \(p\nmid t\), then \(\alpha_e(t)=1+\chi(-\det B\,t)/p\).
- For \(e=1\) and \(t=0\bmod p\), one has \(\alpha_1(0)=1\).
- For \(e\ge2\) and \(p\mid t\), the primitive solutions contribute \(1-p^{-2}\). If in addition \(p^2\mid t\), add \(p^{-1}\alpha_{e-2}(t/p^2)\).

Indeed in the last term substitution \(x=pw\) requires a solution for \(w\bmod p^{e-2}\), with \(p^3\) free lifts to \(w\bmod p^{e-1}\). The normalization gives the displayed factor \(p^{-1}\), also when \(e=2\). Induction gives, for all \(e\ge1\) and every target,
\[
                      1-1/p\le\alpha_e(t)\le1+1/p.               \tag{1}
\]
The largest recursive right-hand side is \(1-p^{-2}+p^{-1}(1+1/p)=1+1/p\), and the primitive contribution at a target divisible by the prime is at least \(1-1/p\). Requiring the completing vector to be primitive locally gives the alternative density \(\alpha_e^*(t)\). It equals \(\alpha_e(t)\) for a unit target and \(1-p^{-2}\) for any target divisible by \(p\), including \(e=1\). It also satisfies (1). For a known \(p\), integer arithmetic and a Legendre symbol compute either density exactly using \(O(e)\) steps on integers of \(O(\log d)\) bits.

## An exact acceptance coin without the modulus factors

For a proposed auxiliary value put \(U_p=1+1/p\) and \(q_p=1-\alpha_e(t(y))/U_p\). The failure probability is nonnegative, and
\[
                q_p\le\frac{2}{p+1}\le\pi_p=1-(1-1/p)^2.        \tag{2}
\]
Independently choose two uniform residues modulo \(d\). Propose each prime divisor of \(d\) which divides at least one ticket. CRT makes these prime indicators independent, each of mean \(\pi_p\). Identify all proposed primes in expected polynomial bit work by first sieving all primes through \(\max(16,L^2)\) where \(L=\operatorname{bitlen}(d)\). Test the tickets at the removed prime divisors. For each ticket trial-factor its gcd with the remaining cofactor. For that gcd \(g\), local divisibilities have probabilities \(\Pr(p^j\mid g)=p^{-j}\) for \(j\le v_p(d)\). Independence at the remaining primes and summation by tails give
\[
          \mathbb E\sqrt g\le\prod_{p\mid d_{\rm rough}}
                \left(1+\frac1{\sqrt p-1}\right)
                \le\exp(2\omega(d)/L)\le e^2 .
\]
Thus even the rare expensive trial divisions are paid. No small-prime exception to (1) or (2) is needed. [Uniform-residue tickets for cyclic neighbors](unfactored-cyclic-lattice-neighbors.md)

At each proposed prime compute \(p^e\parallel d\) by division, then declare failure with independent exact probability \(q_p/\pi_p\). Accept \(y\) if there is no failure. Conditional on \(y\) this has probability
\[
       A(y)=\prod_{p^e\parallel d}\frac{\alpha_e(t(y))}{1+1/p}
           =\frac{\#\{x\in R^3:x^tBx=t(y)\}}
                  {d^2\prod_{p\mid d}(1+1/p)}.                  \tag{3}
\]
The algorithm implements the event without evaluating the product on the right. The envelope is positive and independent of \(y\). Every proposal has acceptance probability at least
\[
          \prod_{p\mid d}\frac{p-1}{p+1}
             \ge\prod_{i=1}^{\omega(d)}\frac{i}{i+1}
             =\frac1{\omega(d)+1}.
\]
On acceptance draw a uniform ternary completion at \(t(y)\) by the regular-shell algorithm. Formula (3) cancels its reciprocal fiber size in the joint probability. Repeating with fresh prior draws on rejection yields the asserted normalized law. The expected proposal work is at most \((1+\log_2 d)\) times the expected cost of a prior draw, target evaluation and the polynomial ticket arithmetic in one attempt. This renewal bound also holds when the cost of an attempt depends on its outcome. The completion call is made only once.

For the primitive joint law, the auxiliary data now specify vector coordinates \(y\). At primes dividing every coordinate of \(y\), require the ternary completion to be primitive. At the remaining primes every ternary completion is allowed. Compute \(g=\gcd(d,y_1,\ldots,y_s)\), with \(g=d\) if there are no auxiliary coordinates, and \(d_1=\gcd(d,g^L\bmod d)\). This extracts exactly the full prime powers in \(d\) belonging to the first set. On a proposed prime in that set use \(\alpha_e^*\) in (2)–(3). Its envelope and the acceptance bound are identical. After accepting \(y\), use the primitive ternary sampler modulo \(d_1\) and the full ternary sampler modulo \(d/d_1\), independently, omitting moduli one. Coordinatewise CRT gives a uniform admissible completion. Thus the same bit bound holds for primitivity of the entire vector, also when the ternary entries alone can have a common prime factor.

## Relative approximation of the unnormalized count

Write \(U=\prod_{p\mid d}(1+1/p)\). Let \(A\) be the mean of the joint acceptance coin with the given prior and its chosen primitive or full condition. Calibration uses a second copy of the *full* ternary coin with a target drawn uniformly in \(R\). Its mean is \(A_0=1/U\), since summing the ternary counts over all targets counts each of the \(d^3\) triples exactly once. The total prior-weighted fiber size is therefore
\[
  Z=\sum_y\Pr_{\rm prior}(y)\,C(y)=d^2\,A/A_0 ,
\]
where \(C(y)\) includes the chosen local conditions. For uniform \(y\in R^{r-3}\), the number of solutions is \(d^{r-3}Z\). Independent estimates of the two Bernoulli means suffice. Each mean is at least \(1/(L+1)\), so for \(0<\varepsilon\le1/2\) and \(0<\delta\le1/2\), multiplicative Chernoff bounds give relative error \(\varepsilon/4\) in both estimates with probability at least \(1-\delta\) from \(O((L+1)\varepsilon^{-2}\log(2/\delta))\) trials of each coin. Their ratio has relative error at most \(\varepsilon\) on this event. A zero empirical denominator may return zero on the failure event. For a worst-case polynomial time limit with uniform auxiliary coordinates, run a constant-error estimate with failure probability at most \(1/16\) and stop it at sixteen times its one-run expected polynomial work bound, returning zero upon timeout. Markov’s inequality raises failure probability to at most \(1/8\). The median of \(O(\log(2/\delta))\) independent capped runs gives the stated confidence. This gives a fully polynomial randomized approximation scheme. For a supplied samplable prior the expectation bound charges its per-draw work.

## Examples and the counting distinction

For \(G=\operatorname{diag}(n,1,1,1)\) the three unit squares give this construction for every odd \(d\), even when \(d\) shares all its prime factors with \(n\). For \(\operatorname{diag}(1,n,n,n)\) at \(d=n\) odd, the reduction has rank one at every prime. At target one all solutions are a root \(z^2=1\bmod n\) and three unrestricted coordinates. An exactly uniform sampler over this shell would return independent fair root signs at the prime powers of \(n\) and yield a proper divisor by \(\gcd(z-1,n)\) with probability \(1-2^{1-\omega(n)}\). These assertions concern modular shells.

A regular binary block can have much larger variation. For \(xy=t\bmod p^e\), a unit \(t\) has \(p^e(1-1/p)\) completions. For \(t=0\), the number is \(p^e[1+e(1-1/p)]\), by summing over the truncated valuation of \(x\). Thus in this binary example even admitting zero among the targets loses the ternary envelope. When the auxiliary prior gives only unit targets, the same split binary block has the constant fiber size \(\varphi(d)\). A uniform unit \(x\) and \(y=t/x\) then give its exact conditional completion without any reweighting.

Finally take \(B=\operatorname{diag}(1,-1,1)\) and \(t=1\). At each prime \(\chi(-\det B\,t)=1\), so the exact ternary count is
\[
                d^2\prod_{p\mid d}(1+1/p)=d\,\psi(d),
\]
where \(\psi\) is Dedekind's psi function. For distinct primes \(d=pq\), a scalar reading of this integer with absolute error below \(d/2\) determines \(\psi(d)\) by dividing by \(d\) and rounding. Subtracting \(d+1\) gives \(p+q\). The roots of \(X^2-(p+q)X+d\) give both factors. At the same target every local failure probability in (3) is zero. The uniform-sampling algorithm therefore operates without reconstructing this scalar. The displayed relative approximation bound at the precision sufficient for such rounding has numerical dependence on \(d\).
