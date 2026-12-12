# One unmodulated Gaussian reading of quadratic exponent relations

Alexander Kolpakov — Thanksgiving 2026

One unnormalized real number with absolute error at most one suffices to factor a product of two distinct odd primes with constant probability. The number is the mass of the integer exponents at which a quadratic unit bank satisfies its conjugation equations at some prime dividing the input. Its Gaussian has width $16n^4$, center zero and no frequency parameter. The reduction uses a Jacobi symbol to leave a single contributing prime. Poisson summation then gives its period to sufficient accuracy for integer rounding. Reading this wide mass from an unfactored modulus is the outstanding operation.

## The scalar and its public point test

Let $n$ be odd and let $a$ be a unit modulo $n$. Write $B_a=(\mathbb Z/n)[w]/(w^2-a)$ and $\overline w=-w$. For a supplied list of norm-units $z_i\in B_a$, define $I(k)$ to be one if there exists a prime $r\mid n$ such that $z_i^k=\overline z_i$ in both ring coordinates modulo $r$ for every $i$; otherwise set $I(k)=0$. All the rows must use the same $k$ and the same prime. A known exponent, including a negative one, can be tested by binary powering and the gcd of $n$ with all coordinates of the differences. No factorization is required for this point test.

The requested scalar is
\[
 G(\sigma)=\sum_{k\in\mathbb Z} I(k)\exp(-\pi k^2/\sigma^2),\qquad \sigma=16n^4 .
\]
A supplier returns any numerical $Y$ with $|Y-G(\sigma)|\le1$, for the public bank it was given. A rational output with $O(\log n)$ bits is adequate; an integer rounded to the nearest unit suffices. The negative half-line participates in the sum. Dividing by the mass of the Gaussian would require absolute precision of order $1/\sigma$ in the resulting normalized statistic.

## A single surviving progression

Suppose the rows generate all local units at every prime dividing $n$. At an inert $r$, conjugation acts as $z\mapsto z^r$ on the cyclic group of order $m_r=r^2-1$. Thus the simultaneous equations hold precisely at $k\equiv r\pmod {m_r}$. At a split odd prime the local algebra is $\mathbb F_r\times\mathbb F_r$ with coordinates interchanged. Applying the equations on the generated group to $(x,1)$, for $x\ne1$, proves there is no such exponent. This argument works for a list because exponentiation and conjugation are homomorphisms on the abelian unit group. The indicator uses existence over primes, so any shared exponent is counted once.

Rows may be sampled independently from the uniform norm-units. Their reductions are uniform and independent across distinct primes by the Chinese remainder theorem, including on prime powers. At an inert site, $h$ such rows fail to generate with probability at most $\sum_{j\ge2}j^{-h}$. At a split site, every proper subgroup lies in the kernel of a homomorphism onto a cyclic group of prime order $\ell\mid r-1$. There are $\ell+1$ distinct kernels for this $\ell$, each containing all rows with probability $\ell^{-h}$. The union bound is at most $\sum_{j\ge2}(j+1)j^{-h}$. It is $O(2^{-h})$ for $h\ge4$, with an absolute constant by integral comparison. Consequently $h=\lceil4\log_2(2L)\rceil+8$, $L=\operatorname{bitlen}(n)$, gives simultaneous generation with probability $1-O(L^{-3})$. These rows have polynomial generation cost: norm-unit density is at least $\prod_{r\mid n}(1-1/r)^2\ge (1+L)^{-2}$, by ordering the distinct primes and telescoping. A proper gcd during sampling can be returned immediately.

The same reduction accommodates two banks of additive shifts $z_{ji}=\alpha_j+i$ with independent uniform $\alpha_j$ and $0\le i<h$. The established local failure bound, counting nonunit rows, is $O(2^{-h}+(h^4+h^2\log r)/r)$. For completeness the inert bound follows by expanding the indicators of membership in each prime-index subgroup and estimating the complete multiplicative sums at the $h$ distinct shifts. The normalized nontrivial-character error is $O(h/r)$ over $\mathbb F_{r^2}$. At a split site noncoordinate kernels give a product of two independent normalized errors $O(h/\sqrt r)$ in one bank, and the two banks square the resulting probability. Separating the two coordinate kernels and summing the $\ell-1$ remaining kernels for each $\ell\mid r-1$ gives the bound above. These estimates apply once $r>h$. Trial division through $L^6$ and the displayed logarithmic choice of $h$ give simultaneous success $1-o(1)$, with bounded $n$ handled directly. A public norm test rejects unsuitable rows. [Weil, *On Some Exponential Sums*](https://doi.org/10.1073/pnas.34.5.204). [Full shifted-bank calculation](https://github.com/sashakolpakov/wimmelbilder/blob/706bd51dde364afb81726a3f3ea3c2567434de56/research/2026-12-12-225258-373511Z-hourly-27812e5140b9/exponent-lattices-of-shifted-quadratic-units-and-divisor-windows.md).

For $n=pq$ with $p\ne q$ odd primes, choose a uniform unit $a$ with Jacobi symbol $(a/n)=-1$. Exactly half the units have this symbol. One of the primes is inert and the other is split. On generation success, $I(k)$ is the indicator of the single progression $r+(r^2-1)\mathbb Z$, where $r$ is the inert prime. Square inputs can first be recognized by an integer square root.

## Rounding the unmodulated reading

For an integer $c$ and a positive integer $m$, put $t=\sigma/m$. Poisson summation for the translated Gaussian yields
\[
 \sum_{j\in\mathbb Z}e^{-\pi(c+jm)^2/\sigma^2}
 = t\left(1+2\sum_{b\ge1} e^{-\pi t^2 b^2}\cos(2\pi bc/m)\right).
\]
Indeed, periodize $e^{-\pi x^2/\sigma^2}$ at period $m$. Its $b$th Fourier coefficient is $(\sigma/m)e^{-\pi(\sigma b/m)^2}$ and the Fourier series converges absolutely. The distance from $t$ is at most $2t e^{-\pi t^2}/(1-e^{-\pi t^2})$. For $t\ge4$ this is less than $1/8$. This bound is uniform in the translation and includes every negative alias. [NIST Digital Library of Mathematical Functions, Poisson summation](https://dlmf.nist.gov/1.8.iv). [Micciancio, *Gaussian Sums*, Theorem 3](https://cseweb.ucsd.edu/classes/wi24/cse206A-a/LecGaussian.pdf).

Here $c=r$, $m=r^2-1<n^2$ and $t>16n^2$. Thus $|Y-t|\le9/8<2$ and $Y\ge t/2$. It follows that
\[
 \left|\frac{\sigma}{Y}-m\right|
 =\frac{m|Y-t|}{Y} < \frac{4m^2}{\sigma}<\frac14 .
\]
Round $\sigma/Y$ to the nearest integer $m'$, take the integer square root of $m'+1$, and require both an exact square and a verified proper divisor of $n$. An inconsistent or nonpositive reading can be rejected. This costs polynomially many bit operations beyond the one scalar call and the generation of its public inputs. Failed generation can cause a rejection but cannot create a false factor. Independent trials therefore have bounded expected count. The large amplitude $\sigma/m$ carries the period information; the uniform precision requirement in the raw ordinate is part of the hypothesis.

## Multiple prime divisors and the scope of one call

For an arbitrary odd $n$ with $s$ distinct prime divisors, one uniform discriminant leaves exactly one inert site with probability $s/2^s$. The same algorithm, now without a Jacobi requirement, gives expected $O(2^s/s)$ calls under the all-site generation bounds. For any budget $\exp(O(Q))$, the call count lies within it whenever $s=O(Q)$. For an unrestricted discriminant on a general input the density of a union of congruence classes can differ from the reciprocal of a single period. For example, if both 5 and 13 are inert, $k\equiv5\pmod{24}$ and $k\equiv13\pmod{168}$ are disjoint. Their union has density $1/21$; rounding the reciprocal would give 21, and 22 is not a square.

There is a stronger all-input query with a different input signature. Supply $J$ independent discriminants and their banks. In the definition of $I(k)$ require that **one and the same prime** satisfies every equation in every bank. If all local banks generate, the surviving sites are exactly the primes inert in every one of the $J$ algebras. At such a surviving site the period and residue remain $r^2-1$ and $r$. Every site survives independently with probability $2^{-J}$. For $s\ge2$ choose $J=\lceil\log_2 s\rceil$; the probability of exactly one survivor is $s2^{-J}(1-2^{-J})^{s-1}\ge1/(2e)$. To avoid knowing $s$, try $J=1,\ldots,\lceil\log_2 L\rceil$ and verify the output each time. One appropriate trial splits $n$ with constant probability, so this stronger interface takes $O(\log L)$ expected calls after trivial prime-power cases. Union bounding the generation failures over $J$ changes the error by at most this factor. The hypothesis concerns the joint ordinate. Separate raw numbers returned for the individual algebras give no stated way to evaluate it. Its point test remains polynomial by one gcd with all coefficients.

## Numerical checks

The checker selected radicands by the public Jacobi symbol on each of $35,77,143,323$. Its 96 panels each used two banks of three consecutive additive shifts. The known prime factors supplied the period for exhaustive grading. The calculation performed 61,632 joint two-coordinate exponent checks. On 88 panels the Boolean table equaled the predicted single progression. Rounding at both extreme ends of the certified error interval recovered the factor on every one of these panels. The eight other panels all rejected at both endpoints. Proposals with a nonunit row were counted and redrawn. Thirty-two finite interval comparisons checked the direct and Poisson expansions at four moderate widths, with 1,600 negative direct summands. The wide-ordinate check used exact rational densities and analytic bounds for the discarded dual terms.

On a 239-bit semiprime, separate known-period forward grades exercised both possible inert primes, including the two adverse precision endpoints. The bare receiver used a 720- or 721-bit integer value and the modulus. No public computation of the large ordinate was timed. A further orientation test at $5^2\cdot7\cdot11$ found all eight local sign vectors equally often. For one, two, and three independent discriminants the counts of unique-site patterns were $3/8$, $27/64$, and $147/512$. In 12 of the 64 two-discriminant patterns both individual tests selected a site but had no common selected prime. These finite tests use the same predicates as the theorem.
