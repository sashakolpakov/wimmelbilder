# Recovering a short polynomial relation that distinguishes a prime

Let \(N=pq\) and \(0\le x<N\) be public. Suppose some prime \(\ell\mid N\) satisfies \(\ell\ge N^\beta\), and a primitive irreducible integer polynomial \(f\) of fixed positive degree \(k\) satisfies \(\ell\mid f(x)\) and \(N\nmid f(x)\). Let \(M(f)=|a_k|\prod_j\max(1,|\alpha_j|)\) be its Mahler measure, where \(a_k\) is its leading coefficient and \(\alpha_j\) are its complex roots. For any fixed \(\beta>0\) and any fixed \(\gamma<\beta^2/(2k)\), the promise \(M(f)\le N^\gamma\) suffices to find a proper divisor of \(N\) in polynomial bit time, given only \(N,x\) and the fixed parameters.

Use the [multiplicity lattice for a scalar reading](folded-resultants-and-short-local-ratios.md). For integers \(1\le m\le d\), apply LLL to the coefficient basis \(N^{(m-i)_+}(T-x)^i,\ 0\le i\le d\). Its determinant is \(N^{m(m+1)/2}\), so it supplies a nonzero integer polynomial \(P\) with
\[
            \|P\|_1\le \sqrt{d+1}\,2^{d/4}
                          N^{m(m+1)/(2(d+1))}.
\]
Here is an elementary local proof sufficient throughout the advertised parameter range. The Mahler bound implies \(|a_k|\le M(f)<\ell\) when \(0<\beta\le1\). Thus every root of \(f\) in \(\overline{\mathbb Q}_\ell\) is integral. Normalize valuations by \(v(\ell)=1\). Since \(f(x)\) vanishes modulo \(\ell\),
\[
           \sum_{j=1}^k\min(1,v(\alpha_j-x))\ \ge\ 1 .
\]
Indeed all valuations are nonnegative and their sum equals \(v(f(x))\); a single term of size at least one suffices. Allow \(v(0)=+\infty\). Every lattice basis polynomial evaluated at \(\alpha_j\) has valuation at least \(m\min(1,v(\alpha_j-x))\). Integer linear combination preserves that lower bound. Taking the product shows that \(\ell^m\) divides the integer \(\operatorname{Res}(f,P)\), even for repeated residual roots.

Over the complex numbers,
\[
                  |\operatorname{Res}(f,P)|\le M(f)^d\|P\|_1^k .
\]
Hence a zero resultant follows as soon as the right-hand side is less than \(N^{\beta m}\). With \(m/d\) tending to \(\beta/k\), the limiting strict inequality on \(\log_N M(f)\) is \(\gamma<\beta^2/(2k)\). Choose sufficiently large fixed \(m,d\) to preserve the strict gap for all sufficiently large inputs. The fixed finite initial range can be treated directly. Factor \(P\) over \(\mathbb Q\), and test the gcd of \(N\) with each primitive irreducible factor evaluated at \(x\). The factor \(f\) occurs in the list. Both the lattice and rational polynomial factorization operate in polynomial bit time. [Lenstra, Lenstra and Lovász](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf)

## Frequency in the independent folded measurements

At the larger prime of a balanced pair the exponent supplied by this unscaled decoder approaches \(1/(8k)\). The number of degree-\(k\) primitive polynomials with Mahler measure at most \(B\) is \(O_k((1+B)^{k+1})\), since the coefficient bounds are \(|a_i|\le\binom{k}{i}B\). Each polynomial has at most \(k\) roots modulo \(p\), since primitivity excludes an identically zero polynomial modulo a prime. For the [generic folded scalar](independent-linear-folded-measurements.md), each residue has mass \(O(p^{-1/2})\). This gives the joint occurrence bound
\[
   O_k\big((1+B)^{k+1}p^{-1/2}\big)
\]
before charging the two exceptional folded levels. It applies to a ratio of independent readings by conditioning on a nonzero denominator. At \(B=N^{1/(8k)}\), this is \(O_k(p^{-(k-1)/(4k)})\) for \(p\ge\sqrt N\) and \(k\ge2\). For two linearly independent linear combinations of independent readings with an invertible two-column minor, condition on all but two pivots. A nonexceptional projective slope has atom \(O(p^{-1/2})\) by conditioning on one pivot after translating them; a zero or a pole of the pivot ratio has the same bound, up to the exceptional masses. The same finite-degree counting argument applies to those overlapping rows. This prices the stated height promise on that particular source. Finding a source with a frequent one-prime polynomial relation remains an independent requirement.

## Several distinct readings of the same polynomial

Suppose \(s\le k\) public scalars \(x_1,\ldots,x_s\) are distinct modulo \(\ell\), all satisfy \(f(x_i)=0\bmod\ell\), and at least one separates the two primes. Put \(U(T)=\prod_i(T-x_i)\). For \(d\ge sm\), use the monic-degree-ordered factors
\[
  N^{(m-\lfloor j/s\rfloor)_+}U^{\lfloor j/s\rfloor}T^{j\bmod s},
                \qquad 0\le j\le d .
\]
The determinant is \(N^{s m(m+1)/2}\). When \(M(f)<\ell\), all roots of \(f\) are \(\ell\)-adically integral and the leading coefficient is a unit. A given root \(\alpha\) can have \(v(\alpha-x_i)>0\) for at most one \(i\). Therefore the single-residue argument yields
\[
     \sum_{\alpha:f(\alpha)=0}\min(1,v(U(\alpha)))\ \ge s,
\]
counting multiplicities. Each lattice polynomial evaluated at \(\alpha\) has valuation at least \(m\min(1,v(U(\alpha)))\). Thus \(\ell^{sm}\mid\operatorname{Res}(f,P)\). The same archimedean calculation permits any fixed Mahler exponent
\[
               \gamma<s\beta^2/(2k).
\]
Indeed \(m/d\) can approach \(\beta/k\) with \(sm\le d\), and the limiting objective is \(s\beta(m/d)-ks(m/d)^2/2\). The promised range guarantees \(M(f)<\ell\). After rational factorization, test each candidate at each received scalar, retaining any proper gcd. All operations have polynomial bit cost for fixed parameters. If only an unordered menu of \(\exp(O(Q_N))\) scalars is supplied, exhaustive testing of its \(s\)-tuples also has quarter-exponent cost for fixed \(s\).

This calculation quantifies an advantage of acquiring genuinely related readings. For example, two distinct local roots of the same cubic at the larger prime permit every fixed height exponent below \(1/12\), versus \(1/24\) for one root in this decoder. If the readings are independent generic folded samples, a union over polynomials at \(B=N^{s/(8k)}\) instead gives \(O_{k,s}(B^{k+1}p^{-s/2})=O_{k,s}(p^{-s(k-1)/(4k)})\) on the generic event at the larger prime. Exceptional samples retain their original charge. Producing the common-root event at adequate frequency, with at least one root distinguishing the primes, is a concrete source condition.
