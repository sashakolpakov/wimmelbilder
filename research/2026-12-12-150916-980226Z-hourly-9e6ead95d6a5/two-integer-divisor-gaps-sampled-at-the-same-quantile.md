# Two integer divisor gaps sampled at the same quantile

Alexander Kolpakov — Thanksgiving 2026

Let \(n\) be composite with \(\gcd(n,6)=1\), let \(p\) be its least prime factor and set \(q=n/p\). At address \(n-1\), the consecutive native divisors of \(n\) are \(q,n\); for the modulus \(3n\) they are \(3q,n\). For the second assertion, reciprocals of divisors immediately below \(n\) must be strictly greater than 3. The smallest such divisor of \(3n\) is \(p\), since \(3\nmid n\). Both uniform integer-site marginals can be sampled in expected polynomial bit work using \(n\) alone. This note identifies a two-site coupling from which two integer tests recover a proper factor with probability at least \(1/2\). It also gives an exact, polynomial-cost common-quantile coupling for scaled terminal intervals.

## Keeping the upper endpoint fixed

Use one continuous uniform rank \(U\in[0,1)\) for the two sites:
\[
       X_a=a q+\lfloor(n-aq)U\rfloor,\qquad a\in\{1,3\}.
\]
Only \(n,X_1,X_3\) are supplied to the decoder. Set \(w_a=n-X_a\) and compute the rational
\[
              \widehat q=\frac{n(w_1-w_3)}{3w_1-w_3}.
\]
Test the floor and ceiling for proper divisibility into \(n\). On a malformed pair with a nonpositive denominator the decoder can return failure.

On the stated law put \(V=1-U\). Then \(w_a=\lceil(n-aq)V\rceil=(n-aq)V+\varepsilon_a\), with \(0\le\varepsilon_a<1\). The positive integers \(w_1\ge w_3\) give a positive denominator. Direct cancellation yields
\[
       \widehat q-q=
       \frac{(n-3q)\varepsilon_1-(n-q)\varepsilon_3}
            {2nV+3\varepsilon_1-\varepsilon_3}.
\]
The numerator has absolute value strictly less than \(n-q\). On \(U\le1/2\) the denominator is greater than \(n-1\), so \(|\widehat q-q|<1\) and the candidates include \(q\). This proves the probability claim for all multiplicities of native primes. A source within total variation \(\delta<1/2\) of this **joint** law retains success probability at least \(1/2-\delta\). Independent repetitions give constant expected attempts when \(\delta\) is bounded away from \(1/2\). Stripping 2 and 3, testing primality, and repeating verified splits reduces general factorization to such a source on composite cofactors.

## What common proposal randomness gives

For either \(a=1,3\), propose \(x\) uniformly from \(0,\ldots,n-1\). Reject zero. At a positive \(x\), accept if no divisor \(u\mid n\) lies in \(2\le u\le\lfloor(an-1)/x\rfloor\), clipping at \(n\). This is exactly \(x\ge aq\). Acceptance has probability \(1-a/p\ge2/5\); the harmonic sum over the original proposal bounds the mean number of trial divisions per attempt by \(O(1+a\log n)\). Thus each exact marginal is inexpensive on the unfactored input. This specializes the reciprocal terminal-site sampler. [Earlier divisor-gap sampling proof](https://github.com/sashakolpakov/wimmelbilder/blob/0627d3bc79b9b1e92423043d31d88ddd03c07552/research/2026-12-12-145551-442053Z-hourly-8b8d492a7603/exact-nearby-angular-reports-at-lower-divisor-gap-addresses.md).

Feed the same infinite proposal stream to both rules and return each rule's first accepted site. The outputs are equal exactly when the first accepted site for \(a=1\) already lies in \([3q,n)\). Their equality probability is \((p-3)/(p-1)\). Under a common physical rank, equality of the two rounded deficits requires \(2qV<1\), since two real numbers with equal ceilings differ by less than one. Its probability is therefore at most \(1/(2q)\). The distance between these two explicit joint laws is at least
\[
                       \frac{p-3}{p-1}-\frac{1}{2q}.
\]
This comparison establishes which correlation the receiver uses. It gives no computational lower bound on other constructions of the common-rank law.

## Scaling both endpoints

Let \(c\ge2\) be an integer whose prime factors are all at least \(p\). One unconditional public choice is \(c=n\). At the respective terminal addresses \(n-1,cn-1\), the relevant intervals are \([q,n)\) and \([cq,cn)\). Draw the first site \(X\) by the preceding marginal sampler and draw \(J\) independently and uniformly from \(0,\ldots,c-1\). Return
\[
                              (X,\ cX+J).
\]
This is exactly the common-quantile law. For a uniform \(U\), the integer and fractional parts of \((n-q)U\) are independent, and the fractional part is uniform on \([0,1)\). Its first base-\(c\) digit supplies \(J\). The algorithm takes expected polynomial work in \(\log n+\log c\). The same digit argument applies whenever a second integer interval is a known positive integral scaling and integer translation of the first. The fixed-upper-endpoint construction above changes the length by an amount depending on \(q\).

## Finite controls

The registered checker determined both divisor gaps independently on 168 composites and integrated the discrete common-rank law over all 117,792 intervals on which its two outputs were constant. It checked both neighboring integer candidates on 59,064 first-half intervals or boundary cases. The lowest exact probability of returning a verified divisor in these fixtures was \(157/186\), at \(n=961\); the theorem uses only the uniform lower bound \(1/2\). The same suite checked 196,548 marginal proposal decisions and 192 additional seeded ranks. A separate registration verified the scaled sampler by enumerating all 56,708 fine rank intervals across 18 configurations. The fixed-upper-endpoint tests use reference factors to generate the common rank; the decoder and the scaled terminal construction require only their stated public inputs.
