# Two fully factored offsets in a prescribed residue class

For any composite \(N\ge4\) and any specified unit \(r\bmod N\), one can sample an integer \(D\equiv r\bmod N\) together with the complete prime factorizations of
\[
                      D-N,\qquad D+N.
\]
The numbers are positive, differ by exactly \(2N\), and have \(O(\log N)\) bits. The sampler takes polynomial expected bit time. It is uniform on an explicit subset of \([3N^{20},6N^{20})\) in the prescribed class. The subset occupies more than \(0.019\) of that class for every composite \(N\ge4\). It is defined by requiring a prime exceeding \(\sqrt{7N^{21}}\) in each offset. For a public square \(r=z^2\bmod N\), both factorizations can be released with the original conditional law of the private \(z\) intact.

The choice of a larger interval pays for the prescribed congruence in written bit length. The construction specializes the complementary-cofactor sampler for ordinary uniform moduli. [Ordinary two-offset law](uniform-moduli-with-two-factored-angular-offsets.md) · [Opposite signed Fourier readings](factored-opposite-angular-modes-from-two-spatial-readings.md)

## Density in a fixed progression

Let \(Y\ge N\) be an integer and fix \(1\le s\le Y^{1/20}\) and \(0\le r<s\) with \(\gcd(r,s,N)=1\). In the progression \(D\equiv r\bmod s,\ 3Y\le D<6Y\), write \(M\) for its size, \(M=3Y/s+O(1)\). Set \(m_+=D-N,\ m_-=D+N,\ L=\sqrt{7Ys}\). Let \(E\) require \((D,N)=1\) and a prime \(\ell>L\) dividing each \(m_\pm\), with a separate prime allowed for each sign. Such a prime occurs once and is unique in its offset since \(m_\pm<7Y\le L^2\).

Fix either sign. Every prime \(L<\ell\le Y/s\) is coprime to \(s\) and selects \(M/\ell+O(1)\) members of the progression, with absolute counting error at most one. By uniqueness we can add these counts. The marginal probability is at least
\[
 \sum_{L<\ell\le Y/s}\frac1\ell-\frac{\pi(Y/s)}{M}
        \ \ge\ \log(38/21)-o(1).
\]
Indeed partial summation of the prime number theorem gives the logarithm of \(\log(Y/s)/\log L\) up to \(o(1)\), uniformly here since \(L\ge\sqrt{7Y}\), \(\log(Y/s)\ge(19/20)\log Y\) and the logarithmic ratio stays bounded. At the upper allowed \(s\), \(\log L\le(21/40)\log Y+\tfrac12\log7\). The floor error is \(O(1/\log Y)\). Thus the two large-prime conditions hold together on a fraction at least \(2\log(38/21)-1-o(1)\). This uses the marginal counts for the actual fixed class. [Prime number theorem](https://dlmf.nist.gov/27.11)

A prime \(p\mid (s,N)\) never divides \(D\) by admissibility. For \(p\mid N\) with \(p\nmid s\) removing nonunits loses at most \(\sum_p(1/p+1/M)\). This explicitly controls the density whenever the uncovered input primes are sufficiently large, for instance after trial division through \(100\lceil\log_2(2N)\rceil^2\). In the main specialization \(s=N,\ Y=N^{20}\), every candidate is already a unit, regardless of the factorization of \(N\).

For the latter specialization there is also a finite bound. Write \(a=(21\log N+\log7)/2=\log L\), \(b=19\log N=\log(Y/s)\). Here \(M=3N^{19}\) exactly. By the explicit reciprocal-prime and prime-count inequalities of Rosser and Schoenfeld, each marginal probability exceeds
\[
     \log(b/a)-\frac{1}{2a^2}-\frac{1}{2b^2}-\frac{1.25506}{3b}.
\]
The reciprocal-prime upper bound applies since \(L>286\) at \(N\ge4\). All four terms in this expression are increasing functions of \(\log N\); at \(N=4\) its value exceeds \(0.5096\). Thus the two events hold together with probability greater than \(0.019\) for every such input. [Rosser and Schoenfeld, inequalities (3.6), (3.17), (3.18), pp. 69–70](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=6)

## Exact inverse sampler

In the general progression let \(g_+=(r-N,s),\ g_-=(r+N,s)\), where gcds are positive. To return the full factorizations, supply the factorizations of these two known divisors when they exceed one. At \(s=N\) they both equal one. For a successful \(D=r+st\), write \(m_\pm=g_\pm c_\pm\ell_\pm\). Since \(\ell_\pm>s\), it cannot divide \(s\). Both \(c_\pm\) lie between one and \(B=\lfloor\sqrt{7Y/s}\rfloor\). Moreover \((c_\pm,s/g_\pm)=1\), because \((m_\pm/g_\pm,s/g_\pm)=1\). Finally \((g_+c_+,g_-c_-)\le2\), since the common divisor of the two offsets divides \(2N\) and both are units modulo \(N\).

Put \(F=1+\lfloor\log_2 B\rfloor\). Independently propose each \(c\) by choosing a uniform bin \(i\in\{0,\ldots,F-1\}\), then a uniform factored integer in \([2^i,2^{i+1})\). Reject values exceeding \(B\). Every remaining integer has a known per-proposal subprobability \(\nu(c)=1/(F2^{\lfloor\log_2 c\rfloor})\ge1/(Fc)\). The factored bin can be drawn by constant-probability interval rejection from Kalai's sampler, with deterministic polynomial-time primality tests. [Kalai, *Generating Random Factored Numbers, Easily*](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

Require the two coprimality tests with \(s/g_\pm\) and the gcd bound of two just proved. The conditions \(g_\pm c_\pm\mid D\mp N\) now give one residue class each for \(t\):
\[
      (s/g_\pm)t\equiv -(r\mp N)/g_\pm \pmod{c_\pm}.
\]
Combine them by CRT, rejecting incompatible classes. Count the \(B_0\) solutions for \(t\) with \(3Y\le r+st<6Y\) by integer division. Restart if \(B_0=0\); otherwise draw one uniformly. Test that \(D\) is a unit modulo \(N\) and that the two residual quotients \(\ell_\pm=m_\pm/(g_\pm c_\pm)\) are primes with \(\ell_\pm^2>7Ys\). Each eligible \(D\) determines exactly one pair of residual cofactors \(c_\pm\).

Writing \(g=(c_+,c_-)\le2\), we have \(B_0\le 1+3Yg/(s c_+c_-)\). For the last coin accept with probability
\[
       \frac{B_0}{\nu(c_+)\nu(c_-)}\,\frac{s}{13Y F^2}.
\]
This ratio is at most one because \(c_+c_-\le 7Y/s\). The proposal probability \(\nu(c_+)\nu(c_-)/B_0\) times the coin is exactly \(s/(13Y F^2)\) for every eligible \(D\). The output therefore has the uniform law conditional on \(E\); the accepted prime quotients, the supplied \(g_\pm\), and the generated cofactors give both complete factorizations. At a fixed positive eligible fraction the mean number of proposals is \(O(\log^2(2Y))\). Euclidean arithmetic, exact rational coins, uniform interval draws, and certified primality testing have polynomial expected bit cost, including all rejections. In particular no integer up to the numerical modulus \(s\) is scanned.

## What the public congruence preserves

At \(Y=N^{20},\ s=N\), the cost bound holds uniformly in the prescribed unit \(r\). Given \(r=z^2\bmod N\), run a fresh copy at that *same* \(r\) until it outputs. The conditional distribution of its entire output given \(r,z\) depends only on \(r\). Thus even after revealing \(D\) and both factor lists, the conditional private-root law equals its original law given \(r\). If \(z\) was uniform among the unit roots, all four possibilities remain equiprobable on a product of two distinct odd primes. This concerns the output of the sampler; access to private randomness encoding \(z\) is unnecessary.

For a prescribed height \(H\), the two factorizations also supply fresh independent spatial Fourier readings conditional on either exact angular label \(+D\) or \(-D\), given \(D\). At \(s=N\), fixed moments of \(\tau(m_\pm)\) on the returned law are polynomial in \(\log N\). The dyadic proposal has polylogarithmic fixed divisor moments on each bin by \(\tau(c)^d\le\tau_{2^d}(c)\) and the elementary summatory estimate for ordered factorizations. Acceptance costs at most \(O(\log^2 N)\) in this moment bound and \(\tau(m_\pm)\le2\tau(c_\pm)\). Hence the all-frequency conditional sampler has polynomial expected bit cost in \(\log(2NH)\) averaged over the generated record. The distribution of \(D\) here is the specified arithmetic progression law. [High-frequency spatial sampler](high-angular-spatial-refresh-from-factored-offsets.md)

There is a direct test of square relations for these particular representatives. Each has an odd prime of exponent one above \(L\); the two in any one record are distinct because the offsets have gcd at most two. In a new record at *any* prescribed unit residue, a fixed prime \(\ell>L\) occurs in one of the two offsets with probability at most
\[
        \frac{2}{0.019}\left(\frac1\ell+\frac{1}{3N^{19}}\right).
\]
This follows by counting \(D\) in the prescribed class before conditioning on \(E\), since \(\ell>N\). The bound applies conditional on the entire past if the next residue is chosen adaptively and the next sampler has fresh randomness. Thus, over \(u\) such records at the fixed \(Y=N^{20}\), the probability that any distinguished prime occurs in another offset is \(O(u^2(L^{-1}+N^{-19}))\). A later distinguished prime can occur in an earlier offset only if it equals the latter's unique prime above \(L\). Outside the collision event, inspecting these prime valuations modulo two shows that the \(2u\) positive offsets have independent rational squareclasses. In particular every nonempty product of distinct returned offsets fails the ordinary integer-square test. This is the private-prime argument for the present prescribed-class law; a related count for two prime witnesses at the smaller scale uses a different modulus distribution. [Comparable-height opposite-mode source](factored-opposite-angular-modes-from-two-spatial-readings.md)

The congruence therefore supplies fully factored representatives and preserves a private root. A factoring application that uses the representatives still needs a way to obtain an independent root or another verifiable factor-producing event at sufficient joint probability.
