# Short factorial and geometric multiples of divisor sums

A written positive multiple of \(\sigma(N)=\sum_{d\mid N}d\) is enough for the existing Bach–Miller–Shallit receiver, with its actual bit length charged. Short factorial products give such multiples on a smoothness condition. A single infinite family of odd semiprimes defeats all adaptive products built from bounded-degree polynomial and geometric factors of the sizes below. [Existing receiver and its bit cost](weighted-divisor-coefficients-and-singleton-primes.md)

Write \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). For a public integer \(B\ge2\) put \(n=\lceil\log_2 N\rceil\) and \(M_B=(B!)^{2n}\). Each prime \(r\le B\) has \(v_r(M_B)\ge2n\), which is sufficient for its part of \(\sigma(N)\) since \(\sigma(N)\le N^2\). Thus \(M_B\) is a multiple of \(\sigma(N)\) exactly when every prime divisor of \(\sigma(N)\) is at most \(B\). The written length is \(O(nB\log B)\). Ordinary multiplication and powering cost polynomial bit work in \(B,n\), hence \(\exp(O(Q_N))\) when \(B\le\exp(CQ_N)\) for a fixed \(C\). Geometric products in base \(N\) can cover some additional primes by order conditions already analyzed in the public-exponent construction. [Public exponents and order coverage](public-exponents-in-quadratic-norm-groups.md)

## One simultaneous counterfamily for the bounded factors

Fix an integer \(d\ge1\), a constant \(C>0\), and a parameter rule \(B(N)\le\exp(CQ_N)\). Consider the following integer factors evaluated at \(N\).

- \(P(N)\), where \(P\) is a nonzero polynomial of degree at most \(d\) with integer coefficients of magnitude at most \(B(N)\).
- \(P(N)^j+1\) and \(P(N)^j-1\), with the same polynomial and an integer exponent \(1\le j\le B(N)\). Omit identically zero polynomial factors, including the constant cases such as \(1^j-1\).

For infinitely many \(N=pq\) with distinct odd primes \(p,q>B(N)\), there is a prime \(\ell\mid\sigma(N)\) that divides none of these values. Consequently any positive integer formed using products, powers, exact quotients, gcds or lcms of the listed factors omits \(\ell\). The same conclusion holds if the factors or operations are chosen using \(N\) or previous values, since the prime is absent from every allowable factor at those inputs.

For the proof take \(X\) large and \(H=\lfloor X^{1/[4(d+3)]}\rfloor\). First exclude the primes dividing a nonzero integer \(c^j\pm1\), for any integer \(|c|\le H\) and \(1\le j\le H\). The product of the absolute nonzero values has logarithm \(O(H^3\log(2H))\), by counting \(O(H^2)\) terms of at most \(O(H\log(2H))\) bits. Its number of prime divisors is at most this order. The prime number theorem gives \(\gg X/\log X\) primes in \([\sqrt X,X]\), so some prime \(\ell\) in this interval remains. Also \(\ell>H\), which makes every nonzero constant \(c\) of magnitude at most \(H\) a unit modulo \(\ell\). [Prime number theorem, §16.2](https://math.mit.edu/classes/18.785/2021fa/LectureNotes16.pdf#page=3)

There are \(O_d(H^{d+1})\) nonconstant polynomials with coefficients in \([-H,H]\) and degree at most \(d\). Each has leading coefficient nonzero modulo \(\ell\). Thus the corresponding \(P\) and \(P^j\pm1\) remain nonzero polynomials modulo \(\ell\), of degrees at most \(d\) and \(dj\). The union of their root sets over all \(P\) and \(j\) has cardinality at most
\[
        O_d(H^{d+1})\left(d+2d\sum_{j=1}^{H}j\right)
              =O_d(H^{d+3})=O_d(X^{1/4}).
\]
Since \(\ell\ge\sqrt X\), choose a residue \(t\) outside this union and outside \(\{0,1\}\), and take \(2\le t\le\ell-1\). Every permitted constant or nonconstant factor with cutoff \(H\) is nonzero at \(t\) modulo \(\ell\).

By Linnik's theorem, there are primes \(p,q\le A\ell^{2L}\) in the respective classes
\[
                   p\equiv2\ell-1\pmod{\ell^2},
             \qquad q\equiv2\ell-t\pmod{\ell^2},
\]
for absolute constants \(A,L\). These are distinct reduced classes and their positive representatives exceed \(\ell\). Therefore \(p,q>\ell\) are distinct, \(N=pq\equiv t\pmod\ell\), and
\[
            \ell^2<N\le A^2\ell^{4L},\qquad
            \ell\mid p+1\mid(p+1)(q+1)=\sigma(N).
\]
The bounds yield \(\log N=\Theta(\log X)\) and \(B(N)=X^{o(1)}<H\) for all sufficiently large \(X\). Thus every factor allowed at this \(N\) is an \(\ell\)-unit. All the permitted operations preserve this property where defined, including quotients that give integers. The inputs are unbounded as \(X\) grows. These existence arguments give no bound on \(p/q\). [Linnik bound as stated by Xylouris](https://arxiv.org/abs/0906.2749)

The scope includes short rising and falling factorials in affine forms of \(N\), and binomials \(\binom{aN+b}{k}\) with \(|a|,|b|,k\le\exp(O(Q_N))\) and nonzero integer value. Expand the latter into linear numerator factors \(aN+b-j\) and constant denominator factors up to \(k\). A fixed enlargement of the coefficient bound absorbs the shifts. For a geometric factor the cutoff is on the numerical exponent \(j\), which also bounds its written bit length by \(O(j(\log N+\log(2B(N))))\) at fixed degree. A bound on the bit length of a symbolic \(j\) alone would allow much larger factors.

The result concerns full multiples assembled with the stated operations. General sums of intermediate values, modular reductions, arithmetic of increasing polynomial degree, and direct uses of compact but unwritten powers are outside this model. Acquiring a written full multiple from arbitrary unfactored \(N\) at the required cost remains open.
