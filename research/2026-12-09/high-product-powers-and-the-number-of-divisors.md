# High product powers on the full box and the number of divisors

For binary integers \(N\ge4,\ E\ge1\), put

\[
 Z(N,E)=\sum_{\substack{2\le x,y<N\\xy\ge N}}(N/(xy))^E .
\]

At \(E\ge cN\ln N\) for any fixed \(c>0\), a relative approximation scheme for this global scalar is polynomial-time equivalent to a relative approximation scheme for the ordinary divisor count \(\tau\). On promised semiprimes there is a deterministic FPTAS without knowing either prime. A separate two-query reduction shows that fixed-factor estimates on general composite inputs determine the number \(\omega(N)\) of distinct prime divisors. These statements use both orientations of every pair, the full box, equal powers, and no marks. The same divisor multiplicities occur in the moderate-exponent estimate. [Moderate powers and the divisor error term](canonical-product-powers-and-the-divisor-error-term.md)

## A finite tail estimate

Choose a fixed integer \(d\ge\max(1,1/c)\), so \(E\ge N\ln N/d\). Define the integer constants

\[
 g=8d,\qquad C_d=g^{\,2^g},\qquad K_d=24dC_d+1+(8d)^3 .
\]

For every positive integer \(n\), \(\tau(n)\le C_dn^{1/g}\). For primes \(p\ge2^g\) one has \(v+1\le2^v\le p^{v/g}\). For \(p<2^g\), write \(v=gj+r,\ 0\le r<g\). Then \(v+1\le g(j+1)\le g2^j\le gp^{v/g}\). Multiply over the prime powers in \(n\), paying the factor \(g\) fewer than \(2^g\) times.

Use a deterministic polynomial-time primality test. Set \(n_0=N\) for composite \(N\), and \(n_0=N+1\) for prime \(N\). In the second case \(N\ge5\) is odd, \(N+1\) is composite, and its nontrivial proper divisors lie between 2 and \((N+1)/2<N\). The first occupied product thus has \(D_0=\tau(n_0)-2\ge1\) ordered pairs in both cases. With \(W_0=(N/n_0)^E\) we have

\[
 Z(N,E)=W_0(D_0+T),\qquad 0\le T\le K_d N^{-1/g}. \tag{1}
\]

For \(1\le j\le n_0\), the multiplicity at \(n_0+j\) is at most \(\tau(n_0+j)\le2C_dN^{1/g}\) because \(2n_0\le3N\). Its weight relative to \(W_0\) is at most \(\exp(-Ej/(2n_0))\le N^{-j/(3d)}\), using \(\ln(1+j/n_0)\ge j/(2n_0)\). Moreover \(1-N^{-1/(3d)}\ge1-2^{-1/(3d)}\ge1/(12d)\), by \(1-e^{-t}\ge t/2\) for \(0\le t\le1\). Summing the geometric series bounds these terms by \(24dC_dN^{-5/(24d)}\le24dC_d N^{-1/g}\). For \(j>n_0\) the rescaled weight is at most \(2^{-E}\), with fewer than \(N^2\) sites. If \(N\ge8d\) then \(E\ln 2\ge4\ln N\), giving at most \(N^{-2}\). If \(N<8d\), use \(N^2\le(8d)^3N^{-1/g}\). This proves (1) even when the prime-input scale \(W_0\) is extremely small.

## Relative approximation in both directions

Take \(0<\varepsilon\le1/2\) rational. Compare \(N\le(8K_d/\varepsilon)^g\) exactly. If it holds, the fewer than \(N^2\) sites can be enumerated, testing \(xy\ge N\) exactly and summing positive terms to relative accuracy \(\varepsilon\). This costs polynomial work in the input length and \(1/\varepsilon\) for fixed \(d\). Trial division also suffices to compute \(\tau(N)\) on this branch.

Otherwise \(T<\varepsilon/8\). A relative \(\varepsilon/16\) estimate of \(\tau(n_0)\) gives, after subtracting two, absolute error at most \(3\varepsilon D_0/16\), since \(D_0\ge1\). It estimates \(D_0+T\) to relative error at most \(5\varepsilon/16\). Multiplying by \(W_0\) to relative error at most \(\varepsilon/8\) gives relative error below \(\varepsilon\), with slack for rounding. This prices the forward scheme at every allowed binary \(E\).

Conversely, to estimate \(\tau(N)\), handle \(N<4\) and primes directly. On composites apply the same small-\(N\) test and fallback. On the other branch choose the explicit exponent \(E=160D N\operatorname{bitlen}(N)\) for fixed integer \(D\ge\max(1,c)\), and request relative accuracy \(\varepsilon/8\). Here \(W_0=1\). Adding two to the estimate has absolute error at most \((\varepsilon/8)(D_0+T)+T<\varepsilon\tau(N)\). This proves the equivalence for deterministic FPTAS existence and also preserves a specified success probability for the single approximation call. The fixed exponent rule already suffices for the reverse reduction.

Answers use a mantissa and a signed binary exponent. Compute \(W_0\) from \(E\log_2(N/n_0)\) with guard bits for \(E\) and \(1/\varepsilon\). When enumerating, the logarithm of any weight has magnitude \(O(E\log N)\), hence its integer part has \(O(\log(E+1)+\log\log(N+2))\) bits. Use directed rounding of powers and positive additions, for example with relative error \(O(\varepsilon/N^2)\) per operation and a sufficiently small absolute constant. This needs \(O(\log N+\log(1/\varepsilon))\) mantissa bits plus evaluation guards. Large exponent gaps permit rounding away the smaller summand within that budget. Raw sums of \((xy)^{-E}\) can be rescaled by \(N^E\) in log scale, paying guard bits for \(E\) and the returned exponent.

On a promised product of two primes a perfect-square test distinguishes repeated from distinct primes. The exact \(D_0\) is respectively 1 or 2. Use this value in the forward scheme, including its small-\(N\) fallback at tighter tolerances. This gives an FPTAS for the full-box scalar on both types of semiprime. Restricting an operand to an interval can change the leading coefficient.

## Two fixed-factor estimates recover the number of distinct primes

Shallit and Shamir proved that an exact divisor-count oracle gives the Möbius function, and more generally permits computing functions determined efficiently by the multiset of prime exponents. Here the input to the decoder is two coarse multiplicative estimates of high-exponent sums, with an additional accuracy requirement below for squarefreeness. [Shallit and Shamir, *Number-theoretic functions which are equivalent to number of divisors*](https://doi.org/10.1016/0020-0190(85)90084-5)

Suppose an oracle estimates \(Z(M,E)\) within a known fixed two-sided factor \(C\ge1\). Use the high exponent rule \(E=160D M\operatorname{bitlen}(M)\) above. For any composite \(M\) it gives

\[
 \tau(M)-2\le Z(M,E)<\tau(M)-2+1/100 ,
\]

because the total from \(xy\ge M+1\) is at most \(M^2\exp(-E/(2M))<1/100\). [Coordinate-power bound on the proper box](two-affine-powers-on-one-convex-hyperbola-cap.md)

For \(N\ge2\), write \(L=\operatorname{bitlen}(N)\), \(k=100L\). Choose a fixed integer \(b\ge16(C+1)^6\). Query \(M_1=N^k\) and \(M_2=N^{bk}\), both composite. Write \(t_i=\tau(M_i)\) and \(r=\omega(N)\). Since \(t_i\ge k+1\), the two true scalars are between \(0.98t_i\) and \(t_i\). For positive prime exponents \(v_p\) of \(N\),

\[
 \frac{t_2}{t_1}
 =b^r\prod_{p\mid N}\frac{1+1/(bk v_p)}{1+1/(k v_p)}
 \in [b^r e^{-r/k},\,b^r]\subseteq[b^r e^{-1/100},\,b^r].
\]

Thus the ratio of the two estimates lies between \(0.98e^{-1/100}b^r/C^2\) and \(C^2 b^r/0.98\), even for errors in opposite directions. This puts it between \(b^r/(2C^2)\) and \(2C^2 b^r\). Since \(\sqrt b\ge4(C+1)^3>4C^2\), rounding its base-\(b\) log to the nearest integer gives \(r\). One may instead compare the squared ratio with \(b^{2j+1}\) for \(0\le j\le L\), with room for an additional factor \(1.1\) of numerical error before squaring.

With a further 10%-relative estimate on a composite \(N\) itself at the same exponent rule, squarefreeness follows. Add two to this estimate. If \(N\) is squarefree, \(\tau(N)=2^r\) and the result is at most \(1.1\tau(N)+0.011<1.2\,2^r\). If a prime is repeated, \(\tau(N)\ge(3/2)2^r\) and the result is at least \(0.9(\tau(N)-2)+2>1.2\,2^r\). Compare at \(1.2\,2^r\). Primes are squarefree directly. For randomized oracles all the required answers must be accurate simultaneously, obtainable with fixed confidence by independent median amplification from per-call success above \(1/2\) with a fixed positive margin.

The enlarged arguments and their requested exponents each have \(O(bL^2+\log(D+1))\) bits. They can be written with polynomial bit work for fixed \(b,D\). This preserves polynomial time. A subexponential bound in the original input length must be recomputed at \(O(bL^2)\) bits. The scalar reductions return a relative divisor count, a distinct-prime count, or a squarefreeness decision under their respective premises. Reconstructing the individual prime factors would require a further result.
