# A fixed balanced-divisor decision and noisy minimum heights

For odd \(M>1\), write \(a\parallel M\) if \(a\mid M\) and \((a,M/a)=1\). Let \(B(M)\) be the bit indicating whether \(M\) has a coprime factor pair whose larger member is at most four times its smaller member. Equivalently some unitary divisor lies in \([\sqrt M/2,2\sqrt M]\). Complete factoring reduces to this fixed bit on ordinary integers with a constant-factor increase in bit length, polynomially many queries, and expected polynomial bit work outside the queries. Conversely the full factorization suffices to compute the bit deterministically in polynomial time, even if the number of unitary divisors is large.

A second reduction uses numerical estimates of
\[
                       H_{\rm u}(M)=\tfrac12\min_{a\parallel M}(a+M/a).
\]
An additive error of \(C\ge1\) in \(H_{\rm u}(M)/\sqrt M\) suffices with \(O((1+C)\operatorname{polylog}(2n))\) additional bit work on an input \(n\), taking a common bound on \(C\) over the queries. An estimate need only be a number. The height is the least unit denominator of a nonaxial rational point on the scaled circle. The bit above equals the truth value of \(16H_{\rm u}(M)^2\le25M\). [Denominator and divisor identity](least-denominators-on-the-scaled-rational-sphere.md)

## Locating a divisor with the fixed bit

Strip 2 and 3, test primality, and process a perfect power by factoring its base and restoring multiplicities. A remaining composite \(n\) has at least two distinct prime factors. Its least unitary divisor \(d>1\) is proper, at least five and at most \(\sqrt n\). For any integer \(4\le b\le n\), choose distinct primes \(P,Q>4n\) satisfying
\[
                         b<2\sqrt{nQ/P}<b+1 .
\]
A coprime pair for \(nPQ\) whose ratio is at most four must separate the primes, since a factor containing both exceeds four times \(n\) and the other factor is at most \(n\). Thus the factor containing \(P\) is \(Pe\) with \(e\parallel n\). The ratio condition becomes
\[
                \tfrac12\sqrt{nQ/P}\le e\le 2\sqrt{nQ/P}.
\]
The real upper endpoint belongs to \((b,b+1)\) and the lower belongs to \((b/4,(b+1)/4)\). Hence the integer points are precisely those in \((b/4,b]\), including when \(4\mid b\). The single bit \(B(nPQ)\) decides whether this interval contains any unitary divisor of \(n\).

For the primes use \(S=n^{12}\), \(T=4nS/(b+1/2)^2\) and \(\eta=1/(100n)\). Sample \(Q\in[S,(1+\eta)S]\) and \(P\in[T,(1+\eta)T]\), excluding \(Q\) when sampling \(P\). The ratio of \(2\sqrt{nQ/P}\) to \(b+1/2\) lies between \((1+\eta)^{-1/2}\) and \((1+\eta)^{1/2}\), so its absolute displacement from \(b+1/2\) is less than \((b+1/2)\eta<1/2\). Each interval has rational endpoints. The bit length of \(nPQ\) is \(O(\log n)\).

For either lower endpoint \(x\), \(n^{11}\le x\le4n^{13}\), and the interval width \(x/(100n)\) exceeds \(x^{3/4}\) for all sufficiently large \(n\). The unconditional prime number theorem for short intervals gives density \(\gg1/\log x\) uniformly here. In the von Mangoldt formulation the total contribution from higher prime powers is \(O(\sqrt x\log^2 x)\), negligible at this width. Excluding one prime preserves the density bound. Draw uniform integers with replacement and apply deterministic primality tests. Cap each search at \(\lceil\log_2(2n)\rceil^3\) attempts. On exhaustion or an empty interval, factor the residual \(n\) by trial division. The conditional failure probability per search is \(\exp[-\Omega((\log n)^2)]\) for sufficiently large \(n\), so this fallback has polynomial expected cost even after all the searches. It also handles the finitely many smaller inputs without a supplied asymptotic cutoff. [Huxley, *On the difference between consecutive primes*](https://doi.org/10.1007/BF01418933) · [Bazzanella, introduction, equation (1) and the uniform range](https://doi.org/10.1017/S1446788709000020)

Scan \(b=4,16,64,\ldots\) until the first occupied interval. Its endpoint satisfies \(b<4d\le4\sqrt n\le n\) on these residual composites. For integers \(t\) between \(b/4\) and \(b\), the lower endpoint \(t/4\le b/4<d\); every such query in the bisection has \(t\ge4\) and excludes 1. It answers exactly whether \(d\le t\). Recover and verify \(d\), then recurse. There are \(O(\log n)\) bit queries per split.

## Ordinary multiplication-table membership

The bit reduction also works if the two factors may have a common prime. Equivalently, the input is the single odd integer \(M\), and the question is whether \(M\) appears in the multiplication table of side \(\lfloor2\sqrt M\rfloor\). A product equal to \(M\) with both factors at most \(2\sqrt M\) automatically has both factors at least \(\sqrt M/2\). In the padded query the two large primes still separate and each occurs to exponent one. The divisor \(e\) now ranges over all divisors of \(n\). The same search returns its least prime divisor. In the reverse algorithm below use one item for every prime occurrence instead of one item per prime-power block. The score and bit bounds persist since the product of all the items is still \(M\). This is an individual decision problem. Estimates for the number of distinct entries in a multiplication table describe a distribution over inputs. [Ford on integers with a divisor in a dyadic interval](https://arxiv.org/abs/math/0607473)

The moving ratio of the two known primes here implements an interval test. Two primes of nearly equal size also support a different reduction using a single bit of the binary exponent of the minimum height. [Exponent-parity reduction](exponent-parity-of-the-unitary-closest-divisor-height.md)

## Slopes from approximate numerical heights

For the same residual \(n\) take \(P=3^j\), \(j\ge1\). The unitary divisors of \(n^2\) are exactly \(e^2\) for \(e\parallel n\), and the full power of 3 goes to one side. Hence
\[
             2H_{\rm u}(n^2P)=\min_{e\parallel n}\{P e^2+(n/e)^2\}.
\]
The line of the least \(d>1\) meets the line for \(e=1\) at \(P=n^2/d^2\), lying below for smaller \(P\). For \(e>d\) the crossing is at \(n^2/(d^2e^2)\), with the line for \(d\) below for larger \(P\). Thus \(d\) minimizes throughout \([n^2/d^4,n^2/d^2]\).

The largest power of three \(P\le n^2/(3d^2)\) exceeds \(n^2/(9d^2)\). It is at least 3 on the residual inputs, and \(d\ge5\) puts both \(P\) and \(3P\) in the displayed interval. At this pair the unnormalized height difference is exactly \(Pd^2\). Try all adjacent powers with \(3\le P\le n^2\); their arguments are at most \(3n^4\). If the two approximate heights have absolute errors at most \(C\sqrt M\) at their respective arguments, their difference divided by \(P\) is a number \(Y\) satisfying, on the good pair,
\[
           |Y-d^2|\le(1+\sqrt3) Cn/\sqrt{P}<3(1+\sqrt3) C d .
\]
When \(Y\ge0\), divide by \(d+\sqrt Y\). When \(Y<0\), use \(d^2\le |Y-d^2|\). In either case \(\sqrt{\max(0,Y)}\) differs from \(d\) by at most \(3(1+\sqrt3)C\). Enumerate integers within that distance, allowing two extra units for arithmetic rounding and intersecting the range with \([2,n-1]\). Retain only verified proper divisors. For normalized readings, round the reading to an integer, clip it to \([0,M]\), and multiply by \(\sqrt M\) to absolute error at most one. This enlarges \(C\) by at most two. Ordinary binary readings of \(O(\log M+\log(2+C))\) bits suffice. Recursing on verified factors preserves a work bound of \(\exp(O(L^{1/4}(\log L)^{3/4}))\) if the oracle fits this bound and so does \(C\), where \(L\) is the original input bit length.

## Both readings from the prime factors

Given the full prime-power blocks \(u_i\) of \(M\), let \(L=\operatorname{bitlength}(M)\) and choose an integer \(K\ge1\). Give each item score \(s_i=\operatorname{bitlength}(u_i^K)-1\). For each reachable score sum retain the smallest and largest product of a subset with that score. Start with 1 at score zero. Including or skipping each positive item gives both extrema by integer comparisons and multiplication. There are at most \(1+KL\) scores, and every integer used has \(O(1+KL)\) bits.

For score \(s\), the base-two logs of the products lie between \(s/K\) and \((s+L)/K\). In a bin on one side of \(\sqrt M\), the endpoint nearest \(\sqrt M\) minimizes \((a+M/a)/2\) in that bin. If the extrema straddle \(\sqrt M\), every product in the bin is within the factor \(2^{L/K}\) of \(\sqrt M\). Its height is at most \(\sqrt M\cosh((\log 2)L/K)\). Minimize over all endpoints to obtain an attained height \(H'\). Either the true minimum is an endpoint height, or
\[
       0\le H'-H_{\rm u}(M)\le
               \sqrt M\,[\cosh((\log 2)L/K)-1].
\]
At \(K=L\) the bracket is \(1/4\). This same table decides \(B(M)\) exactly. In a straddling bin either endpoint is within a factor of two of \(\sqrt M\); in a one-sided bin the nearest endpoint suffices. Test \(16H'^2\le25M\) in integer arithmetic. More generally for \(0<\epsilon\le1\), taking \(K\ge L/\sqrt\epsilon\) bounds the bracket by \(\epsilon/4\) by the power series for \(\cosh\). Taking the ceiling gives polynomial work in \(L\) and \(1/\sqrt\epsilon\). The desired cost for either reading on arbitrary unfactored inputs remains open.
