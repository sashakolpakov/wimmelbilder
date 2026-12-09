# Projected square coincidences at prescribed content

At replica power \(m=1\) the all-low marginal is exactly uniform modulo every odd \(n>1\). Indeed, on each whole prime power \(D\) the local row sum of \(\cos^2\) on the complete digit grid is \(D/2\), independently of the row. For two independent root lows \(u,v\), the words \(x=u-v,\ y=u+v\bmod n\) are therefore independent uniform residues. Square coincidence \(u^2=v^2\bmod n\) is exactly \(n\mid xy\). Sampling an unconditioned coincidence bit takes two uniform words and a modular multiplication. We consider the normalized law after imposing coincidence and a supplied content \(g=\gcd(x,y,n)\). [Complete local row sum](sampling-the-globally-tilted-common-low-at-binary-power.md#the-local-row-law)

## Exact stratum masses

Supply any \(g\mid n\), put \(L=\lceil\log_2(2n)\rceil\), and compute
\[
 d=n/g,\qquad M=d/\gcd(d,g),\qquad d_1=\gcd(d,M^L),\qquad d_0=d/d_1 .
\]
The gcd with \(M^L\) selects the whole powers in \(d\) supported on primes of \(M\). No list of those primes is required. After both words are multiples of \(g\), write \(x=ga,\ y=gb\). Before the remaining tests \(a,b\) are uniform modulo \(d\). The tests are \(\gcd(a,b,d)=1\) and \(M\mid ab\). Their original joint stratum, including the initial multiples, has probability
\[
 {\cal P}_g=\frac{2^{\omega(M)}}{g^2 M}\,
     \frac{\varphi(M)}{M}
     \prod_{p\mid d_0}(1-p^{-2}).                                   \tag{1}
\]
In fact at \(p^e\parallel d\), with \(p^\ell\parallel M,\ \ell>0\), the two disjoint orientations are equally likely. In one, \(a\) is a unit and \(p^\ell\mid b\); in the other, their roles are exchanged. Together these have probability \(2(1-1/p)/p^\ell\). At the remaining primes the sole condition is that at least one entry is a unit. CRT gives (1), including \(g=n\) and \(M=1\) with the usual empty-product conventions.

The normalized multiplier \(g^2 M {\cal P}_g/2^{\omega(M)}\) is the mean of a factorization-free exact coin: test a uniform word for coprimality to \(M\), and two fresh uniform words for joint coprimality to \(d_0\). Its mean is at least \(1/((1+L)\zeta(2))\), since for the ordered distinct primes \(p_j\ge j+1\), the reciprocal of the first Euler product is at most \(1+\omega(M)\). Thus bounded sampling gives inverse-polynomial relative precision at polynomial cost. If two supplied strata have matching radicals of \(M\) and matching radicals of \(d_0\), their mass ratio is exactly \(g_2^2M_2/(g_1^2M_1)\). Radical equality can be tested by mutual divisibility into the other integer raised to \(L\). On any listed family of such strata, a conditional stratum label can be drawn with rational weights \(1/(g^2M)\). These operations do not require evaluating \(2^{\omega(M)}\). After trial division through an integer bound \(Y\ge2\), the product of known local factors in the normalized multiplier is an upper bound. The relative loss against that upper bound is at most \(\log n/((Y+1)\log(Y+1))\), since each omitted factor is at least \(1-1/p\) and there are at most \(\log n/\log(Y+1)\) omitted primes. This deterministic certificate costs \(O(Y\operatorname{poly}(L))\) bit work.

If the orientation is specified, the full pair is also attainable. Supply any coprime split \(M=M_aM_b\), specifying that \(a\) is the unit at primes of \(M_a\) and \(b\) is the unit at primes of \(M_b\). On the whole support of \(M_a\) in \(d_1\), take an independent uniform unit \(a\) and uniform multiple of \(M_a\) for \(b\). Reverse roles on the other part. On \(d_0\) take a uniform pair conditioned on joint coprimality by rejection, of mean cost at most \(\zeta(2)\). CRT and multiplication by \(g\) give \(x,y\), and inversion of 2 recovers \(u,v\). Each particular orientation has conditional probability \(2^{-\omega(M)}\) in the original stratum. This construction includes the publicly specified common orientation \(M_a=M\).

## One projected coordinate with every orientation included

Consider \(w=C+Ax+By\bmod n\) with arbitrary written integers \(A,B,C\). Let \(h=\gcd(A,B,d)\), \(E=d/h\). If \(E=1\) the output is constant. Otherwise put
\[
 A'=A/h,\quad B'=B/h,\quad E_1=\gcd(E,M^L),\quad E_0=E/E_1 .
\]
Assume \(\gcd(A',E_1)=\gcd(B',E_1)=1\). In particular both initial coefficients may be units at all active primes, and a public multiplier of either unit or nonunit stride may be folded into both coefficients. The stratum law of \(w\) equals \(C+gh z\bmod n\), where \(z\in\mathbb Z/E\) has weight proportional to
\[
              {\bf1}_{\gcd(z,E_1)=1}\,
              \frac{\varphi(\gcd(z,E_0))}{\gcd(z,E_0)} .              \tag{2}
\]
This formula includes every hidden orientation in (1).

At an active prime surviving in \(E\), one summand of \(A'a+B'b\) is a uniform unit and the other is a multiple of that prime, independently conditional on the local orientation. Addition permutes the units for each such second summand. This remains true on reduction to the power in \(E\), in either orientation. At each passive power surviving in \(E\), reduction of a primitive pair remains uniform on primitive pairs, since every such pair has equally many lifts. At least one reduced coefficient is a unit at this prime by the definition of \(h\). The linear form extends to an invertible two-by-two matrix locally; for a given \(z\) its other coordinate may be arbitrary if \(z\) is a unit and must be a unit otherwise. Independence across primes gives (2).

For an exact sampler propose uniform \(z\bmod E\), require \(\gcd(z,E_1)=1\), draw an independent uniform \(v_0\bmod E_0\), and require \(\gcd(v_0,z,E_0)=1\). This implements (2) without a totient evaluation. For every allowed \(z\) the last test succeeds with probability at least \(1/(L+1)\).

One can even condition \(w\) on a supplied canonical interval without paying its inverse global probability. Intersect that interval with the progression \(C\bmod gh\). Since \(n=ghE\), the candidate \(z\) form a contiguous interval of integers modulo \(E\), which may be treated as one unwrapped interval. If no progression point occurs, report empty. Scan the interval until finding a number coprime to \(E_1\), or certify emptiness on exhaustion. By Iwaniec’s Jacobsthal gap bound, every interval of \(J=O((1+L)^2\log^2(2L))\) consecutive integers contains such a number. The cases \(E_1=1\) or one prime base are immediate. The scan stops within this bound without using its implied constant. A nonempty interval of length below \(J\) contains at least one allowed site, and at length \(H\ge J\) it contains at least \(\lfloor H/J\rfloor\ge H/(2J)\) allowed sites. Proposing uniformly in the interval and applying the same gcd tests thus costs \(O(J(1+L))\) mean trials, including when the interval consists of a single reachable operand value. All arithmetic has polynomial bit cost. [Iwaniec, *On the Problem of Jacobsthal*, p. 226, corollary](https://www.degruyterbrill.com/document/doi/10.1515/dema-1978-0121/pdf#page=2)

This coefficient condition matters for a full-orientation projection. At \(g=1,\ M=n\), returning \(x\) itself would split \(n\) by a gcd with probability \(1-2^{1-\omega(n)}\) when \(n\) has two or more prime bases. At each prime its whole power divides \(x\) or \(x\) is a unit, independently and fairly. The one-coordinate sampler above retains its stated reduced-coefficient hypothesis.

## A common exact coin for every power of the modulus

Let \(G(N)=\sum_{j\bmod N}\gcd(j,N)\). The unconditional probability of agreement of the two uniform squares at odd \(N\) is \(G(N)/N^2\). Indeed the second factor of the zero product has \(\gcd(j,N)\) possible values when the first is \(j\). For each \(k\ge1\),
\[
 \frac{G(n^k)}{n^k\tau(n^k)}
    =\prod_{p^e\parallel n}\left(1-\frac{ke}{(ke+1)p}\right).      \tag{3}
\]
Grouping the \(j\)'s at a prime power by their valuations gives \(G(p^a)=p^a[1+a(1-1/p)]\). CRT and the divisor count give (3).

A single random threshold, using no supplied factorization, realizes all the means (3), including for binary \(k\) without writing \(n^k\). Draw one uniform word \(U\bmod n\). Factor \(s=\gcd(U,n)\) by trial division of the changing remainder, stopping when its square-root limit is passed. Apart from bit factors this takes at most one plus the largest prime divisor of \(s\), with that largest value taken as zero for \(s=1\). Its expectation is at most \(1+\sum_{p\mid n}p\Pr(p\mid U)=1+\omega(n)\). For each exposed prime recover its exponent \(e\) in \(n\) by division. Draw an independent uniform \(V_p\in(0,1)\) at each of these primes and return
\[
       T=\min_{p\mid s}\left\lceil\frac{V_p}{e(1-V_p)}\right\rceil ,
       \qquad \min\varnothing=\infty .
\]
The incidences \(p\mid U\) are independent with probabilities \(1/p\). At an exposed prime the local threshold is at most \(k\) with probability \(ke/(ke+1)\). Thus \(\Pr(T>k)\) is exactly (3) for every \(k\) simultaneously. A finite result may include the exposed prime attaining the minimum.

For exact binary implementation, on \(2^{-j-1}<1-V_p\le2^{-j}\) there are at most \(2^{j+1}+1\) possible rounding boundaries, each rational. At precision \(2j+t+O(1)\) the conditional chance of an unresolved comparison is \(O(2^{-t})\) by the interval lengths. Interval arithmetic on the monotone rational function determines the ceiling without listing the boundaries. The shell index \(j\) has a geometric tail, giving polynomial expected bit work including the written threshold. The means (3) are at least \(\varphi(n)/n\), so inverse-polynomial relative estimates are available in polynomial work. The comparison supplies the normalized means; recovering \(G(n^k)/n^{2k}\) from them additionally needs the scale \(\tau(n^k)/n^k\).

The content stratum, projection and simultaneous power comparison were developed in discussion with ROOT.
