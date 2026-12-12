# Proper gcd probabilities under public coherent phase filters

Alexander Kolpakov — Thanksgiving 2026

A measured finite sum of characters can bias a public arithmetic test on the same integer record. The arithmetic event and the period of the characters matter. For a count read modulo the integer being factored, we give an exact formula valid also at repeated prime factors. With no factor already exposed by the public frequencies, the gain in proper-gcd probability is at most \(2/n\). A broad binomial approaches this formula quantitatively. A separate parity example genuinely improves a modular-power gcd, whose relevant period is a group order rather than \(n\).

## The exact residue formula

Let \(n>1\), let \(a_1,\ldots,a_k\) be distinct residues modulo \(n\), and let \(c_j\in\mathbb C\) be supplied coefficients, not all zero. Write
\[
 f(u)=\sum_{j=1}^k c_j e^{2\pi i a_j u/n},\qquad
 S=\sum_j|c_j|^2,\qquad R=\frac{|\sum_jc_j|^2}{S}.
\]
Assume every difference \(a_i-a_j\), \(i\ne j\), is a unit modulo \(n\). Repeated frequencies can first be merged. Any proper nonunit difference already gives a verified factor by an ordinary gcd, before sampling.

For Haar \(U\) on \(\mathbb Z/n\), tilt its law by \(|f(U)|^2\). Orthogonality gives normalizer \(S\). With \(\varphi\) the Euler totient and \(\mu\) the Moebius function, the probability of a proper numeric gcd is exactly
\[
 \boxed{\quad
 \Pr_f[1<\gcd(U,n)<n]
 =1-\frac{\varphi(n)}n+\frac{\mu(n)}n
       -\frac{\mu(n)+1}{n}R .\quad}                         \tag{1}
\]
The factors of \(n\) are not inputs to the filter. They occur only in interpreting the formula.

Here is an elementary proof. For a unit \(h\bmod n\), inclusion-exclusion gives
\[
 \sum_{\gcd(u,n)=1}e^{2\pi i h u/n}
 =\sum_{d\mid n}\mu(d)\sum_{v\bmod n/d}e^{2\pi i h d v/n}
 =\mu(n).
\]
Thus the unnormalized unit mass is
\(\bigl(\varphi(n)S+\mu(n)(|\sum c_j|^2-S)\bigr)/n\).
The mass at residue zero is \(|\sum c_j|^2/n\). Remove these two disjoint events from total mass \(S\) to obtain (1).

The Haar proper-gcd probability is \(1-(\varphi(n)+1)/n\). Hence the change is
\[
                 \frac{\mu(n)+1}{n}(1-R)\le\frac2n.          \tag{2}
\]
For squarefree \(n\) with an odd number of prime factors it is identically zero. For nonsquarefree \(n\) the maximal improvement is \(1/n\). For a distinct semiprime \(n=pq\), (1) becomes
\[
                 \frac1p+\frac1q-\frac{2R}{n}.               \tag{3}
\]
The public two-character filter \(1-e^{2\pi i u/n}\) has \(R=0\), attaining the gain \(2/n\). This is a genuine correlation with the computed gcd, but on balanced semiprimes its probability remains of order \(n^{-1/2}\).

## Transfer from a binary-sized binomial

Let \(U\sim\operatorname{Bin}(m,\rho)\), with binary \(m\), rational \(0<\rho<1\), and \(V=m\rho(1-\rho)>0\). Let \(\delta\) denote total variation distance of its residue law modulo \(n\) from Haar. Fourier inversion and \(\sin(\pi h/n)\ge2h/n\) for \(0\le h\le n/2\) give
\[
 \delta\le\frac12\sum_{h=1}^{n-1}
       |1-\rho+\rho e^{2\pi i h/n}|^m
 \le\sum_{h\ge1}e^{-8Vh^2/n^2}
 \le\frac{e^{-8V/n^2}}{1-e^{-24V/n^2}}.                     \tag{4}
\]
The last step uses \(h^2\ge1+3(h-1)\). This estimate is also valid for even \(n\); the central frequency only reduces the paired upper bound.

Put \(K=(\sum_j|c_j|)^2/S\le k\). If \(K\delta<1\), tilting the binomial and Haar laws by the same \(|f|^2\) changes the probability of every event by at most
\[
                       \frac{K\delta}{1-K\delta}.           \tag{5}
\]
To see this, let \(M=(\sum|c_j|)^2\), so the weight lies in \([0,M]\). Its binomial normalizer is at least \(S-M\delta\). For an event with tilted Haar probability \(b\), the function \(|f|^2(1_A-b)\) has oscillation at most \(M\). Integrating the difference of the two base laws therefore costs at most \(M\delta\); division proves (5). The same bound applies to total variation of the tilted laws by taking the supremum over events.

Consequently (1) approximates the actual proper-gcd probability of the binomial record with this explicit error. A variance of order \(n^2\log(k/\eta)\) makes that error at most a requested \(\eta\). This numerical variance has only \(O(\log n+\log\log(k/\eta))\) additional written bits. It does not make rare factor events frequent. The transfer theorem describes the law; it does not by itself implement a general finite-character sampler.

## A different arithmetic event can improve

The preceding conclusion concerns \(\gcd(U,n)\) and characters of period \(n\). It does not apply unchanged to \(\gcd(a^U-1,n)\). For example let \(n=35\), \(a=2\), and consider a uniform exponent modulo the public orbit period \(12\). The native orders are \(4\) and \(3\). A proper factor appears with probability \(5/12\). The public filter \((1+(-1)^U)/2\), whose squared weight is the indicator of even \(U\), raises it to \(1/2\).

More generally, for a distinct semiprime, a supplied unit \(a\), native orders \(d_p,d_q\), and \(L=\operatorname{lcm}(d_p,d_q)\), take Haar exponents modulo \(\operatorname{lcm}(L,2)\). Write \(\alpha(d)=2\) for even \(d\) and one for odd \(d\). The proper-gcd probability after the parity filter is
\[
             \frac{\alpha(d_p)}{d_p}
             +\frac{\alpha(d_q)}{d_q}
             -\frac{2\alpha(L)}{L}.                          \tag{6}
\]
Indeed conditioning an exponent to be even doubles its probability of being divisible by an even order, and leaves that probability unchanged for an odd order. Apply inclusion-exclusion and exclude the event where both native powers equal one. In particular (6) is at most \(2/d_p+2/d_q\). Large native orders can still make it very small.

This parity count is actually affordable with binary \(m\). Draw \(S_0\sim\operatorname{Bin}(m-1,1/2)\) and return \(U=S_0+(S_0\bmod2)\). Its mass at any even \(u\) is \(\binom mu/2^{m-1}\), exactly the conditional binomial law. Then compute \(a^U\bmod n\) and its gcd by ordinary binary powering. No order or factor is supplied to these operations. Since \(L\le\varphi(n)<n\), applying (4) and (5) with period at most \(2n\) shows that a sufficiently broad public binomial approaches (6), without needing to discover the period.

For completeness, an exact binary-sized binomial draw can use its known mode and \(O(\log(2+m))\) dyadic distance shells on either side. Select a shell uniformly and then a site uniformly in it. If its size is \(h\), accept with probability \(h\Pr[S_0=s]\). There are at least \(h\) sites toward the mode with mass no smaller, so this is a valid coin; every accepted site has the desired mass divided by the number of shells. Log binomial masses are evaluated using certified log-factorials and a retained uniform binary ticket. Stirling remainders give polynomial work in the written arguments and required precision; the ambiguous-ticket tail is geometric. Thus the expected work is polynomial in \(\log m\). [NIST DLMF, Stirling expansions and remainder bounds](https://dlmf.nist.gov/5.11)

This example is the elementary order-parity mechanism, not a new all-input factor bound. A norm-one torus uses orders dividing native \(p-1\) or \(p+1\), and a graph-isogeny test uses a different incidence set again. Such events can escape (1). Applying the coherent sampler to them still requires public phases and a proved successful incidence. Unknown native eigenphases, an uncomputed Hom-shell count or a hidden order cannot simply be supplied as rational turns.

## Finite controls

Registered 192-bit interval controls checked nine semiprime Haar banks and eighteen finite binomial envelopes for a three-character profile. The latter used \(m=7,31,127\), \(\rho=1/2,1/7\), and \(n=35,77,143\). With a dyadic lower normalizer \(t_0\), the exact rational envelope \(s(u)=\max(2^{\lceil\log_2\Pr[U=u]\rceil},t_0/(m+1))\) obeyed its pointwise bound and acceptance at least \(1/3\). The smallest measured normalizer was approximately \(2.56\cdot10^{-6}\). Three further broad-binomial tests used \(m=8n^2\) and approached (3) within the certified recorded intervals.

A separately registered extension checked (1) on 39 banks over thirteen inputs, including prime powers, nonsquarefree products and squarefree products with an odd number of prime factors. Twenty broad-binomial cases checked (4) and (5), and eight modular-power cohorts checked (6) against their literal public gcd events. Reference factors were used only to grade the formulas. The finite Fourier computations enumerate the small modulus; they are forward controls, not implementations of an all-input Fourier contractor. Both deterministic JSON outputs replayed byte-for-byte. These checks do not infer a full arbitrary-character sampler from the finite envelope example.
