# One anonymous parity reading exposes the factor sum

Let \(N=pq\) with distinct odd primes. At frequency \(k\), the four pooled near-flat filters applied to a shifted Jacobi spectrum have power \(S(k)|J(k+a)|^2\), where \(S(k)>0\). Thus the dark bins are exactly those for which \(k+a\) is a multiple of \(p\) or \(q\). A bin divisible by both is dark **once**. At a requested integer width \(m\), start at a fresh uniform bin and report \(+1\) for an even number of dark bins in the next \(m\) positions and \(-1\) for an odd number. Discard the start. The shift \(a\) drops out of this law by uniform translation. This is a joint statistic of the bins visited in one scan. Individual photon detections alone do not flag an exactly dark bin.

**Polynomially many such readings, with a small constant error permitted in their means, suffice to recover \(p+q\) and factor \(N\).** The proof identifies four candidate frequency offsets independent of \(N\). There is also a polynomial-cost arithmetic sampler at three particular long widths. The general choice of widths needed by the decoder remains open. [Earlier paired-window decoder and measurement model](labelled-filter-paths-and-window-parity.md)

## Where the spectral line occurs

Use a start \(x+1\) and set
\[
 f(x)=(-1)^{\lfloor x/p\rfloor+\lfloor x/q\rfloor-\lfloor x/N\rfloor}.
\]
The parity of the next \(m\) bins is exactly \(f(x)f(x+m)\) by inclusion and exclusion. Since \(p+q-1\) is odd, \(f(x+N)=-f(x)\). Its product at two given lags has period \(N\) in the start, so the bit mean \(C(m)\) is the cyclic autocorrelation on \(\mathbb Z/(2N)\). With Fourier coefficients normalized by averaging, \(\widehat C(\nu)=|\widehat f(\nu)|^2\). In particular the spectrum is nonnegative, of total mass one. By \(C(-m)=C(m)\) and \(C(m+N)=-C(m)\), every lag can be evaluated with a known sign and a width between \(0\) and \(\lfloor N/2\rfloor\).

The width label is essential to this reading. If it is uniform on \(0,\ldots,N-1\) and discarded, \(C(m)\) and \(C(N-m)\) cancel for every \(1\le m<N\). Since \(C(0)=1\), the remaining bit is positive with probability exactly \((1+1/N)/2\), which is already public. On the full doubled cycle with the length discarded the bit is exactly fair.

To locate the factor sum, first remove the one common zero. Define \(g(x)=(-1)^{(x\bmod p)+(x\bmod q)}\), with residues represented by least nonnegative integers. Oddness of the primes gives \(f(x)=w(x)g(x)\), where \(w=+1\) on \([0,N)\) and \(-1\) on \([N,2N)\). The alternating word on an odd \(\ell\)-cycle has Fourier coefficient of magnitude
\[
  \frac{1}{\ell|\cos(\pi u/\ell)|}
\]
at \(u\), by a finite geometric sum. At \(u=(\ell+1)/2\) this is at least \(2/\pi\). On the \(N\)-cycle the product of the two local modes is at \(q(p+1)/2+p(q+1)/2\equiv(p+q)/2\bmod N\). On the doubled cycle this is \(s=p+q\). Consequently \(|\widehat g(s)|\ge4/\pi^2\).

The correction for the common zero moves this line. Write \(\theta_x=\pi(x+1/2)/N\); then \(w(x)=\operatorname{sign}(\sin\theta_x)\). Approximate it by the four Fourier modes of
\[
 b(x)=\frac{3\sin\theta_x-\sin^3\theta_x}{2}
     =\frac{9\sin\theta_x+\sin(3\theta_x)}{8}.
\]
This function has the same sign as \(w\) and magnitude at most one. The exact average absolute error is
\[
  1-\frac{9}{8N\sin(\pi/(2N))}
    -\frac{1}{8N\sin(3\pi/(2N))}
  \ \le\ 1-\frac{7}{3\pi}.
\]
For the equality, sum the two sines at the \(N\) midpoints of the positive half cycle. Since \(g=fw\), the coefficient of \(fb\) at \(s\) has magnitude at least \(4/\pi^2-1+7/(3\pi)\). The sum of the absolute Fourier coefficients of \(b\) is \(5/4\). Hence
\[
\max_{j\in\{-3,-1,1,3\}}|\widehat f(p+q+j)|^2
 \ \ge\ \left[\frac45\left(\frac4{\pi^2}-1+\frac7{3\pi}\right)\right]^2
 \ >\ \frac1{80}.
\]

Apply the [triangular frequency-window search](labelled-filter-paths-and-window-parity.md) on the doubled cycle with threshold \(\tau=1/80\). Its proof allows \([-1,1]\)-valued observations and works on an even cycle with tent radius at most half its length. It tests boundedly many cells per depth using chosen lags, fresh independent readings and constant mean accuracy, for example \(\tau/64\). There are \(O(\log N\,\log((2+\log N)/\eta))\) calls for failure probability \(\eta\). Only one spectrum is searched. For each returned frequency \(\nu\), try all four offsets and reduce \(\nu-j\) modulo \(2N\). For the true sum \(s\), \(s^2-4N=(p-q)^2\). Test this square and verify that the integer quadratic roots are proper factors. The frequency need not be the largest peak.

## Which long readings can actually be generated?

The following arithmetic calculation applies to the anonymous distribution. Fix a mean tolerance \(0<e<1\). In \(\operatorname{poly}(\log N,1/e)\) work a public procedure can return a factor or simulate the following three readings to mean error \(e\), individually, with fresh coins. The signs in the table are public Jacobi symbols; screen out \(2,3\) first.

| Width | Mean of the simulated sign |
|---|---:|
| \(\lfloor N/3\rfloor\) | \(1/27\) |
| \(\lfloor N/4\rfloor\) | \((2/N)/8\) |
| \(\lfloor N/6\rfloor\) | \(8(3/N)/27\) |

Here are the approximation and its cost. Let \(\operatorname{tri}(u)=(-1)^{\lfloor u\rfloor}(1-2\{u\})\). At a prime \(\ell\) the local parity \(b_{\ell,m}(x)=(-1)^{\lfloor(x+m)/\ell\rfloor-\lfloor x/\ell\rfloor}\) has mean \(\operatorname{tri}(m/\ell)\). Without the once-only correction their product has exactly the product of these means, by CRT. For \(0\le m\le N\) the correction multiplies the local product by \(1-2\mathbf1_{[N-m,N)}(x)\). After a public check for small linear relations between the primes, one has, uniformly in \(m\),
\[
 \left|C(m)-(1-2m/N)\operatorname{tri}(m/p)\operatorname{tri}(m/q)\right|
 \le 4\sqrt{2/J}+(1+2H_J)^2/D .
\]
Here \(J,D\) are positive integers and \(H_J=\sum_{i\le J}1/i\). To verify the inequality, each local sign is a constant sign times one minus twice an interval indicator. Its nonzero normalized Fourier coefficients have magnitude at most \(1/|j|\) at least-absolute residues. Truncating at \(|j|\le J\) costs at most \(\sqrt{2/J}\) in averaged \(L^2\) norm per prime. On the \(N\)-cycle, the change in the prefix average of the product is at most \(2\sqrt{2/J}\) by Cauchy–Schwarz, since each full or truncated local factor has \(L^2\) norm at most one. The truncated constant term is the product of the local means.

For the other retained modes, first screen for primes up to \(\max(4J,D)\). Then \(|jq+kp|\le N/2\) for \(|j|,|k|\le J\), and the zero mode requires \(j=k=0\). Enumerate \(1\le a,b\le J\) and \(0\le c\le D\). If \(c=|a q-b p|\), then \(c^2+4abN=(a q+b p)^2\). Test for a square, try both signs of \(c\) to recover a candidate \(q\) by division by \(2a\), and verify a proper divisor. On continuing, all nonconstant modes have absolute frequency greater than \(D\); this includes frequencies with only one nonzero index. Their prefix averages are bounded by \(1/(2D)\) from the geometric sum. The two truncated coefficient absolute sums are each at most \(1+2H_J\). Multiplying the prefix error by two gives the displayed estimate.

Choose \(J=O(e^{-2})\) with sufficiently large constant and \(D=O((1+\log J)^2/e)\) likewise; also screen primes of size \(O(1/e)\) to cover endpoint rounding. At \(m=\lfloor N/B\rfloor\), replace \(m/p,m/q\) by \(q/B,p/B\), with total error \(O(1/p+1/q)\) from Lipschitz continuity. For an odd prime \(\ell>3\), \(\operatorname{tri}(\ell/3)=1/3\), \(\operatorname{tri}(\ell/4)=(2/\ell)/2\), and \(\operatorname{tri}(\ell/6)=2(3/\ell)/3\), by checking residues modulo \(6,8,12\). Multiplying the two values and the wrap factor gives the public table. Its rational means can be sampled directly. Also \(|C(m+1)-C(m)|\le2(p+q-1)/N\) since appending one bin changes parity only at a dark site. Thus under a size bound the table covers an explicit neighborhood of each listed length to any specified larger tolerance.

For the general width the two triangle factors still depend on the unknown primes. Three public means do not supply the chosen-lag readings used in the frequency search. Another paid range comes from the small-root interval search: with a supplied \(p,q\ge N^\beta\), it lists all dark sites of the public reference, including a possible whole-modulus zero, in \(O((1+m/N^{\beta^2})\operatorname{poly}(\log N))\) work. Count each distinct site once. Anonymous translation invariance gives the same law for every shifted Jacobi spectrum. This prices the actual shorter readings; a quarter-time source for the factor-bearing spectrum remains open.

Independent blocks illustrate precisely what can be lost. If \(m=\lfloor N/3\rfloor\) and \(r=N-3m\), the true mean at \(2m\) is \(-C(m+r)\), within \(2r(p+q-1)/N\) of \(-C(m)\). Multiplying two independently observed parities of length \(m\) instead gives mean \(C(m)^2\). On inputs passing the small-relation screen at high precision these are close to \(-1/27\) and \(1/729\), respectively. Concatenation needs the second block to start exactly where the first ended.

A weaker sufficient acquisition target is a bounded output at requested lags whose mean function \(v(m)\) has \(|\widehat v(\nu)|\ge \exp(-O(Q_N))\) at one of the four indicated frequencies, where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). The general [heavy-frequency decoder](hidden-root-moments-and-quadratic-phase-readings.md#sufficient-accuracy-on-the-actual-distribution-of-tags) applies also on modulus \(2N\), with the same short discriminant check at the end. Expected quarter cost averaged over uniform lags suffices for that decoder. In particular, small average absolute error in \(v-C\) preserves the heavy coefficient. A statistic equal to a constant outside a set of density \(\sigma\) has all nonzero coefficients bounded by \(2\sigma\) if its magnitude is at most one. On balanced inputs, even \(\exp(O(Q_N))\) intervals of width \(O(\sqrt N)\) around selected lengths occupy only \(N^{-1/2+o(1)}\) of the lags. Padding those readings alone with a constant cannot meet the weaker target.

## Numerical checks

The [finite checker](check-labelled-window-readings.py) computes the raw dark parities from gcds only and directly averages over all starts. It feeds these means to a tent decoder which receives \(N\) and the means. It verifies both factors at \(N=15,35,77,143,221,323,589\) and checks the Fourier mass bound near \(p+q\) after recovery. Full enumeration is a test oracle with a cost quadratic in \(N\).

The same checker with \(\texttt{--sample-parity 31099}\) supplies individual noisy signs at fresh anonymous starts. With seed 7572 it returned \(137,227\) after 983,040 readings, retaining 35 candidate bins at the final depth. The synthetic bit source used a length-\(2N\) table constructed by gcd, and the test decoder used dense arrays for the lag distributions. The run tests the information content of the readings.
