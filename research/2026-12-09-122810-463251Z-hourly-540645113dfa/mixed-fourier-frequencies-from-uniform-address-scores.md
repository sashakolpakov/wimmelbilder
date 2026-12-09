# Recovering mixed Fourier frequencies from scores at uniform addresses

Let \(L=\lceil\log_2(2n)\rceil\) for odd \(n>1\). We give a classical factoring reduction using two evaluations of a bounded score at correlated addresses, each individually uniform modulo \(n\). The supplier can have expected cost averaged over uniform addresses and appreciable error at some addresses. It must accept a written address: the algorithm chooses the first and requests another at a specified offset. The smoothed density and the frequency-interval question arose in discussion with the companion research thread. [Physical interval tests on independent digits](affine-interval-tests-of-independent-centered-digits.md)

## An interval estimate with two uniform queries

Write \(e_n(z)=\exp(2\pi i z/n)\). At a supplied \(t\), let an oracle return a real score \(X(t)\in[-3,3]\), independently on each call, with mean \(g(t)\). Its mean bit cost over uniform \(t\) is \(T\). Bounded binary rational outputs suffice. Put \(\widehat g(k)=n^{-1}\sum_t g(t)e_n(-kt)\). The following search lists a set containing every \(k\) with \(|\widehat g(k)|\ge\gamma\), \(0<\gamma\le1\), with probability at least \(9/10\) in expected \(\operatorname{poly}(L,1/\gamma)(1+T)\) bit work.

For an ordinary frequency interval \(I\subset[0,n)\), put \(D_I(s)=\sum_{k\in I}e_n(ks)\). For independent uniform \(s,t\), orthogonality gives
\[
 \sum_{k\in I}|\widehat g(k)|^2
 =\mathbb E_{s,t}[\overline{D_I(s)}g(t)g(t+s)].
\]
Use \(v(0)=1\) and \(v(s)=2^{-\lfloor\log_2\|s\|_n\rfloor}\) elsewhere, with least absolute residue \(\|s\|_n\). The mass \(W=\sum_s v(s)\) is at most \(1+2L\), and geometric summation gives \(|D_I(s)|\le n v(s)\). Draw \(S\) with probability \(v(s)/W\) by choosing its signed dyadic interval and then a uniform site. Draw an independent uniform \(A\bmod n\). The real variable
\[
 W\,\frac{\Re\,\overline{D_I(S)}}{n v(S)}X(A)X'(A+S)
\]
is unbiased for the interval energy and bounded by \(9W\). Both addresses are uniform conditional on \(S\), even for an interval adaptively chosen from earlier rounds. Use fresh score randomness also at \(S=0\). Use \(D_I(0)=|I|\); the geometric denominator elsewhere has modulus at least \(4/n\). Truncating the bounded scores and calculating the weight to give total per-sample rounding error below \(\gamma^2/32\) requires polynomially many bits in \(L+\log(2/\gamma)\). Reading a variable-length oracle output is charged to its evaluation.

Bisect the frequency interval, retaining intervals whose estimated energy is at least \(\gamma^2/2\). Aim for error at most \(\gamma^2/8\), including arithmetic. Then every ancestor of a required frequency survives and every retained interval has energy at least \(3\gamma^2/8\). Parseval bounds the total energy by nine. Abort that attempt if more than \(\lceil32/\gamma^2\rceil\) intervals survive at a level. Even on erroneous runs the number of estimates is \(O(L/\gamma^2)\). Averaging \(O(W^2\gamma^{-4}\log(2+L/\gamma^2))\) bounded independent samples per estimate with a sufficiently large absolute constant gives the stated overall confidence by Hoeffding's inequality and the union bound. Uniform addresses conditional on each current query preserve the average runtime. The construction estimates energies of the actual mean \(g\), including any unintended peaks.

## An all-input score requirement

Take the stationary scalar \(U\) on \(\mathbb Z/n^2\) with mass proportional to \(\left|\sum_{z^2=1\bmod n^2}e_{n^2}(Uz)\right|^2\), and prescribe low digit zero so \(U=nj\). Add \(s=\lceil\log_2(4L)\rceil\) independent copies of \(j\) modulo \(n\). Let \(f(t)\) be **\(n\) times** the point probability of that sum. The unsmoothed conditional density has Fourier labels choosing \(0,2,-2\) at every whole \(p^e\parallel n\), each with coefficient \(2^{-a}\) for \(a\) nonzero choices. Distinct labels have distinct reductions modulo \(n\). Convolution raises their coefficients to the power \(s\); no phases remain at low zero. If \(b=2^{-s}\), then
\[
 f(t)=\prod_{p^e\parallel n}\left(1+2b\cos\left(4\pi (n/p^e)^{-1}t/p^e\right)\right),
 \qquad (8L)^{-1}<b\le(4L)^{-1},
\]
where the inverse in each factor is modulo \(p^e\). Hence \(0\le f\le\exp(2b\omega(n))<2\). [Single-digit labels](exact-centered-norm-tests-with-up-to-four-distinct-primes.md)

The same positive density can be defined using actual quadratic high digits at unit lows. In the law represented with stationary low \(u\), recover \(j=(2u)^{-1}(Y-\lfloor u^2/n\rfloor)\bmod n\) from the norm high digit \(Y\). Conditioning on the observable norm low \([u^2]_n\) gives the same law of \(Y\): multiplying the stationary scalar by a root of one modulo \(n^2\) preserves its law and its square, and permutes transitively the possible unit lows above \([u^2]_n\) by odd prime-power lifting. Use independent copies. A pair at lows \(1,1\) with signs \(+,-\) contributes coefficient \(2^{-2a}\) because the phases cancel. If \(s\) is odd, first use a triple at lows \(1,1,2\) with signs \(+,+,-\), contributing \(2^{-3a}\), and fill the remainder with pairs. Both one and two are units and \(s\ge3\). The sum has precisely density \(f\). At stationary low zero the quadratic high digit itself is deterministic; the unit-low construction supplies the observable version of the target. [Unit-low difference construction](bounded-convolution-density-and-factor-recovery.md)

Suppose \(n^{-1}\sum_t|g(t)-f(t)|\le1/(32L)\). Every Fourier coefficient changes by at most this amount. A label active at one prime has coefficient \(b\), leaving a coefficient of \(g\) of modulus at least \(1/(16L)\). For at least two distinct primes, this address equals \(\pm2\) at one whole prime power and zero at all others. Its gcd with \(n\) is proper. Search with \(\gamma=1/(16L)\) and take the gcd at every candidate, ignoring unproductive peaks. Verified splits and independent repetition cost a bounded expected number of attempts. Strip two, test primality and handle perfect powers by exact integer roots; recursion on proper factors completes the reduction on arbitrary inputs. A uniform expected score cost bound \(T(n)\le\exp(O((\log n)^{1/4}(\log\log(3n))^{3/4}))\) on all odd inputs would preserve that factoring scale. Conversely known factors evaluate the bounded product to the requested accuracy in polynomial bit work.

At a distinct odd semiprime, the same search works for the normalized difference density \(D(t)=n\Pr(j_1-j_2=t)\) of two independent digits at any common low. Its one-prime coefficients are \(1/4\) and \(\sup D\le9/4\), so even fixed average absolute score bias \(1/16\) suffices. The acquired physical singleton test gives a Bernoulli coin of mean \(D(t)/n\). Multiplying it by \(n\) produces a score of numerical range \(n\). For general \(n\), the existing fixed-dimensional affine transcript also has dimensional costs when \(s\) grows. Neither operation establishes the bounded normalized score used here.

A second access model allows a fixed-accuracy reading of \(D(k)\) at chosen lags. In the two-query model a sufficiently finer fixed average bias instead yields such readings of \(G(k)=\mathbb E_A D(A)D(A+k)\): for mean bias \(\delta\), replacing \(D\) by \(g\) changes this masked product mean by at most \((3+9/4)\delta\), uniformly in \(k\). Independent bounded samples and confidence amplification price each of the following lag estimates under, for example, \(\delta\le10^{-7}\). Fourier coefficients are squared under this autocorrelation, giving the product normalization \(G=F_{1/8}\) below.

## Recovering a semiprime from dyadic lag readings

Let \(n=pq\) for distinct odd primes. Write \(v=2\,\mathrm{CRT}(1,0)-1\bmod n\), with the CRT coordinates ordered \(p,q\). For identical lows, the direct normalized lag density \(D(t)=n\Pr(j_1-j_2=t\bmod n)\) is \(F_{1/2}(t)\) below. The same argument uses the random-mask squared statistic \(G(t)=F_{1/8}(t)\) in its product normalization. With \(\theta=2\pi t/n,\ \phi=2\pi vt/n,\ C=\cos\phi\), both products have the form
\[
 F_g(t)=(1+g\cos(\theta+\phi))(1+g\cos(\theta-\phi))
       =1+2g\cos\theta\,C+g^2(\cos^2\theta+C^2-1).
\]
At \(t\le n/12\), the derivative in \(C\in[-1,1]\) is at least \(2g(\sqrt3/2-g)>.18\) for either \(g\). An absolute \(10^{-5}\) reading of the normalized statistic therefore gives \(\widehat C_t\) with error below \(6\cdot10^{-5}\), by clamping to the allowed range and bisecting with sufficient guard bits.

For \(n<1024\) use trial division. Otherwise let \(r\) be the least signed residue of \(2v\). Since \(r\ne\pm2\) and \(r^2\equiv4\bmod n\), we have \(|r|\ge\sqrt{n+4}\). If \(|r|/n\ge1/3\), take \(t=1\). Otherwise the first dyadic multiple of \(|r|/n\) reaching \(1/3\) lies in \([1/3,2/3]\). Thus some dyadic \(t\le\max(1,2\sqrt n/3)\) has \(|\cos(2\pi vt/n)|\le1/2\). Scan for the first \(t_0\) with \(|\widehat C_{t_0}|\le.6\). Every dyadic \(k\le n/16\) then satisfies \(k+t_0\le n/12\).

For each such \(k\), pair \(\widehat C_k\) with
\[
  (\widehat C_k\widehat C_{t_0}-\widehat C_{k+t_0})/
                  \sqrt{1-\widehat C_{t_0}^2}.
\]
The denominator is at least \(.8\). The cosine addition formula gives the second coordinate error below \(4\cdot10^{-4}\) relative to \(\sin(2\pi kv/n)\operatorname{sgn}(\sin(2\pi t_0v/n))\). The resulting angle in turns has circular error below \(.001\), with one orientation \(\sigma\in\{\pm1\}\) throughout. Start at the largest dyadic \(K\le n/16\). At each halving choose the preimage under doubling closest to the measured angle for the smaller lag. The two candidates are half a turn apart and the correct one is within \(.0015\) of that measurement. Its error halves at every step, leaving error at most \(.001/K<1/(2n)\) at lag one. Round after multiplying by \(n\) to recover \(\sigma v\bmod n\). Its difference from one has a proper gcd with \(n\). This uses \(O(\log n)\) selected lag readings at fixed absolute accuracy in the normalized mean.
