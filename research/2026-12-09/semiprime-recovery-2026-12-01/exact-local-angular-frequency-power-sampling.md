# Exact factored frequency sampling for the local angular mean

Let \(N\ge3\) be an integer, \(H=\lceil\sqrt N\rceil\), and let \(V\ge1\) be rational. Write
\[
 A(x)=(x^{1/2}+x^{3/2})e^{-\pi(x+x^{-1})},\qquad e(t)=e^{2\pi i t}.
\]
The already acquired local reading has the absolutely convergent expansion
\[
 I_V(z)=\sum_{h\ge1}b_h e(hz),\qquad b_h=A(h/H)B_h.
\]
Here \(B_h\) is the expectation of the primitive numerator phase under an exponential angular displacement with mean \(V/H\). In particular \(|B_h|\le1\). This note constructs an exact classical draw of a positive integer \(h\), together with its complete factorization, with probability
\[
                \Pr(h)=\frac{|b_h|^2}{Z_\infty},\qquad
                Z_\infty=\sum_{u\ge1}|b_u|^2.                 \tag{1}
\]
On the explicit public guard in the [local spatial sampler](local-angular-reading-spatial-power-sampler.md), the expected bit work is \(O(V)\) times a fixed polynomial in the written input lengths. This samples Fourier frequencies of the **local** mean. It does not sample frequencies of the unknown uniform-angular mean, and it does not give a quarter-exponent factoring algorithm.

## The row coefficient from supplied factors

Put \(q_h=e^{-H/(Vh)}\). The unwrapped numerator \(l\ge0\) has probability \((1-q_h)q_h^l\). Thus
\[
 B_h=(1-q_h)\sum_{\substack{l\ge0\\(l,h)=1}}q_h^l e(Nl/h).
                                                               \tag{2}
\]
All wraps are retained. At \(h=1\), integer \(N\) makes every phase one and the gate always passes, so \(B_1=1\). For \(h>1\), insert the exact elementary identity
\(\mathbf1_{(l,h)=1}=\sum_{d\mid(l,h)}\mu(d)\), and sum the convergent geometric series. This gives
\[
 B_h=(1-q_h)\sum_{d\mid h}
       \frac{\mu(d)}{1-q_h^d e(Nd/h)}.                       \tag{3}
\]
The cancellation of the \(l=0\) term is exact because \(\sum_{d\mid h}\mu(d)=0\). The wrapped form of (2) is already recorded in [the numerator-averaging note](numerator-averaging-of-local-primitive-readings.md); (3) is its finite geometric-series evaluation on a factored row.

Given the factorization of \(h\), enumerate its divisors and their Möbius values. This takes \(\tau(h)\) times polynomial written work. None of the denominators in (3) vanish. With \(t=Hd/(Vh)>0\),
\[
 |1-e^{-t}e(Nd/h)|\ge1-e^{-t}\ge\tfrac12\min(1,t).
                                                               \tag{4}
\]
Consequently their inverses have magnitude at most \(2(1+Vh/H)\). Computing the exponential and the reduced rational phase, and then summing with guard bits, evaluates \(B_h\) to absolute error \(2^{-j}\) in
\[
 \tau(h)\operatorname{poly}\big(j,\log(2N),\log(2h),
                  \operatorname{bits}(V)\big)                 \tag{5}
\]
bit work. For example, allocating error \(2^{-j}\) divided by a fixed polynomial in \(\tau(h)\) and \(2(1+Vh/H)\) to the elementary computations suffices by (4). The extra precision is logarithmic in these quantities. Large positive exponential arguments require no numerical-length loop: once the exponential is below the requested absolute tolerance, a certified interval including zero suffices. Cancellation in the divisor sum is paid by the guard bits. No factorization of \(N\) is used.

## One complete proposal

Draw an integer \(B\ge0\) with probability \(2^{-B-1}\). Generate a uniformly distributed **factored** integer \(h\) in
\[
                         BH<h\le(B+1)H.
\]
Use [Kalai's uniform factored-integer algorithm](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf) up to \((B+1)H\) and reject integers at most \(BH\). The expected number of calls, conditional on \(B\), is \(B+1\). Deterministic polynomial-time primality decisions make the factored-integer law exact. At cutoff one the factored integer one is returned directly.

Accept the proposal with probability
\[
             a(h,B)=\frac{2^B}{4}A(h/H)^2|B_h|^2.           \tag{6}
\]
This is a valid probability. Indeed \(A(x)\le2e^{-x}\) for every \(x>0\), as proved in the spatial-sampler input; hence for \(h/H>B\),
\[
 a(h,B)\le2^B e^{-2h/H}\le(2/e^2)^B\le1.
\]
The joint mass of proposing and accepting a particular \(h\) is exactly
\[
                  \frac{|b_h|^2}{8H}.                       \tag{7}
\]
The interval index is uniquely determined by \(h\). Repeating independent proposals until acceptance therefore gives (1), without knowing \(Z_\infty\).

## Exact probabilities and all rejected work

Compute nested rational enclosures of (6) and compare them with fresh uniform random bits. At precision stage \(j\), an enclosure of width \(2^{-j}\) is enough. The probability that the uniform number is still undecided is at most a constant times \(2^{-j}\), conditional on the proposal. Equations (4)–(5), with an additional \(O(B)\) guard for \(2^B\), make each refinement cost \(\tau(h)\) times a polynomial in \(j,B\) and the written inputs. Thus exact comparisons terminate almost surely and have that polynomial expected cost. Zero acceptance probabilities need no separate zero test.

The divisor count is also paid under the actual proposal, rather than treated as uniformly small. For integer \(X\ge1\),
\[
 \sum_{n\le X}\tau(n)=\sum_{d\le X}\lfloor X/d\rfloor
                     \le X(1+\log X).
\]
Therefore, conditional on \(B\), the mean of \(\tau(h)\) on its interval is at most
\((B+1)(1+\log((B+1)H))\). A fixed polynomial in \(\log h\) is bounded by the corresponding polynomial at the interval endpoint. The geometric distribution of \(B\) pays every remaining polynomial moment. Kalai's interval-rejection work is paid separately, including discarded factored integers. The unconditional expected cost of one complete proposal is polynomial in the written input lengths.

Use exactly the effective constants \(E_0,c_*\) in the spatial-sampler input, and require
\[
                         H\ge(4E_0/c_*)^2V^8.              \tag{8}
\]
Its continuous Parseval estimate gives
\[
 Z_\infty\ge Hc(V)-E_0V^3\sqrt H\ge\frac{3c_*H}{4V}.
\]
Consequently (7) accepts with probability at least \(3c_*/(32V)\). The expected number of proposals is at most \(32V/(3c_*)\). Multiplying this by the unconditional expected work of one proposal pays the complete runtime. Cost and acceptance within a proposal need not be independent: reaching proposal \(i\) depends only on earlier proposals and is independent of its fresh cost.

This proves the claimed \(O(V)\operatorname{poly}(\log N,\operatorname{bits}(V))\) expected bit bound on (8). The output integer and its factor list have polynomial expected written length by the same argument. The algorithm has no fixed worst-case random-bit bound. Fixed \(V\) gives polynomial expected work beyond an explicit finite threshold; \(V=\exp(O(Q_N))\) gives \(\exp(O(Q_N))\) expected work eventually, with \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\).

## What a gcd readout receives

For balanced odd \(N=pq\), \(p<q<2p\), a prime-divisor row satisfies
\[
 B_p=\frac{q_p-e^{-H/V}}{1-e^{-H/V}}.
\]
Under (8), \(p/H\) lies in a fixed positive compact interval and \(H/V\) is large. Thus \(|b_p|\) is bounded above and below by positive absolute constants; likewise for \(q\). Conversely, \(|b_h|\le A(h/H)\), and the sum of \(A(h/H)^2\) on multiples of \(p\) or \(q\) is bounded by an absolute constant. Together with \(Z_\infty=\Theta(H/V)\), these facts give
\[
 \Pr\{1<\gcd(h,N)<N\}=\Theta(V/H).                         \tag{9}
\]
This is the **entire** useful spatial-index gcd event, not merely the two prime rows. For every frequency set \(S\),
\[
 \Pr(h\in S)\Pr(1<\gcd(h,N)<N\mid h\in S)
 \le C V/H.
\]
Rejection conditioning cannot increase the useful mass per original frequency draw. This says nothing about a separately acquired conditional source, arithmetic decoding of several outputs, or other factor exits. No general factoring lower bound follows.

## Scope and provenance

This is a new application of the completed factored-row proposal and the local-mean norm estimate, using ordinary finite Möbius inversion and rejection sampling. It does not require the longer prospective deterministic interval-mass construction. It does not acquire the unknown uniform-angular mean or alter the saved-root conditions of earlier factoring sources.

Completed inputs: `local-angular-reading-spatial-power-sampler.md`, SHA-256 `a2c8368cc0d6e184d2390cdebc65eeca4dd65807b9e748481d709f92377855fb`; `primitive-angular-readings-and-the-factor-coefficient.md`, SHA-256 `47fe1504ec4a7a26e4957442bc2a98ce06594b3dfc4f7615ebcd883dda84a2c0`; `numerator-averaging-of-local-primitive-readings.md`, SHA-256 `ebce5a868fa7b21754881446506559deb8023c30f451fd904bff6f70ca636dbc`. The factored-shell proposal is credited to `joint-angular-and-spatial-fourier-power-sampling.md`, SHA-256 `f8341e5372296c9f7677ab53651558b452fee6fa38a544e7c838aa01e1ebb21c`.

No source or factoring instance, numerical experiment, build, or Git operation was run. This proof does not establish expected quarter-exponent factoring.
