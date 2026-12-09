# Searching for a Fourier coefficient with fixed uniform inputs

Let \(n>1\) be odd and \(L=\lceil\log_2(2n)\rceil\). An address \(k\bmod n\) gives a split if \(1<\gcd(k,n)<n\). A randomized program takes a written address \(t\bmod n\) and a list of \(J\) written residues. Suppose its mean as a function of \(t\), using a specified law for those residues, has a Fourier coefficient of magnitude at least \(\gamma\) at a split address. The algorithm below can find a factor by calling the public program at many addresses with the same list of **uniform** residues. Its cost depends on the second moment of the original list density. The question arose in discussion of normalized interval observations with the companion research thread.

## One-dimensional search on each list

Let \(U\) be any publicly samplable reference law on a finite set of lists. Let \(P\) be a second law independent of the address, with density \(D=dP/dU\). Supply an upper bound \(C\ge\mathbb E_U D^2\). Only the proof uses \(P\). Let \(K(t,x)\) be the conditional mean of a public program returning a score in \([-1,1]\) at the supplied \(t,x\). Use fresh program randomness at every call. Its mean bit cost over uniform \(t\) and independent \(x\sim U\) is \(T\). Set
\[
 G(t)=\mathbb E_P K(t,x),\qquad c_k(x)=\frac1n\sum_{t\bmod n}K(t,x)\exp(-2\pi i kt/n).
\]
If \(|\widehat G(k)|\ge\gamma\), then
\[
 \gamma^2\le |\mathbb E_U D(x)c_k(x)|^2\le C\,\mathbb E_U |c_k(x)|^2 .
\]
Thus \(|c_k(x)|\ge\gamma/\sqrt{2C}\) with probability at least \(\gamma^2/(2C)\) over a draw from \(U\). Indeed the squared magnitude lies in \([0,1]\), and a variable in this interval of mean at least \(v\) is at least \(v/2\) with probability at least \(v/2\).

Draw \(x\) once and hold it fixed throughout one heavy-frequency search on the sole varying coordinate \(t\). A dyadic threshold within a factor two below \(\gamma/\sqrt{2C}\) suffices. To estimate the squared Fourier mass in an interval, draw a shift according to a dyadic upper bound for the absolute Dirichlet kernel and choose an independent uniform origin. Query the two addresses with fresh program randomness and the same \(x\). Each is uniform conditional on the shift, \(x\), and earlier interval estimates. Parseval bounds the number of intervals requiring refinement. The search caps the number of estimates even on inaccurate runs. At each fixed \(x\) it lists all frequencies above threshold with probability at least \(9/10\). Verify gcds at the reported addresses. [Interval estimator, precision bounds and search cap](mixed-fourier-frequencies-from-uniform-address-scores.md)

Repeat with independent lists until a factor is verified. The expected cost of a capped search given \(x\) is bounded by a polynomial in \(L,\sqrt C/\gamma\) times one plus the mean cost at uniform \(t\) for this \(x\). Averaging therefore uses \(1+T\), even when successful lists are expensive. Each attempt starts only after earlier independent failures, so its mean cost divided by its success probability bounds the total expected cost. Including reference sampling at mean cost \(T_U\), the bound is
\[
                       (1+T+T_U)\operatorname{poly}(L,\sqrt C/\gamma).
\]
The proof also covers correlated lists when an upper bound for the second moment of their joint density is available.

## Centered sums and rejection sampling

Use the smoothed centered-sum density relative to uniform on residues
\[
 f(x)=\prod_{p^e\parallel n}\bigl(1+2a\cos(2\pi Z_p x/n)\bigr),
 \qquad 0<a\le(4L)^{-1},
\]
where \(Z_p\equiv2\bmod p^e\) and is zero on each other whole prime power. Suitable powers of \(1/4\) arise from independent differences of observed high digits. [Physical construction at unit lows](bounded-convolution-density-and-factor-recovery.md)

Under uniform \(x\) the local phases are independent by CRT. Each cosine has mean zero and second moment \(1/2\), since the odd local modulus exceeds one and does not divide four. For \(J\) independent residues of this law versus \(J\) independent uniform residues,
\[
 \mathbb E_U D^2=(1+2a^2)^{J\omega(n)}\le \exp\!\bigl(J/(8L)\bigr).
\]
The upper bound uses only the written length. One may use the integer bound \(2^{\lceil J/L\rceil}\). For \(J=O(L\log(2L))\) and \(\gamma^{-1}\) polynomial in \(L\), the search has polynomial overhead. More generally put \(Q=L^{1/4}(\log(2L))^{3/4}\). For \(J=O(LQ)\) and \(\gamma^{-1}=\exp(O(Q))\), the overhead is \(\exp(O(Q))\). These bounds allow for writing the list.

One source of such a program is rejection at a written address. A proposal consists of one \(f\)-distributed residue and fresh internal randomness. At \(t\), public code tests whether to accept and computes a signed score of magnitude at most one on acceptance. Let \(p(t)>0\) be its acceptance probability and \(B(t)\) its mean accepted score. Given \(J\) independent proposals, return the first accepted score and return zero if all fail. The mean is exactly
\[
                      G_J(t)=\bigl(1-(1-p(t))^J\bigr)B(t).
\]
Every Fourier coefficient changes from that of \(B\) by at most \(\mathbb E_{t\ {\rm uniform}}(1-p(t))^J\). If \(|\widehat B(k)|\ge\gamma\) at a split address, it suffices that this expectation be at most \(\gamma/2\). For \(p(t)\ge\alpha\) at every address, use \(J=\lceil\log(2/\gamma)/\alpha\rceil\) with natural logarithm. If only the mean reciprocal \(\mathbb E_t[1/p(t)]\le1/\alpha\) is supplied, the mean waiting time and Markov's inequality give the alternative \(J=\lceil2/(\alpha\gamma)\rceil\). A lower bound on \(\mathbb E_t p(t)\) alone gives neither cutoff. Programs using several independent residues per proposal count them all in the second-moment bound.

The truncated program runs on the written uniform list using the same public acceptance and score rules. It may test all entries and return the first accepted score. Thus \(J\) times the average cost of one test at an independent uniform address and uniform residue bounds its mean evaluation cost, plus overhead for handling the list. For example, if \(p(t)\ge c/L\) and \(\gamma\ge L^{-d}\) for fixed \(c,d>0\), a bounded score with the stated split coefficient gives a polynomial-overhead reduction. This argument requires the test to run on supplied residues. An interface delivering only a fresh conditional outcome does not provide those evaluations.

## An equality with a public anchor

An exact conditional transcript is available for bounded public weights. Let \(X\) consist of a fixed number of independent centered digits at written lows with a supplied count \(\omega(n)\le4\). Put \(Z=[b+\sum c_iX_i]_n\). Let the independent anchor \(A\) have point probability \(w(a)/n\), with \(0\le w\le M\) and uniform mean one. At the observed equality \(A+Z=t\bmod n\), the weight on \(X\) is \(w(t-Z)\) and the equality has probability \(\mu(t)/n\), where \(\mu(t)=\mathbb E w(t-Z)\). Suppose an acceptance test with conditional success probability \(w(t-Z)/M\), together with the desired decisions after substituting \(A=t-Z\), can be implemented by a randomized tree of a fixed number of affine interval tests on the same digits. The acceptance randomness must be independent of any separate output randomness conditional on the digits. Draw the tree's public randomness, sample its joint decision path, and keep the requested output on acceptance. The conditional law is exact and the expected number of trials is \(M/\mu(t)\) when \(\mu(t)>0\). Charge the cost of constructing the trees as well as sampling their paths. [Affine interval tests of independent centered digits](affine-interval-tests-of-independent-centered-digits.md)

For example, take \(A\) uniform on a written cyclic interval of length \(h\) comparable with \(n\). Here \(M=n/h\) and one affine test suffices for acceptance. If \(Z\) has density bounded below by a positive constant then so does \(\mu(t)\). For two independent stationary digits at the same fixed low, the density of their difference is at least \(2^{-\omega(n)}\), since its local factors are one plus half a cosine. The difference of two observed quadratic high digits has the same lower bound at a common unit low, where multiplication by twice the low permutes the residues. This prices fixed-depth conditional decisions at every equality value in constant expected trials although the equality itself has probability of order \(1/n\). For a fixed anchor shape, \(\widehat\mu(k)=\widehat f_Z(k)\widehat w(k)\), where \(f_Z\) is the density of \(Z\). A large coefficient of \(\mu\) requires a coefficient at least as large in the public \(w\), since the characteristic function of a probability law has modulus at most one.

The uniform-list search permits the tests and the subsequent processing of their outputs to depend on the address. Its factoring conclusion requires an exhibited public score and a lower bound on a split coefficient for every input needing a split. The bounded-anchor construction establishes the conditional decisions. Such a coefficient bound for them remains open.
