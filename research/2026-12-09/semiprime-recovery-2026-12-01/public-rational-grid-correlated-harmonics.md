# Correlated harmonic readings on a public rational grid

Let \(N=pq\) be a product of distinct odd primes, \(p\) the named prime, and \(P\le\min(p,q)\) a public lower bound. Choose integers \(2\le b<P\), \(2\le W<p\), and \(D\ge1\). At the public lags
\[
 c_t=\operatorname{round}(Nt/b),\qquad 0\le t<b,
\]
ties may be resolved either way. Prescribe a nonzero first bin \(0<h<W\) of the stride-one Fejér reading for a uniform nonzero harmonic \(J\bmod p\). A policy may choose up to \(D\) follow-up lags from this grid. At each step it chooses the grid index and a rational phase \(\varphi\) from its previous replies and independent public coins. The next sign uses fresh randomness with conditional mean \(\cos(2\pi(c_tJ/p+\varphi))\), keeping the same \(J\) throughout.

If
\[
                       b(W-1)+Db/2<P,                               \tag{1}
\]
one draw from a public posterior modulo \(N\) simulates the **entire conditional transcript exactly**, for every such policy and every prescribed \(h\). The certificate uses just (1). The computation needs one posterior draw and at most \(D\) scalar cosine draws. Earlier strip and signed-path results use agreement of divisibility across the frequencies on a path. Here multiplication by the common denominator \(b\) proves that agreement for every path in advance. [Conditional strip argument](conditional-frequency-strips-and-divisor-multiples.md) · [Adaptive signed-path argument](adaptive-shared-phase-binary-transcripts.md)

## Why one posterior draw suffices

Write \(e(x)=\exp(2\pi i x)\) and \(f_h(\theta)=|W^{-1}\sum_{a=0}^{W-1}e(a(\theta-h/W))|^2\). For \(m=p,N\), averaging \(f_h\) on the full \(m\)-grid gives \(1/W\), since its only frequencies satisfy \(|z|\le W-1<m\) and its constant coefficient is \(1/W\). Also \(f_h(0)=0\). Removing the zero harmonic changes the unconditional probability of bin \(h\) to \(m/((m-1)W)\), but gives exactly the same conditional mass \((W/m)f_h(j/m)\). This is why the specified nonzero bin needs no correction to the posterior.

Fix the policy coins and one complete path of length \(d\le D\), with signs \(y_i\), grid indices \(t_i\), and phases \(\varphi_i\). Conditional on bin \(h\), its probability on the \(m\)-grid is \(W\) times the full grid average of
\[
  f_h(\theta)\,2^{-d}\prod_{i=1}^d
  \bigl[1+y_i\cos(2\pi(c_{t_i}\theta+\varphi_i))\bigr].
\]
Each frequency is \(k=z+\sum_i\epsilon_i c_{t_i}\) with \(|z|\le W-1\) and \(\epsilon_i\in\{-1,0,1\}\). The integer
\[
 v=bk-N\sum_i\epsilon_i t_i
   =bz+\sum_i\epsilon_i(bc_{t_i}-Nt_i)
\]
satisfies \(|v|\le b(W-1)+Db/2<P\). If \(p\mid k\), then \(p\mid v\), forcing \(v=0\). Thus \(N\mid bk\), and \(\gcd(b,N)=1\) gives \(N\mid k\). The converse follows from \(p\mid N\). The two grid averages retain the same coefficients. This holds for every terminal path, including paths that stop early, so averaging over the policy coins preserves the joint law.

The simulator draws \(j\bmod N\) with weights \((W/N)f_h(j/N)\) and uses that same draw to generate all the signs. The dyadic rejection envelope for a prescribed bin has total weight at most \(5N/W\) against target weight \(N/W\). Certified comparisons with successive random bits give expected polynomial bit work in \(\log N\) for that draw. For rational phases of at most \(L\) bits, each further Bernoulli comparison has expected polynomial bit work in \(L+\log N\), in addition to the policy's own work. Only the lags actually requested on the realized path are evaluated. [Exact public posterior sampler](postselected-fourier-readings-at-a-prescribed-bin.md)

## Which correlations survive

At any \(0<t<b\) and \(|z|<W\), the condition \(p\mid c_t+z\) would imply \(b(c_t+z)=Nt\) by the same size argument. This is impossible because \(b\nmid t\) and \(\gcd(b,N)=1\). The posterior first moment \(\mathbb E[e(c_tJ/p)\mid h]\) therefore vanishes. For two independent posteriors given \(h\), the difference-probe mean is the squared modulus of that moment, hence **zero at every nonzero numerator**. This holds for each \(h\), and therefore for a random nonzero bin as well. [Difference-probe energy and its resolving regime](difference-of-two-harmonics-at-a-random-bin.md)

The single-harmonic transcript can still have a large joint moment. For \(b\ge5\) and \(D\ge3\), use zero phases and lags \(c_1,c_1,c_2\), writing \(X_1,X_2,X_3\) for the signs. The modes \(c_2\) and \(2c_1+c_2\) vanish by the preceding argument with numerator sums \(2,4\), neither divisible by \(b\). The residual \(r=2c_1-c_2\) belongs to \(\{-1,0,1\}\). The cosine product identity and the Fejér coefficient at \(r\) give
\[
 \mathbb E[X_1X_2X_3\mid h]
       =\tfrac14(1-|r|/W)\cos(2\pi r h/W).
\]
At \(h=1\) this approaches \(1/4\) as \(W\) grows. For inputs with \(\max(p,q)<2\min(p,q)\) one can take \(P=\lfloor\sqrt{N/2}\rfloor\), \(W=\lfloor P/(2b)\rfloor\), and \(b,D\) polynomial in \(\log N\). For sufficiently large \(N\), (1) holds and the whole policy costs polynomial expected work if the policy and its phase descriptions have polynomial cost. These widths exceed \(N^{1/4}\). The surviving moment is determined by the public rounding residual \(r\).
