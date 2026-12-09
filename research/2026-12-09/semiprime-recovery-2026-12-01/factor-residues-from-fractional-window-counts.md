# Factor residues from ordinary counts near rational starts

Let \(N=pq\) for distinct odd primes. A sufficient arithmetic reading for factoring is the answer to a comparison of nonnegative counts. The comparison has one threshold, the selected window width stays fixed through the whole reconstruction, and every requested start is \(t/m\bmod N\) for a small prime \(m=O(\log N)\). In fact the decoder only needs the comparison on random, recorded numerators \(t\). The quantity being compared uses no complex phase.

## The count to measure

For a residue \(x\) let \(R(x)\) count its square roots modulo \(N\). Choose a uniform unit \(d\) of Jacobi symbol \(-1\) by rejection, checking gcds. Keep the same \(d\) throughout. One of the two primes \(\ell\mid N\) has \(\chi_\ell(d)=1\), the other has character value \(-1\). The worker does not need to know which is which. Multiplying the local root counts gives the identity at every residue, including nonunits,
\[
      \tfrac12\{R(x)+R(dx)\}=1+\chi_\ell(x).
\]
A positive record with this law relative to uniform measure is easy to draw: choose \(s\) uniformly modulo \(N\) and return \(s^2\) or \(s^2/d\), fairly. The mixture and the selection of one local character are established sources. [Existing semiprime source](balanced-period-fourier-reduction.md) · [Two aligned measurements](factor-harmonics-at-every-window-start.md)

For a positive integer \(B\), use a triangular window and define
\[
 C_B(y)=\tfrac12\sum_{0\le i,j<B}\big[R(y+i-j)+R(d(y+i-j))\big],
 \qquad V_B(y)=(C_B(y)-B^2)/B .
\]
The center \(B^2\) is the exact mean count under a uniform choice of \(y\). Fix a prime \(m\ge257\) coprime to \(N\), choose \(t\) uniformly from \(0,\ldots,m-1\), and put \(y_t=t m^{-1}\bmod N\). Request a sign in \(\{-1,1\}\). It must equal the sign of \(C_B(y_t)-B^2\) when \(|C_B(y_t)-B^2|>B^{3/2}/256\); either answer is allowed inside that band. One may additionally corrupt up to 1% of comparisons in probability, averaged over uniform numerators, for each modulus. Fresh independent calls suffice. The good width satisfies
\[
                    0.45\ell\le B\le0.55\ell .
\]
A geometric schedule with fixed ratio \(1.1\), rounding to integers, includes such a width for each large \(\ell\). Small factors can first be tried directly. The decoder caps the work and number of trials for each guess. When \(p<q<2p\), a constant number of guesses on the known interval \([\sqrt{N/2},\sqrt{2N}]\) covers either prime.

## Why the answer reveals a residue

Write \(e(z)=\exp(2\pi\mathrm{i}z)\) and \(D_B(z)=\sum_{a=0}^{B-1}e(az)\). Gauss inversion gives the exact finite identity
\[
 V_B(y)=\frac1{B\tau_\ell}\sum_{j=1}^{\ell-1}
           \chi_\ell(j)\,e(jy/\ell)|D_B(j/\ell)|^2,
 \qquad \tau_\ell=\sum_{j\bmod\ell}\chi_\ell(j)e(j/\ell).
\]
The terms at \(j=\pm1\) form a real sinusoid of amplitude
\(M=2|D_B(1/\ell)|^2/(B\sqrt\ell)\). Its phase is fixed independently of \(y,m,t\). Put \(s=B/\ell\). The classical quadratic Gauss sum has modulus \(\sqrt\ell\). On the good width, the geometric sum implies \(M/\sqrt B\ge 2\sin^2(0.45\pi)/(\pi^2 0.55^{3/2})>0.48\). Parseval gives \(\sum_{j\bmod\ell}|D_B(j/\ell)|^2=\ell B\). After deleting the zero term and the two leading terms, the total remaining absolute amplitude divided by \(M\) is at most
\[
 \frac{B(\ell-B)}{2|D_B(1/\ell)|^2}-1
 \ \le\ \frac{\pi^2s(1-s)}{2\sin^2(\pi s)}-1 <0.266 .
\]
This deterministic bound applies separately at every integer \(y\).

Let \(h=-\ell^{-1}\bmod m\). From \(m y_t=t+N a_t\) for an integer \(a_t\),
\[
       y_t/\ell = ht/m+t/(m\ell)\pmod 1 .
\]
Indeed \(a_t(N/\ell)\equiv-t\ell^{-1}\bmod m\). With the phase of the leading sinusoid denoted by \(\phi\), put \(\theta_t=2\pi ht/m+\phi\). The displacement of the leading cosine is at most \(2\pi/\ell\). Remove primes through 4096 at the outset. Combining this error, the tail \(0.266\), and the uncertain count band \(1/(256\cdot0.48)\) shows that whenever \(|\cos\theta_t|>0.30\) the required response equals \(\operatorname{sgn}(\cos\theta_t)\), apart from any extra corruption.

Let \(g_m(t)\) be the mean of a sign response at numerator \(t\). In the absence of the extra corruptions its correlation with this cosine is at least
\[
 \frac2\pi-\frac4m
 -2\left[\frac2\pi(1-\sqrt{1-0.30^2})+\frac{8(0.30)}m\right]>0.54
 \qquad (m\ge257).
\]
In fact the first term bounds the grid mean of \(|\cos|\) from below. The term in brackets bounds the grid mean of \(|\cos|\,\mathbf1_{|\cos|\le0.30}\) from above. Each grid differs from the circle integral by at most the function's total variation divided by \(m\). The respective variation bounds are \(4\) and \(8(0.30)\), and multiplication by \(h\) permutes the grid. Adversarial answers on the uncertain band were already charged. A further 1% sign error reduces the correlation by at most 0.02. Thus
\[
                  |\widehat g_m(h)|>0.52 .
\]
Because \(g_m\) is real and \(\mathbb E_t|g_m(t)|^2\le1\), every *other* nonzero frequency pair has magnitude at most \(\sqrt{(1-2(0.52)^2)/2}<0.48\). Estimating all \(m-1\) nonzero coefficients to error 0.01 therefore identifies the pair \(\{\pm h\}\). Hoeffding's inequality takes \(O(\log(m/\delta))\) uniform labelled responses for simultaneous success \(1-\delta\). The same response contributes to every empirical coefficient. A polynomial number of precision bits suffices for the elementary phases; a fixed additive precision inside the 0.01 budget suffices as well.

## From residues to a divisor

Invert either of the two recovered residues and square the result. This gives \(\ell^2\bmod m\) regardless of the sign. Take consecutive primes starting at 257 until their product exceeds \(N^2\); check each against \(N\) first. Their largest value is \(O(\log N)\) by the usual elementary Chebyshev bound. For example, the middle binomial coefficient \(\binom{2n}{n}\ge 4^n/(2n+1)\) divides \(\operatorname{lcm}(1,\ldots,2n)\) by the factorial valuation formula. Prime powers of exponent at least two contribute at most \(\sqrt{2n}\log(2n)\) to the log of this lcm. Removing the fixed initial primes gives the asserted bound. CRT in the nonnegative range now gives the integer \(\ell^2\) itself. Take an exact integer square root and verify the divisor. Assign the per-modulus error so their sum is at most \(1/4\). Bad width guesses cannot produce an incorrect verified split.

Consequently a bounded \(\exp(O(Q_N))\) implementation of this real comparison, \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), would split every semiprime in that time in expectation. For a uniform-expected-time implementation, a cap at 2,000 times its expected budget adds at most 0.0005 to the mean failure probability. Even on top of the allowed 1%, the displayed numerical lower bound still exceeds 0.52 after this loss. The threshold compares two integers at relative precision of order \(B^{-1/2}\) on actual root counts. Cheap fresh square records alone give neither that precision nor the sign.

The usual sample-mean estimate has a concrete cost here. Draw one record \(X\) from the positive mixture, and write \(Y=(1-|X-y|_N/B)_+\), where \(|\cdot|_N\) is least circular distance. At the favorable balanced width \(B\asymp\sqrt N\),
\(\mathbb EY=C_B(y)/(NB)=(B/N)(1+O(B^{-1/2}))\) uniformly in \(y\), by the preceding amplitude and tail estimates. Since the density is at most two, \(\Pr(Y>0)\le4B/N\). Cauchy–Schwarz gives \(\mathbb E Y^2\ge(\mathbb EY)^2/\Pr(Y>0)\), and \(Y^2\le Y\). Hence \(\operatorname{Var}(Y)=\Theta(B/N)\). The estimator \(NB\overline Y\) from \(T\) independent records has root-mean-square count error \(\Theta(B^{3/2}\sqrt{N/T})\). This specific estimator takes order \(N\) records at the required precision. The calculation leaves open methods using the latent roots jointly or directly evaluating the arithmetic sum.

## What can already be computed at these starts?

There is a small explicit list of profiles, with one unknown multiplication of the labels for each modulus. For \(|j|\le\ell/2\) the bound \(|D_B(j/\ell)|\le\ell/(2|j|)\) gives, after scaling \(V_B\) by \(\sqrt B\), a uniform tail of at most \(1/(2s^{3/2}J)\) beyond \(|j|=J\). For each fixed desired accuracy, \(J\) is fixed. The remaining normalized coefficient for a positive \(j\), up to the unit phase of \(\tau_\ell\) and the sign \(\chi_\ell(j)\), is
\[
     \frac{\sin^2(\pi s j)}{s^{3/2}\ell^2\sin^2(\pi j/\ell)} .
\]
At fixed \(J\) this converges uniformly to \(\sin^2(\pi s j)/(s^{3/2}\pi^2 j^2)\). Guess a sufficiently fine fixed grid value of \(s\in[0.45,0.55]\), the parity of the local character, and its signs at the first \(J\) positive integers. One list entry then approximates every normalized column on every \(m\) to the desired accuracy when evaluated at the angle \(ht/m\). Sampling an *unrecorded* uniform angle on this discrete grid is possible because multiplication by \(h\) is a permutation. The list construction cannot identify the corresponding recorded numerator \(t\) in that entry, which is the association the CRT decoder uses.

A directly known part of the centered sum at \(y=0\) comes from the positive integer squares \(j=z^2<B\). For \(\sqrt B<\ell\), their character is one, and their contribution is exactly \(\sum_{1\le z^2<B}(1-z^2/B)=(2/3)\sqrt B+O(1)\) by integer square root and the sum of squares. The opposite squares also have a common local sign. For a general numerator \(t\), the identity \(\chi_\ell(y_t+j)=\chi_\ell(m)\chi_\ell(t+mj)\) gives an exact similar sum of weights over each progression of \(z\) with \(t+mj=z^2\). One may choose an odd square modulus \(m\) coprime to \(N\) to make \(\chi_\ell(m)=1\) in this observation. The count comparison still requires the aggregate over the rest of the interval. The computed contribution at zero and an unlabelled profile do not supply the requested labelled signs.

## An exact half-period comparison on short ordinary intervals

There is also a way to use only starts of size \(O(B)\) before the public dilation. It gives an exact transition at half the hidden prime. It requires more precision near the last bisection steps.

Let \(Z\) be the sum of five independent differences of independent uniform integers from \(0,\ldots,B-1\), and set \(A(y)=\mathbb E_Z[(R(y+Z)+R(d(y+Z)))/2-1]\). This is a rational number with denominator dividing \(B^{10}\). Use the public shift \(\Delta=\lfloor B/2\rfloor\) and form
\[
 T(y)=A(y)-A(-y)+A(y-\Delta)+A(-y+\Delta)-A(y+\Delta)-A(-y-\Delta).
\]
The six constant baselines cancel. At each favorable \(B\), exactly
\[
 \operatorname{sgn}T(y)=\operatorname{sgn}\sin(2\pi y/\ell)
          \quad\hbox{for every integer }y .
\]
Moreover \(|T(y)|\ge|\sin(2\pi y/\ell)|/(200\sqrt\ell)\) for \(\ell>4096\).

To see this, put \(\alpha_j=(|D_B(j/\ell)|/B)^{10}\), \(\theta=2\pi y/\ell\), and \(\eta=2\pi\Delta/\ell\). When \(\ell=3\bmod4\), Gauss inversion with \(\tau_\ell=+\mathrm{i}\sqrt\ell\) makes \(A\) an odd function. Then
\(T(y)=(4/\sqrt\ell)\sum_{j=1}^{(\ell-1)/2}\chi_\ell(j)\alpha_j\sin(j\theta)\).
When \(\ell=1\bmod4\), \(A\) is even and
\(T(y)=(8/\sqrt\ell)\sum_{j=1}^{(\ell-1)/2}\chi_\ell(j)\alpha_j\sin(j\theta)\sin(j\eta)\).
For \(1\le j\le(\ell-1)/2\),
\[
 \frac{\alpha_j}{\alpha_1}\le(1.6/j)^{10},\qquad
 \sum_{j=2}^{(\ell-1)/2}j^2\frac{\alpha_j}{\alpha_1}
 \le(0.8)^{10}(4+8/7)<0.56 .
\]
Here \(\sin(\pi j/\ell)\ge 2j/\ell\), \(\pi/(2\sin(0.45\pi))<1.6\), and the tail from \(j=3\) is bounded by an integral. The inequality \(|\sin(j\theta)|\le j|\sin\theta|\) shows that all higher harmonics together have absolute value at most 0.56 times the absolute leading term, using it also at \(\eta\) in the even case. We have \(\sin\eta>1/2\) and \(\alpha_1\ge [\sin(0.45\pi)/(0.55\pi)]^{10}\). This proves the sign and the stated margin, including exact zeros by symmetry.

The integers from \(\lceil0.8B\rceil\) through \(\lfloor1.2B\rfloor\) lie in \((0,\ell)\) and strictly bracket \(\ell/2\) at a favorable width. Binary-search the transition from positive to negative. The adjacent bracketing integers sum to \(\ell\). Each measurement uses only integer offsets of size at most \(7B\) before multiplication by \(d\). At the adjacent integers the normalized margin is of order \(\ell^{-3/2}\): the lower bound follows above and the matching upper follows from the same sine inequality and tail bound. This procedure trades the fractional decoder's tolerance for its small ordinary starts. Its arithmetic acquisition also remains open.

The [finite verifier](verify_fractional_window_counts.py) separately checks the fractional sign decoder. It used direct square-root counts at all 3,127 starts for \(N=53\cdot59\). On \(65537\cdot65539\), local tables built with the known primes supplied 2,194 signs per orientation. Interval arithmetic certified all winning frequency pairs and both CRT squares. These checks distinguish access to the reference counts from the cost of extracting a divisor once counts are available.

The ten-box transition was also checked by exact integer summation at 20,286 ordinary positions on 24 prime/width combinations. The [partial count calculation](partial-counts-on-fractional-square-grids.md) computes two restricted sets of positive counts directly from the composite input and quantifies the variation left outside them.
