# Dithered thresholds of two coupled modal padding marks

An agreement bit between two threshold readings suffices for the prime-padding factorization receiver when the two padding residues have inverse-polynomial dependence. The coupling can be unknown. The receiver uses both equal and opposite signs for the written core coordinates. Each trial uses fresh hidden variables and two recorded, independently uniform dithers. The argument arose in discussion with ROOT.

## The observed trial

Let \(b>1\) be odd, \(t\ge3\) odd and coprime to \(b\), and \(P\) a supplied prime coprime to \(b\) with \(P\equiv1\bmod 2t\). For an odd modulus \(N\) and a unit \(u\), write
\[
 H_N(u)=\sum_{D=p^e\parallel N}(N/D)^2
           [\,2(N/D)^{-2}u\,]^{\rm signed}_D ,
\]
using least signed residues and all whole prime powers. At a written unit \(u\bmod b\), set \(A=P^2H_b(u)\bmod t\). Choose public signs \(\nu,\sigma\in\{1,-1\}\). The two lows modulo \(bP\) have core coordinates \(\nu P^2u,\nu\sigma P^2u\bmod b\) and hidden padding coordinates \(\rho_1,\rho_2\bmod P\). Each \(\rho_i\) is a uniform unit. Their joint law is fixed across core lows, signs and dithers at this \(b,P,t\).

The two marks \(H_{bP}\bmod t\) are \(M_1=S+\nu A,\ M_2=T+\nu\sigma A\), where \(S,T\) are the respective padding contributions \(b^2[2b^{-2}\rho_i]^{\rm signed}_P\bmod t\). Each of \(S,T\) is uniform because each signed half of the unit interval modulo \(P\) consists of complete blocks of length \(t\). Let \(C\) be the law of \((S,T)\) on \((\mathbb Z/t)^2\). Our dependence hypothesis is \(\|C-U\otimes U\|_{\rm TV}\ge\epsilon>0\), where \(U\) is uniform on \(\mathbb Z/t\). Dependence confined to the fibers of \(\rho_i\mapsto S,T\) is invisible to these marks. [Prime-padding identity and marginal counts](shared-padding-cancellation-of-finite-state-modal-marks.md)

Take the interval \(I=\{0,\ldots,(t-3)/2\}\). Draw \(d_1,d_2\) independently uniformly modulo \(t\), independently of the hidden pair. Read \(Y_i=\mathbf1_I(M_i+d_i)\). The trial needs only the single joint bit \(E=\mathbf1_{\{Y_1=Y_2\}}\) and the two public dithers. A supplier of both bits at the same trial implements this observation. Either individual bit has a law independent of the core even with its own dither specified.

## Learning a translated Fourier mode

Set \(e_t(s)=\exp(2\pi i s/t)\), \(\widehat I(k)=t^{-1}\sum_{a\in I}e_t(-ka)\), and \(\Phi(k,\ell)=\mathbb E e_t(kS+\ell T)\). For \(k,\ell\ne0\bmod t\) the observable complex mean is
\[
 M_{\nu,\sigma}(k,\ell)
   =\mathbb E[E e_t(-kd_1-\ell d_2)]
   =2\widehat I(k)\widehat I(\ell)\Phi(k,\ell)
                    e_t\big(\nu(k+\sigma\ell)A\big).                 \tag{1}
\]
Indeed \(E=1-Y_1-Y_2+2Y_1Y_2\). The constant and the two single-channel terms vanish after integration over the dithers. For the product, integrating each dither first gives \(\widehat I(k)e_t(kM_1)\) and \(\widehat I(\ell)e_t(\ell M_2)\).

At \(1\le k<t\), geometric summation gives \(|\widehat I(k)|=|\sin(\pi k(t-1)/(2t))|/(t\sin(\pi k/t))\). This is \(1/(2t|\cos(\pi k/(2t))|)\) for even \(k\) and \(1/(2t|\sin(\pi k/(2t))|)\) for odd \(k\), hence at least \(1/(2t)\) throughout. The uniform marginals give zero Fourier coefficients on the two punctured axes. Cauchy–Schwarz followed by Parseval gives
\[
   4\epsilon^2\le t^2\sum_{s,v}|C(s,v)-t^{-2}|^2
                     =\sum_{k,\ell\ne0}|\Phi(k,\ell)|^2 .
\]
Some mode thus has \(|\Phi|\ge2\epsilon/t\), and its mean in (1) has magnitude at least \(\epsilon/t^3\) for every sign arrangement.

For **prime \(t\)**, estimate (1) in all four sign arrangements. In each arrangement the same samples estimate every nonzero pair of frequencies. Let \(\eta=\epsilon/(100t^4)\). Bounded real and imaginary Hoeffding estimates and a union bound give simultaneous complex error at most \(\eta\) with probability \(1-\delta\), using in total
\[
               O\big(t^8\epsilon^{-2}\log(8t^2/\delta)\big)          \tag{2}
\]
independent agreement-bit calls. Here a supplied lower bound for the dependence may be used as \(\epsilon\). A channel may also flip the agreement bit with mean probability at most \(\eta/8\) at each written low and sign arrangement, averaged over the dithers and hidden draws with fresh independent trials. Its bias in every complex mean is at most \(\eta/8\). Computing the phases to absolute error at most \(\eta/8\) leaves the remaining error budget for sampling without changing (2). Direct accumulation costs \(O(t^2)\) arithmetic operations per sample with polynomially many bits in \(\log t,\log(1/\epsilon),\log(1/\delta)\).

Select a frequency pair of greatest estimated magnitude in the \(+,+\) arrangement. Its true magnitude is at least \(\epsilon/t^3-2\eta\) on the simultaneous good event. Choose \(\sigma\) so that \(m=k+\sigma\ell\ne0\bmod t\), which is possible since \(t\) is odd. At \(u\) and \(-u\) the means with this arrangement have ratio \(e_t(2mA)\). The common noise coefficient and both interval coefficients cancel, including their phases. To decode, take the argument of \(\widehat M_{+,\sigma}\overline{\widehat M_{-,\sigma}}\) for the two empirical means and round to the nearest \(t\)th root of unity. Its angular error is at most \(4\eta/(\epsilon/t^3-2\eta)<\pi/(2t)\), since an estimate with relative error \(x\le1/2\) changes an argument by at most \(2x\). The remaining rounding margin permits polynomial-bit arithmetic. Invert \(2m\bmod t\) to obtain \(A\). Resampling on different addresses may use the same unknown coupling, but each individual trial uses a fresh independent draw.

## All-input transfer with a prime menu

For each residual core \(b\), put \(L=\lceil\log_2(2b)\rceil,\ K=16L\). Handle primes, perfect powers and prime divisors through \(200L\) first. For each prime \(5\le t\le K\), use the prime \(P\equiv1\bmod 2t\) found in polynomial bit work by the least-prime construction in the full-marks proof. A common prime divisor of \(P\) and the remaining composite already splits it. The padded moduli have bit length \(\log_2 b+O(\log(2L))\). Obtain \(x_b(u)=(H_b(u)-2u)/b\bmod t\) from \(A\) by modular inversion.

Every binomial coefficient in row \(K\) divides \(\operatorname{lcm}(1,\ldots,K)\) by the prime-valuation floor formula, so that least common multiple is at least \(2^K/(K+1)\). Removing repeated powers costs at most \(K^{\sqrt K}\), since their bases are at most \(\sqrt K\). Removing \(2,3\) costs at most another factor six. Thus the prime product exceeds \(b\) for all sufficiently large \(L\), with the finite smaller cases handled by trial division. After the small-prime pretest the signed bound \(|x_b(u)|<b/16\) from the full-marks proof gives its exact integer by centered CRT.

Use these readings at a uniform \(u\bmod b\) and at \([2u]_b\), taking an immediate proper gcd when present and restarting at zero. Put \(J(v)=[2^{-1}x_b(v)]_b\) for each of the two units. The full-marks receiver takes the gcd with \(b\) of
\[
           ([2u]_b-2u)/b + J([2u]_b)-2J(u).
\]
With correct readings this gives a split or an earlier nonunit exit with probability at least \(4/9\) on an odd core having at least two prime bases. Choose \(\delta=1/(100K)\) for each residue reading. The two prime menus fail with probability at most \(1/50\), preserving constant split probability. Verify every divisor and restart independently as needed. [Signed bound, doubled-low gcd and recursive transfer](shared-padding-cancellation-of-finite-state-modal-marks.md)

If \(\epsilon>0\) lower-bounds the induced dependence at every menu member, one split attempt uses \(O(K^9\epsilon^{-2}\log(2K))\) calls by (2), with polynomial additional bit work in \(L,1/\epsilon\). The four sign arrangements are sampled with fixed batch sizes. Thus an expected per-call cost bound at these arrangements and uniformly random written core units and dithers suffices by linearity of expectation. Recursing on verified divisors yields complete factorization if the channel guarantee holds on the residual cores as well. An inverse-polynomial dependence lower bound then gives polynomial expected call count and polynomial additional bit work on the original input.

## What opposite signs alone identify

With only the opposite-sign arrangement, each nonzero \(\Phi(k,\ell)\) gives the phase \(e_t(2(k-\ell)A)\) by calibration at \(u,-u\). For odd composite \(t\) as well, let \(d=\gcd(t,\{k-\ell:\Phi(k,\ell)\ne0\})\). In the exact-law model these phases determine \(A\bmod(t/d)\) by Bézout. Shifting \(A\) by \(t/d\) preserves every coefficient of the full pair law, proving that this modulus is exact for the translation experiment. With finite samples the same readout applies to the gcd from modes bounded away from zero, with their magnitudes charged in (2)'s estimation argument.

For example the physical coupling \(\rho_2=-\rho_1\) gives \(T=-S\), so only \(k=\ell\) survive. The entire opposite-sign pair is then a uniform \((X,-X)\) for every \(A\). For a composite example, couple uniform \(S\) to \(T=S+V\), where \(V\) is independently uniform on the subgroup of order \(d_0\mid t\). The surviving pairs satisfy \(k+\ell=0,\ d_0\mid\ell\). Opposite signs disclose exactly \(A\bmod(t/d_0)\) for odd \(t\). Any such coupling on residues is realized on physical padding units by drawing each coordinate uniformly in its indicated fiber, since the fibers have equal size. These examples account for the two sign choices and the prime denominators used above.
