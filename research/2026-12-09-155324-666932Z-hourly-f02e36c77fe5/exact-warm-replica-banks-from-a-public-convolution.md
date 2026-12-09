# Exact warm replica banks from a public convolution

Let \(n>1\) be odd, \(m\ge1\) an integer given in binary, \(L=\lceil\log_2(2n)\rceil\), and \(e(t)=\exp(2\pi it)\). Consider the globally normalized all-low law on \(u,J_1,J_2\bmod n\) with weight \(|F_n(u+nJ_1)F_n(u+nJ_2)|^{2m}\), where \(F_n(v)=\sum_{z^2=1\bmod n^2}e(vz/n^2)\). Write \(W=2(J_1-J_2)\bmod n\). Some whole prime powers dividing \(n\) may be named, with bases and exponents verified by primality tests and division. Supply the number \(r\) of remaining whole prime powers. We give exact samplers for observations of the same \(W\) under a size promise on these remaining components. With \(r=0\) the supplied factors give a direct draw.

* For one Fejér label of width \(B\ge2\) and signed stride \(s\ne0\), put \(K=|s|(B-1)\). It suffices that each remaining \(D\) satisfies \(D\ge K+\sqrt{2m b_F}\), where \(b_F=O(L+\log(2m)+\log B)\).
* For an adaptive binary cosine bank of depth at most \(d\ge1\), assume that on every path the sum of the absolute values of the signed carriers is at most \(K\). It suffices that each remaining \(D\) satisfies \(D\ge K+\sqrt{2m b_d}\), where \(b_d=O(L+d\log((d+1)(m+1)))\).

Explicit sufficient values of \(b_F,b_d\) appear below. Each sampler has polynomial expected bit work in \(L,\log(2m),\log(2+K),d\), the written data and policy work bounds, with \(\log B\) also charged for a Fejér label. The size promise is used in the proof. The expected-work guarantee assumes that the supplied count and size promise are correct. The earlier direct sampler agrees exactly with a public convolution when no relevant alias occurs. Here aliases can contribute, and a rare correction pays for their exact effect. [Direct public banks in the alias-free range](direct-public-banks-of-warm-unsquared-replica-lags.md#the-low-frequency-identity)

## A quantitative alias bound

For a whole component \(D=p^e\parallel n\), let \(\delta_D\) be the local cyclic difference. These differences are independent and \(W/n=\sum_D\delta_D/D\bmod1\). For integer \(a\), put \(h_a=\binom{2m}{m+a}/\binom{2m}{m}\) on \([-m,m]\) and zero elsewhere. Set \(f_D(t)=\sum_{a\equiv t\bmod D^2}h_a\). The exact local characteristic is
\[
 \Phi_D(k)=\mathbb E\,e(k\delta_D/D)
 =\frac{\sum_{t\bmod D^2,\ t\equiv k\bmod D} f_D(t)^2}
             {\sum_{t\bmod D^2,\ t\equiv0\bmod D} f_D(t)^2}
 \quad\in[0,1].
\]
For a named \(D\), this ratio has an absolute-precision evaluator polynomial in \(\log D,\log(2m)\) and the requested bits, including when distinct fine aliases contribute to the same \(f_D(t)\). Named components also admit full local draws with polynomial expected bit work. [Folded characteristic and its evaluator](all-low-replicas-and-their-folded-binomial-characteristics.md) · [Full all-low draws with supplied factors](exact-small-stride-fejer-transcripts-of-an-all-low-replica-lag.md#full-draws-with-supplied-factors)

The folded midpoint inequality gives \(\Phi_D(k)\ge h_k^2\) for every \(D,m,k\). It follows by folding \(h_{a+k}+h_{a-k}\ge2h_k h_a\), squaring by convexity and summing over the zero coarse class. For the other direction, the product for \(h_a\) gives \(h_a\le\exp(-a^2/(2m))\). Fix \(|k|\le K<D\). The sum of \(h_a\) on \(a\equiv k\bmod D,\ a\ne k\), is at most
\[
 T_D=\frac{2\exp(-(D-K)^2/(2m))}{1-\exp(-D^2/(2m))}.
\]
Indeed the two tails have \(|a|\ge jD-K\) at their \(j\)-th sites, \(j\ge1\), and consecutive squared lower bounds differ by at least \(D^2\). The numerator of \(\Phi_D(k)\) is a sum of squares of nonnegative subsums of \(h_k\) and these tails, hence is at most \((h_k+T_D)^2\). Its denominator is at least one. Consequently
\[
             0\le\Phi_D(k)-h_k^2\le 2T_D+T_D^2 .                    \tag{1}
\]
This upper bound charges even the terms folded together modulo \(D^2\). [Folded midpoint inequality](exact-small-stride-fejer-transcripts-of-an-all-low-replica-lag.md#a-folded-binomial-bound-at-every-power)

Let \(b\ge4\). If \(D\ge K+\sqrt{2mb}\), then \(T_D\le3\cdot2^{-b}\), so the right side of (1) is at most \(8\cdot2^{-b}\). Replace each of the \(r\) remaining characteristic factors by \(h_k^2\), retaining the exact named factors. Telescoping the product, all of whose factors belong to \([0,1]\), bounds its error by
\[
                         E_b=8L\,2^{-b}\qquad(|k|\le K).             \tag{2}
\]

## Sampling the common public phase

On an auxiliary power of two \(N\), draw \(Y\bmod N\) with probabilities \(\cos^{2m}(\pi y/N)/(Nc_m)\), where \(c_m=4^{-m}\binom{2m}{m}\). If \(N>2(m+K')\), its finite cosine expansion gives \(\mathbb E\,e(kY/N)=h_k\) at every \(|k|\le K'\). The draw has polynomial expected bit work in \(\log N,\log(2m)\) by dyadic-envelope rejection. The proof uses the uniform grid and the cosine expansion, both valid at even \(N\). In particular the point masses are at most \(2\sqrt m/N\), since \(c_m\ge1/(2\sqrt m)\). [Public cosine component sampler](direct-public-banks-of-warm-unsquared-replica-lags.md#exact-public-component-sampling)

Draw the named local differences and \(r\) independent pairs \(Y_i,Y_i'\). The surrogate is the single rational phase
\[
                     T=\sum_{\rm named}\delta_D/D+
                             \sum_{i=1}^r(Y_i-Y_i')/N\pmod1 .
\]
Use the same \(T\) for all questions in a transcript, with the chosen integer representatives of the carriers. Its characteristic \(\Psi\) on \([-K',K']\) is the product of the named factors and \(h_k^{2r}\). Thus (2) compares the actual characteristic with an acquired probability law. For perspective, with \(m_0=m+1/2\) and \(0\le k\le m/2\), the product gives \(\log h_k=-2\sum_{j<k}\operatorname{atanh}((j+1/2)/m_0)=-k^2/m_0+O(k^4/m_0^3)\), with the sum from \(j=0\). A wrapped centered Gaussian of variance \(r/(\pi^2m_0)\) gives the leading characteristic for the \(r\) replacement components. The algorithm samples the exact cosine powers and retains this dependence on the supplied count.

## A Fejér label

The conditional mass of label \(a\in[0,B)\) at phase \(t\) is \(K_B(st-a/B)\), where \(K_B(z)=B^{-2}|\sum_{j=0}^{B-1}e(jz)|^2\). Let \(p_a\) be its surrogate mass and \(q_a\) its native mass. Cases \(B=1\) or \(s=0\) give the zero label directly. Choose the least power of two \(N>2(m+B|s|)\). The triangular Fourier coefficients \((B-|j|)/B^2,\ |j|<B\), sum to one. Label shifts change them by phases, so \(|q_a-p_a|\le E_b\). For approximation alone, the label distributions have TV distance at most \(\sqrt{B-1}\,E_b/2\). Indeed their nonzero discrete Fourier coefficients are convex combinations of the characteristic values at \(sj\) and \(s(j-B)\), \(1\le j<B\), so Parseval and Cauchy–Schwarz give this bound.

Assume now \(r\ge1\). The sine formula for \(K_B\) implies \(K_B(st-a/B)\ge B^{-2}\sin^2(\pi Bst)\) even at removable singularities. Hence
\[
         p_a\ \ge\ \frac{1-\Re\Psi(Bs)}{2B^2}
               \ \ge\ \Gamma_F^{-1},\qquad
         \Gamma_F=2B^2(m+1).
\]
Here \(\Psi(Bs)\le h_{Bs}^{2r}\le h_1^2=(m/(m+1))^2\) because the named factors are at most one. For explicit parameters take
\[
 g_F=4(L+\lceil\log_2(2B)\rceil+2),\quad
 \theta=2^{-g_F},\quad b_F=g_F+\lceil\log_2(64(L+1)\Gamma_F)\rceil .
\]
At \(b=b_F\), (2) gives \(E_b\le\theta/\Gamma_F\). Thus \(q_a\ge(1-\theta)p_a\) and \(q_a\le p_a+\theta/B\).

With probability \(1-\theta\) issue a surrogate label. On the \(\theta\) branch factor \(n\). The residual distribution has masses \(R_a=p_a+(q_a-p_a)/\theta\) satisfying \(0\le R_a\le p_a+1/B\). Propose a label from the half-and-half mixture of the surrogate and a uniform label, and accept with probability \(R_a/(p_a+1/B)\). The acceptance probability averaged over proposals is exactly \(1/2\), since the residual masses sum to one. Combining both branches gives precisely \(q\).

For an arbitrary integer width \(B\), conditional Fejér labels on a supplied rational phase have an elementary exact sampler. Center at a nearest circular label, giving that label envelope one. At circular integer distance \(j\ge1\), the sine formula bounds its mass by \(1/(4(j-1/2)^2)\le1/j^2\). Use envelope \(2^{-2h}\) on each shell \(2^h\le j<2^{h+1}\), drawing uniformly by the shell's integer multiplicity. The total envelope is at most five. Exact lazy acceptance uses the sine formula, checking integral arguments first. The rational phase denominator divides \(nN\) for \(T\), so a nonzero sine in a denominator costs \(O(\log(nNB))\) guard bits. Dyadic widths alternatively admit sequential cosine bits. [Fejér feedback](fejer-labels-from-dyadic-banks-and-divisor-window-receivers.md#an-actual-label-from-the-warm-bank)

Only on the open branch are \(q_a,p_a\) evaluated pointwise. Use their at most \(2B-1\) Fourier terms and the local characteristic evaluator. For \(j\) absolute bits in the acceptance coin, \(j+O(g_F+\log B+\log L+1)\) bits and polynomial arithmetic guards suffice, since \(p_a+1/B\ge1/B\) and the ratio lies in \([0,1]\). A uniform real comparison has geometrically decreasing probability of refinement. Trial division to complete the factorization costs \(O(\sqrt n)\) times a bit polynomial. Both this cost and the \(O(B)\) evaluation per proposal are paid by \(\theta\).

## A full adaptive cosine transcript

Fix the public policy randomness. At each node the signed outcome \(z_i\in\{-1,1\}\) at latent phase \(t\) has probability \((1+z_i\cos(2\pi(k_i t+\phi_i)))/2\), with rational rotation \(\phi_i\). The carrier and rotation may depend on the earlier outcomes. Assume the policy has a public work and bit-size bound along all answer paths. Pad early termination to \(d\) steps with independent fair signs (\(k_i=0,\ \phi_i=1/4\)) and discard the padding at the end. Take the least power of two \(N\ge256(d+1)(K+1)(m+1)\). At \(K=0\) simulate the public policy directly.

On a fixed sign string \(o\), let \(c(o)\) be the product of its zero-carrier factors. Its remaining factors are shifted squared sines with nonzero integer frequencies of total absolute size at most \(K\). Each has Fourier coefficient one-norm one. Thus (2) gives the leafwise error \(|q_o-p_o|\le c(o) E_b\). For approximation of the entire transcript, the conditional probability of any event is a trigonometric polynomial in the latent phase with values in \([0,1]\) and degree at most \(K\). Its nonconstant Fourier coefficients have squared sum equal to its uniform-input variance, at most \(1/4\). By (2) and Cauchy–Schwarz the TV error is at most \(\sqrt{K/2}\,E_b\). For exact sampling we use a lower bound proportional to the same \(c(o)\) as the leafwise error.

In the draw of \(T\), condition on everything except one public \(Y\). For a fixed nonzero \(|k|\le K\) and any rotation, a circular interval of radius \(\epsilon=1/(64(d+1)\sqrt{m+1})\) occupies a fraction at most \(2\epsilon+2K/N\) of the values of \(kY/N\) under uniform \(Y\), counting multiplicities. This follows from its uniform grid of size \(N/\gcd(k,N)\). Under the cosine law the probability is at most \(2\sqrt m(2\epsilon+2K/N)\le1/[8(d+1)]\). Apply this to the zero of each squared sine as a function of its angle. With probability at least \(1/2\) all the nonzero-carrier factors are at least \(4\epsilon^2\). It follows that
\[
        p_o\ge \tfrac12 c(o)\Gamma^{-d},\qquad
        \Gamma=1024(d+1)^2(m+1).
\]
Take \(g=4(L+d+2)\), \(\theta=2^{-g}\) and
\[
             b_d=g+\lceil\log_2(64(L+1))\rceil+d\lceil\log_2\Gamma\rceil .
\]
Then \(E_{b_d}\le\tfrac12\theta\Gamma^{-d}\). Every leaf obeys \(q_o\ge(1-\theta)p_o\) and \(q_o\le p_o+\theta 2^{-d}\). The same residual algorithm applies with a uniform \(d\)-bit string in the half-and-half proposal. It costs a mean of two proposals on the factorization branch and gives the exact full transcript.

For a proposed leaf, replay its path and expand its at most \(d\) factors, evaluating at most \(3^d\) characteristic terms on the open branch. A zero public factor gives \(q_o=p_o=0\) exactly, detectable by a rational-angle congruence. For a positive zero-carrier factor with rotation denominator \(v\) its squared-sine form is at least \(v^{-2}\), because a nonzero circular distance to its zero is at least \(1/(2v)\). Thus \(2\sum_i\lceil\log_2(2v_i)\rceil\) further bits would cover relative evaluation of a nonzero \(c(o)\). Absolute evaluation suffices for the residual coin because its denominator \(p_o+2^{-d}\) is at least \(2^{-d}\), including on an impossible leaf. Certified absolute \(j+O(g+d+\log L)\) bits with arithmetic guards suffice for \(j\) bits in the coin, using the coefficient one-norm bound to propagate errors. Even term-by-term absolute error allocation uses only \(O(d)\) extra bits. All rational-angle, binary-factorial and integer arguments have polynomial written lengths. The open probability \(2^{-g}\) pays both \(3^d\) and \(\sqrt n\). Each surrogate draw and policy evaluation has polynomial expected cost. An initial independent public policy seed may now be averaged over, using the same bounds for each fixed seed.

The public convolution and rare correction were developed with ROOT and the replica-source reviewers. The returned observations are measurements of a single native lag. The common surrogate phase serves as a proposal and the remaining component count is part of the input.
