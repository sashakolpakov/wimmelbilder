# Direct public banks of warm unsquared replica lags

Let \(n>1\) be odd, let \(m\ge1\) be a binary integer, and supply the exact number \(r=\omega(n)\) of distinct prime divisors. Supply also a nonnegative integer frequency budget \(S\), with the promise that every prime divisor of \(n\) exceeds \(m+S\). For the globally normalized common-unit-low replica law
\[
 \Pr(u,J_1,J_2)\ \propto\ |F_n(u+nJ_1)F_n(u+nJ_2)|^{2m},\qquad
 F_n(z)=\sum_{v^2=1\bmod n^2}e_{n^2}(zv),\quad
 W=2(J_1-J_2)\bmod n,                                      \tag{1}
\]
there is a direct public sampler for the following measurements of the **same unsquared** \(W\). No factorization gate is used.

Supply a sequential policy producing integer carriers \(k_j\) and rational rotations \(\phi_j\) from the preceding signs, with public bounds on its number of signs, bit work and output length. On every possible path require
\[
                    \sum_j|k_j|\le S.                       \tag{2}
\]
The returned transcript has exactly the law obtained by drawing (1) once and, successively, drawing signs with conditional probabilities
\[
       \Pr(b_j\mid W,b_0,\ldots,b_{j-1})
       =\frac{1+b_j\cos(2\pi(k_jW/n+\phi_j))}{2}.            \tag{3}
\]
Expected work is polynomial in \(\operatorname{bitlen}(n),r,\log(2m)\), the written policy bounds, and its number of signs. Neither \(m\), \(S\), nor the number of possible transcripts is an enumeration length. The prime-size hypothesis is a promise, not a claim that it can be verified without factoring. An unknown \(r\) gives a menu of candidate laws, not this exact source.

## The low-frequency identity

Write \(D=p^e\parallel n\) and \(P=n/D\). The exact CRT coordinates of [global same-low replicas](heavy-cofactors-in-globally-normalized-same-low-replicas.md#exact-factorization-of-the-globally-tilted-law) give local weights
\[
 w_D(\rho,x)=\cos^{2m}\!\left(\frac{\pi(x+\rho/D)}D\right),
 \qquad p\nmid\rho,
 \qquad W=\sum_{D\parallel n}(n/D)(x_D-y_D)\pmod n.          \tag{4}
\]
All local coordinates are centered residues. Put
\[
 c_m=4^{-m}\binom{2m}{m},\qquad
 h_a=\binom{2m}{m+a}/\binom{2m}{m}\quad(|a|\le m),
 \qquad h_a=0\quad(|a|>m).
\]
The finite cosine expansion is
\[
 w_D(\rho,x)=c_m\sum_{a=-m}^{m}h_a e_D(ax)e_{D^2}(a\rho).
\]
Since \(D>m+S\ge m\), its sum over \(x\) is the constant \(Dc_m\). Thus global normalization in (1) leaves the local low uniform on the units and the local pair conditionally independent. For every integer \(|k|\le S\), the congruence \(a\equiv-k\pmod D\), \(|a|\le m\), has only the candidate \(a=-k\). Consequently
\[
 \mathbb E[e_D(k(x_D-y_D))\mid\rho]=h_k^2,
 \qquad
                   \mathbb E e_n(kW)=h_k^{2r}\quad(|k|\le S). \tag{5}
\]
This remains true when \(2m\ge D\): the stated budget, not a stronger full-spectrum alias claim, excludes every alias at the frequencies actually used.

Define a **public** integer \(Y\bmod n\) by
\[
 \Pr(Y=y)=\frac{\cos^{2m}(\pi[y]_{\rm signed}/n)}{nc_m}.
\]
Here \(n>m+S\), so the same finite expansion gives \(\mathbb E e_n(kY)=h_k\) for \(|k|\le S\). Draw \(2r\) independent such integers and set
\[
                        T=\sum_{i=1}^r(Y_i-Y'_i)\pmod n.    \tag{6}
\]
Equations (5) and (6) agree on every frequency in \([-S,S]\). At any fixed complete transcript, the policy choices are fixed, and the product of (3) is a trigonometric polynomial supported on sums of signed carriers. These all lie in that interval by (2). Its expectation is therefore identical under \(W\) and \(T\). Simulating the policy on the single public \(T\) proves the joint-transcript claim, including adaptive rotations, adaptive carriers under (2), and permutations. The public surrogate \(T\) itself is not asserted to have the full law of \(W\), and is not returned as an actual replica lag.

## Exact public component sampling

The draw of \(Y\) requires only the written modulus \(n\). Put \(\sigma=\lceil n/\sqrt m\rceil\), computed by integer square-root comparisons, and use centered integers \(|y|\le(n-1)/2\). Give the central set \(|y|\le\sigma\) envelope weight one. For \(j\ge0\), give the shell \(2^j\sigma<|y|\le2^{j+1}\sigma\) weight \(2^{-2j}\), clipping every set at the physical endpoints. There are \(O(\log n)\) sets. Their integer cardinalities and dyadic weights give an exactly samplable rational mixture; conditional on a set, draw a uniform integer from its one or two intervals.

For \(|y|<n/2\),
\[
 \cos^{2m}(\pi y/n)\le\exp(-m\pi^2y^2/n^2)
                    \le\exp(-\pi^2y^2/\sigma^2).
\]
This is below the shell envelope, whose total weight is \(O(\min(n,\sigma))\). Since \(m<n\), one has \(\sigma\le2n/\sqrt m\). The integers \(|y|\le n/(10\sqrt m)\), or just \(y=0\) if this interval is shorter than one, give target total weight \(\gg\min(n,\sigma)\): use \(\log\cos t\ge-t^2\) on \(|t|\le\pi/10\), with an absolute adjustment for the finitely short central interval. Rejection against the envelope therefore has an absolute positive success bound.

The acceptance probability is the cosine power divided by its dyadic envelope. Certified cosine evaluation and binary powering on \([0,1]\) give absolute error \(2^{-v}\) using \(v+O(\log(2m)+j+1)\) guard bits, in polynomial bit work. Independent lazy uniform tapes implement the comparisons exactly; undecided measure decreases geometrically with precision, so their expected refinement work is polynomial. The same method realizes every sign coin in (3). This proves the stated bit invoice without a numerical-\(m\) loop, a normalizer oracle, or factors of \(n\).

## Fejér labels and the boundary of this source

For \(B=2^q\), use the descending carriers \(2^{q-1},\ldots,1\) and the rotations in the [Fejér-label recursion](fejer-labels-from-dyadic-banks-and-divisor-window-receivers.md#an-actual-label-from-the-warm-bank). Their total frequency span is \(B-1\). Under \(m+B-1<p_{\min}(n)\), the returned label \(a\in\{0,\ldots,B-1\}\) has exactly the mixture of
\[
 \Pr(a\mid W)=B^{-2}\left|\sum_{x=0}^{B-1}e\bigl(x(W/n-a/B)\bigr)\right|^2.
\]
The nearest circular label has conditional probability at least \(4/\pi^2\). This is an equality of the returned-label marginal; it does not return \(W\) or a later conditional measurement of that unreturned \(W\).

A supplied integer stride \(s\) requires the actual bound \(m+|s|(B-1)<p_{\min}(n)\), using its chosen integer representative. Being a unit is insufficient. In particular the large strides in the cold divisor-window receiver are not inherited for free. At the useful cold power \(m\asymp D_*^2\log\log n\), even the stride-one prime-size promise fails. Finally, two shifted-square banks with repeated carriers can create zero quadratic leading coefficients; they are not justified by the distinct-carrier Gauss argument for a single mixed-shift bank. None of these different operations is supplied by this note.
