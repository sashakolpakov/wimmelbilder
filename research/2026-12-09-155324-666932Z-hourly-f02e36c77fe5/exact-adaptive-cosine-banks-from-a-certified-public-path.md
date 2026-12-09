# Exact adaptive cosine banks from a certified public path

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), and \(m\ge1\) an integer given in binary. Let \(T=[W]_{\rm signed}/n\), where \(W=2(J_1-J_2)\bmod n\) in the globally normalized all-low replica law with weights \(|F_n(u+nJ_1)F_n(u+nJ_2)|^{2m}\) and \(F_n(v)=\sum_{\sigma^2=1\bmod n^2}e^{2\pi i v\sigma/n^2}\). A public policy chooses, at bit history \(h\), a signed integer stride \(s_h\) and a rational rotation \(\beta_h\) in turns. The next bit has probability
\[
                   q_h(1;t)=\cos^2(\pi(s_ht+\beta_h))
\]
of being one given \(T=t\); write \(q_h(0;t)=1-q_h(1;t)\). All bits use this same lag and conditionally fresh channel randomness. Fix any public randomness of the policy. Assume a written bound on the bit work of the policy, including its depth \(d\) and the lengths of its rotations and strides on all paths. Strides can always be reduced to least signed residues modulo \(n\).

Let \(S_i\) bound \(|s_h|\) over histories at depth \(i-1\), and \(K=\sum_{i=1}^d S_i\). The sampler does not enumerate these histories. It returns the entire transcript exactly with expected work polynomial in the policy bound, \(L,\log(2m)\), plus
\[
     F(n)\min\left\{1,\frac{C K^2 L(1+\log n)}{m+1}\right\},           \tag{1}
\]
where \(F(n)\) bounds the expected work of an independent verified factorization and \(C\) is an absolute constant. Zero strides and deterministic bits are allowed. If all strides vanish, only the ordinary channel at \(t=0\) is needed. For a randomized public policy one may average the bound over its public randomness.

## Using the symmetry of the lag

Swapping the replicas gives \(T\) and \(-T\) the same law. Let \(p_h(t)\) be the product of the edge probabilities along prefix \(h\) at signed angle \(t\), and set
\[
 g_h(t)=\tfrac12(p_h(t)+p_h(-t)),\qquad
 b_h(t)=\tfrac12(p_h(t)-p_h(-t)).
\]
The correct next-bit probability given the unsigned angle \(|T|=|t|\) and \(h\) is \(g_{h1}(t)/g_h(t)\) at every reachable prefix. This uses one shared unknown sign for the entire path. Use independent uniform tapes \(U_1,\ldots,U_d\); at depth \(i-1\) take bit one when \(U_i<g_{h1}(t)/g_h(t)\). Denote the resulting deterministic path by \(A(U,|t|)\), with null equality cases resolved arbitrarily. First compute its public baseline \(A(U,0)\), for which the thresholds are just \(q_h(1;0)\). A policy that stops early can be padded in the analysis with deterministic zero bits of stride zero.

## Certifying one interval for the entire tape

For each realized baseline edge \(i\), write \(q_i^0>0\) for its realized bit probability at zero, and \(s_i\) for its stride. For either bit, the absolute odd change \(|(q_i(t)-q_i(-t))/2|\) is at most \(4|s_i|x\) on \(|t|\le x\). The absolute even change \(|(q_i(t)+q_i(-t))/2-q_i^0|\) is at most \(16s_i^2 x^2\). These follow from the first and second derivatives of the cosine square. The linear bound refers to the odd part, and the quadratic bound to the even part.

At a baseline prefix \(h\) define the positive-coefficient product
\[
 D_h(x)=\prod_{i\ {\rm in}\ h}
       \left(1+\frac{4|s_i|x}{q_i^0}+\frac{16s_i^2x^2}{q_i^0}\right),
\]
and let \(D_h^{\ge j}(x)\) retain its monomials of degree at least \(j\). In the products defining \(p_h(\pm t)\), terms with exactly one odd change and all other factors unchanged cancel in the even average. All the remaining changes in that average are bounded by the terms of degree at least two of the displayed envelope. The odd difference is bounded using all terms of positive degree. Thus, with \(P_h=p_h(0)>0\),
\[
   |g_h(t)-P_h|\le P_h D_h^{\ge2}(x),\qquad
   |b_h(t)|\le P_h D_h^{\ge1}(x).                                     \tag{2}
\]
Both tails increase along the given baseline path. Require \(D_{\rm end}^{\ge2}(x)\le1/2\). In the implementation evaluate this terminal number to absolute error at most \(1/16\) and pass the terminal test when the computed value is at most \(3/8\). This implies the requirement and always passes when the true number is at most \(1/4\). The deterministic evaluation avoids an exact real equality decision.

At every baseline prefix \(h\) with a next question, also require
\[
 |U_i-q_h(1;0)|>
             16s_i^2x^2+8|s_i|xD_h^{\ge1}(x).                         \tag{3}
\]
Indeed, write the one-bit probability as \(q_h(1;\pm t)=q_h(1;0)+e\pm o\). The exact conditional threshold is
\[
        \frac{g_{h1}(t)}{g_h(t)}
         = q_h(1;0)+e+\frac{b_h(t)}{g_h(t)}o.
\]
By (2) and the terminal test, \(g_h(t)\ge P_h/2\) along the entire baseline. Condition (3) keeps every decision unchanged, by induction. Passing both tests therefore certifies \(A(U,|t|)=A(U,0)\) for all \(|t|\le x\).

For each fixed \(x\), the chance of failing this certificate is at most \(C_0K^2x^2\) for an absolute constant. To see the depth dependence, take baseline expectations of coefficients in \(D_h\). At each prefix the next branch has its baseline probability \(q_i^0\); it cancels the denominator of each added positive-degree term. At most two branches have positive probability. Consequently at depth \(j\) the expected coefficients are bounded coefficientwise by those of
\[
              \prod_{i\le j}(1+8 S_i x+32S_i^2 x^2).
\]
For \(Kx\le1\), the tail of degree at least one is \(O(Kx)\), and the tail of degree at least two is \(O(K^2x^2)\), uniformly in \(j\). For example, bound the product by \(\exp(8K_jx+32K_j^2x^2)\), with \(K_j=\sum_{i\le j}S_i\), and subtract the constant and, for the second tail, the linear coefficient \(8K_jx\). Markov's inequality at the **terminal** prefix charges its test failure only once. In (3), conditional on the prefix, \(U_i\) is fresh. Its chance of being inside the forbidden interval is at most twice the right side. Summation over depths costs \(O(x^2\sum_i S_i^2+x\sum_i S_i Kx)=O(K^2x^2)\). For \(Kx>1\) the bound is immediate.

Test the dyadic radii \(2^{-j}\), \(1\le j<J=\lceil\log_2 n\rceil\), and take the largest passing radius \(\eta\). If none passes, use \(\eta=2^{-J}\); this radius is between \(1/(2n)\) and \(1/n\), strictly below \(1/n\) since \(n\) is odd. Only the zero lag lies there, so the baseline is certified on the grid without a further test. Put \(B=1/\eta\). For any tested radius \(x\), \(\Pr(\eta<x)\le C_0K^2x^2\), even if rounded terminal tests at different radii are evaluated separately. Summing the dyadic tail gives
\[
     \mathbb E B^2\ \le\ 4+\sum_{j=2}^J 4^j\Pr(\eta<2^{1-j})
                   \ \le\ 4+O(K^2\log(2n)).                           \tag{4}
\]
A realized path of zero strides can be returned immediately, since the given tape follows it at every angle.

## Exact correction outside the certified interval

All steps here condition on the original uniform tape \(U\), so \(\eta,B\) are fixed and the native lag is still independent of that tape. Define
\[
 K_B(t)=B^{-2}\left|\sum_{\ell=0}^{B-1}e^{2\pi i\ell t}\right|^2,\qquad
 H_B(t)=1-K_B(t),\qquad a=\mathbb E_T H_B(T).
\]
For \(\eta<|t|\le1/2\), the sine formula and \(|\sin\pi t|\ge2|t|\) give \(K_B(t)\le1/(4B^2t^2)\le1/4\). For two independent uniform \(V,V'\in\{0,\ldots,B-1\}\), take \(k=[V-V']_{\rm signed,n}\). Writing \(\Phi(k)=\mathbb E_T e^{2\pi i kT}\) gives \(a=\mathbb E_k(1-\Phi(k))\). The folded binomial bound gives \(0\le1-\Phi(k)\le 2Lk^2/(m+1)\). With the factors supplied, \(\Phi(k)\) is finely evaluable and independent full draws of the native \(T\) cost polynomial expected bit work. [Folded bound, correction coins and full draws](exact-small-stride-fejer-transcripts-of-an-all-low-replica-lag.md)

Set \(r_B=4L(B-1)^2/(m+1)\). If \(r_B\ge1\), factor \(n\), draw a fresh native \(T\), and return \(A(U,|T|)\). Otherwise open a rational gate of probability \(r_B\), returning the baseline if it closes. On opening, factor \(n\) and accept a coin of mean \(2(1-\Phi(k))/r_B\), using independent \(k\) as above. It lies in \([0,1]\) because \(|k|\le B-1\). If this coin rejects, return the baseline. The unconditional chance of reaching the next step at this fixed tape is \(2a\).

On reaching that step, draw fresh native angles repeatedly, accepting each with probability \(H_B(T)\). This draws the angle with its exact \(H_B\)-tilted law. It can be implemented by accepting a nonzero Fejér label at width \(B\), or by the sine formula for \(K_B\), taking \(K_B(0)=1\). Away from zero on the grid the sine denominator before squaring is at least \(2/n\). If the accepted angle is outside \([-\eta,\eta]\), return \(A(U,|T|)\) with probability \(1/(2H_B(T))\); in all other cases return the baseline. The last probability is well-defined on the outside region, where \(H_B\ge3/4\). Multiplying \(2a\), the tilted law, and the final coin gives exactly the original native measure on that region. Inside it the certified tape already gives the baseline. When \(a=0\) the tilted loop is never entered. Thus at this fixed tape the returned path has the law of \(A(U,|T|)\) for an independent native \(T\); averaging tapes gives the desired adaptive transcript. Replaying the original thresholds, including at depths after divergence, implements this coupling.

The chance of invoking factorization is at most \(\mathbb E\min(1,r_B)\); (4) gives (1), absorbing its constant term when some integer stride is nonzero. For \(a>0\) the tilted loop costs a mean of \(1/a\) full proposals conditional on entry and is entered with probability \(2a\). Renewal bounds the unconditional expected bit cost by twice the mean cost of a single trial, including any dependence of that trial's cost on its own outcome. The number of required draws can be large on an individual correction branch.

## Precision for the coupled decisions

All rotations use rational turns of written bit length. At an angle on the native \(n\)-grid a nonzero sine or cosine squared in a channel edge is at least \(2^{-O(1+\log n+\text{rotation bit length})}\), by its distance from the nearest zero. Exact zeros are recognized by modular arithmetic on the angle. Thus every positive baseline edge has a polynomial bit guard for division, and every reachable \(g_h(t)\) on replay has one as well, by using a positive sign-product in its average. The logarithms of the envelope products are bounded by a polynomial in the policy bound and \(L\); rational-angle trigonometric evaluation, positive product expansions and their thresholds admit certified absolute enclosures at polynomial precision cost.

At a fixed depth and tested radius the margin test (3) uses two thresholds determined by the previous baseline history. The fresh uniform \(U_i\) is within \(2^{-b}\) of either with probability at most \(4\cdot2^{-b}\) before revealing its current bit. The same argument applies to baseline sampling. Charge all \(O(d\log(2n))\) such counterfactual comparisons on the full baseline path, so later decisions to test a radius require no new independence assumption. The resulting precision tails have polynomial moments. On the small open gate \(1/r_B\le m+1\), so \(O(\log(2m)+\log(2L))\) additional absolute bits in the local characteristic evaluations suffice for the scaled correction coin. Tilt and thinning use independent uniform comparisons and only divide by \(H_B\) on the outside region.

Finally, where replay occurs on the small-gate branch, its joint entry measure in \(U,T\) equals the original independent joint measure restricted to the outside region and that branch's tapes. On the direct branch it is the original joint measure on those tapes. Hence expected replay cost is bounded by that of ordinary same-tape path evaluation under independent \(U,T\). At each visited prefix and fixed \(T\) the next \(U_i\) is fresh in that ordinary evaluation. This supplies the lazy comparison guard even though the accepted correction angle and the certificate were obtained using the same tape. The construction and the depth-independent terminal estimate were developed with ROOT.
