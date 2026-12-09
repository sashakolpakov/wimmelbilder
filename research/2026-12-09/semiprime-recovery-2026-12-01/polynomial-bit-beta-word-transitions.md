# A polynomial-bit approximation to one beta word transition

One step of the discrete word chain associated with the equal-power beta identity can be sampled to total-variation error \(\eta\) in expected bit work polynomial in the written domain, the binary exponents, and \(\log(1/\eta)\). This is a transition theorem. It gives neither a mixing bound nor an acquired normalizing sum.

Let \(N\ge4\), \(L=\lfloor\log_2N\rfloor+1\), and let \(E>F\ge0\) be binary integers. Let \(\Omega\) be the nonempty set of integer sites of a supplied rational polygon intersected with
\[
 2\le x\le y\le N-1,\qquad xy\ge N.
\]
Fix the mark \(v(x,y)=x\) or \(y\). An input word \(w=(x,y)\) belongs to \(\Omega\). For \(0<t<1\), define the probability law on words
\[
 \pi_t(x',y')=\frac{v(x',y')^F[tx'+(1-t)y']^{-2E}}{Z_F(t)},
 \quad Z_F(t)=\sum_{\Omega}v^F[tx+(1-t)y]^{-2E}.                 \tag{1}
\]
The ideal transition \(K\) first draws \(U\sim\operatorname{Beta}(E,E)\), sets
\[
 t=t_w(U)=\frac{Uy}{x(1-U)+Uy},
 \qquad \operatorname{logit}t=\operatorname{logit}U+\log(y/x),    \tag{2}
\]
and draws the next word from \(\pi_t\). The algorithm below implements a law \(\widehat K(w,\cdot)\) with
\[
 \sup_{w\in\Omega}\|\widehat K(w,\cdot)-K(w,\cdot)\|_{\rm TV}
 \le\eta\qquad(0<\eta\le1/2),                                 \tag{3}
\]
where \(\eta\) is rational and total variation is one half of the \(\ell_1\) difference on the finite word set.

## The two conditional laws

The joint positive density on \(\Omega\times(0,1)\) proportional to
\[
 v(x,y)^F t^{E-1}(1-t)^{E-1}[tx+(1-t)y]^{-2E}                    \tag{4}
\]
has word marginal proportional to \(v^F(xy)^{-E}\), by the beta integral. Its word conditional is (1). Given the word, substitute (2). If \(d=x(1-U)+yU\), then
\[
 t=Uy/d,\quad 1-t=x(1-U)/d,\quad tx+(1-t)y=xy/d,\quad
 dt/dU=xy/d^2.
\]
The resulting measure is \((xy)^{-E}U^{E-1}(1-U)^{E-1}\,dU\), proving the beta conditional. The mark is constant in this substitution. Consequently the ideal chain has stationary word law proportional to \(v^F(xy)^{-E}\).

For each **rational** \(t\), the word conditional in (1) is already acquired. Its upper levels have the form
\[
 tx'+(1-t)y'\le c\,v(x',y')^{F/(2E)},
\]
which is convex because the right side is concave. The [binary-power convex-level construction](../convex-levels-of-products-with-binary-powers.md), including the convex hyperbola guard, supplies the required integer supports and logarithmic scale. The [exact conditional lattice sampler](../exact-sampling-from-convex-lattice-levels.md) then samples (1) in expected polynomial bit work in the rational parameter and written data. It refines independent uniform-height comparisons against certified point values; its probability of ambiguity at precision \(b\) is \(O(2^{-b})\). It does not require a relative estimate of \(Z_F(t)\). We will call this sampler only at a rational parameter of polynomial bit length.

## A uniformly efficient lazy beta draw

The continuous random variables in this proof are latent variables specified by independent infinite fair-bit streams. The implementation reveals only finitely many bits almost surely. It ultimately returns a discrete word, not an exact written real number.

For \(E=1\), \(U\) is uniform on \((0,1)\). For \(E\ge2\), put \(a=E-1\) and propose
\[
 V\sim N(0,1/(8a)),\qquad
 A_a(v)=\begin{cases}(1-4v^2)^a\exp(4av^2),&|v|<1/2,\\
                     0,&|v|\ge1/2.
       \end{cases}                                             \tag{5}
\]
Accept the proposal when an independent uniform number lies below \(A_a(V)\), and on acceptance set \(U=1/2+V\). Since \(\log(1-z)+z\le0\), \(0\le A_a\le1\). Multiplying the normal density \(2\sqrt{a/\pi}\,e^{-4av^2}\) by (5) gives a constant times \((1-4v^2)^a\) on \((-1/2,1/2)\). Thus the accepted latent \(U\) has exactly the beta law.

The acceptance probability exceeds \(1/4\), uniformly in \(a\). On \(|v|\le1/(4\sqrt a)\), put \(z=4v^2\le1/(4a)\). The series for \(-\log(1-z)-z\) is at most \(z^2/[2(1-z)]\le2z^2/3\), so \(A_a(v)\ge e^{-1/24}\). The normal probability of this interval is at least \(e^{-1/4}/\sqrt\pi\). Their product is greater than \(1/4\). Every trial uses fresh streams.

Here are explicit bit-cost details for the continuous decisions. A standard normal latent variable can be obtained from independent uniforms \(R,S\in(0,1)\) by
\[
 Z=\sqrt{-2\log R}\cos(2\pi S),\qquad V=Z/\sqrt{8a}.             \tag{6}
\]
The polar-coordinate Jacobian gives the usual two-dimensional normal density for the two cosine/sine outputs, so the displayed marginal is standard normal. Read enough initial bits of \(R\) to obtain a dyadic interval bounded away from both zero and one. If \(K\) is the number required, then \(\Pr(K>k)\le2^{1-k}\); it is the length needed to see both bit values. After at most a fixed extra number of bits, the certified interval is contained in \([2^{-K-O(1)},1-2^{-K-O(1)}]\). On this interval the derivative of \(\sqrt{-2\log R}\) is bounded by \(2^{O(K)}\), and its magnitude is \(O(\sqrt{K+1})\). Consequently evaluating (6) to absolute error \(2^{-b}\) requires only \(b+O(K+\log(a+1))\) input and guard bits and polynomial arithmetic work in those quantities. Logarithm, square root, sine/cosine and \(\pi\) admit certified polynomial-bit evaluation on these bounded ranges by range reduction and their convergent series. The geometric tail of \(K\) makes the expected work polynomial in \(b+\log(a+1)\).

No ill-conditioned comparison at \(|V|=1/2\) is needed. The acceptance function extended by zero is continuous and globally Lipschitz with constant at most \(4ea\). Indeed, inside its support, with \(z=4v^2\),
\[
 |A_a'(v)|=4a z^{3/2}(1-z)^{a-1}e^{az}\le4ea,                 \tag{7}
\]
using \((1-z)^{a-1}e^{az}\le e^z\le e\). This also covers \(a=1\), and continuity handles the endpoints. Approximate \(V\) to \(2^{-b}/(32a)\), evaluate (5) at that rational approximation to suitable absolute accuracy, and use (7) to enclose \(A_a(V)\) within an interval of width \(O(2^{-b})\). At rational arguments strictly inside the support, evaluate \(a[\log(1-4v^2)+4v^2]\) with \(O(\log(a+1))\) guard bits. If this logarithm is sufficiently negative, output the certified absolute bound instead of exponentiating a huge negative number. At or outside the rational endpoints use zero. All argument heights and requested precision remain polynomial in \(b+\log(a+1)+K\).

Reveal the same independent acceptance uniform to precision \(b\) and refine both certified intervals until they separate. Conditional on the proposal streams, ambiguity at stage \(b\) has probability \(O(2^{-b})\). Endpoint equality has probability zero. The estimate holds uniformly in the proposal streams, so it also controls precision work multiplied by any polynomial in their guard depth \(K\). Summing the stage costs proves expected polynomial work per trial; the acceptance bound gives a constant expected number of trials. The accepted latent \(U\) can subsequently be approximated to absolute accuracy \(\delta\) with expected work polynomial in \(\log(E+1)+\log(1/\delta)\), reusing its streams. Conditioning on acceptance multiplies any unconditioned nonnegative expected cost by at most four. This proves the required bit statement without a unit-cost exact-real primitive.

## Clip and round the parameter, then sample a word exactly

Let
\[
 \tau=2^{-\lceil\log_2(64/\eta)\rceil},\qquad
 \delta=\frac{\eta\tau}{256E}.                                  \tag{8}
\]
The symmetric beta density is nondecreasing on \([0,1/2]\). Its average on an initial interval is at most its average on \([0,1/2]\), which is one. Therefore
\[
 \Pr\{U\notin[\tau,1-\tau]\}\le2\tau\le\eta/32.                 \tag{9}
\]
This includes \(E=1\). Let \(U_c=\min(1-\tau,\max(\tau,U))\). Obtain a dyadic rational \(\widehat U\in[\tau,1-\tau]\) with \(|\widehat U-U_c|\le\delta\): first approximate \(U\), clip the approximation, and round to a fine dyadic mesh which also represents the dyadic endpoints. Clipping is one-Lipschitz. A mesh with \(O(\log(E+1)+\log(1/\eta))\) bits suffices, with constants large enough for the two errors. Compute the rational number
\[
 \widehat t=\frac{\widehat U y}{x(1-\widehat U)+\widehat U y}      \tag{10}
\]
exactly, and run the acquired exact sampler for \(\pi_{\widehat t}\). Its parameter bit length is \(O(L+\log(E+1)+\log(1/\eta))\).

To compare the resulting discrete word laws, couple the ideal and rounded transitions through the same latent beta draw. On the event in which no clipping occurs, the derivative of logit on \([\tau,1-\tau]\) is at most \(2/\tau\). Thus (2) gives
\[
 |\operatorname{logit}\widehat t-\operatorname{logit}t|
 \le2\delta/\tau\le\eta/(128E).                                \tag{11}
\]
For any fixed next word, put \(s=\operatorname{logit}t\). Its unnormalized conditional weight obeys
\[
 0\le\frac{d}{ds}\log\{v(x',y')^F[tx'+(1-t)y']^{-2E}\}
 =\frac{2E t(1-t)(y'-x')}{tx'+(1-t)y'}\le2E.                    \tag{12}
\]
Hence the ratio of each pair of unnormalized weights is between \(e^{-b_0}\) and \(e^{b_0}\), where \(b_0=\eta/64\). Their normalizers satisfy the same bounds, and the ratio of normalized probabilities is between \(e^{-2b_0}\) and \(e^{2b_0}\). In particular,
\[
 \|\pi_{\widehat t}-\pi_t\|_{\rm TV}
 \le e^{2b_0}-1\le4b_0=\eta/16.                                \tag{13}
\]
On the clipped event use the trivial upper bound one. Integrating (13) over the common beta draw and using (9) bounds the transition discrepancy by \(3\eta/32<\eta\). This is a comparison of **discrete next-word laws**. No finitely supported approximation to the beta law is asserted to be close to its continuous law in total variation.

The beta phase costs expected \(\operatorname{poly}(\log(E+1),\log(1/\eta))\) bit work. The exact word sampler at (10) costs expected polynomial work in the written domain and its rational parameter, including all integer supports, scale acquisition, point evaluations, random bits and adaptive precision. Thus their composition proves (3) with total expected work
\[
 \operatorname{poly}(\text{domain bit length},L,\log(E+1),
                          \log(1/\eta)).                       \tag{14}
\]
The degree and number of affine readings are fixed here; the binary mark exponent \(F<E\) is included in this invoice.

## Repeated transitions and scope

If a chain uses \(T_0\) such steps and the implemented conditional kernel at step \(j\) is uniformly within \(\eta_j\) of its ideal kernel, then the laws of the entire discrete history, and therefore of the final word, differ by at most \(\sum_{j=1}^{T_0}\eta_j\). Couple each next-word draw maximally while the histories agree; the chance of their first disagreement is bounded by this sum. This remains valid for time-dependent kernels or choices determined by the previous discrete history, provided the same uniform conditional error bound holds. With constant \(\eta\) the bound is \(T_0\eta\). For a desired total error \(\varepsilon\) at a supplied length \(T_0\), use \(\eta\le\varepsilon/T_0\), adding only \(O(\log T_0)\) to the precision parameters per step.

These statements do not assert rapid convergence to the stationary marginal, a small burn-in, or recovery of its normalizer. They also do not turn conditional sampling into a priced outer beta integral. A separate argument is required for any of those conclusions on the actual arithmetic domain. The construction provides the finite-bit transition needed to formulate and test such an argument, with the approximation cost fully charged.
