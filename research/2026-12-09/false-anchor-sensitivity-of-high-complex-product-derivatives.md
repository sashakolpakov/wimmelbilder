# False anchors and the sensitivity of high complex product derivatives

Fix \(0<c<1\), and let \(N=pq\) for distinct primes with \(1+c\le q/p\le2\). Take \(E\ge N,\ j\ge E\), \(z=t+iv\) with \(t<((N+1)/(N-3))^2\), and \(b\ge1\). Delete the two ordered true words \((p,q),(q,p)\) from the proper integer cap \(2\le x,y<N,\ xy\ge N\). Write \(G^{(j)}\) and \(G^{(j)}_-\) for the derivatives before and after deletion, with the same normalization. Large-\(N\) constants below can depend on \(c\).

Put \(h=1-t\) and \(\alpha_*=4pq/(q-p)^2\). For \(b\le\kappa_c E\) with a sufficiently small positive constant \(\kappa_c\), and sufficiently large \(N\), a deletion exceeding the acquired error allowance satisfies
\[
 |G^{(j)}(z)-G_-^{(j)}(z)|>2^{-b}G^{(j)}(t)
 \quad\Longrightarrow\quad
 h>0,\qquad
 \left|\log\alpha_*-\log(Eh/j)\right|
 \le C_c\left(N^{-1/4}+\sqrt{b/E}\right).                 \tag{1}
\]
There is no upper limit on \(j/E\) or on \(|v|\). The smallness hypothesis on \(b/E\) matters for a necessary condition on the *unclamped* center. The proof gives a clamped estimate at all precisions. The complex supplier controls error against the positive real derivative \(G^{(j)}(t)\), even if the complex value is small. Equation (1) uses precisely that scale. When deletion is within one quarter of tolerance, a dyadic approximation to the reduced value within \(2^{-b-2}G_-^{(j)}(t)\) is admissible for both measures. The same width estimate holds with \(b+2\), shrinking \(\kappa_c\) if necessary. This conclusion uses the freedom to choose an answer within the stated error guarantee. The original measure is the one at the given integer input. Deleting its true words changes the model. [Complex supplier](complex-high-symmetric-derivatives-on-the-full-product-cap.md) · [Earlier real endpoint and low-order comparisons](semiprime-recovery-2026-12-01/high-symmetric-jets-and-endpoint-reconstruction.md)

## Actual integer anchors at each balanced angle

On \(x<y\) set \(U=(y-x)^2/(4xy)\), \(\theta=\log U\), \(W=(N/(xy))^E\). After removing the common positive factor \((E)_j\), the real response of a word at \(t\) is
\[
 W\exp(\ell(\theta)),\qquad
 \ell(\theta)=j\theta-(E+j)\log(1+he^\theta).
\]
The absolute complex response is at most this, since
\(|1+(h-iv)U|\ge1+hU>0\). At a true word \(W=1,\ \theta_*=-\log\alpha_*\). The map \(r\mapsto\log((r-1)^2/(4r))\) increases smoothly from \(-\infty\) to \(+\infty\) on \(1<r<\infty\). The true angle belongs to a fixed compact interval \(I\), the image of \([1+c,2]\).

Enlarge \(I\) by one at each end to obtain \(I_1\), and by two to obtain \(I_2\). For every \(\theta_0\in I_2\), invert the displayed map to get \(r\), round \(\sqrt{N/r}\) to a nearest integer \(x\), and take \(y=\lceil N/x\rceil+1\). On this compact range \(r\) stays bounded and bounded away from one. Uniformly for large \(N\), these are proper ordered false sites with \(N<xy\le N+2x\), \(x\asymp_c\sqrt N\). The ratio \(y/x\) differs from \(r\) by \(O_c(N^{-1/2})\), so the false angle differs from \(\theta_0\) by at most \(a=C_c/\sqrt N\) and \(W\ge\exp(-C_c E/\sqrt N)\). These sites and their swaps remain after deletion. The argument needs one such anchor per comparison; it never enumerates the entire mesh.

## Uniform control of the mode

For \(h>0\), let \(\mu=\log(j/(Eh))\), and let \(m\) be its projection onto \(I_1\). Direct differentiation gives
\[
 \ell'(\mu+s)=E\,\frac{1-e^s}{E/j+e^s}.
\]
This has sign opposite to \(s\) and absolute value at least \(E\tanh(|s|/2)\). On \(|s|\le1/2\) it has absolute value at most \(2E|s|\). If \(\mu\in I_1\), take a false anchor within \(a\) of \(\mu\). Otherwise target \(m+2a\,\operatorname{sgn}(\mu-m)\) using \(I_2\). This places the anchor on the side of \(m\) toward the mode. Before it reaches the mode its value of \(\ell\) is at least \(\ell(m)\); if it goes past, it is within \(3a\) of \(\mu\). In all cases \(\ell(\theta_{\rm anc})\ge \ell(m)-C_c E/N\). This one-sided choice also works for a mode arbitrarily far from the compact interval.

From \(m\) toward \(\theta_*\), integration of the lower slope bound gives
\[
 \ell(m)-\ell(\theta_*)\ge 2E\log\cosh((m-\theta_*)/2)
                  \ge c_1 E|m-\theta_*|^2 .
\]
The last constant is positive since \(I_1\) has fixed length. Comparing just the two true orientations to the two false anchor orientations bounds their real fraction, and their complex change in units of \(G^{(j)}(t)\), by
\[
 \exp\!\left(C_1 E/\sqrt N-c_1E|m-\theta_*|^2\right).       \tag{2}
\]
If \(\mu\notin I_1\), then \(|m-\theta_*|\ge1\). For \(h\le0\) the real pole condition ensures positive denominators on the whole cap, and \(\ell'(\theta)\ge j\) between the true angle and a false anchor at least \(1/2\) above it. This gives the separate bound \(\exp(C_1 E/\sqrt N-j/2)\). Taking \(\kappa_c\) small enough excludes these two cases whenever the strict inequality in (1) holds. In the remaining case \(m=\mu\); solving (2) gives (1). The proof yields the same upper bounds when the denominator is reduced to the real contribution of the chosen false anchors.

## A fixed catalog over prime pairs

Let \(R\le p<q<2R\), still with \(1+c\le q/p\le2\). Suppose every query with \(h>0\) must select its effective center \(\log(Eh/j)\) from a catalog of \(J\) real numbers fixed before the prime pair is chosen. Actual grade, real and imaginary coordinates, or choice among these \(J\) centers may depend on the pair. Let \(b\le b_{\max}\), \(E\ge E_{\min}\ge R^2\), with \(b_{\max}\le\kappa_c E_{\min}\), and put
\[
 w=R^{-1/2}+\sqrt{b_{\max}/E_{\min}} .
\]
The fraction of these prime pairs for which **any** catalog query can exceed its tolerance under deletion is \(O_c(\min\{1,Jw\})\).

For fixed \(p\), the log rate \(\log(4r/(r-1)^2)\) has absolute derivative \((r+1)/(r(r-1))\) at \(r=q/p\). Its derivative stays bounded away from zero. A single band from (1) thus gives \(O_c(1+Rw)\) possible integers \(q\). The clipped interval can be enclosed in a positive interval of length comparable to \(Rw\) when \(w\) is small, with \(Rw\ge\sqrt R\). Brun–Titchmarsh at modulus one gives \(O_c(Rw/\log R)\) primes there. The prime number theorem gives \(O(R/\log R)\) choices of \(p\), and \(\gg_c(R/\log R)^2\) admissible pairs by choosing two fixed scaled subintervals strictly inside the ratio requirements. Summing over centers proves the fraction. The same bound holds in expectation for a random catalog independent of the prime pair. A catalog computed from \(N\) requires a separate restriction on its possible centers beyond its cardinality on a single input. [Montgomery and Vaughan, equation (1.12)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3) · [Prime number theorem](https://dlmf.nist.gov/27.2.E3)

For \(J,b_{\max}\le\exp(O((\log R)^{1/4}(\log\log R)^{3/4}))\) the fraction is \(O_c(J/\sqrt R)\). Presence inside a counted band alone gives no lower bound on a query's change. The integer input remains available to a factor algorithm, including algorithms choosing subsequent centers from actual arithmetic anchors. [Output-sensitive secant search](secant-search-from-symmetric-product-derivatives.md)

## Separate adaptive experiment with one extra boundary atom

Fix \(N\) and a background consisting of the above false integer anchors (one copy of each distinct site and its swap). Use the canonical full-cap pole restriction. Add one hidden ordered pair \((x,N/x)\) and its swap with \(x\) an integer in a balanced subinterval corresponding to the interior of \(I\). The second coordinate is allowed to be real. Every alternative adds the same two units to the underlying \(W\)-mass for each \(E\), which may be disclosed. There are \(\Theta_c(\sqrt N)\) possible \(x\). Their angles have successive gaps \(\asymp_c1/\sqrt N\) since \(r=N/x^2\) and the ratio stays on a compact subinterval of \((1,\infty)\).

Choose an even number of consecutive candidates of this order and ask which half contains the hidden \(x\), with equal prior on positions. Allow adaptive high-grade queries, any independent private randomness and arbitrary answers inside the complex real-envelope error contract. For \(E\ge N,\ 1\le b\le\sqrt N\), (2) and the one-sided bound for \(h\le0\) show that each query can require a response different from a fixed dyadic approximation to the background (at \(b+2\) envelope bits) at only \(O_c(N^{1/4})\) positions. Using (2) with two guard bits keeps both the extra atom and the background rounding error within tolerance outside the band, even on the background real-derivative scale. For each hidden position choose the oracle to give that value whenever admissible and any admissible dyadic approximation otherwise. Along the background-answer path the next queried band is fixed conditional on the seed. With \(m\) calls, its union hits the random position with probability \(O_c(mN^{-1/4})\). Until a hit the transcript agrees with one independent of the position. The success probability is at most \(1/2+O_c(mN^{-1/4})\). A constant advantage requires \(\Omega_c(N^{1/4})\) calls. Capping at a large constant times a worst-case expected budget gives the corresponding fixed-confidence expected-call bound. The experiment uses a tolerance oracle with permitted common answers and an extra, generally nonintegral boundary word. It establishes an adaptivity statement for this specified family of measures only.
