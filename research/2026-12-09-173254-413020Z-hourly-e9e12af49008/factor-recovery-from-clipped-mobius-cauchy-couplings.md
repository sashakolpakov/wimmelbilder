# Factor recovery from clipped Möbius–Cauchy couplings

A generic all-width contractor for two unrelated circle maps would already reach the factoring target on a fixed-degree, two-coordinate input. This note gives an explicit reduction using one real disk automorphism, the identity map, and a known ternary grid. We first prove concentration on two ordinary canonical intervals, then show that the second coordinate can range over the full grid: only one clipped coordinate is needed. The required trace accuracy is the fixed absolute error \(1/8\). An exact normalized retained-coordinate sampler, or one within total variation \(1/4\), also suffices. No such generic clipped contractor is acquired here.

Let \(N\ge4\), and let \(P\) be the first power of 3 at least \(2^{20}N^4\). In polynomial time in \(L=\lceil\log_2(2N)\rceil\), choose a positive dyadic rational \(c\) satisfying
\[
 \left|c-\frac{\pi^2N}{P^2}\right|\le P^{-4},\qquad
 a=\frac{1-c}{1+c},\qquad
 \delta=\frac{1}{2^{12}N^2P}.                                  \tag{1}
\]
Here \(0<c<1\) and \(0<a<1\). Only the rational numbers in (1), not \(\pi\), occur in the contractor's input. For example, the fixed-argument arctangent series in Machin's identity approximate \(\pi\) to the required \(O(L)\) bits using polynomial bit work.

Put
\[
 B(u)=-\frac{u-a}{1-au},\qquad
 K_N(x,y)=\frac{\delta^2}
 {\delta^2+|B(e_P(-x))-e_P(y)|^2},
 \qquad 2\le x,y\le N-1.                                    \tag{2}
\]
The first phase has canonical index \(P-x\in[P-N+1,P-2]\); the second has index \(y\in[2,N-1]\). Thus (2) is a product of two written interval restrictions, with no nonlinear support test or hidden product constraint. The maps \(B\) and the identity are disk automorphisms with rational coefficients and degree one.

For any subrectangle \(E\subseteq[2,N-1]^2\cap\mathbb Z^2\), define the actual raw trace and integer factor-pair count
\[
 Z_N(E)=\sum_{(x,y)\in E}K_N(x,y),\qquad
 C_N(E)=\#\{(x,y)\in E:xy=N\}.
\]
We prove the uniform estimate
\[
                         |Z_N(E)-C_N(E)|<2^{-17}.            \tag{3}
\]
The same bound holds for every subset of the proper box; rectangles are enough for the reduction.

## Tangent coordinates and an explicit gap

Write \(z=e_P(x)\), \(w=e_P(y)\), and
\[
 t(z)=-i\frac{z-1}{z+1}=\tan\frac{\pi x}{P}.
\]
Direct algebra gives
\[
 |B(z^{-1})-w|
 =\frac{|(z+1)(w+1)|}{(1+c)|z-a|}
       |c-t(z)t(w)|.                                        \tag{4}
\]
All denominators are nonzero on the written box. Set \(\alpha=\pi x/P\), \(\beta=\pi y/P\). They lie in \([0,1/4]\). On this interval \(0\le\tan t\le2t\) and
\(0\le\tan t-t=\int_0^t\tan^2s\,ds\le2t^3\).
Consequently
\[
 0\le\tan\alpha\tan\beta-\alpha\beta
 \le4\alpha^3\beta+2\alpha\beta^3
 \le8(\pi N/P)^4<800N^4/P^4.
\]
Together with (1), this proves
\[
 \left|c-t(z)t(w)-\frac{\pi^2(N-xy)}{P^2}\right|
                       \le801N^4/P^4.                       \tag{5}
\]
The choice of \(P\) makes the last bound smaller than \(\pi^2/(2P^2)\). Since \(xy-N\) is an integer, a false pair satisfies
\[
                         |c-t(z)t(w)|\ge4/P^2.              \tag{6}
\]

Let \(H(x,y)\) be the positive prefactor in (4). We have \(c\le11N/P^2\),
\(|z-a|\le2\pi x/P+2c\le9N/P\), and \(1+c\le2\). Also each of \(|z+1|,|w+1|\) is at least 1. These give the lower bound below. For the upper bound use
\(|z-a|\ge\operatorname{Im}z=\sin(2\pi x/P)\ge4x/P\) and \(|(z+1)(w+1)|\le4\). Hence
\[
                     \frac{P}{32N}\le H(x,y)\le\frac Px.   \tag{7}
\]
Equations (4), (6) and (7) show that every false pair has residual at least \(1/(8NP)\). A true pair instead has, by (5) and \(x\ge2\),
\[
 |B(z^{-1})-w|\le2^{10}N^4/P^3,\qquad
 \frac{|B(z^{-1})-w|}{\delta}
 \le\frac{2^{22}N^6}{P^2}\le\frac{2^{-18}}{N^2}.           \tag{8}
\]
Thus false and true weights obey, respectively,
\[
 K_N(x,y)\le\frac{2^{-18}}{N^2}\quad(xy\ne N),\qquad
 1-K_N(x,y)\le\frac{2^{-36}}{N^4}\quad(xy=N).               \tag{9}
\]
There are fewer than \(N^2\) sites. Summing (9), with either sign of the error, proves (3).

## One clipped coordinate and a complete second grid

Keep the same parameters and first-coordinate interval, but now allow every \(0\le y<P\). Define the actual circular center
\[
 s_x=\frac P\pi\arctan\left(\frac{c}{\tan(\pi x/P)}\right).
\]
The Cayley identity gives \(B(e_P(-x))=e_P(s_x)\). Uniformly for \(2\le x<N\),
\[
                         |s_x-N/x|\le32N^3/P^2.             \tag{10}
\]
Here is a direct bound. Set \(\alpha=\pi x/P\), \(c_0=\pi^2N/P^2\), and \(q_x=c/\tan\alpha\). Since \(\tan\alpha\ge\alpha\) and \(\tan\alpha-\alpha\le2\alpha^3\),
\[
 \left|q_x-\frac{c_0}{\alpha}\right|
       \le\frac{P^{-4}}\alpha+2c_0\alpha,
 \qquad 0<q_x\le\frac{2\pi N}{Px}.
\]
Use \(0\le q-\arctan q\le q^3/3\) and multiply by \(P/\pi\). The resulting error is at most
\(P^{-2}+2\pi^2Nx/P^2+(8\pi^2/3)N^3/(x^3P^2)\), which proves (10).

Put \(h=P\delta=2^{-12}N^{-2}\) and
\(F_x=\sum_{y=0}^{P-1}K_N(x,y)\). If \(x\nmid N\), then
\(\operatorname{dist}(N/x,\mathbb Z)\ge1/x\), and (10) gives
\(d_x=\operatorname{dist}(s_x,\mathbb Z)\ge1/(2x)\).
For circular distance \(d_P(s_x,y)\le P/2\), the chord is at least \(4d_P(s_x,y)/P\). The finite circular reciprocal-square sum is bounded by the full integer sum. Choosing a nearest integer and bounding the other distances by \(j-1/2\) gives
\[
 \sum_{k\in\mathbb Z}|s_x-k|^{-2}
 \le d_x^{-2}+\pi^2<7x^2.
\]
Consequently
\[
                           F_x\le h^2x^2\quad(x\nmid N).    \tag{11}
\]
If \(x\mid N\), the integer \(y_0=N/x\) is in the proper box. Equation (10) and \(|e_P(s_x)-e_P(y_0)|\le2\pi|s_x-y_0|/P\) imply
\[
 1-K_N(x,y_0)\le2^{-40}N^{-6},\qquad
 \sum_{y\ne y_0}K_N(x,y)\le h^2.                            \tag{12}
\]
For the second inequality, the center error is below \(1/4\); sum
\((|j|-1/4)^{-2}\) for nonzero integers and apply the same chord bound. Its total is less than 16. For the first, the residual divided by \(\delta\) is at most
\(2^{20}N^5/P^2\le2^{-20}N^{-3}\).

For every integer interval \(I\subseteq[2,N-1]\), (11)–(12) now give
\[
 \left|\sum_{x\in I}F_x-\#\{x\in I:x\mid N\}\right|
 \le h^2N^3+h^2N+2^{-40}N^{-5}<2^{-22}.                    \tag{13}
\]
Thus one first-coordinate clip and a complete second grid suffice for the fixed-accuracy prefix receiver below. The normalized whole-pair law with this complete second grid also hits a true pair with probability greater than \(1-2^{-20}\). For completeness, multiplication by the simple mark \(x\) gives
\[
 \left|\sum_{x=2}^{N-1}xF_x-(\sigma_1(N)-N-1)\right|<2^{-22}.
                                                                    \tag{14}
\]
Indeed the false contribution is at most \(h^2\sum_{x<N}x^3<2^{-26}\); the true-row tails and deficits are smaller. The factor receiver does not need to appeal to a separate theorem about a divisor-sum oracle.

## Fixed absolute trace accuracy or one normalized draw

Suppose the contractor supplies either \(Z_N(I\times[2,N-1])\) or \(\sum_{x\in I}F_x\) to absolute error \(1/8\) for each written integer interval \(I\subseteq[2,N-1]\). By (3) or (13), rounding the result to the nearest integer returns the exact number of proper divisors in \(I\). In particular, a threshold at \(1/2\) decides whether that interval contains one. After a primality test, a composite input has a proper pair in the full box, including when it is a prime power. Bisect the first interval, query the left child, and retain a child known to contain a divisor. After \(O(L)\) calls the remaining integer is a verified proper divisor. The second-coordinate support never changes. No normalized or relative trace accuracy is used.

Alternatively, suppose the contractor samples the first proper interval with either second-coordinate support above, with probability proportional to (2), retaining \(x,y\), or merely retaining \(x\). Every composite input has at least one true pair. The preceding estimates give true-pair probability greater than \(1-2^{-17}\) in either case. A total-variation error at most \(1/4\) leaves a fixed positive success probability. Test the returned \(x\) by exact division, and retry until a proper divisor is verified. Independent repetitions therefore cost only a constant expected number of calls. This is a statement about a genuinely normalized whole-support draw, not the already available conditional draw of \(y\) at a supplied \(x\).

All outputs are verified. Inputs below 4 and even inputs are handled directly; deterministic polynomial-time primality testing terminates prime branches. Perfect-power tests may be used but are not required by this receiver. Recursing on verified factors gives complete factorization with at most \(O(L)\) nontrivial splits. [Polynomial-time primality testing](https://annals.math.princeton.edu/2004/160-2/p12)

The construction has \(\log P=4\log N+O(1)\), \(\log(1/\delta)=O(L)\), and \(\log(1/(1-a))=O(L)\). Indeed \(c\) is between positive constant multiples of \(N/P^2\), and \(1-a=2c/(1+c)\). Clearing the Möbius denominator in (2) leaves the explicitly positive denominator
\[
 \delta^2|1-ae_P(-x)|^2+
   |-(e_P(-x)-a)-e_P(y)(1-ae_P(-x))|^2
 \ \ge\ \delta^2(1-a)^2.                                  \tag{15}
\]
Its logarithmic guard is \(O(L)\), and its degree and number of written terms are absolute constants. The coefficients, interval endpoints and ternary exponent all have \(O(L)\) bits. There is no numerical \(P\), \(1/\delta\), or distortion parameter in the requested receiver input length.

Consequently, a generic contractor for these inputs with expected bit cost
\(\exp[O(L^{1/4}(\log L)^{3/4})]\) would yield classical all-input expected \(L_N[1/4,O(1)]\) factorization. The \(O(L)\) input-length inflation, recursive calls and prefix calls preserve that scale. A polynomial-time contractor would give polynomial-time factorization. These are reductions to the stated operation, not claims that the operation has been acquired.

## The exact marginal and the scope of existing sources

The complete-second-grid version is exactly the binary-power marginal already exposed by the [critical-width coupling source](critical-width-cauchy-couplings-of-two-phase-laws.md). Define
\[
 r=\frac{2}{2+\delta^2+\delta\sqrt{\delta^2+4}},\qquad
 P_q(v)=\frac{1-q^2}{|1-qv|^2}.
\]
Finite Poisson summation gives the pointwise row identity
\[
 F_x=P\frac{1-r}{1+r}\,
       P_{r^P}\!\left(B(e_P(-x))^P\right).                  \tag{16}
\]
Each row is computable by binary powering with polynomial-bit guards. Its sum or normalized law over a written first-coordinate prefix is the missing operation. Here \(P\delta=2^{-12}N^{-2}\), outside the constant-width rejection regime. A constant-size matrix for the iterate of \(B\) does not evaluate the sum of the pointwise powers in (16).

The [near-matched all-width source](sharp-cauchy-couplings-of-near-matched-circle-maps.md) requires a uniform closeness certificate which is absent here: \(B(1)=-1\), so its distance from the identity is already 2 at that point. The exact-zero source does not locate these near coincidences either. In fact the numerator
\[
                         u+w-a(1+uw)                        \tag{17}
\]
has no zero at all on \(\mu_P^2\), since \(P\) is a power of 3 and \(a\in(1/2,1)\) is rational. To see this, an irredundant four-term vanishing relation would, by the rational Mann theorem used in [the short affine-phase support source](exact-support-of-short-affine-phase-sums.md), force \(u,w\in\mu_3\). Substitution of those nine pairs gives only \(a\in\{1,-1/2,-2\}\). A reducible relation must split into two vanishing pairs. Pairing equal-magnitude coefficients would require \(u=-w\) or \(uw=-1\), impossible on an odd-order grid; pairing across coefficient magnitudes requires \(|a|=1\). Thus the exact coincidence set is empty even while every true integer product receives weight almost one. This is an exact support distinction, not an unproved quantitative root-separation claim.

The elementary separation proved above is specific to the small tangent-coordinate box. It supplies a receiver for the present generic circle-coupling question; it does not acquire the scalar or normalized first-coordinate marginal in (16).
