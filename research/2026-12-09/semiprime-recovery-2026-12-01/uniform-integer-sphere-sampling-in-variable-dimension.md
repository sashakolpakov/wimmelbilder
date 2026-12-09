# Exact uniform integer-sphere sampling in variable dimension

For a binary integer \(N\ge0\) and a written dimension \(d\ge4\), the finite set
\[
 \mathcal S_{N,d}=\{x\in\mathbb Z^d:\|x\|^2=N\}
\]
has an exact uniform sampler with expected bit work polynomial in \(d\) and \(\log(N+2)\). The numerical dimension and the output are charged. No factorization of \(N\), representation count, higher-dimensional mixing theorem, or ideal real-number oracle is supplied. This uses the published [exact full four-square sampler](primitive-seeds-and-uniform-four-square-conditionals.md), frozen at 11557 bytes / SHA256 75887683cb40a4185471ed506adf54e9790ba6aa2ad9267bd967da8582b1e053.

All vectors are signed and ordered, and all distributions below are exact. Expected work, rather than a deterministic running-time cap, includes the random-bit rejection routines and the four-square terminal. The construction gives an independent sphere sample; it does not infer a mixing bound for a coordinate heatbath.

## 1. Reduction and a count-free Jacobi coin

For \(N=0\), output the zero vector. For \(d=4\), invoke the four-square terminal. Otherwise put
\[
 k=d-4\ge1,\qquad L=\lceil\log_2(N+1)\rceil+1.
\]
If \(N\le256k^3\), ordinary counting dynamic programming is already polynomial in the charged parameters. Set \(C(0,0)=1\), \(C(0,s)=0\) for \(s>0\), and
\[
 C(j,s)=\sum_{z=-\lfloor\sqrt s\rfloor}^{\lfloor\sqrt s\rfloor}
                  C(j-1,s-z^2).                                      \tag{1}
\]
Fill the table through \(j=d,s=N\), then draw coordinates successively with probabilities \(C(j-1,s-z^2)/C(j,s)\). There are \(O(dN\sqrt N)\) elementary updates; each count has at most \(O(d\log(N+2))\) bits. Uniform integers below written positive counts and all rational coins are sampled exactly by binary rejection. Thus this branch has polynomial expected bit work and the desired uniform law.

Assume from now on \(N>256k^3\), and let
\[
 \mathcal B=\{y\in\mathbb Z^k:\|y\|^2\le N\}.
\]
Sections 2 and 3 acquire an exact uniform \(y\in\mathcal B\) in polynomial expected work. Put \(m=N-\|y\|^2\). For \(m>0\), make one ticket:

1. Choose \(j\) uniformly from \(\{0,\ldots,L-1\}\), and choose an integer \(D\) uniformly from \([2^j,2^{j+1})\).
2. Reject unless \(D\mid m\) and \(4\nmid m/D\).
3. If these tests pass, accept with the rational probability \((m/N)2^j/D\).

The probability in step 3 is at most one. Every divisor \(D\le m\le N\) occurs in exactly one of the written bands. Hence this single ticket accepts with probability
\[
 \frac{m}{LN}\sum_{\substack{D\mid m\\4\nmid m/D}}\frac1D
   =\frac{r_4(m)}{8LN},                                             \tag{2}
\]
by Jacobi's formula \(r_4(m)=8\sum_{e\mid m,\,4\nmid e}e\). The signed, ordered convention and formula are recorded in [DLMF 27.13](https://dlmf.nist.gov/27.13). No divisor list or value of \(r_4\) is computed. When \(m=0\), use instead the rational acceptance probability \(1/(8LN)\), which is exactly the same formula with \(r_4(0)=1\).

After rejection, start a fresh independent \(y\) and ticket. After acceptance, independently draw \(z\) uniformly from \(\mathcal S_{m,4}\) using the four-square source, and output \((y,z)\). For each fixed full vector the probability in one outer attempt is
\[
 \frac1{|\mathcal B|}\,\frac{r_4(m)}{8LN}\,\frac1{r_4(m)}
       =\frac1{8LN|\mathcal B|}.                                  \tag{3}
\]
Thus eventual output is exactly uniform. Section 4 proves a polynomial lower bound on the outer acceptance probability.

## 2. Uniform lattice-ball proposals from a continuous ball

Write
\[
 R=\sqrt N,\qquad a=\sqrt k/2,\qquad R_+=R+a.
\]
Draw a continuous uniform point \(X\) from the Euclidean ball \(B_k(R_+)\), round each coordinate to its nearest integer, and retain the resulting \(y\) exactly when \(\|y\|^2\le N\). Ties have probability zero; Section 3 gives a finite-bit implementation.

Every unit rounding cube centered at \(y\in\mathcal B\) is wholly contained in \(B_k(R_+)\). Each therefore has probability exactly \(1/\operatorname{vol} B_k(R_+)\), so conditioning on retention makes \(y\) uniform on \(\mathcal B\). Moreover the union of these retained cubes contains \(B_k(R-a)\), up to boundaries. Consequently the retention probability is at least
\[
 \left(\frac{R-a}{R+a}\right)^k
 \ge \left(1-\frac1{16k}\right)^k
 \ge \frac{15}{16}.                                               \tag{4}
\]
Here \(R>16k\sqrt k\), so \(a/R<1/(32k)\), and \((1-x)/(1+x)\ge1-2x\). All volume comparisons are proofs of acceptance bounds; the algorithm does not evaluate a ball volume.

## 3. Exact random-bit implementation of the continuous proposal

Only the rounded integer vector is output. The continuous point can be represented by independent infinite fair-bit streams, read adaptively.

Put \(n=k+2\). From independent uniform streams \(U_i,V_i\in(0,1)\), paired Box--Muller transformations give independent standard normals
\[
 (G_{2i-1},G_{2i})
 =\sqrt{-2\log U_i}\,(\cos(2\pi V_i),\sin(2\pi V_i)).
\]
Generate enough pairs for \(n\) normals and discard an unused last coordinate if necessary. Set
\[
 X=R_+\frac{(G_1,\ldots,G_k)}
                  {\sqrt{G_1^2+\cdots+G_{k+2}^2}}.                 \tag{5}
\]
The polar Gaussian density makes the full direction uniform on the sphere in \(\mathbb R^{k+2}\). The first \(k\) coordinates have a constant density on the unit ball: equivalently, the sum of their squares divided by the full squared Gaussian norm has the beta distribution with parameters \((k/2,1)\), and their direction is uniform and independent. Thus (5) is exactly the required uniform ball point.

Here is a certified finite-bit procedure and its cost. At stages \(t=3,4,\ldots\), read
\[
 B_t=64\bigl(t+L+\lceil\log_2(k+3)\rceil+10\bigr)                 \tag{6}
\]
bits of each stream. If any resulting interval for \(U_i\) is not contained in \([2^{-t},1-2^{-t}]\), refine at the next stage. Otherwise evaluate (5), including the algebraic radius, by certified rational interval arithmetic, using \(B_t\) fractional guard bits for the elementary operations. The functions involved admit polynomial-bit enclosures: logarithms by range reduction and a convergent series, trigonometric functions on the bounded angle interval by their series, and square roots by integer/rational interval refinement. No exact transcendental equality test is required.

The conditioning bounds that justify (6) are explicit. On the guarded intervals,
\[
 \sqrt{-2\log U_i}\ge\sqrt2\,2^{-t/2},\qquad
 \sqrt{-2\log U_i}\le\sqrt{2t\log2},\qquad
 \left|\frac{d}{dU_i}\sqrt{-2\log U_i}\right|
       \le 2^{3t/2}.
\]
There is at least one whole Gaussian pair among the retained \(k+2\) coordinates. It ensures \(\|G\|^2\ge2^{1-t}\). The derivative of \(G\mapsto R_+G/\|G\|\) has operator norm at most \(R_+2^{(t-1)/2}\). Summing the written operations, interval widths and rounding errors bounds the final coordinate enclosure widths by
\(C R_+(k+3)^3 2^{6t-B_t}\), for an absolute constant \(C\); the generous guards in (6) make this at most \(2^{-t}\). One may equivalently enlarge the absolute constant 64 once for a chosen elementary-function implementation. All arithmetic at a stage is polynomial in \(k,L,t\). Near an excluded logarithmic endpoint, the algorithm only refines, rather than evaluating a singular interval.

Stop when every coordinate enclosure lies strictly inside one nearest-integer rounding cell, and return those integers. Failed input guards have probability \(O(k2^{-t})\): it suffices that every exact \(U_i\) lie in \([2^{1-t},1-2^{1-t}]\). Independently of this guard event, a coordinate of a uniform ball point has density at most \(\sqrt{k+1}/R_+\). This follows by slicing the ball and the elementary gamma-ratio bound
\(\Gamma(z+1/2)/\Gamma(z)\le\sqrt z\).
There are at most \(6R_+\) relevant half-integer boundaries for a coordinate, since \(R_+\ge1\). Hence
\[
 \Pr(\text{some coordinate is within }2^{-t}
                    \text{ of a rounding boundary})
       \le12k\sqrt{k+1}\,2^{-t}.                                \tag{7}
\]
Outside these two bad events, the algorithm has finished by stage \(t\). It therefore halts almost surely, with expected bit work polynomial in \(k,L\); the exponentially decaying stage tail pays all higher-precision calls. Points on boundaries and dyadic stream ambiguities form null events. The returned integer is the exact rounding of the exact ball sample, not an approximation in total variation.

The number of independent continuous proposals before (4) accepts has bounded expectation. Their costs may depend on their success; renewal still bounds the total expected work by the mean single-proposal cost divided by the acceptance probability.

## 4. A polynomial outer acceptance bound

Let \(\Lambda=\{y\in\mathbb Z^k:\sum_i y_i\equiv0\pmod2\}\). It has covolume 2 and covering radius at most \(\sqrt k\). For \(k=1\) this is \(2\mathbb Z\). For \(k\ge2\), nearest-coordinate rounding followed, if needed, by changing one integer coordinate proves the radius bound: choose the direction of that change to increase squared error by at most 1, giving at most \(k/4+1\le k\). Its other parity coset has the same covering radius.

Since \(\|y\|^2\equiv\sum_i y_i\pmod2\), choose the parity coset opposite to \(N\). Put
\[
 R_0=R\sqrt{1-1/(2k)}.
\]
Voronoi-cell volume comparison gives at least
\(\operatorname{vol} B_k(R_0-\sqrt k)/2\) points of that coset in \(B_k(R_0)\): the radius-\(\sqrt k\) cells centered at these points cover the smaller ball. The rounding-cube upper bound gives \(|\mathcal B|\le\operatorname{vol} B_k(R+a)\). Thus the fraction of such prefixes is at least
\[
 \frac12\left(\frac{R_0-\sqrt k}{R+a}\right)^k
 \ge\frac12\left(1-\frac{19}{32k}\right)^k
 \ge\frac{13}{64}>\frac18.                                     \tag{8}
\]
Indeed, \(\sqrt{1-1/(2k)}\ge1-1/(2k)\), \(\sqrt k/R<1/(16k)\), and \(a/R<1/(32k)\), which give the middle inequality directly.

Every prefix counted in (8) has odd residual
\(m=N-\|y\|^2\ge N/(2k)>0\). Jacobi's formula gives \(r_4(m)\ge8m\), so its ticket probability in (2) is at least \(1/(2Lk)\). The unconditional outer acceptance is therefore at least
\[
                         \frac1{16Lk}.                         \tag{9}
\]
Each rejected attempt uses polynomial expected bit work, and the full four-square completion is called only after acceptance. Equations (3)--(9), together with the finite dynamic-programming branch, prove the claimed polynomial-expected-work uniform sampler. Every output coordinate uses \(O(\log(N+2))\) bits and there are \(d\) coordinates.

ROOT proposed the ball/Jacobi-ticket construction. The convex-integer reviewer supplied the parity-lattice count and explicit volume constants, and the beta support reviewer independently checked the ticket, geometry, and conditional normalization. The analytic reviewer supplied the exact random-bit ball implementation and assembled this proof. No arithmetic target or simulation was run. This source acquires higher-dimensional sphere samples; useful lattice-frame or factor-readout probability remains a separate question.
