# A coarser prescribed Fourier reading suffices for the simultaneous decoder

Let \(N=pq\) have distinct odd primes and let the public dyadic band \(P\le p<2P\), \(P\le\sqrt N\), contain the smaller prime. Write \(n=\lceil\log_2 N\rceil\) and \(\ell=\log_2(2P)\). For sufficiently large \(N\), a decoder using \(\exp(O(Q))\) bit operations and space, where \(Q=n^{1/4}(\log_2(2n))^{3/4}\), suffices given independent samples of the following **one specified** angular reading:
\[
 A_i=\left\lfloor \frac{B}{D}[N^{-1}m_i]_D\right\rfloor,\qquad
       m_i=[qj_i]_D,\quad j_i\text{ uniform odd in }[1,p-1].
\]
The modulus \(D\) can be any public power of two with \(D\ge B\). The bin count \(B\) is a public power of two satisfying
\[
 \log_2 B=\log_2(2P)
        +O\!\left(\log(2n)+\sqrt{\ell\log(2Q)/Q}\right).                   \tag{1}
\]
The cost bound includes arithmetic on the samples; for an externally supplied, unnecessarily large \(D\) its written description and the cost of producing any samples are separate. The natural choice is \(D=B\) or the least power of four at least \(B\). An enlarged chart can report just \(A_i\). On balanced inputs the excess precision in (1) is \(O(n^{3/8}(\log n)^{1/8})\) bits. The earlier polynomial-time LLL decoder used \(O(\sqrt n)\) excess bits. Both are sufficient bounds on authentic prescribed readings. [Earlier simultaneous decoding proof](folded-random-factor-harmonics-and-shared-readout.md)

## Integer parameters and success

Choose \(k\) as the least integer at least 2 with \(k^4\ge n\lceil\log_2(2n)\rceil^3\). With \(u=\lceil\log_2(2k)\rceil\), take
\[
 d=k\max(2,\lceil\sqrt{\ell/(ku)}\rceil),\quad b=d-1,\quad
 F=(2k)^{\lceil d/(k-1)\rceil},\quad H=2P F\lceil\sqrt d\rceil .
\]
Take the least dyadic \(B\) with \(B^b\ge(16H)^b 64H\). All choices use integer comparisons. Use \(b\) independent samples for one batch. In particular \(D\ge B>H>p\). Put \(a_i=[N^{-1}m_i]_D\). Then \(p a_i=j_i+D h_i\) with \(1\le h_i<p\), and \(h_i=-D^{-1}j_i\bmod p\) is uniform on a subset of size \((p-1)/2\). The coarse bin satisfies
\[
           p A_i=B h_i+v_i,\qquad
           v_i=Bj_i/D-p\{B a_i/D\},\qquad |v_i|<p .
\]
This identity includes the quantization error. It works without knowing the lower bits of \(a_i\).

Use the rank-\(d\) integer lattice consisting of
\[
   (x,\ xA_1-Bz_1,\ldots,xA_b-Bz_b),\qquad x,z_i\in\mathbb Z .
\]
It contains the vector \((p,v_1,\ldots,v_b)\) of length \(< 2P\sqrt d\). Gama–Nguyen slide reduction with \(k\mid d\) and fixed accuracy uses polynomially many exact shortest-vector calls in ranks at most \(k\). Its length factor relative to the shortest vector is at most \(((1+\epsilon)\gamma_k)^{(d-k)/(k-1)}\), where \(\gamma_k\le k\) is Hermite's constant; use \(\epsilon=1\). Thus our \(F\) bounds the length factor. The deterministic Micciancio–Voulgaris algorithm performs the block calls in \(\exp(O(k))\) time and space times a polynomial in the representation size. This use of exponential block space is part of the invoice. [Gama and Nguyen, original slide reduction](https://doi.org/10.1145/1374376.1374408) · [Nguyen, Eq. 1.34 and oracle complexity](https://www.di.ens.fr/~pnguyen/Nguyen_HermiteConstant.pdf#page=38) · [Micciancio and Voulgaris, exact lattice algorithms](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi_full.pdf)

The returned vector has length at most \(H\) and \(x\ne0\), since a nonzero vector with \(x=0\) has length at least \(B\). For each fixed \(0<|x|\le H\) with \(p\nmid x\), a coordinate \(y_i=xA_i-Bz_i\) of absolute value at most \(H\) requires an integer
\[
        t_i=(xv_i-py_i)/B\equiv-xh_i\pmod p,\qquad
             0<|t_i|\le 2pH/B.
\]
The nonzero congruence excludes \(t_i=0\). There are at most \(4pH/B\) possible integers \(t_i\); each permits at most one \(h_i\) in its range modulo \(p\). Independence and the union bound imply that any such \(x\) occurs with probability at most
\[
        2H\left(\frac{8pH}{(p-1)B}\right)^b
             \le 2H(12H/B)^b\le1/32 .
\]
We have \(H<N\) for all sufficiently large \(N\), by (1) and \(P\le\sqrt N\). Outside the exceptional event, \(\gcd(x,N)=p\). The routine verifies its gcd. A total variation error in the batch adds that error to the failure probability. A batch sampler that instead returns a verified factor on an early exit gives the same lower bound on the combined success.

To check the price, \(\log_2 F=O((d/k)\log(2k))\), and
\[
 \log_2 B\le \ell+O\!\left(\log(2d)+d\log(2k)/k+\ell/b+1\right).
\]
The stated \(d\) gives (1), including the case \(d=2k\). Dimension, sample count, and the written bit sizes of the lattice basis are polynomial in \(n\). The block price is \(\exp(O(Q))\). For \(\log P=O(Q^3/\log(2Q))\) the excess above \(\log_2(2P)\) is \(O(Q)\); the label-supply assumption still applies in that band.

## A limitation of simply shrinking the lattice

Suppose one instead takes \(b=O(Q)\) complete coordinates in a single lattice of this form, on a balanced input and at \(B=p\exp(O(Q))\). Its determinant is \(B^b\) regardless of the samples. By Minkowski's theorem applied to a cube, the shortest Euclidean length is at most \(\sqrt{b+1}B^{b/(b+1)}\). This bound is less than \(\min(p,q,B)\) for sufficiently large \(N\): the saving in \(\log B\) of \(\log B/(b+1)\) dominates \(O(Q+\log(b+1))\). Every shortest vector then has \(0<|x|<\min(p,q)\), so its first-coordinate gcd is one. This rules out that particular direct readout from an exact shortest vector in a small subsystem. The previous proof uses a higher-dimensional lattice with smaller internal reduction blocks.

The [randomly displaced labeled readings](fresh-binary-readings-after-a-prescribed-harmonic-block.md) have a different law. An output bit of a fresh random affine mask of \(m_i\) is not a bit of the prescribed \(A_i\) above. The remaining acquisition question is whether sufficiently accurate independent readings at the specified displacement, or another observation family with its own denominator decoder, can be produced in expected quarter-scale work.
