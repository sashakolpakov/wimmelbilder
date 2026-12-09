# Wrapped binary-stride sums of a fixed divisor transform

Put
\[
 f(t)=f_{10,2}(t)=4\sum_{\substack{x,y\ge1\\3\nmid xy}}
 x^{-10}y^{-2}\cos(2\pi xyt),\qquad C_9=(1-3^{-9})\zeta(9).
 \tag{1}
\]
All errors refer to this physical, unscaled function. Given rational \(\theta\), integers \(P\ge1,d\), binary \(H\ge0\), numerical \(K\ge1\), and accuracy \(b\ge0\), a deterministic algorithm estimates
\[
 S=\sum_{h=0}^{H-1}f(\theta+hd/P)
\]
with absolute error
\[
 2^{-b}+C_J\left(\frac{\Delta}{64K^8}
       +\frac{(H-1)\Delta^2}{56K^7}\right),
 \qquad C_J=8\cdot3^8\pi^2 C_9,                         \tag{2}
\]
and bit cost
\[
 O\!\left(K\log(2K)\,
 \operatorname{poly}(b+\operatorname{bits}(\theta,d,P,H)+\log(2K))\right).
 \tag{3}
\]
Here \(\Delta=|s|/P\le1/2\), with \(s\equiv d\pmod P\) the centered residue (positive at a tie); (2) is stated for \(H\ge2,\Delta>0\). The cases \(H=0,1\) or \(s=0\) have polynomial bit cost and error \(2^{-b}\). The cutoff is charged numerically.

The dependencies are the [unmodulated-band correction](../unmodulated-bands-of-the-continuous-divisor-key-transform.md) and [affine-orbit rational traces and polynomial lattice sums](../affine-orbit-traces-of-products-of-rational-phases.md#summing-the-local-approximations). The new operation permits arbitrary binary strides and arbitrarily many wraps, without enumerating the wraps.

## Endpoints and the atomic measure

Write \(\mathcal B_j(t)=B_j(\{t\})\); in signed sums over \(x\ne0\), require \(3\nmid x\). Absolute uniform convergence gives
\[
 \begin{split}
 f(t)&=2\pi^2\sum_x x^{-10}
       [\mathcal B_2(xt)-3^{-2}\mathcal B_2(3xt)],\\
 G(t)&=\frac{2\pi^2}{3}\sum_x x^{-11}
       [\mathcal B_3(xt)-3^{-3}\mathcal B_3(3xt)],\qquad G'=f.
 \end{split}                                                     \tag{4}
\]
Both are periodic. At rational \(t=a/q\), group signed \(x\) modulo \(M=\operatorname{lcm}(3,q)\). The tenth- and signed eleventh-power periodizations are fixed-degree rational functions of \(e_M(x)\), obtained by differentiating the squared-cosecant identity. The Bernoulli factors are polynomials in canonical affine residues. Since \(3\nmid x\), all attained pole denominators have the guard \(|1-e_M(x)|\ge4/M\). The affine-orbit source evaluates \(f(t),G(t)\) to error \(2^{-p}\) in polynomial bit time in \(p\) and the endpoint encoding. This is the cited endpoint construction with powers \(4,5\) replaced by the fixed powers \(10,11\); no period enumeration is needed.

Let \(\mu=f''\), periodically extended to the real line. The ordinary quadratic curvatures in each bracket cancel. Crossings \(xt\in\mathbb Z\) and \(3xt\in\mathbb Z\) give derivative jumps \(-2|x|\) and \(2|x|/3\), respectively, before multiplication by \(2\pi^2x^{-10}\). Their absolute masses sum to
\[
 \|\mu\|_{\mathrm{TV},\mathbb R/\mathbb Z}
 \le V:=16\pi^2(1-3^{-8})\zeta(8).                         \tag{5}
\]
At each reduced rational \(a/k\), including every integer translate, the atom is
\[
 J_k=\begin{cases}
 -16\pi^2C_9/(3k^9),&3\nmid k,\\
 8\pi^2C_9/[3(k/3)^9],&3\mid k,\ 9\nmid k,\\
 0,&9\mid k.
 \end{cases}                                                     \tag{6}
\]
In the first case both crossings require \(k\mid x\); in the second only the positive crossing occurs, requiring \((k/3)\mid x\). Thus \(|J_k|\le C_J/k^9\). Absolute variation convergence justifies the measure calculations.

## The unrolled correction and its actual computation

For \(H\ge2,s\ne0\), take \(t_0=\theta\) if \(s>0\). If \(s<0\), reverse the sequence and take \(t_0=\theta+(H-1)s/P\). Subtract an integer if desired. Set \(t_1=t_0+(H-1)\Delta\), \(\ell=t_1-t_0\). With \(w(u)=\{u\}(1-\{u\})\), the exact trapezoidal identity is
\[
 S=\frac{G(t_1)-G(t_0)}{\Delta}
    +\frac{f(t_0)+f(t_1)}2
    +\frac\Delta2\int_{[t_0,t_1]}
          w((t-t_0)/\Delta)\,d\mu(t).                    \tag{7}
\]
On a mesh cell, the integrated linear-interpolation error is half the integral of the product of the distances to the two endpoints against \(f''\). Summing cells proves (7). The kernel vanishes at every mesh endpoint, so shared endpoints cause no ambiguity. No physical wrap is enumerated.

Retain precisely the reduced denominators \(k\le K\), giving
\[
 E_K=\frac\Delta2\sum_{k=1}^{K}J_k
 \sum_{\substack{a\in\mathbb Z,\ kt_0\le a\le kt_1\\(a,k)=1}}
       w((a/k-t_0)/\Delta).                              \tag{8}
\]
Every integer numerator in the unrolled interval is included. In particular \(k=1\) atoms need not vanish for general \(\theta,\Delta\). At each discarded denominator there are at most \(1+k\ell\) numerators. Since \(0\le w\le1/4\),
\[
 |E-E_K|\le\frac{\Delta C_J}{8}
 \left(\frac1{8K^8}+\frac\ell{7K^7}\right),               \tag{9}
\]
by integral comparison, proving the tail in (2).

Write \(t_0=A/B\), \(B>0\), and \(\Delta=e/P\), \(e>0\). Use
\(\mathbf1_{(a,k)=1}=\sum_{u\mid(a,k)}\mu_{\rm Mob}(u)\), put \(a=uv\), and set \(T=Bke\). The unique integer quotient \(z\) satisfies
\[
 r=P(Buv-Ak)-Tz,\qquad 0\le r\le T-1,
 \qquad kt_0\le uv\le kt_1.                              \tag{10}
\]
The weight is \(r(T-r)/T^2\). These are bounded rational polygon constraints in \((v,z)\), with a quadratic polynomial summand. The cited fixed-dimensional polynomial-weighted lattice terminal sums it exactly in polynomial bit cost. Sieve the Möbius values and visit all \(O(K\log(2K))\) divisor pairs. Large wrap counts enter only as binary bounds in (10).

For each divisor pair, the number of sites is at most \(1+k\ell/u\). Its logarithm and all polygon and exact moment heights are polynomial in the written input lengths and \(\log(2K)\). Round separate signed contributions and constants with \(b+O(\operatorname{bits}(\theta,d,P,H)+\log(2K))\) guard bits before accumulation. This avoids forming a common denominator across all \(k\). The endpoint \(G\) needs an additional \(\lceil\log_2(1/\Delta)\rceil+O(1)\) bits for (7). Fixed \(\zeta(9)\) is polynomial-bit computable by the Euler transform of its alternating series; the positive integral representation bounds its forward differences by one. These guards give numerical error \(2^{-b}\) and (3). If \(s=0\), evaluate \(Hf(\theta)\) with \(\lceil\log_2(H+1)\rceil\) extra bits; \(H=0,1\) are immediate.

Omitting the correction gives error at most \(V\Delta(\ell+1)/8\). Indeed an interval of length \(\ell\) has periodic variation at most \((\ell+1)V\), with endpoints assigned once. Thus \(H\Delta^2=O(1)\) is a polynomial-cost constant-error regime; any fixed tolerance follows from a sufficiently large constant \(K\) in (2). For \(H\asymp m^{12}\), \(\Delta\asymp m^{-1}\), this bound requires \(K\) of order \(m^{10/7}\) for a fixed tail tolerance. This is an upper invoice, not an algorithmic lower bound or a quarter-scale closure.

## Supplied interlacing

For a supplied numerical integer \(k_0\ge1\), split \(h=r+k_0j\), \(0\le r<\min(k_0,H)\). Each subsequence has step \(k_0d/P\). Let \(s_0\equiv k_0d\pmod P\), \(|s_0|\le P/2\), and \(\delta=|s_0|/P\). Apply the preceding algorithm, reversing each row when needed. With numerical errors budgeted across rows, total error is at most
\[
 2^{-b}+C_J\left(\frac{k_0\delta}{64K^8}
                     +\frac{H\delta^2}{56K^7}\right),             \tag{11}
\]
with work \(O(k_0K\log(2K)\operatorname{poly}(b+\text{input bits}+\log(2k_0K)))\). Constant or singleton rows are evaluated directly. Continued fractions may suggest a supplied \(k_0\); the actual residue \(s_0\), the number of rows and every endpoint evaluation remain charged. For the explicit critical example \(H\asymp m^{12}\), \(|d/P-1/m|\le2/P\), \(P\ge4m\), choosing \(k_0=m\) gives \(\delta\le2m/P\). If also \(P\gg mH\), (11) has small tail, but still charges up to \(m\) endpoint computations. No factor result follows from this operation, and subsequent rescaling must multiply all error bounds explicitly.
