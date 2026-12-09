# Unmodulated bands of the continuous divisor-key transform

Let \(q=3^m\), \(m\ge1\). For \(s=2,4\) put \(W_s^q(x)=\sum_{\ell\in\mathbb Z}(x+\ell q)^{-s}\) at a unit \(x\bmod q\). The physical inverse-graph weight at the unit key \(n\) is \(Z_q(n)=\sum_{x\in U(q)}W_4^q(x)W_2^q(n/x)\). Its unnormalized Fourier transform over keys satisfies
\[
 \sum_{n\in U(q)}Z_q(n)e^{2\pi ihn/q}=F(h/q),\qquad
 F(t)=4\sum_{\substack{v\ge1\\3\nmid v}}\frac{\sigma_2(v)}{v^4}\cos(2\pi vt).
 \tag{1}
\]
Indeed, expanding both periodizations gives the absolutely convergent sum over nonzero signed integer operands prime to three, with weights \(x^{-4}y^{-2}\). Collecting the four signs at each positive product gives (1). All errors below refer to the physical transform \(F\). Passing to the rational-kernel normalization \(T_q(n)=(q/\pi)^6Z_q(n)\) multiplies those errors by \((q/\pi)^6\). [Fixed reciprocal kernel and its normalization](semiprime-recovery-2026-12-01/fixed-bivariate-rational-trace-and-factorization.md)

For any integers \(0\le A<B\le q\), the inclusive band \(\sum_{h=A}^B F(h/q)\) can be estimated with deterministic absolute error at most \(2\pi^2(1-3^{-2})\zeta(2)/q+2^{-b}\) in polynomial bit time in \(b+\log(2q)\). With a numerical cutoff \(K\ge1\), \(O(K\log(2K))\) fixed-dimensional polynomial sums improve the error to \(O(1/(qK))+2^{-b}\). A singleton uses direct point evaluation. Wrapping bands split at the periodic seam with endpoints assigned once.

## Two efficiently evaluated endpoint functions

Write \(\mathcal B_j(t)=B_j(\{t\})\) for the periodic Bernoulli polynomial. In the next two sums \(x\) runs over all nonzero signed integers prime to three. Summing over the signed operand \(y\) first and using \(B_3'=3B_2\) give the following representations of \(F\) and its periodic primitive \(G\).
\[
 \begin{aligned}
 F(t)&=2\pi^2\sum_x x^{-4}\big[\mathcal B_2(xt)-3^{-2}\mathcal B_2(3xt)\big],\\
 G(t)&=\frac{2\pi^2}{3}\sum_x x^{-5}\big[\mathcal B_3(xt)-3^{-3}\mathcal B_3(3xt)\big],
 \qquad G'=F .
 \end{aligned}                                                    \tag{2}
\]
The subtraction with coefficient \(3^{-2}\) removes the multiples of three from the \(y\) sum. The two series in (2) converge absolutely and uniformly, as does the termwise derivative defining \(G'\). Periodic \(B_2\) is Lipschitz with constant one, so \(F\) itself has Lipschitz constant at most \(16\pi^2(1-3^{-3})\zeta(3)/3\). [NIST, Bernoulli Fourier series](https://dlmf.nist.gov/24.8.E1)

At rational \(t=a/d\), put \(M=\operatorname{lcm}(3,d)\). Group signed \(x\) by residue \(r\bmod M\), keeping \(3\nmid r\). The power sums on a class are \(W_4^M(r)\) and \(W_5^M(r)\), respectively. The latter uses the signed fifth power. Both are fixed-degree rational functions of \(e^{2\pi ir/M}\) times known scalars, by differentiating the squared-cosecant identity. Each Bernoulli factor is an ordinary polynomial in the canonical affine residue \([ar]_d/d\) or \([3ar]_d/d\). All points with \(r=0\bmod 3\) are excluded, so every attained univariate pole denominator is bounded using \(|1-e^{2\pi ir/M}|\ge4/M\). On the two progressions \(r=1,2\bmod3\), use the affine-orbit approximation of the rational factor, and multiply its panel polynomial by the exact Bernoulli polynomial in the other canonical residue. The quotient variable for that residue and the panel endpoints give the same fixed-dimensional bounded lattice sum. This computes \(F(a/d)\) and \(G(a/d)\) to absolute error \(2^{-p}\) in polynomial bit time in \(p\) and the written endpoint size, without enumerating \(M\) classes. [Affine-orbit panels and polynomial-weighted lattice sums](affine-orbit-traces-of-products-of-rational-phases.md#summing-the-local-approximations)

## The exact band correction

In distributions on the circle put \(\mu=F''\). For a single \(x\) in (2) the ordinary quadratic curvatures cancel. A crossing of \(xt\in\mathbb Z\) gives a jump \(-2|x|\) in the derivative of the bracket, and \(3xt\in\mathbb Z\) contributes \(2|x|/3\). There are \(|x|\) and \(3|x|\) such crossings per period, respectively. Hence the atomic measures converge absolutely in total variation, with
\[
 \|\mu\|_{\rm TV}\le16\pi^2(1-3^{-2})\zeta(2).
\]
Writing \(C=(1-3^{-3})\zeta(3)\), the right derivative minus the left derivative of \(F\) at a reduced fraction \(a/k\) is the atom
\[
 J_k=
 \begin{cases}
 -16\pi^2 C/(3k^3),&3\nmid k,\\
  8\pi^2 C/[3(k/3)^3],&3\mid k,\ 9\nmid k,\\
  0,&9\mid k .
 \end{cases}                                                       \tag{3}
\]
For the first case both types of crossings occur exactly when \(k\mid x\). In the second only the positive type occurs, at \((k/3)\mid x\). The one-sided derivatives may be taken term by term by the summable Lipschitz bounds.

Define \(w(u)=\{u\}(1-\{u\})\). On a mesh cell \([a,b]\) with \(b-a=1/q\), the integral of the linear interpolant minus the integral of \(F\) is \(\frac12\int_{[a,b]}(t-a)(b-t)\,d\mu(t)\). This follows by integrating twice or checking the interpolation error on \((t-s)_+\) and integrating over \(s\). Adding the cells on the band gives
\[
 \sum_{h=A}^B F(h/q)=q[G(B/q)-G(A/q)]
   +\frac{F(A/q)+F(B/q)}{2}
   +\frac1{2q}\int_{[A/q,B/q]} w(qt)\,d\mu(t).                     \tag{4}
\]
The weight vanishes at each mesh point, including shared endpoints and the periodic seam. Since \(0\le w\le1/4\), dropping the integral proves the first error bound. Compute endpoint values with \(b+\lceil\log_2(2q)\rceil+4\) fractional bits.

Retain the atoms with reduced denominator \(k\le K\) in (4). Put \(W=B-A\). At each larger \(k\) there are at most \(1+kW/q\) fractions of that denominator in the band. From \(|J_k|\le72\pi^2 C/k^3\) and integral comparison, the discarded absolute contribution is at most
\[
 \frac{72\pi^2 C}{8q}\left(\frac1{2K^2}+\frac{W}{qK}\right).         \tag{5}
\]
For fixed \(k\) compute the sum of \(w(qh/k)\) over the reduced numerators using \(\mathbf1_{(h,k)=1}=\sum_{d\mid(h,k)}\mu_{\rm Mob}(d)\). For each \(d\mid k\) set \(h=dv\), restrict \(Ak\le qdv\le Bk\), and introduce the unique integer quotient \(z\) with \(r=qdv-kz\) in \([0,k-1]\). The integer polynomial \(r(k-r)\) summed on this bounded rational polygon, divided by \(k^2\), gives the needed inner sum. This includes \(k=1\), whose endpoint weights vanish. Sieve the Möbius values and visit all \(\sum_{k\le K}\tau(k)=O(K\log(2K))\) divisor pairs. Each polygon calculation has bit cost polynomial in \(\log(2qK)\). Round the separate signed contributions before accumulation using \(b+O(\log(2qK))\) bits to keep the total numerical error in (4) below \(2^{-b}\). Each inner sum is \(O(k+1)\). The constants including \(\zeta(3)\) have polynomial-bit evaluation, for example by the Euler transform of the alternating reciprocal cubes. Its \(j\)-th forward-difference magnitude is at most 1 by the integral representation of \((n+1)^{-3}\), and the transformed weights are \(2^{-j-1}\).

The complete grid with one copy of each residue has sum zero by (1), since every nonzero frequency is prime to three. Equations (4)–(5) concern hard contiguous bands with coefficient one on every sampled key frequency. Recovering an individual nonzero Fourier coefficient introduces an oscillatory weight. The endpoint operation in (2) evaluates the unmodulated band.
