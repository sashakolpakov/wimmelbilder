# Completed cusp-mode rows at supplied prime-square moduli

The original inverse heat-table calculation acquires high cusps by summing the cusp denominator first. A nonconstant transformed Fourier mode introduces an inverse character in that denominator. This note acquires one completed such row, with its actual analytic weight, when the remaining modulus is the square of a supplied prime. It does not replace an ellipse cutoff by a complete row or acquire the complementary table. [Original inverse-table high cusps and normalization](high-cusps-of-the-original-inverse-heat-table.md)

Let \(q=2^m\), \(m\ge3\), let \(N\) be odd with \(0<N<q/2\), and let \(0<\rho\le1\) be rational. Let \(k>1\) be odd and \(n\ge1\) an integer. Write \(e(z)=e^{2\pi iz}\), \(e_k(z)=e(z/k)\), and
\[
 A\equiv-Nq^{-1}\pmod k,\qquad B\equiv-nq\pmod k,
 \qquad a_0=\frac{2\pi nq\rho}{k}.
\]
Inverses in a character are modulo its displayed modulus. Define
\[
 g(c)=\frac{q^2}{(k+i\rho c)^2}
       \exp\left(-\frac{a_0}{k+i\rho c}\right)e\left(\frac{Nc}{qk}\right),
 \quad
 \mathcal R_{k,n}=\sum_{\substack{c\in\mathbb Z\ {\rm odd}\\(c,k)=1}}
                    g(c)e_k(Ac+Bc^{-1}).
 \tag{1}
\]
The sum converges absolutely and is real: opposite \(c\)'s are conjugates. Put \(\psi(z)=J_1(2\sqrt z)/\sqrt z\), with \(\psi(0)=1\), and \(M_j=N+jq/2\). Then
\[
 \boxed{\quad
 \mathcal R_{k,n}=\frac{2\pi^2q}{\rho^2k^2}
  \sum_{j\ge0}(-1)^jM_j e^{-2\pi M_j/(q\rho)}
       \mathrm{Kl}_k(M_j,n)
       \psi\left(\frac{4\pi^2nM_j}{k^2}\right),\quad}
 \tag{2}
\]
where \(\mathrm{Kl}_k(u,v)=\sum_{z\bmod k}^{*}e_k(uz+vz^{-1})\). This identity holds for every odd \(k>1\); it does not make generic complete Kloosterman values free.

**Acquired subcase.** Suppose \(k=p^2\), where an odd prime \(p>n\) is supplied. For integer \(b\ge1\), (1) is acquired to absolute error \(2^{-b}\) in expected bit work polynomial in \(b,m,\operatorname{bits}(\rho),\log p,\log(n+1)\). Primality of the supplied \(p\) can be checked. No factorization of \(N\), generic prime-modulus Kloosterman oracle, or numerical enumeration of \(p\) is assumed. At \(\rho=1/(16m)\), the retained alias count is \(O(1+b/m)\). The value can be signed or zero; this is an absolute-accuracy theorem.

## Provenance of the actual mode

Let \(\tau_a=(a+i\rho)/q\), with \(a\) odd, and take a primitive cusp with bottom row \((c,-h)\), \(c>0\), and \(k=ca-qh\) odd. Thus \(c\) is odd and \((c,k)=1\). If the top row starts with \(a_\gamma\), determinant one gives \(a_\gamma\equiv qk^{-1}\pmod c\), and
\[
 \gamma\tau_a=\frac{a_\gamma}{c}-\frac{q}{c(k+i\rho c)}.
\]
For coprime positive \(c,k\), inverse reciprocity gives
\[
 e_c(nqk^{-1})=e_k(-nqc^{-1})e\left(\frac{nq}{ck}\right).
\]
Consequently
\[
 e(n\gamma\tau_a)
   =e_k(-nqc^{-1})
       \exp\left[-\frac{2\pi nq\rho}{k(k+i\rho c)}\right].
 \tag{3}
\]
The original inverse projector is
\[
 e_q(N\bar a)=e_q(Nck^{-1})
       =e_k(-Ncq^{-1})e\left(\frac{Nc}{qk}\right).
 \tag{4}
\]
With \(\mathcal A=(1-E_2)/24\), the modular transformation has the sign
\[
 \mathcal A(\tau_a)-B_c(k)
       =+\frac{q^2}{(k+i\rho c)^2}\mathcal A(\gamma\tau_a).
 \tag{5}
\]
Here \(B_c(k)\) is the elementary term in the linked source. At \(k=0,c=q\), the square of \(i\rho\) supplies the negative sign in the same-mask involution. Equations (3)--(5) show that (1)'s summand, multiplied by \(\sigma_1(n)\), is precisely the transformed \(n\)-mode. Signed \(c\) with \(k>0\) completes the paired \((c>0,\pm k)\) directions by conjugacy. No high-cusp ellipse condition is retained in (1).

## Fourier transform and parity

Use \(\widehat f(\xi)=\int_{\mathbb R}f(c)e(-\xi c)\,dc\). For real \(\xi\),
\[
 \int_{\mathbb R}(k+i\rho c)^{-2}
       e^{-a_0/(k+i\rho c)}e(\xi c)\,dc
 =\begin{cases}
 \displaystyle\frac{4\pi^2\xi}{\rho^2}
   e^{-2\pi k\xi/\rho}\psi(2\pi a_0\xi/\rho),&\xi>0,\\
 0,&\xi\le0.
 \end{cases}
 \tag{6}
\]
Set \(z=k+i\rho c\) and \(s=2\pi\xi/\rho\). The integral is \(2\pi\rho^{-1}e^{-ks}\) times the inverse Laplace integral of \(z^{-2}e^{-a_0/z}\) at \(s\). For \(s>0\), its residue expansion is \(s\psi(a_0s)\). For \(s\le0\), closing to the right gives zero, also at zero since the integrand is \(O(|z|^{-2})\). Equivalently, expand \(e^{-a_0/z}\) on \(\Re z=k\), dominated for this proof by \(|z|^{-2}e^{a_0/k}\), and use the elementary inverse Laplace integrals of \(z^{-r}\). This potentially large proof bound is not an expansion used by the algorithm.

The discrete multiplier in (1) has period \(2k\). Its finite Fourier coefficient, with positive sign, is
\[
 F_h=\sum_{\substack{r\bmod2k\ {\rm odd}\\(r,k)=1}}
     e_k(Ar+Br^{-1})e_{2k}(hr)
   =(-1)^h\mathrm{Kl}_k(A+h2^{-1},B).
 \tag{7}
\]
Indeed the unique odd lift of a unit \(s\bmod k\) satisfies \(r/(2k)\equiv 2^{-1}s/k-1/2\pmod1\). Poisson on each progression gives
\[
 \mathcal R_{k,n}=\frac1{2k}\sum_{h\in\mathbb Z}F_h\widehat g(h/(2k)).
 \tag{8}
\]
In (6) the frequency is \(\xi=N/(qk)-h/(2k)\). Since \(0<N/q<1/2\), only \(h=-j\), \(j\ge0\), survive. Substitution \(z\mapsto-qz\) in (7) gives \(\mathrm{Kl}_k(M_j,n)\); the parity sign is \((-1)^j\). The factor \((2k)^{-1}q^2(4\pi^2/\rho^2)\xi\) is the prefactor times \(M_j\) in (2).

On the real line \(|g(c)|\le q^2/(k^2+\rho^2c^2)\). All derivatives are integrable, and lattice translates converge locally uniformly. Formula (6) also gives an absolutely convergent Fourier series in (8). Smooth damping followed by a limit, or Poisson with two integrable derivatives, justifies (8). No conditional rearrangement of the original two-dimensional Eisenstein lattice is used.

## Alias tail and the actual prime-square evaluator

The disk-character representation gives \(|\psi(x)|\le1\) for real \(x\ge0\). Also \(|\mathrm{Kl}_k|\le k\), and \(M_j\le(j+1)q\). For \(0<\rho\le1\), the absolute tail of (2) after \(0\le j<J\) is at most
\[
 Cq^2\rho^{-2}(J+1)e^{-\pi J/\rho}.
 \tag{9}
\]
This follows by summing a geometrically decaying linear polynomial and dropping \(k^{-1}\) and the initial damping factor. Let \(B_\rho=\lceil\log_2(1/\rho)\rceil\), \(E=b+2m+2B_\rho+20\). Taking
\[
 J=\left\lceil64(1+\rho E)\right\rceil
 \tag{10}
\]
is more than sufficient for tail error \(<2^{-b-10}\). It costs \(O(1+\rho(b+m+B_\rho))\) aliases, giving the claimed critical-height count.

For \(k=p^2\), write each unit \(z\bmod p^2\) as \(r+p\ell\), with \(1\le r<p\) and \(0\le\ell<p\). Inversion gives \((r+p\ell)^{-1}\equiv r^{-1}-p\ell r^{-2}\pmod{p^2}\). Summing \(\ell\) exactly yields
\[
 \mathrm{Kl}_{p^2}(M,n)
   =p\sum_{\substack{r\bmod p\ {\rm unit}\\Mr^2\equiv n\ (p)}}
           e_{p^2}(Mr+nr^{-1}).
 \tag{11}
\]
In the phase, invert the chosen \(r\) modulo \(p^2\). Its value is unchanged by choosing another lift, by the stationary congruence. Since \(p>n\ge1\), \(n\) is a unit modulo \(p\). If \(p\mid M\), there are no roots. Otherwise there are zero or two roots of \(r^2=n/M\pmod p\). Euler's criterion and modular square-root extraction acquire them in expected polynomial bit work: random trials find a quadratic nonresidue with probability \(1/2\), and the usual repeated-squaring square-root algorithm uses only the decomposition of \(p-1\) into its power of two and odd part. Every returned root is verified. There is no scan of the numerical prime and no factorization of its odd \(p-1\) part. The only randomness here is a Las Vegas arithmetic routine.

The fixed-order function \(\psi\) at positive real arguments is acquired in polynomial bit work using its convergent series near zero and the real-argument Hankel expansion elsewhere. The series or expansion degree is polynomial in requested bits, with argument-reduction bits charged to the argument's binary size. This is the fixed-order point operation proved in the [beta-prime scalar source](beta-prime-bump-kernels-and-the-remaining-product-phase.md#a-polynomial-bit-scalar-algorithm), not a binary-order Bessel assumption. That source's disk formula also gives \(|\partial\psi(x)/\partial\log x|\le\sqrt x\); the occurrence of \(\pi^2\) in (2) therefore costs only \(O(\log(2+nM_J/k^2))\) extra input-precision bits.

The sum of absolute coefficient bounds in (2), including the trivial Kloosterman bound, is at most \(Cq^2\rho^{-2}\). Approximate elementary factors, the at most two phases in (11), and \(\psi\) with \(b+O(m+B_\rho+\log(J+2)+\log(p+1))\) output guard bits, increasing polynomially for their written arguments. Exponentially small factors can be returned as zero once their explicit coefficient bound is below the allocated error; no long underflow representation is required. All rational modular inputs and real arguments have polynomial bit length, even when \(n,p,q\) are numerically large. Allocating the remaining error to the finite sum proves the expected polynomial-bit claim.

## Scope of completion and of the Fourier-mode coefficient

An actual transformed heat mode has the additional multiplier \(\sigma_1(n)\). Its acquisition is charged separately. A supplied coefficient can be multiplied with its bit-length guards; for a numerical mode list \(1\le n\le D\), a divisor sieve through \(D\) supplies all coefficients with its numerical \(D\) cost. The present theorem does not compute an arbitrary binary-index divisor sum for free.

Likewise, (1) completes all odd primitive \(c\)'s at one fixed \(k,n\). It does not retain the high- or moderate-cusp ellipse, a canonical interval, or unique ownership among different cusps. Completing \(c\) reaches arbitrarily small transformed heights, so it does not justify interchanging or truncating the entire transformed \(n\)-series. Summing a written finite list is allowed with its listed size and coefficient norms charged. Generic odd \(k\), acquiring a useful modulus family, and the exact clipped complement require separate arguments.
