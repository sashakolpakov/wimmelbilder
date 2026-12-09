# Isolating one hidden divisor in the ordered Fourier bit test

Let \(N\) be an odd composite with at least two distinct prime divisors. There is a polynomial-cost randomized procedure for fixing a table of public units and issuing signed spatial records. With probability at least \(9/(32n)\), where \(n=\lceil\log_2(N+1)\rceil\), its signed signal is exactly the primitive quadratic character of **one proper squarefree divisor** \(s\mid N\), repeated on the \(N\)-grid. Its normalized Fourier power then gives precisely the angles \(j/s\) with \(j\) uniform among the units modulo \(s\). This also holds when primes occur to higher powers in \(N\). The procedure does not identify a successful table, disclose \(s\), or return a Fourier angle.

The earlier unit and unrestricted square constructions give divisor mixtures on general inputs. The earlier triangular-count argument already used independent unit multipliers and their signs to distinguish candidate denominators. Here a full-rank table selects a single character, and a different rule on nonunit residues makes its period exact across the whole ring. The ordered-bit calculation and its frequency search are inherited from the semiprime case. [Unit square source](all-input-unit-square-fourier-reduction-2026-12-05.md) · [Unrestricted square source](unrestricted-square-fourier-power-all-inputs-2026-12-05.md) · [Earlier separation by sign patterns](all-input-count-comparison-on-small-grids.md#using-a-few-dilations-to-distinguish-large-denominators) · [Ordered-bit decoder](weak-prediction-of-the-next-ordered-fourier-bit.md)

## Public experiment

Choose \(t\) uniformly from \(1,\ldots,n\). Draw independent uniform units \(u_1,\ldots,u_t\) modulo \(N\) by rejection. This has polynomial expected bit cost since \(N/\varphi(N)\le1+\omega(N)\), as follows by ordering the distinct primes \(\ell_i\ge i+1\) and multiplying \(\ell_i/(\ell_i-1)\le(i+1)/i\). For \(t\ge2\), form the public vector \(j_N\in\mathbb F_2^t\) whose \(i\)th coordinate is the sign bit of the Jacobi symbol \((u_i/N)\), with bit one for a negative sign. Choose any nonzero vector \(e\ne j_N\), for example the first of the first two coordinate vectors that differs from \(j_N\). For \(t=1\) take \(e=(1)\). Fix the table and \(e\) for the entire inference attempt.

For each record draw a fresh uniform residue \(R\bmod N\) and an independent uniform bit vector \(b\in\mathbb F_2^t\).

1. Compute \(g=\gcd(R,N)\), \(B=\gcd(N,g^n)\), and \(A=N/B\). Modular powering suffices in the second gcd. Each prime power in \(N\) belongs entirely to \(A\) or entirely to \(B\), with \(B\) containing precisely those whose prime divides \(R\).
2. Use the Chinese remainder theorem to form \(v\bmod N\) with \(v=R^2\bmod A\) and \(v=R\bmod B\). A congruence modulo one is vacuous.
3. Return the location \(X=v\prod_{i=1}^t u_i^{b_i}\bmod N\) and the sign \(\sigma=(-1)^{e\cdot b}\).

All steps use public data and polynomial expected bit work. This describes the record law on every draw, including \(R=0\). An implementation can return a verified proper gcd as a factor when encountered. Continuing through such exits on the same random tapes defines the full reference experiment used in the proof.

## Why the signed records have a single conductor

Write \(r=\omega(N)\). For the proof only, index rows by \(\ell\mid N\), and form the \(r\times t\) matrix \(M\) of the local Legendre sign bits of the \(u_i\). Its columns are independent uniform vectors by the Chinese remainder theorem and the two equal Legendre classes at each odd prime. Conditional on \(t=r\), the probability \(M\) is invertible is \(\prod_{i=1}^r(1-2^{-i})\ge9/32\). Indeed the first two factors give \(3/8\), and the remaining product is at least \(1-\sum_{i\ge3}2^{-i}=3/4\).

On this event let \(c=M^{-T}e\) and \(s=\prod_{\ell:\,c_\ell=1}\ell\). It is nonempty. For squarefree \(N\), \(j_N=M^T\mathbf1\), so the choice \(e\ne j_N\) excludes \(s=N\). For nonsquarefree \(N\), the radical of \(N\) is already smaller than \(N\). Thus every invertible table at \(t=r\) selects a proper divisor, irrespective of the way the public choice between the two coordinate vectors broke ties.

Condition on the set \(Z\) of primes dividing both \(R\) and \(N\). At the local prime powers, the entries of \(R\) remain independent. The entries outside \(Z\) are uniform units. Squaring them gives independent uniform square units, since squaring is a homomorphism and the square units of an odd prime power are exactly the units with positive Legendre sign. At primes in \(Z\), the entries are uniform multiples of the prime. Multiplication by any unit preserves each such distribution. Hence, for fixed \(b\), the entries of \(X\) outside \(Z\) are uniform in the sign classes specified there by \(Mb\), while the entries inside \(Z\) reveal no information about \(b\).

Now \(Mb\) is uniform, so \(X\) is uniform on the same stratum as \(R\), and therefore uniform on all of \(\mathbb Z/N\) after averaging. Conditional on its full value \(X=x\), the sign coordinates of \(Mb\) indexed by \(Z\) remain independent fair bits. As \(e\cdot b=c\cdot Mb\), this proves
\[
       \mathbb E[\sigma\mid X=x]=\chi_s(x),\qquad
       \chi_s(x)=\prod_{\ell\mid s}\left(\frac{x}{\ell}\right)
\]
for every \(x\). In particular the conditional mean vanishes when a prime of \(s\) divides \(x\). Locations divisible by other primes have the correct nonzero mean. Keeping \(R\) unsquared on \(B\) is what gives this statement for higher prime powers.

Consequently the signed signal \(N\mathbb E[\sigma\,1_{X=x}]\) is the \(s\)-periodic \(\chi_s\). Its normalized discrete Fourier transform on the \(N\)-grid vanishes unless \(k=(N/s)j\). On that layer the coefficient is the normalized Gauss sum of \(\chi_s\) at \(j\). It vanishes if \((j,s)>1\) and has magnitude \(s^{-1/2}\) otherwise. This follows by CRT from the prime Legendre sums, which have zero DC and unnormalized magnitude \(\sqrt{\ell}\) at every nonzero frequency. The total squared mass is \(\varphi(s)/s\). A power-weighted angle is exactly uniform on the primitive \(j/s\), independent of the multiplicities in \(N\). The record is sampled at a fresh random \(X\). The construction does not evaluate \(\chi_s\) at a chosen location.

## What a weak labeled reading would now prove

Assume a single classical procedure works on the above public descriptions for every residual odd composite and every invertible table at \(t=r\). It accepts the width \(W\) and a *requested* address \(Y\), and can use fresh signed spatial records. On the unique dyadic width \(s<W<2s\), put
\[
  Y_j=\lfloor Wj/s\rfloor,\qquad b_j=\lfloor2Wj/s\rfloor-2Y_j .
\]
Require that the procedure give an independent fresh bounded score in \([-1,1]\) on each call, with mean function \(h(Y)\) satisfying
\[
 \mathbb E_{j\in(\mathbb Z/s)^\times}h(Y_j)(-1)^{b_j}\ \ge 2\gamma,
 \qquad 0<\gamma\le\tfrac12 .
\]
Only its mean cost \(C\) under these primitive numerators at the good width and table needs to be bounded. Queries must be possible at any requested address, including pairs of correlated addresses. Bounds on \(1/\gamma\) and \(C\) are inputs to the budget schedule. A promise confined to semiprime inputs or an advantage averaged over unspecified bad and good tables does not give this premise.

First test divisors through \(D=\lceil8n/\gamma\rceil\), stopping at a proper divisor. Primes and prime powers can be handled before this test. In the remaining case the total variation distance between the primitive numerator and a uniform integer in \(1,\ldots,s-1\) is
\[
       1-\varphi(s)/(s-1)\ \le\sum_{\ell\mid s}1/\ell\le n/D .
\]
Cap each call after \(\lceil8(1+C)/\gamma\rceil\) operations, assigning score zero on timeout. On the primitive law the lost correlation is at most \(\gamma/8\); transfer **the capped score** to the all-numerator law, losing at most \(2n/D\le\gamma/4\). Thus the all-numerator signed correlation is still at least \(\gamma\). This calculation never transfers an unbounded mean cost by total variation.

For every odd \(s\), multiplication by \(-s\) permutes the dyadic grid. For uniform \(1\le j<s\), the occupied addresses are exactly those with \(1\le[-sY]_W<s\), and their two bit signs are the adjacent equal-length intervals in that residual coordinate. This is the semiprime ordered-bit proof verbatim with \(s\) in place of its named prime. The public heavy-frequency search lists a \(-ks\bmod W\) with \(0<|k|=O(\gamma^{-2})\) and solves the resulting congruence for candidate \(s\)'s. Their gcds with \(N\) are verified. The good width is reached by sweeping the dyadic widths up to the next power of two above \(N\); schedules on all tables and widths are capped. Fresh tables cost only an \(O(n)\) expected retry factor, since \(t=r\) and invertibility together have probability at least \(9/(32n)\) and the good-width decoder succeeds with constant probability there.

If \(1/\gamma\) and \(C\) are at most \(\exp(O(Q_N))\) with \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), the conditional expected cost of a verified split is \(\exp(O(Q_N))\). Verify primes, remove powers of two, compress perfect powers and recursively split composite children. There are \(O(\log N)\) nodes, so the same conditional bound gives complete factorization for every positive input. The missing mathematical result is the weak reading on an individually requested address with this advantage and cost. The single-period signed source and its setup probability are unconditional.
