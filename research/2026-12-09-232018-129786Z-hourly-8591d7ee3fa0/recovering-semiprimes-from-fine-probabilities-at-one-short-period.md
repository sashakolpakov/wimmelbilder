# Recovering semiprimes from fine probabilities at one short period

Let \(n=pq\) for distinct unknown odd primes \(p<q\). Choose a uniform divisor of \(n\) and draw independent words from its Menon grid. The four grid sizes are \(1,p-1,q-1,(p-1)(q-1)\), and on a grid of size \(B\) each word is zero with probability \(1/B\). Write \(T_k\) for the position of the \(k\)-th zero, with the first position numbered one. Set
\[
  k\ge1,\qquad s=\lceil\sqrt n\rceil,\qquad J=ks,\qquad M=12k.
\]
At this one quota and one period, \(6k\) specified residue probabilities of \(T_k\) through \(J\), each read to \(O(k^2\log(2n)+k\log(2k))\) fractional bits, suffice to recover both primes deterministically. Either the unconditional probabilities \(\Pr(T_k\le J,\ T_k\bmod M=z)\) or the conditional probabilities \(\Pr(T_k\bmod M=z\mid T_k\le J)\) work. The algorithm uses polynomial bit work in the numerical \(k\) and \(\log n\). In particular \(k=2\) uses the single period 24. For \(s<13\), ordinary trial division has bounded cost. [Periodic timestamp observation](periodic-residues-of-a-central-menon-hitting-time.md)

## A run with the same number of lifts

Suppose \(s\ge13\). Consider the \(M-1\) consecutive integers \(z=k+1,\ldots,k+M-1\) as representatives modulo \(M\). Each is the first time at least \(k\) in its class, and all avoid the deterministic time \(k\). There are \(N(z)=1+\lfloor(J-z)/M\rfloor\ge1\) possible times through the cutoff in that class. The list has at most two runs of constant \(N(z)\). Pick \(6k\) consecutive representatives starting at \(z_0\) inside a longest run. This is possible because \(M-1=12k-1\). In particular a run crossing residue zero causes no change in the lift count formula.

For the three stochastic sizes \(B_i\), let \(\rho_i=1-1/B_i\). Write \(u_h\) for four times the chosen probability at representative \(z_0+h\), for \(0\le h<6k\). The mass at time \(v\ge k\) on grid \(i\) is \(\binom{v-1}{k-1}B_i^{-k}\rho_i^{v-k}\). Summing this over \(v=z_0+h+jM,\ 0\le j<N(z_0)\), gives
\[
 u_h=\sum_{i=1}^3 \rho_i^h\sum_{\ell=0}^{k-1} a_{i\ell}\binom h\ell,\qquad
 a_{i,k-1}=\gamma B_i^{-k}\rho_i^{z_0-k}
                      \sum_{j=0}^{N(z_0)-1}\rho_i^{jM}.
\]
Indeed \(\binom{h+v_0-1}{k-1}\), as a polynomial in \(h\), has coefficient one on \(\binom h{k-1}\). Here \(\gamma=1\) for the unconditional readings and \(\gamma=1/\Pr(T_k\le J)\) for the conditional readings. This common scale is at least one and drops out of the recurrence. The sizes \(p-1<q-1<(p-1)(q-1)\) are distinct including at \(p=3\).

## Recovering the recurrence at explicit precision

Set \(d=3k\) and \(H=(u_{h+j})_{0\le h,j<d}\). The exponential-polynomial expression extends to every \(h\ge0\) as an auxiliary sequence. Its monic recurrence polynomial is
\[
 C(x)=\prod_{i=1}^3(x-\rho_i)^k=x^d+\sum_{j=0}^{d-1}c_j x^j .
\]
Each factor corresponds to taking \(k\) finite differences after removing \(\rho_i^h\). The first \(2d\) observed terms therefore satisfy \(Hc=-(u_{h+d})_{0\le h<d}\).

For a quantitative nonsingularity bound set \(V_{h,(i,\ell)}=\binom h\ell\rho_i^{h-\ell}\), interpreted as zero for \(h<\ell\). The binomial addition identity gives \(H=V D V^{\mathsf T}\). The \(i\)-th diagonal block of \(D\) has entries \(a_{i,\ell+j}\rho_i^{\ell+j}\) when \(\ell+j<k\), zero otherwise. Its anti-diagonal is constant. The determinant of \(V\) in absolute value is \(\prod_{i<j}|\rho_j-\rho_i|^{k^2}\). This follows from the ordinary Vandermonde determinant by replacing a cluster of \(k\) columns by its successive divided differences and letting the cluster coalesce at \(\rho_i\). The resulting columns are the normalized derivatives of \(x^h\) displayed above. Thus
\[
 |\det H|=\prod_{i<j}|\rho_j-\rho_i|^{2k^2}
             \prod_i(a_{i,k-1}\rho_i^{k-1})^k
       \ \ge\ 2^{-39k^2}n^{-15k^2}.
\]
Indeed \(2\le B_i\le n\), the distinct rationals \(\rho_i\) differ by at least \(n^{-2}\), and \(a_{i,k-1}\rho_i^{k-1}\ge n^{-k}2^{-13k}\) because \(z_0<13k\), \(\rho_i\ge1/2\) and there is at least one lift.

The coefficient denominators of \(C\) divide \(\prod_i B_i^k\le Q=n^{3k}\), and \(\|c\|_\infty\le2^d\). All entries of \(H\) are at most four. Its adjugate and the determinant bound therefore give \(\|H^{-1}\|_\infty\le U=d!\,4^d2^{39k^2}n^{15k^2}\) in maximum row-sum norm. Request each probability with absolute error at most
\[
                 \varepsilon=\big[64U(1+d\,2^d)Q^2\big]^{-1}.
\]
Rounded dyadic inputs at this accuracy change the matrix by at most \(4d\varepsilon\) in that norm and each right-hand side by at most \(4\varepsilon\). Since \(4dU\varepsilon<1/2\), the perturbed matrix has inverse norm at most \(2U\). Exact rational solution of the perturbed system gives coefficient errors bounded by \(8U(1+d\,2^d)\varepsilon<1/(2Q^2)\). Continued fractions recover the unique coefficient of denominator at most \(Q\) within the certified error. The requested binary precision, the matrix dimensions and the bit sizes in rational linear algebra give the claimed work. With the exact \(C\), divide by \(\gcd(C,C')\) to obtain a cubic. Sturm bisection isolates its three rational roots to intervals narrower than \(1/(4n^2)\) in polynomial bit work, recording any root encountered at an endpoint directly. Recover each root of denominator at most \(n\) by continued fractions. The smallest is \(1-1/(p-1)\), giving \(p\) and \(q=n/p\), verified by division.

## What independent records resolve

On the three stochastic roles, replace the residue at a hit by an independent uniform residue while preserving the mixture's hit probability \(h_*\). Retain the deterministic role exactly. An explicit comparison with this experiment shows how little these residues can add to an ordinary sample at small \(k\). At each stochastic size the truncated time mass is unimodal with peak \(O(1/(B_i\sqrt k))\). This follows directly for \(k=1\) and from Fourier inversion for \(k\ge2\). In a horizontal level set, which is an integer interval, any two residue multiplicities differ by at most one. Integrating the levels, the actual mass in each residue differs from the uniformly redistributed hit mass by \(O(1/((p-1)\sqrt k))\). The smaller-prime grid hits with probability bounded below by an absolute constant. For \(k=1\) its miss probability is at most \(\exp(-s/(p-1))\), and for \(k\ge2\) the centered fourth-moment bound gives \(h_*\ge1/75\). [Peak and hit bounds](periodic-residues-of-a-central-menon-hitting-time.md#sampling-the-hit-and-bounding-a-point-mass)

Each residue of the replacement experiment therefore has mass at least \(3h_* /(4M)\). The miss probabilities agree. Summing the squared differences divided by the replacement masses bounds the one-record relative entropy by \(O(M^2/(p^2k))\). Independence and Pinsker's inequality give total variation \(O(M\sqrt{N}/(p\sqrt k))\) for \(N\) records. At \(M=12k\) this is \(O(\sqrt{Nk}/p)\). This comparison retains all information in the unmarked hit probability. The recurrence receiver uses fine numerical readings of the individual masses. Estimating all those readings directly by frequencies at the certified precision costs \(O(\varepsilon^{-2}\log(2k/\delta))\) independent records for success probability \(1-\delta\).
