# Sampling a shifted lattice Gaussian subject to an affine unit condition

Fix the rank \(d\). Let \(Q\) be a positive definite rational quadratic form up to a common positive scalar whose square is rational, \(a\in\mathbb Q^d\), and \(f(x)=f_0+\sum_{i=1}^d f_i x_i\) an integer affine form. Put \(E(x)=Q[x-a]\). For \(n\) the product of two distinct odd primes, the distribution on \(\mathbb Z^d\) proportional to
\[
                        e^{-\pi E(x)}\,{\bf1}_{\gcd(f(x),n)=1}          \tag{1}
\]
has an exact polynomial-expected-bit sampler whenever its support is nonempty. The algorithm needs no factors of \(n\), lower bound on the Gaussian width or lower bound on the unnormalized mass. It first computes nearest feasible sites under the same unit condition. All empty supports are recognized. The argument also supplies a relative approximation with polynomial cost in the numerical inverse relative error. The two-prime proof is elementary apart from ordinary lattice reduction and centered Gaussian sampling.

## Closest feasible sites

An affine form on all of \(\mathbb Z^d\) assumes a unit value modulo \(n\) exactly when \(\gcd(n,f_0,f_1,\ldots,f_d)=1\). Necessity follows by divisibility. For sufficiency, consider any translate of \(\{0,1,2\}^d\). For each input prime, a form constant modulo that prime either never vanishes or violates the gcd hypothesis. For a nonconstant form choose a coordinate with unit coefficient. With all other coordinates fixed, at most one of its three sites vanishes because the prime is at least three. The two excluded sets together have size at most two thirds of the cube. A deterministic gcd scan therefore finds a feasible site in it. In rank zero the gcd test itself decides feasibility.

Here is a fixed-rank closest-vector algorithm with that constraint. Use an LLL-reduced basis \(b_1,\ldots,b_d\) in the rational Gram, transforming the affine form along with the coordinates. Write \(\lambda_i\) for the Gram–Schmidt lengths, including the common scale. Size reduction and the Lovász inequalities give \(\|b_i\|_Q\le C_d\lambda_d\) for every \(i\). Nearest-plane rounding first supplies an integer site at distance at most \(C'_d\lambda_d\) from the requested center. Scan its translate of the three-site cube in basis coefficients. On a feasible instance this gives a unit site at distance at most \(C''_d\lambda_d\). Every optimum lies within that radius. Projecting onto the last orthogonal coordinate leaves only \(O_d(1)\) possibilities for the last integer coefficient. Fix each one, apply the gcd test to the induced affine form on the prefix, and recurse on its feasible cases. The squared contribution perpendicular to the prefix is constant at that coefficient. Comparing the returned squared distances yields the minimum. One can use the actual squared distance of the feasible rounded site as the search cutoff. Norm comparisons use rational squared lengths after canceling the common scale. The recursion has bounded size for fixed \(d\), and all projected centers, forms and bases have polynomial bit length.

## Exact rejection after a four-class subdivision of each coordinate

For each residue vector \(r\bmod 4\), find a minimizing feasible site \(m_r\) in that coset by substituting \(x=r+4y\) in the preceding algorithm. All such cosets are feasible when (1) is nonempty since 4 is invertible modulo \(n\). Let \(\rho^2=\min_r E(m_r)\) and choose a global minimizer \(m_*\). Draw \(r\) uniformly from the \(4^d\) residue vectors and independently draw \(z\in\mathbb Z^d\) from the centered Gaussian with mass \(e^{-\pi Q[z]}/\Theta(Q)\), where \(\Theta(Q)=\sum_z e^{-\pi Q[z]}\). Propose \(x=m_r+4z\). Reject nonunits and otherwise accept with probability
\[
                     \exp\{-\pi(E(x)-\rho^2-Q[z])\}.                    \tag{2}
\]

To verify the envelope, along \(m_r+jz\) either the form is a nonzero constant modulo an input prime or at most one of \(j=1,2,3\) vanishes there. Hence some intermediate site is feasible. At its relative position \(s=j/4\) the squared norm identity gives
\[
 \rho^2\le E((1-s)m_r+sx)
       =(1-s)E(m_r)+sE(x)-s(1-s)Q[x-m_r]
       \le E(x)-3Q[z].
\]
Here \(x\) is feasible, \(m_r\) minimizes within its coset, and \(s(1-s)\ge3/16\). Thus (2) is a valid coin. Residues are disjoint and each \(x\) determines its unique proposed \(z\). The accepted weights are proportional to (1).

For a uniform acceptance bound, take each \(z\) and choose a sign \(\epsilon\) with \(\langle m_*-a,\epsilon z\rangle_Q\le0\). Some \(j\in\{1,2,3\}\) gives a unit at \(m_*+\epsilon jz\) by the same three-site test. Its energy exceeds \(\rho^2\) by at most \(9Q[z]\). Each image has at most six preimages, one per sign and \(j\). It follows that
\[
       \sum_{x\ {\rm feasible}} e^{-\pi(E(x)-\rho^2)}
           \ge \tfrac16\Theta(9Q)
           \ge \frac{\Theta(Q)}{6\cdot3^d}.
\]
The last inequality is Poisson summation on \(\mathbb Z^d\), since the dual mass at \(Q^{-1}/9\) dominates that at \(Q^{-1}\). Dividing by \(4^d\Theta(Q)\) gives an acceptance probability at least \(1/(6\cdot12^d)\).

The centered sampler works in expected polynomial bit time at fixed rank. For (2) compute the exact rational energy difference before multiplying by the common scalar, and compare a certified exponential to lazy uniform bits. The centered proposal has polynomial moments of its output bit lengths. Conditional on each proposal, the extra comparison bits have geometric tails. Very negative exponents need only an absolute upper bound at the current precision. These steps and the lower acceptance bound give the claimed expected work. [Fixed-rank centered Gaussian algorithms](gaussian-determinant-frequencies-and-the-semiprime-projection.md)

The raw mass equals \(e^{-\pi\rho^2}4^d\Theta(Q)\) times the acceptance probability. Independent trials estimate the last factor to relative error \(\varepsilon\) with failure probability at most \(\delta\) in \(O_d(\varepsilon^{-2}\log(2/\delta))\) trials. Centered theta evaluation to sufficient relative accuracy costs polynomial work since \(\Theta(Q)\ge1\). A logarithm or scientific exponent represents the possibly very small prefactor using polynomially many bits for the requested relative accuracy. Fine deterministic scalar evaluation can carry additional arithmetic. For \(d=1,a=0,f(x)=x\), take \(Q[x]=x^2/W^2\) with \(W=n\lceil\sqrt{\lceil\log_2(2n)\rceil}\rceil\). Poisson on each residue class gives unit mass divided by \(W\) equal to \(\varphi(n)/n+O(\exp(-\pi W^2/n^2))\). An additive \(1/(8n)\) reading of this normalized scalar recovers \(\varphi(n)\) by rounding for sufficiently large \(n\), and hence both primes from \(p+q=n+1-\varphi(n)\).

## The physical three-coordinate projection at any width

Use the notation of the three-coordinate projection, with \(J=K/h\) and \(n\mid J\). At all prefixes its projected physical triple has integer coordinates \((z,b')\in\mathbb Z^3\times\mathbb Z\), public physical Gaussian evaluated at \(Cz+k(n/K)b'\), and the sole unit condition \(\gcd(\Delta(z),n)=1\). The root multiplicity is exactly two. This is (1) in rank four after a rational invertible change of variables. Apply the sampler and return \(z,d=(n/K)b',j_0=-b'\bmod h\). For a fixed prefix \(j_0\), replace \(d\) by \(-nj_0/K+(n/J)b'\) in the affine change and return that coset. This proves exact unconditional sampling of the indicated physical projection in polynomial expected time even when the width is arbitrarily small and the completed-square center varies with \(z\). The physical Gram has the single common scale described above. The conclusion concerns the quadratic physical weight. A separately prescribed non-Gaussian prior keeps its own sampling and normalization costs. [The projection and its root multiplicities](three-coordinate-projections-of-complementary-determinant-pairs.md)

## Other moduli and a Jacobsthal bound

For general \(n\ge2\), let \(G\ge1\) be a valid upper bound such that any interval of \(G\) consecutive integers contains a site avoiding one prescribed residue per prime in any subset of the primes dividing \(n\). The Chinese remainder theorem converts such a collection into a translated coprimality test. Iwaniec's corollary for arbitrary sets of \(u\) primes gives a fixed valid choice \(G=O((1+u\log(2u))^2)\), or a public upper bound of this order with \(u=\lceil\log_2(2n)\rceil\). This bound will be used only to analyze an algorithm which can select its own subdivision parameter. [Iwaniec, *On the problem of Jacobsthal*, p. 226](https://www.degruyterbrill.com/document/doi/10.1515/dema-1978-0121/pdf#page=2)

The algorithm with a supplied valid \(G\) has cost \(G^{O_d(1)}\operatorname{poly}(\text{bit length})\). At any integral starting point, adjust its basis coefficients successively. After adjusting through coordinate \(i\), require the current value of \(f\) to be coprime to \(g_i=\gcd(n,f_{i+1},\ldots,f_d)\), taking \(g_d=n\). Initially this holds for \(g_0\) by the feasibility gcd test. When changing coordinate \(i\), at every prime dividing \(g_i\) where \(f_i\) vanishes, the current value is already a unit since \(\gcd(g_i,f_i)=g_{i-1}\). Each remaining prime forbids one offset modulo itself. Among \(G\) consecutive offsets one therefore works, found by testing gcd with \(g_i\). This makes the rounded candidate feasible within \(O_d(G\lambda_d)\) and the closest-vector recursion costs \(O_d(1+G)\) branches at each level.

Take \(D=4G\), use the \(D^d\) coefficient cosets, and reject a proposed infeasible coset. Compute each feasible \(m_r\) as before, now with \(x=r+Dy\). Along \(m_r+jz\) some \(G\le j<2G\) is feasible, since primes at which the step vanishes already see a unit at \(m_r\) and every other prime forbids one residue. For a feasible \(x=m_r+Dz\) interpolation gives \(E(x)-\rho^2\ge(3/16)D^2Q[z]\ge Q[z]\). Thus (2) still applies. In the lower bound use a downhill sign and some \(1\le j\le G\), giving at most \(2G\) preimages and excess at most \(G^2 Q[z]\). Poisson gives \(\Theta(G^2Q)\ge G^{-d}\Theta(Q)\). The resulting acceptance probability is at least \(1/(2G^{d+1}D^d)\), proving the cost formula. There is also an implementation that uses only \(n\), with no numerical gap constant as input. In the closest-vector algorithm try successive offsets until the required gcd is one and use the measured feasible radius in the recursion. The gap bound controls the running time. Compute \(\rho^2\) once, then try \(D=2,4,8,\ldots\). For each feasible coset certify
\[
         \min_{x=r\bmod D,\ \gcd(f(x),n)=1}
              \bigl(E(x)-\rho^2-Q[(x-m_r)/D]\bigr)\ \ge 0.
\]
After completing the square this is one more unit-constrained closest-vector computation with positive Gram \((1-D^{-2})Q\) and a rational center, plus a constant in the same common scale. Stop at the first \(D\) for which all cosets pass. For any power of two \(D\ge4G\) one can take an intermediate \(j\) in \([D/4,D/4+G-1]\), giving the preceding interpolation certificate. Thus the successful \(D\) is at most \(8G\), all tests together take \(G^{O_d(1)}\) times polynomial bit work, and the downhill acceptance estimate still applies. This gives a uniform polynomial-expected-bit sampler by Iwaniec's bound, without determining any prime divisor.
