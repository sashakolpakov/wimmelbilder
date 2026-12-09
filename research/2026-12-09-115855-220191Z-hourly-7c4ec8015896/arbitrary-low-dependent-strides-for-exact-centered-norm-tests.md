# Exact centered-norm tests at an arbitrary supplied low digit

Let \(n=p_1p_2\) with distinct odd primes, \(M=n^2\), and \(e_m(t)=\exp(2\pi it/m)\). Give \(U\bmod M\) the law \(\Pr(U=v)=|\sum_{z^2=1\bmod M}e_M(vz)|^2/(4M)\). Fix **any** supplied low digit \(u=[U]_n\), using \([\,\cdot\,]_m\) for least nonnegative residues, and write \(U=u+nj\) with \(0\le j<n\). At each node of a fixed-depth binary tree, test \([a j+b]_n\in I\) for a cyclic interval \(I\). All three parameters may be arbitrary polynomial-time functions of \(u\) and the preceding bits. There is an exact sampler of the entire path, conditional on this \(u\), in expected polynomial bit work for fixed depth. The factors are not inputs.

This includes tests on the high digit \(y=\lfloor[U^2]_M/n\rfloor\), since \(y=[\lfloor u^2/n\rfloor+2uj]_n\). The high digit of \([sU^2+c]_M\) is \([sy+\lfloor(s[u^2]_n+c)/n\rfloor]_n\). These identities allow arbitrary carries, nonunit strides and \(u=0\). Drawing \(u\) uniformly gives the unconditioned joint law. The public baseline below, suggested by ROOT, strengthens the polynomial-stride extension of the [joint interval sampler](joint-hard-strided-interval-bits-of-the-centered-conic-norm.md). The [centered norm identity](centered-dual-norms-and-projections-of-conic-fourier-intensity.md) identifies the scalar \(U^2\).

## Removing the two public frequencies

The true conditional density relative to uniform \(j\) is
\[
 w(j)=\sum_{Z}2^{-b_Z}e_M(uZ)e_n(jZ).
\]
Each address \(Z\bmod M\) chooses \(0,\pm2\) at each of \(p_1^2,p_2^2\), and \(b_Z\) counts its nonzero entries. This follows by expanding the squared sign sum at the two CRT components. The nine addresses reduce distinctly modulo \(n\), so only the constant term survives high-digit averaging. Equivalently the density is a product of two factors of the form \(1+\cos(2\pi v/P)\) at \(P=p_1^2,p_2^2\). Since \(P\) is odd, \(1-\cos(\pi/P)\ge 2/P^2\), giving \(4/n^4\le w\le4\) at every site.

Keep the addresses \(0,+2,-2\) in a public proposal density
\[
                w_0(j)=1+\tfrac12\cos(4\pi(u+nj)/M).
\]
Its mean is one and \(1/2\le w_0\le3/2\), so uniform proposals and the coin \(2w_0(j)/3\) sample it exactly. Run the tree on this baseline draw. For the proposed path, let \(q,q',t\) denote its probabilities under the uniform, baseline and true laws respectively. Then \(q\ge1/n,\ q/2\le q'\le3q/2\), and \(8/(3n^4)\le t/q'\le8\).

Fix the realized path with strides \(a_1,\ldots,a_s\), \(s\le d\). Its event is a product of interval or complementary-interval indicators. Use the dyadic envelope \(v(0)=1,\ v(k)=2^{-\lfloor\log_2\|k\|_n\rfloor}\) for \(k\ne0\), which bounds the absolute normalized Fourier coefficient of each such indicator. Here \(\|k\|_n\) is the least absolute residue. Draw independent \(k_i\) with probabilities proportional to \(v\); put \(A=(\sum_k v(k))^s\le(1+2L)^d\), \(L=\lceil\log_2(2n)\rceil\). For \(k=\sum_i a_i k_i\bmod n\) declare a hit precisely when
\[
                  k(k-2)(k+2)=0\bmod n,\qquad
                  k\notin\{0,2,-2\}\bmod n .                             \tag{1}
\]
Every hit exhibits the two primes by taking gcds with \(n\) of \(k,k-2,k+2\): at each prime exactly one of these residues vanishes, and the chosen one differs across primes. If \(P_H\) is the probability of (1), then \(|t-q'|\le A P_H\). Indeed the three public coefficients cancel in the difference of the two cell masses. Only the six other frequencies can contribute, each with modulus at most one. Expanding the product of indicators and bounding each tuple by its product envelope gives the stated bound, including relations among strides.

## An exact acceptance rule conditional on each low digit

Compute the rational uniform mass \(q\) by fixed-dimensional lattice counting on the cell. Set \(m=\lceil64 A L/q\rceil\) and run at most \(m\) tests, stopping at the first hit. Put \(\theta=1-(1-P_H)^m\). On a miss accept the proposal with probability \(1/16\). On a hit, use the factors exhibited in (1) and accept with probability
\[
                         \frac{1+(t/q'-1)/\theta}{16}.                    \tag{2}
\]
For \(x=A P_H/q'\) we have \(mP_H\ge32Lx\). If \(0<x\le1/2\) then \(\theta\ge1-e^{-2x}\ge x\ge|t/q'-1|\). If \(x>1/2\) then \(1-\theta\le e^{-16L}<8/(3n^4)\le t/q'\), and \(\theta\ge1/2,\ t/q'\le8\) bound (2) above by \(15/16\). If \(P_H=0\) then \(t=q'\) and only the miss rule is used. The acceptance probability for this proposal is \(t/(16q')\). Independent attempts at the fixed \(u\) therefore succeed with probability \(1/16\) and have the correct accepted output law.

The expected test count per attempt is at most \(\sum q'm\le2^d(96(1+2L)^dL+2)\). This holds for every \(u\), even when the strides depend on it. On a hit, compute \(P_H\) exactly by the dyadic-box counts for the six frequencies, \(q'\) from the three public character sums on the cell, and \(t\) from all nine sums. A cell with wrap constraints is cut out by one integer quotient per test. A further quotient and a Taylor polynomial for a single binary character give those sums to \(b\) absolute bits in polynomial bit time. Full details of these fixed-dimensional counts and the dyadic proposal are in the [joint interval sampler](joint-hard-strided-interval-bits-of-the-centered-conic-norm.md). The guards \(q'\ge1/(2n)\), \(P_H\ge[n(1+2L)]^{-d}\) on a hit, and \(m=O_d(n L^{d+1})\) allow (2) to be computed to absolute error \(2^{-b}\) with \(b+O_d(L+\log(2+L))\) working bits. Comparing certified intervals to a fresh uniform binary fraction gives an exact coin with a geometric precision tail. Thus all correction branches fit the stated expected work and no trial-division fallback is needed.
