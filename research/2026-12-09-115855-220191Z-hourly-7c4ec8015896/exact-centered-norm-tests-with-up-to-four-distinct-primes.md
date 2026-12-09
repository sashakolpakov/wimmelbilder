# Exact centered-norm tests with up to four distinct primes

Supply an odd integer \(n>1\) and the exact value \(r=\omega(n)\le4\). The prime factors need not be supplied, and their exponents are unrestricted. Put \(M=n^2,\ e_m(t)=\exp(2\pi it/m)\) and
\[
 \Pr(U=v)=\frac{1}{M2^r}\left|\sum_{z^2=1\bmod M} e_M(vz)\right|^2.
\]
Fix any supplied low digit \(u=[U]_n\), with \([v]_n\) the least nonnegative residue, and write \(U=u+nj\), \(0\le j<n\). A binary decision tree of fixed depth \(d\) tests \([a j+b]_n\in I\) at each node. The stride \(a\), offset \(b\) and cyclic interval \(I\) may be arbitrary polynomial-time functions of \(u\) and the preceding bits. **The full path has an exact sampler in expected polynomial bit work at each fixed \(u\).** This includes the high digit of \([U^2]_M\), given by \([\lfloor u^2/n\rfloor+2uj]_n\), and any of its prescribed strided interval tests.

The [centered dual-norm identity](centered-dual-norms-and-projections-of-conic-fourier-intensity.md) identifies the scalar \(U^2\). The [two-prime sampler](arbitrary-low-dependent-strides-for-exact-centered-norm-tests.md) uses a different correction that exposes both primes on a hit. Here a positive bound on the Fourier coefficients of each output event lets us search only the frequencies needed for the current precision. This construction arose in joint discussion with ROOT.

## A coefficient at a supplied frequency

In the expansion of the squared sign sum, a frequency address \(Z\bmod M\) has one label from \(0,2,-2\) on each whole \(p^{2e}\parallel M\). The \(3^r\) addresses reduce distinctly modulo \(n\), since \(p\) is odd. If \(a_Z\) labels are nonzero, the coefficient is \(2^{-a_Z}\): at zero there are two equal-sign pairs and at either nonzero difference there is one. Thus \(u\) is uniform, and the density of \(j\) relative to uniform, conditional on \(u\), is
\[
                        w_u(j)=\sum_Z 2^{-a_Z} e_M(uZ)e_n(jZ).              \tag{1}
\]
For a supplied \(k\bmod n\), there is an address \(Z\equiv k\bmod n\) exactly when \(k(k-2)(k+2)=0\bmod n\). Indeed an odd prime divides at most one of the three factors. On a hit the three gcds \(g_0=(n,k),\ g_+=(n,k-2),\ g_-=(n,k+2)\) are pairwise coprime and multiply to \(n\). The lift \(Z\) is determined by labels \(0,+2,-2\) modulo \(g_0^2,g_+^2,g_-^2\), respectively. These gcds and the CRT lift require only modular arithmetic.

It remains to compute \(a_Z=\omega(E)\), where \(E=n/g_0\). The integers \(E\) and \(g_0\) are coprime and their prime counts sum to the supplied \(r\). One and prime powers have counts zero and one; exact integer roots and primality testing recognize both cases in polynomial bit time. If either part has one of these two counts the other follows by subtraction. Otherwise both parts have at least two distinct primes, forcing \(r=4\) and two in each. This gives every requested coefficient of (1), including the zero frequency, without finding a complete factorization.

## Which frequencies a path requires

Fix an output leaf and \(u\). Its indicator \(H(j)\) is a product of at most \(d\) interval indicators \(\mathbf1_{J_i}([a_i j+b_i]_n)\), using complementary intervals for negative decisions. Put
\[
 C_H(k)=n^{-1}\sum_{j=0}^{n-1}H(j)e_n(kj).
\]
The true leaf mass is the sum of \(2^{-a_Z}e_M(uZ) C_H([Z]_n)\) over the addresses. For a nonzero residue \(l\) set \(v(l)=2^{-\lfloor\log_2\|l\|_n\rfloor}\), where \(\|l\|_n\) is the least absolute residue, and set \(v(0)=1\). A single interval's normalized Fourier coefficient has modulus at most \(v(l)\): geometric summation gives \(1/(2\|l\|_n)\) for \(l\ne0\). Summing \(v\) over dyadic shells gives \(\sum_l v(l)\le 1+2L\), where \(L=\lceil\log_2(2n)\rceil\).

For a canonical residue interval \(I\subseteq[0,n)\), define
\[
        W(I)=\sum_{[-\sum_i a_i l_i]_n\in I}\prod_i v(l_i).
\]
Fourier expansion of the factors of \(H\) gives \(|C_H(k)|\le W(\{k\})\); shifts affect only phases. The total mass \(W([0,n))\le (1+2L)^d=:A\). Compute \(W(I)\) exactly by dividing the signed representatives of each \(l_i\) into the singleton zero and the positive and negative halves of its dyadic shells. There are \(O_d((1+L)^d)\) boxes; on each, the product weight is a constant dyadic rational. Count integer points in the box subject to \(-\sum_i a_i l_i-nt\in I\) with an integer quotient \(t\). Its range is bounded, and each eligible tuple has exactly one quotient. This is a bounded rational polytope in fixed dimension, and the summed dyadic rational has polynomial bit length. [Barvinok and Pommersheim, Algorithm 5.2](https://library.slmath.org/books/Book38/files/barvinok.pdf#page=22)

To list all \(k\) with \(W(\{k\})>\varepsilon\), recursively bisect \([0,n)\) into canonical integer intervals and discard any with mass at most \(\varepsilon\). Disjoint intervals at one depth have total mass at most \(A\). Thus the whole search uses \(O((1+A/\varepsilon)L)\) interval evaluations. Among listed sites keep only the addresses passing the cubic support test. **All omitted terms of the true leaf mass together have modulus at most \(3^r\varepsilon\).** The bound uses the number of actual addresses, even if the Fourier expansion of \(H\) itself is dense.

On each kept address evaluate \(C_H(k)\) to any specified absolute precision using one integer quotient for each interval test on \(j\). Split wrapped intervals into disjoint ordinary pieces. Add the least residue of \(kj\bmod n\) and its quotient as another affine coordinate. The normalized residue lies in \([0,1]\); a Taylor polynomial for its exponential gives error \(2^{-b}\) after summation at degree \(O(L+b+1)\). Fixed-dimensional polynomially weighted lattice counting gives the needed polynomial moments. All polynomial evaluations here have bit cost polynomial in \(L,b\) and the written parameter sizes for fixed \(d\). [Affine-orbit summation with interval constraints and a binary character](affine-orbit-traces-of-products-of-rational-phases.md)

## Exact selection and the expected cost

Order the at most \(2^d\) leaves and draw one uniform binary fraction \(V\). At precision level \(b\ge1\) use \(\varepsilon=2^{-b}/(16\cdot 2^d3^r)\) in each leaf search. Evaluate each retained term with certified absolute error at most \(\varepsilon\), including its phase. Taking real parts, the omission and numerical errors combined are at most \(2\cdot3^r\varepsilon\) per leaf, so all cumulative probabilities have certified error at most \(2^{-b}/8\). Read \(b+3\) digits of \(V\). Return the selected leaf whenever these intervals separate \(V\) from the cumulative boundaries; otherwise increase \(b\). Ambiguity at level \(b\) requires \(V\) within \(O(2^{-b})\) of one of the fixed true boundaries, with probability \(O(2^d2^{-b})\) even when boundaries coincide.

Through level \(L\) each refinement costs \(O_d(2^b\operatorname{poly}(L))\), also charging polynomial dependence on the written tree parameters. Reaching each level after the first has probability \(O_d(2^{-b})\); summing over these \(L\) levels gives polynomial expected work. If ambiguity persists, scan all \(n\) residues once for the cubic support test and cache the at most \(3^r\) addresses and their coefficients in phase notation. Entry probability is \(O_d(1/n)\), paying this scan. From then on compute only the cached terms with increasing precision. Their polynomial cost per level is paid by the same geometric ambiguity bound. The comparisons use the original \(V\) throughout and terminate almost surely, giving the exact conditional law. An independent uniform \(u\bmod n\) yields the unconditioned joint transcript.

## What a higher prime count would require

For supplied \(r\ge5\), the same coefficient calculation can encounter two parts \(E,g_0\) each containing at least two distinct primes. At \(r=5\), testing each part for being a prime power alone leaves the assignments \(2+3\) and \(3+2\) unresolved. The missing multiplicity is itself observable. Given a unitary divisor \(E\mid n\), meaning \((E,n/E)=1\), choose \(k=2\bmod E,\ k=0\bmod n/E\) by CRT. Equation (1) gives
\[
                         \left|\mathbb E[e_n(kj)\mid u=1]\right|
                         =2^{-\omega(E)} .
\]
To estimate it with hard tests, draw independent \(s\bmod n\) uniformly, let \(h=\lfloor n/2\rfloor\), and query \([kj-s]_n\in[0,h)\). Multiply its indicator by \(e_n(s)/\beta\), where \(\beta=n^{-1}\sum_{t=0}^{h-1}e_n(-t)\). Averaging \(s\) first gives \(e_n(kj)\); \(|\beta|\ge\sqrt3/(2\pi)\) by geometric summation for odd \(n\ge3\). At \(u=1\) the high digit of the centered norm is \(2j\bmod n\), so the test can also be written with stride \(k/2\) on that digit. The bounded observation distinguishes the possible values \(2^{-a}\), \(0\le a\le r\), with constant success probability in \(O(4^r)\) independent calls. This identifies the arithmetic quantity needed by the coefficient method beyond four primes. It does not assume an evaluator for that quantity on arbitrary inputs.
