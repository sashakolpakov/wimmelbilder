# Factorization from magnitudes of square-modulus Kloosterman sums

For an odd positive integer \(n>1\), put \(M=n^2\), \(e_m(x)=\exp(2\pi i x/m)\), and
\[
 K_M(a)=\sum_{x\in(\mathbb Z/M)^\times}e_M\big(x+(a/2)^2x^{-1}\big),
 \qquad (a,n)=1 .
\]
The division by two is modular. There exist absolute constants \(\delta,\eta>0\) with the following reduction. Suppose a procedure, on a uniform unit \(a\bmod M\), returns an estimate of \(|K_M(a)|\) within **additive error \(\delta n\)** with probability at least \(1-\eta\). The probability includes the input and any independent internal randomness. Require this guarantee for every odd input on which the procedure is used. The exceptional inputs may depend on \(n\), and their answers may be arbitrary. An expected polynomial number of calls and expected polynomial overhead in \(\log n\) suffice for a verified proper split whenever \(n\) has at least two distinct primes. Recursion gives full Las Vegas factorization. A uniform expected \(L_n[1/4,O(1)]\) bound for the magnitude procedure on unit inputs would meet the same all-input factoring bound. Here \(L_n[\alpha,O(1)]=\exp(O((\log n)^\alpha(\log\log n)^{1-\alpha}))\). Query integers have \(O(\log n)\) bits. Reading and rounding supplied answers is charged. The reduction does not provide the magnitude procedure.

The key observation is that a positive part of a logarithm retains a Fourier coefficient of constant size for **each** prime-power component, even if the normalized sum is tiny on some inputs. The argument arose from the two possible complementary roots in one integral fiber of a Gaussian determinant pair.

## Stationary residues at a square modulus

Define \(R_M(a)=\sum_{z^2=1\ (M)}e_M(az)\). For every unit \(a\), put \(b=a/2\bmod M\). In a fixed invertible class \(x_0\bmod n\), write \(x=x_0+nj\), \(j\bmod n\). The phase numerator is
\[
 x_0+b^2x_0^{-1}+nj(1-b^2x_0^{-2})\pmod{n^2}.
\]
Summing over \(j\) gives zero unless \(x_0^2=b^2\bmod n\). Such a class has exactly one lift \(y=x_0+nt\) with \(y^2=b^2\bmod n^2\), because \(2x_0\) is a unit modulo \(n\). This is a counting identity even when the classes have not been found. In a surviving class the phase is constant and equals \(2y\bmod n^2\). Writing \(y=bz\) proves \(K_M(a)=nR_M(a)\). This computation allows repeated prime powers in \(n\).

For analysis only write \(M=\prod_{i=1}^r s_i\), where \(s_i=p_i^{2e_i}\) are its exact prime-power components. Thus \(s_i\ge9\). Each has exactly the two square roots of one. Write \(u_i=(M/s_i)^{-1}\bmod s_i\). The Chinese remainder theorem gives, now at *every* integer \(a\),
\[
 R_M(a)=\prod_i 2\cos(2\pi a u_i/s_i).
\]
No factor vanishes since \(s_i\) is odd. For a uniform \(a\bmod M\), the factors are independent. Let \(f_i=\log |2\cos(2\pi a u_i/s_i)|\) with natural logarithms, and let \(F=(\sum_i f_i)_+=\log^+ |R_M(a)|\), with \(\log^+ x=\log\max(1,x)\). The latter is 1-Lipschitz for nonnegative arguments.

## Fourier coefficients that reveal primes

Let \(c_i=\cos(4\pi a u_i/s_i)\). Then \(f_i=\tfrac12\log(2+2c_i)\). On the uniform grid \(\mathbb E c_i=0\), \(\mathbb E c_i^2=1/2\), and \(f_i-c_i/4\) is increasing in \(c_i\). The covariance of increasing functions of a real variable is nonnegative, by pairing two independent copies. Hence \(\operatorname{Cov}(f_i,c_i)\ge1/8\) and \(\operatorname{Var}f_i\ge1/32\).

Here are the moment estimates used after truncating the logarithm. For odd \(s\) the product of \(|2\cos(2\pi x/s)|\) over \(x\bmod s\) is 2. Indeed it is the absolute product of \(1+e_s(2x)\), and multiplication by two permutes the grid. Thus \(\mathbb E f_i=\log(2)/s_i\ge0\), and the sum of these means is bounded by an absolute constant since \(\sum_{j\ge2}j^{-2}<\infty\). Also \(\mathbb E|f_i|^4\le C\) uniformly. The upper tail stops at \(\log2\). For \(t\ge0\), sites with \(|2\cos(2\pi x/s)|<e^{-t}\) lie in two arcs of length \(O(e^{-t})\) on the unit circle, giving a fraction \(O(e^{-t}+1/s)\). The least possible absolute value is at least \(2\sin(\pi/(2s))\ge2/s\), so on the nonempty range \(1/s\le e^{-t}\). Integrate the tail to obtain the fourth moment.

Fix \(i\). Let \(S=\sum_{j\ne i}f_j\), \(X=S-\mathbb E S\), and \(k=r-1\). For \(k\ge1\), independence and the variance bound give \(ck\le\mathbb E X^2\le Ck\); the fourth moment expansion of independent centered terms gives \(\mathbb E X^4\le Ck^2\). Interpolation gives \(\mathbb E|X|\ge(\mathbb E X^2)^{3/2}/(\mathbb E X^4)^{1/2}\ge c'\sqrt k\). Since \(\mathbb EX_+=\mathbb E|X|/2\), Cauchy–Schwarz implies \(\Pr(X\ge0)\ge c''>0\). In particular \(\Pr(S\ge0)\ge c''\). The same probability is one if \(k=0\). Applying the fourth moment expansion to all the blocks and using their bounded total mean also gives \(\mathbb E F^4\le C_0 r^2\).

For every fixed \(S\), \((S+f_i)_+\) is increasing in \(c_i\). Both \(c_i\ge1/2\) and \(c_i\le-1/2\) have probability bounded below by an absolute constant on every odd grid \(s_i\ge9\): each condition describes an arc of length one third of the unit circle. On the high arc \(f_i\ge\tfrac12\log3\), and on the low arc \(f_i\le0\). If \(S\ge0\), the positive part on the high arc exceeds its value on the low arc by at least \(\tfrac12\log3\). The independent-copy covariance identity, restricted to those two arcs, now gives \(\operatorname{Cov}((S+f_i)_+,c_i\mid S)\ge c_1>0\) for \(S\ge0\), and nonnegative covariance for the other \(S\). Consequently, for some effective absolute \(\gamma>0\),
\[
 \operatorname{Re}\widehat F(b_i)=\mathbb E F(a)c_i\ge\gamma,
 \qquad b_i=2u_i(M/s_i)\bmod M,
 \qquad \widehat F(b)=\mathbb E_a F(a)e_M(-ba).
\]
These \(r\) frequencies are distinct. For \(r\ge2\), \(\gcd(b_i,n)=n/p_i^{e_i}\) is a proper factor. Further frequencies introduced by the positive part do not interfere with testing these addresses.

## Inaccurate data on a fixed fraction of units

Take \(L=\lceil\log_2(2M)\rceil\). Try integers \(j=2,\ldots,L\), so one trial uses \(j=r\). For a constant \(A\ge1\) cap the observed \(\log^+(\max(0,\widetilde K)/n)\) in \([0,B_j]\), \(B_j=A\sqrt j\), where \(\widetilde K\) is the supplied magnitude estimate. The cap may be rounded upwards to an integer. A nonfinite answer can be replaced by zero. Before every scalar call take a gcd of its argument with \(n\) and return any proper factor found. On multiples of \(n\) use the value zero. For the success analysis extend the experiment at all other nonunits by using the capped true value. The actual algorithm either follows this experiment or has already found a proper factor.

Let \(G(a)\) be the mean capped response at \(j=r\), including any fresh randomness in the scalar call. The fraction of lattice sites and response coins on which the cap can have an arbitrary error is at most \(\eta+1/n\), by the conditional guarantee on units and the density of multiples of \(n\). On good sites the discrepancy from the capped true value is at most \(\delta\) by the Lipschitz inequality. Hence Jensen's inequality gives
\[
 \mathbb E|G-F|^2\le 3C_0 r^2/B_r^2+3\delta^2+3B_r^2(\eta+1/n).
\]
The tail term uses \((F-B_r)_+^2\le F^4/B_r^2\). Choose \(A\) large enough, then \(\delta,\eta\) small enough, and handle bounded small \(n\) directly. These effective choices make the right side less than \(r\gamma^2/4\). By Parseval at least one of the \(b_i\) has \(|\widehat G(b_i)|\ge\gamma/2\). This argument tolerates persistent errors on a fixed fraction of all unit parameters, without assuming a per-input success probability at every parameter. It also permits the good additive error to be \(c\sqrt r\,n\) for sufficiently small absolute \(c>0\).

## Finding a frequency without scanning the modulus

For an interval \(I\) of frequency addresses in \([0,M-1]\), put \(D_I(t)=\sum_{b\in I}e_M(-bt)\). Its Fourier energy satisfies
\[
 \sum_{b\in I}|\widehat G(b)|^2
       =\mathbb E_{x,t}G(x)G(x-t)\operatorname{Re} D_I(t),
\]
with \(x,t\) uniform. Use independent response coins even when the two arguments coincide. Estimate this energy by sampling \(x\) uniformly and \(t\) from the following public distribution \(\nu\). Choose uniformly between the singleton \(0\) and the nonempty bins \(2^h\le\min(t,M-t)<2^{h+1}\), then uniformly inside the chosen bin. For any interval, \(|D_I(0)|\le M\) and \(|D_I(t)|\le M/(2\min(t,M-t))\) otherwise. Since each bin has at most \(2\cdot2^h\) sites,
\[
               |D_I(t)|/(M\nu(t))=O(L)
\]
uniformly. Multiply the two capped replies by \(\operatorname{Re}D_I(t)/(M\nu(t))\). Each sample is bounded by \(O(L B_j^2)\), and its expectation is exactly the interval energy. Both query addresses are uniform modulo \(M\) even though \(t\) is biased. Thus independent calls to an average-cost scalar procedure have precisely the required input distribution on units before the gcd exit. One may generate all independent pairs for the analysis, and stop early on a verified split in the implementation.

For each \(j\), a single bank of polynomially many independent pairs estimates all intervals in a fixed binary partition tree to additive \(\gamma^2/32\) with probability at least \(3/4\). Hoeffding's inequality and a union bound over fewer than \(2M\) fixed tree nodes need only \(O(\log M)\) in the confidence exponent. Allow a further \(\gamma^2/64\) for numerical rounding, by evaluating the geometric sum and response logarithms to polynomial precision. At nonzero \(t\), the geometric denominator has magnitude at least \(4/M\). Compute only on visited nodes, bisecting an interval if its estimate is at least \(\gamma^2/8\). All ancestors of a frequency with amplitude at least \(\gamma/2\) survive. On the good event each kept interval has energy at least \(\gamma^2/16\). At most \(16B_j^2/\gamma^2\) disjoint intervals survive per level by Parseval. Cap that count, abandoning the trial if the cap is exceeded, to bound the work even on a bad bank. At surviving singletons test gcds with \(n\). Run all candidate \(j\)'s as needed and repeat independently on a miss. The correct \(j\) alone suffices for a constant success probability per round. All polynomial factors absorb the fixed constants.

Remove powers of two, test for primality and proper perfect powers, and apply the verified splitter recursively to the remaining odd composites. Every modulus in a recursive scalar call has the form \(d^2\) for a divisor \(d\) of the original input. Its parameter and the two Kloosterman arguments likewise have polynomial bit length. This proves the stated all-input transfer. The stationary formula itself replaces the Kloosterman sum by a sum over unknown roots. Evaluating its magnitude with the stipulated average-case accuracy on an unfactored base remains the missing arithmetic operation.
