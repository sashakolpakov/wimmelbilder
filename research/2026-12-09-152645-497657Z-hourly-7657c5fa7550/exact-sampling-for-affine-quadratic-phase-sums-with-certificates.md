# Exact sampling for affine quadratic phase sums with certificates

On the odd modulus \(n>1\), supply \(S\) polynomials in \(r\ge1\) variables
\[
 P_j(x)=x^\mathsf T M_jx+\ell_j^\mathsf T x+d_j\bmod n,\qquad
 H(x)=\sum_{j=1}^S c_j e_n(P_j(x)),\qquad e_n(t)=\exp(2\pi i t/n).
\]
Use the symmetric representative \((M_j+M_j^\mathsf T)/2\bmod n\) for each matrix. The written coefficients \(c_j\) are Gaussian rational, and \(H(x)\) is promised real and nonnegative at every input. Clear coefficient denominators by a positive integer \(C\), put \(a_j=Cc_j\), \(H_c=CH\), and let \(B=\sum_j(|\Re a_j|+|\Im a_j|)\). Drop zero terms and handle \(B=0\) directly. Write \(Z=\mathbb E_x H_c(x)\) for the uniform-input mean.

Two sufficient tests give exact sampling of the entire vector with weight \(H(x)\). The first computes bounds on pairwise inner products and uses rejection from the uniform law. The second solves a modular linear system that permits simultaneous square scaling after a translation. It also gives a deterministic zero test. Neither test requires the prime factors of \(n\). For unrestricted affine phases a supplied lower bound in bits on a nonzero \(Z\) suffices by the prefix computation below.

## A rational Gram test and direct rejection

For \(i\ne j\), put \(M=M_i-M_j\), \(b=(\ell_i-\ell_j)/2\) modulo \(n\), and \(I=|\operatorname{im} M|\) for the map on \((\mathbb Z/n)^r\). Smith form computes \(I\) and tests \(b\in\operatorname{im}M\) in polynomial bit work. If the Smith entries are \(s_k\), then \(I=\prod_k n/\gcd(n,s_k)\), including zero entries. The unit-modulus functions \(g_j(x)=e_n(P_j(x))\) satisfy
\[
 |\langle g_i,g_j\rangle|=
 \begin{cases}0,&b\notin\operatorname{im}M,\\ I^{-1/2},&b\in\operatorname{im}M.\end{cases}
\]
The inner product uses the uniform input. Translation by \(\ker M\) forces zero in the first case since \((\ker M)^\perp=\operatorname{im}M\). In the second case complete the square. In the squared modulus of the remaining homogeneous mean the change \((x,y)\mapsto(x-y,x+y)\) is bijective, giving \(|\ker M|/n^r=1/I\). Offsets have unit absolute value throughout.

Use the upper bound \(h_{ij}=0\) in the zero case and \(h_{ij}=1/\lfloor\sqrt I\rfloor\) otherwise. Check the rational inequalities \(\sum_{j\ne i}h_{ij}\le1/2\) for all \(i\). On success the Gram quadratic form is bounded below by half the Euclidean squared norm, by \(2|u_i u_j|\le |u_i|^2+|u_j|^2\). Since \(0\le H_c\le B\),
\[
 BZ\ \ge\ \mathbb E |H_c|^2\ \ge\ \tfrac12\sum_j|a_j|^2\
 \ge\ B^2/(4S).
\]
Draw \(x\) uniformly and accept with probability \(H_c(x)/B\). The accepted word has the prescribed law, with at most \(4S\) trials in expectation. A certified enclosure of the acceptance probability to \(s\) bits costs polynomial work in \(r,S,\log n,\log(2+B),s\) and the input lengths. Comparing against an independent uniform tape gives an exact coin with polynomial expected bit cost.

One automatic case has every prime divisor of \(n\) greater than \(4S^2\), detectable by trial division, and pairwise distinct coefficient pairs \((M_j,\ell_j)\) modulo \(n\) after symmetrization. At \(M=0\) the nonzero linear difference gives inner product zero. At \(M\ne0\) its image order is divisible by a prime of \(n\), so \(\lfloor\sqrt I\rfloor\ge2S\). The row tests therefore pass for arbitrary offsets and arbitrary linear coefficients.

## A simultaneous scaling test on the common radical

Look for a matrix \(E\) and a translation \(z\) satisfying, for every \(j\),
\[
             M_j E=0,\qquad \ell_j^\mathsf T E=\ell_j^\mathsf T+2z^\mathsf T M_j
             \pmod n.                                                     \tag{1}
\]
These are linear congruences in the entries of \(E,z\), solvable by Smith form. One can prescribe \(z=0\) or any other translation. For a computed or supplied solution define \(d'_j=P_j(z)\) and \(f=\operatorname{lcm}_j n/\gcd(n,d'_j)\), the common order bound for the offset phases. The cost below uses the \(f\) of this solution. Put \(T_j(y)=P_j(z+y)-d'_j\). For any scalar \(v\) define \(D_vy=v y+(v^2-v)Ey\). Symmetry of \(M_j\) and (1) give
\[
                           T_j(D_vy)=v^2 T_j(y).
\]
Indeed the quadratic part scales by \(v^2\), and the linear row \(\ell_j^\mathsf T+2z^\mathsf T M_j\) is unchanged by right multiplication by \(E\). The identity works on every local component, and \(D_0y=0\). No projector condition on \(E\) is needed. For example \(2-\cos(2\pi x^2/n)-\cos(2\pi y/n)\) satisfies (1) at \(z=0\) with \(E=\operatorname{diag}(0,1)\). It vanishes at the origin and its linear phase has no stationary point.

Set \(U=\max(2,B)\). We claim
\[
                    Z=0 \quad\text{or}\quad
                    Z\ge n^{-r}U^{-(fS^2-1)}.                            \tag{2}
\]
For \(f=1\) this is the homogeneous normalization bound. For general \(f\) freeze the whole prime powers at primes of \(f\) in the following support argument. Among positive witnesses choose one whose joint vector \((T_j(y))_j\) is nonzero on as few of the other whole powers as possible. Call their number \(t\).

For each of these \(p^e\) take a digit \(a\in\mathbb F_p\). At \(a=0\) replace the local vector by zero. Otherwise multiply the local vector by an independent uniform lift of \(a\bmod p\), and average the phase sum on this digit grid, retaining the offsets everywhere. Each zero-digit slice vanishes. First zero the indicated components of the witness using \(D_0\). Minimality gives zero there. The other unit multipliers extend by CRT to an automorphism of the \(4n\)-th roots fixing \(i\), the offsets and all frozen components. Its conjugate of zero is zero. At the all-ones digit, all lifts are square units at odd \(p\), hence are realized by the displayed scaling. The average there is positive.

After the normalized Fourier transform on the digit grid, each local factor of each phase term is either a standard basis vector or the constant vector \(1/p\). Indeed a mode on \(p^e\) averages on nonzero digits to a character when \(p^{e-1}\) divides its frequency and to zero otherwise, always taking value one at digit zero. Frozen and offset phases enter the scalar coefficients of these tensors. The transformed grid has zero sums along every coordinate line and has a nonzero entry. In each coordinate evaluate at its distinguished index minus a scalar times the coordinate sum, preserving that entry and the remaining zero line sums. Every local vector sums to one. Choosing the scalar as the most frequent distinguished entry among \(0,1,1/p\) eliminates at least one third of the surviving terms. Thus \(1\le S(2/3)^t\) and \(2^t\le S^2\). [Support contraction for joint quadratic phases](exact-sampling-of-nonnegative-sparse-quadratic-phase-sums.md#a-lower-bound-for-a-nonzero-normalization)

The nonzero cleared witness value is integral in \(\mathbb Q(i,\zeta_n)\). Its relative norm to \(\mathbb Q(i)\) has magnitude at least one, and each conjugate has magnitude at most \(U\). In the group of units modulo \(n\) take multipliers that are \(1\bmod f\) and are squares at the \(t\) active bases outside \(f\). This subgroup has index \(\varphi(f)2^t\) by CRT. At primes of \(f\) its multipliers are already squares because they are \(1\bmod p\). The offsets are fixed and the local scaling realizes every conjugate in this subgroup, taking the identity on inactive components outside \(f\). Bounding the other factors in the norm by \(U\) gives some attained value at least \(U^{-(\varphi(f)2^t-1)}\), proving (2). The proof uses no factorization algorithm. The resulting bit cost is polynomial in the **numerical** \(f\), the written input, \(r,S,\log n\). Zero offsets have \(f=1\).

## Prefix sampling with a normalization bound

For arbitrary affine input, suppose either \(Z=0\) or \(Z\ge2^{-G}\) for a supplied \(G\ge0\). The complete quadratic-sum theorem evaluates each harmonic mean without factoring \(n\). Summing with the cleared coefficients to absolute error below \(2^{-G-2}\) decides emptiness with threshold \(2^{-G-1}\). In the positive case use the lexicographic cumulative mass divided by \(Z\). Each of its at most \(r\) prefix boxes fixes some coordinates, restricts one coordinate \(t\) to an interval and leaves the subsequent coordinates free. For every term the free variables have quadratic matrix \(B_0\), linear term \(2b(t)\) with \(b(t)\) affine, and offset quadratic in \(t\). Smith form gives the compatible \(t\)'s as a single progression or the empty set. On the progression, square completion gives one complete Gauss sum times one incomplete univariate quadratic sum. The arbitrary original linear and constant terms merely change \(b(t)\) and the offset. [Complete and incomplete evaluations, with precision bounds](exact-sampling-of-nonnegative-sparse-quadratic-phase-sums.md#prefix-sums-with-one-incomplete-coordinate)

The logarithms of all sum magnitudes are bounded above by \(O(r\log(2n)+\log U)\). Use \(O(G+1)\) further guard bits for division by the global \(Z\). Binary search on the integer word rank with one uniform real tape returns the full word. A tape within \(2^{-s}\) of any cumulative boundary has probability at most \(2(n^r+1)2^{-s}\), giving polynomial expected bit work in the input and \(G\). This also applies with the automatic bound (2). [Precision for the global cumulative distribution](exact-sampling-of-nonnegative-sparse-quadratic-phase-sums.md#recovering-the-complete-vector)

With unrestricted offsets, a numerical separation theorem already includes constant weights of the form \(\left|\sum_{\ell=1}^k e_n(v_\ell)\right|^2\), expressible using \(k^2\) constant phases. A polynomial-bit bound for all positive affine normalizers would bound every such nonzero sum below by \(\exp[-\operatorname{poly}(k,\log n)]\) on odd moduli. This is a condition on a separation proof. For a nonzero constant weight the sampling law itself is uniform. [Zhuang, Cheng and Wen, *Solution counts and sums of roots of unity*, §1.1](https://qcheng2023.github.io/paper/sum_roots.pdf#page=2)

The Gram and simultaneous-scaling certificates were developed in discussion with ROOT.
