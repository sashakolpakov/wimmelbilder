# What two common-address rank comparisons reveal across balanced inputs

Let \(Y\le p<q\le2Y\) be primes, \(N=pq\), \(X=\lceil\sqrt N\rceil\). Use the two individually labeled rows, the powers \(T,C\) of 2 and 3, and the address modulus \(U\) from the two-threshold experiment. A single rank comparison uses a uniform pivot for each row, takes the intersection of the two prefixes in the row orderings, then tests membership at addresses \(a\) and \(a+h\) using the same pivots and native labels. Write \(F_N(k)\) for the normalized Fourier coefficient of the mean of that lag bit. Equivalently it is the mean squared absolute Fourier coefficient of the intersection at \(k\). [Experiment and earlier lower bounds](two-labeled-thresholds-for-the-factor-sum.md)

Put \(Q_Y=(\log Y)^{1/4}(\log\log Y)^{3/4}\). For every fixed \(c>0\), the fraction of these prime pairs with \(F_N(p+q)\ge e^{-cQ_Y}\) is at most \(Y^{-1/2+o(1)}\). The same bound holds at \(q-p\). It holds for the ideal ranks and for the specified deterministic, polynomial-time, finite-precision implementation. It also bounds the fraction on which *any* pair of scalar thresholds, chosen after seeing \(N\) and both native labels, can achieve inverse-quarter Fourier contrast at the sum or gap in the mean over native labels. The two thresholds may be different on every draw. Their cutoffs are held fixed across the queried addresses.

The proof keeps the interference terms between different pairs of frequencies that have the same sum. It gives a stronger conclusion about the observable: at fixed \(X\) its entire power spectrum is uniformly approximated, outside the exceptional population described below, by a distribution depending only on \(X\). For the implemented reference, a quarter-cost search returns a short list containing all bins above the chosen inverse-quarter threshold, with arbitrarily high stated confidence.

## Native translations

First work on the common grid \(M=UC\). Define \(s=Nt\bmod T,\ r=Nc\bmod C\), where \(t,c\) are independent uniform native labels. Then \(s,r\) are independent uniform labels. For the first arm let \(f_s\) be a uniform-rank prefix of its native address ordering. Let \(g_r\) be an independent uniform-rank prefix of the reflected second native row. Both take values zero or one. Each ordering is common to all inputs with this \(X\). Up to tie conventions, the intersection observable is the product
\[
     f_s(a+cM/C)\,g_r(a-tM/T).
\]
The reflection accounts for the minus sign on the second address in the original rows. Write \(H=O(X(1+\log U))\). Each prefix has at most \(H\) transitions. The implemented native functions are nonconstant piecewise polynomials with a uniform bound on the number of their crossings at every level. For ideal exact rows one can take \(H=O(X)\). Transporting the address tie convention on the fine grid costs \(O(H/M)\) in power. Passing between fine-grid and original-grid powers at a common centered frequency \(k\) costs \(O((H+|k|)/U)\). The implementation evaluates only the cells requested by the sampler; a pointwise error guarantee for an arbitrary numerical routine would not suffice to control the ordering of close values. [Finite-precision construction and grid estimates](implementing-common-address-rank-comparisons.md)

For shifts \(b\) uniform modulo \(M\), define the reference on the fine grid by
\[
 D_X(k)=\mathbb E_{s,r,\mathrm{ranks},b}
         \big|\widehat{f_s(\,\cdot+b)g_r}(k)\big|^2,\qquad
 \widehat u(k)=M^{-1}\sum_a u(a)e_M(-ka).
\]
This uses independent relative rotation. Its total mass is at most one. It depends only on \(X\) and the chosen implementation.

## Bounding the common-address interference

Convolve each native prefix with the nonnegative Fejér kernel of bandwidth \(K<M/4\), with normalized mass one. Denote the smoothed prefixes by \(f,g\). They take values in \([0,1]\). Translation by \(j\) changes an original prefix on at most \(H|j|_M\) sites. The kernel is bounded by \(\min(K,M^2/(4K|j|_M^2))\) at nonzero \(j\). Its average circular displacement is \(O(M\log(2M)/K)\). Thus each smoothing changes normalized \(L^1\) norm by an error at most \(O(H\log(2M)/K)\) in the sense that the distance between the original and smoothed functions obeys this bound. Every product coefficient, and its squared absolute value, changes by the same order, uniformly in the labels and rotations.

Write \(D_X^K\) for the reference with smoothed prefixes. For each integer difference \(d\) of frequency indices define
\[
 A_{x,d}(j)=\mathbb E_{s,\mathrm{rank}}\!
       \left[\hat f_s(x)\overline{\hat f_s(x-d)}e_T(js)\right],
 \qquad
 B_{y,d}(l)=\mathbb E_{r,\mathrm{rank}}\!
       \left[\hat g_r(y)\overline{\hat g_r(y-d)}e_C(lr)\right].
\]
Here and below \(x,y\) are frequency indices modulo \(M\); differences in the band are represented by \(|d|<2K\). Parseval in the native label, Jensen over the rank and Parseval in the address give
\[
    \sum_{x,d,j}|A_{x,d}(j)|^2
       \le \mathbb E_{s,\mathrm{rank}}\left(\sum_x|\hat f_s(x)|^2\right)^2
       \le 1 .
\]
The same estimate holds for \(B\).

Expand the squared absolute coefficient of the product of the translated smoothed arms at \(k\). Two first-arm frequencies \(x,x-d\) give the second-arm frequencies \(k-x,k-x+d\). Their phase difference is \(e_C(dc)e_T(dt)\). Independence of the transported labels makes their expected contribution exactly
\[
       A_{x,d}(dN^{-1}\bmod T)\ B_{k-x,-d}(dN^{-1}\bmod C).
\]
The \(d=0\) terms sum to \(D_X^K(k)\), since averaging an independent relative rotation retains exactly these terms. Denote the sum of the other terms by \(E_N^K(k)\).

Fix \(X\). The distinct integers \(N\) in \(((X-1)^2,X^2]\) occupy an interval shorter than both native moduli. Sum over any subset of those coprime to six. For a fixed \(d\ne0\), the multiplicity with which \(dN^{-1}\) takes a given residue modulo \(T\) is at most \(O(g_2)\), where \(g_2=\gcd(d,T)\). Indeed that residue prescribes \(N\) modulo \(T/g_2\) when it occurs. The corresponding bound for \(C\) is \(O(g_3)\), where \(g_3=\gcd(d,C)\). Since the moduli are coprime, \(g_2g_3\mid |d|\).

Choose *any* frequency \(k_N\) for each input. Bound the off-diagonal sum by absolute terms and apply Cauchy–Schwarz over \(N,x,d\), dividing the squared \(A\)-terms by \(g_2\) and the squared \(B\)-terms by \(g_3\). Each resulting sum is \(O(1)\) by the multiplicity estimate and the Parseval bounds. In the \(B\)-sum change variables \(y=k_N-x\) separately for each input, before counting multiplicities. The factor pulled out of the two sums is at most \(\sqrt{2K}\). In particular
\[
             \sum_{N}\max_k |E_N^K(k)|=O(\sqrt K).                 \tag{1}
\]
There is no assumption of randomness or equidistribution of the prime factors in (1).

## Resolution and the exceptional inputs

Fix \(0<\rho\le1\) with \(\rho^{-1}\le e^{O(Q_Y)}\), and take \(K=\lceil C_0 H\log(2M)/\rho\rceil\) for a sufficiently large absolute \(C_0\). For large \(Y\) this is \(Y^{1+o(1)}<M/4\). Smoothing costs less than \(\rho/10\) in each of the two powers. For the original grid, it suffices to use the grid comparison at \(|k|\le C_1 H/\sqrt\rho\), where its error is \(o(\rho)\). At any larger centered original-grid frequency, an intersection indicator has at most \(O(H)\) transitions, so its coefficient is \(O(H/|k|)\) by cyclic summation by parts. The independently rotated product on the fine grid has the same bound. Their powers are each less than \(\rho/10\) by choosing \(C_1\) large. This also applies to a prefix with lexicographic ties, since a cutoff can add at most \(O(H)\) isolated equalities.

Consequently, except for \(O(\sqrt K/\rho)\) integers per \(X\), (1) gives
\[
                  \max_{|k|\le U/2}|F_N(k)-D_X(k)|<\rho,
\]
using centered representatives and either choice at the Nyquist frequency. There are \(O(Y)\) possible \(X\) in the prime-pair population. It contains \(\asymp Y^2/\log^2 Y\) pairs by the prime number theorem. The exceptional fraction is \(Y^{-1/2+o(1)}\).

The reference has at most \(1/\rho\) bins of mass \(\ge\rho\). At a fixed \(X\), a prescribed factor sum \(k\) belongs to at most \(O(\sqrt X)\) pairs: \((q-p)^2=k^2-4N\) lies in an interval of length \(O(X)\), which contains at most \(O(\sqrt X)\) squares. A prescribed gap belongs to \(O(1)\) pairs since \((q+p)^2=k^2+4N\) is an interval of the same length at height \(\asymp X^2\). Hence the fraction for which the *reference itself* has a heavy bin at the factor sum or gap is also at most \(Y^{-1/2+o(1)}\). Taking \(\rho\) a fixed fraction of the desired power threshold proves the first assertion.

Thresholds may even be selected separately for each input and label pair. Let \(m_\lambda(k)\) be the maximum coefficient magnitude of a rectangular intersection of the two rank prefixes. The uniform-pivot experiment on the original grid satisfies \(F_N(k)\ge\mathbb E_\lambda m_\lambda(k)^4/64\): changing the two prefix lengths by \(j,l\) changes the coefficient by at most \((|j|+|l|)/U\). Uniform pivots have at least \(m^2/16\) chance to land within distance \(mU/4\) of each maximizing prefix, giving coefficient at least \(m/2\). Thus an inverse-quarter coefficient in the mean of selected thresholds forces inverse-quarter power in \(F_N\). The argument covers a signed sum of rectangles with coefficient one-norm at most \(e^{O(Q_Y)}\) on each draw, including the product of two bounded-variation scalar responses at this budget, by summation by parts. [Uniform-rank lemma](two-labeled-thresholds-for-the-factor-sum.md#choosing-thresholds-without-sorting)

The same population conclusion permits one relative address offset chosen from at most \(S\le e^{O(Q_Y)}\) original-grid offsets per input. Both the offsets and their selection rule may use \(N\); the choice may depend jointly on the two native labels, and is kept fixed across the addresses in a reading. For a constant offset the off-diagonal summands above gain a phase of modulus one depending on \(d\), and the diagonal stays fixed. The proof of (1) took absolute values before bounding, so the exceptional count holds simultaneously over all frequencies and all constant offsets, including the grid and smoothing estimates. For a selection among \(S\) offsets the uniform-rank power is at most the sum of the \(S\) constant-offset powers: partition the label draws by the chosen offset, then drop each restriction inside its nonnegative mean squared coefficient. The same bound for arbitrary selected thresholds follows by taking the maximum over prefix pairs before using the uniform-rank lemma for each offset. For example the squared coefficient in the mean of one selected rectangle is bounded by \((64S\max_b F_N^{(b)}(k))^{1/2}\), where \(F_N^{(b)}\) is the constant-offset power. This last estimate uses \(\mathbb E_\lambda\max_b m_{\lambda,b}^4\le64\sum_bF_N^{(b)}\). Applying the preceding population estimate at thresholds smaller by powers of the original contrast and by \(S\) preserves the \(Y^{-1/2+o(1)}\) fraction.

## Recovering the reference list

The implemented reference admits bounded classical queries. Draw independent native labels and two independent pivot ranks using uniform pivot *addresses*, then test each native prefix at a separate uniform address and again at that address plus the requested lag \(h\). The product of the four bits has a mean with Fourier coefficients \(D_X(k)\): independent addresses at the two arms implement the uniform relative rotation. Processing a requested lag has polynomial bit cost.

For an interval \(I\) of bins the sum of the coefficients on \(I\) is the Fourier pairing of this mean with the interval indicator. Its normalized Fourier coefficients at nonzero \(j\) have magnitude at most \(1/(2|j|_M)\), by the finite geometric sum. A dyadic envelope on \(|j|_M\), with the zero mode handled separately, has total mass \(O(\log M)\) and can be sampled using polynomially many bit operations in \(\log M\). Importance weighting therefore estimates the real interval mass to additive error \(\rho/8\) in \(\operatorname{poly}(\log M,1/\rho,\log(1/\delta))\) work at failure probability \(\delta\), including phase precision. Bisect the bin interval and discard any node of estimated mass below \(\rho/2\). With simultaneous estimates of this accuracy every true bin of mass \(\ge\rho\) survives, and at most \(O(1/\rho)\) nodes per depth survive because masses are nonnegative and sum to at most one. Allocating failure probability across a capped tree gives the same polynomial total price. Thus the input-independent list can be obtained without a factor or an oracle for a Fourier coefficient.

These statements concern the specified scalar orderings and native-label distribution on balanced semiprimes. The exceptional pairs need not be easy to recognize. A short circuit can select among far more than a quarter-sized number of relative offsets; its evaluation cost alone gives no bound on its output range. Such rules and other uses of the labeled amplitudes remain open.
