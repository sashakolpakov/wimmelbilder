# Factoring from small prime-index traces with real powered spectrum

Alexander Kolpakov — Thanksgiving 2026

Let \(n=pq\) be a product of distinct odd primes, \(p<q\). For any integer matrix \(A\), put \(s_k=\operatorname{tr}(A^k)\). Binary powering gives
\[
                      s_n+s_1\equiv s_p+s_q\pmod n.                 \tag{1}
\]
Indeed \(\operatorname{tr}(B^\ell)\equiv\operatorname{tr}(B)\bmod\ell\) at any prime \(\ell\), by Frobenius on the eigenvalues in an algebraic closure. Apply this to \(A\) and its powers at both native primes. If the integer on the right is small in ordinary absolute value, (1) gives its signed lift. The next result determines what the *promise* of a small lift already supplies for a class of transfer matrices. The matrix may be chosen using \(n\). [Byszewski, Graff and Ward, *Dold sequences, periodic points, and dynamics*](https://doi.org/10.1112/blms.12531)

**Theorem.** Supply an integer \(d\)-by-\(d\) matrix \(A\), an integer \(h\ge1\) such that all nonzero eigenvalues of \(A^h\) are positive real numbers, and a nonnegative integer \(B\). Under the promise
\[
                                |s_p+s_q|\le B,                     \tag{2}
\]
a deterministic algorithm returns a verified factor or proves that \(s_k\) has a common, computable value for all positive \(k\) coprime to \(h\). Its bit work is polynomial in \(d,h,\log(2+\|A\|),\log(2+B),\log n\), where \(\|A\|\) is any integer upper bound on the maximum absolute row sum. In particular \(h=2\) suffices for any integral matrix with real spectrum, including signed symmetric matrices. No diagonalizability assumption is needed. The certificate-of-constancy branch depends only on \(A,h\). The search uses \(B\); it does not need the value \(s_p+s_q\).

## Which eigenvalues contribute on prime indices?

Set \(H=\max(2,\|A\|)\). A proper gcd of \(h,n\) splits. If \(n\mid h\), trial division is within the numerical \(h\) budget. Otherwise continue with \((h,n)=1\). For \(1\le t\le h\) coprime to \(h\), and for positive \(k=t+hj\), group the eigenvalues with their algebraic multiplicities \(m_\lambda\):
\[
       s_{t+hj}=\sum_{\gamma>0} b_\gamma(t)\gamma^j,\qquad
       b_\gamma(t)=\sum_{\lambda^h=\gamma}m_\lambda\lambda^t.       \tag{3}
\]
All \(b_\gamma(t)\) are real algebraic integers. Given one member \(\lambda_0\) of a fiber, the ratios \(\lambda/\lambda_0\) are \(h\)-th roots of unity. The nonvanishing of their weighted sum after raising to \(t\) is independent of the unit class \(t\), by the cyclotomic automorphism \(\zeta\mapsto\zeta^t\). Thus the same \(\gamma\)'s contribute for every unit class. Call these values active.

Each \(b_\gamma(t)\) lies in \(\mathbb Q(\gamma)\), since every automorphism fixing \(\gamma\) permutes the multiset in (3). Its degree is at most \(d\); all its conjugates have absolute value at most \(C=dH^h\). A nonzero coefficient therefore has absolute value at least \(C^{1-d}\). The active set is Galois invariant. If every active \(\gamma\le1\), the integer norm of a nonzero algebraic integer with only positive conjugates at most one forces all its conjugates to be one. Only the fiber at \(\gamma=1\) can remain. That fiber is a rational multiset of roots of unity, so its sum at any unit \(t\) has the same integer value as at 1. An empty active set gives zero. Otherwise the largest active value \(\Gamma\) is at least 2: if the conjugates of a nontrivial active \(\gamma\) all belonged to \((0,2)\), the nonzero integer norm of \(\gamma-1\) would have absolute value less than one.

These data are effectively available. For each written \(t\), compute the reduced rational series \(\operatorname{tr}(A^t(I-ZA^h)^{-1})\) using rational polynomial arithmetic and determinants. Its poles at \(1/\gamma\) are simple; taking the trace removes all off-diagonal Jordan contributions. Formula (3) identifies \(b_\gamma(t)\) as the value at \(Z=1/\gamma\) after multiplication by \(1-\gamma Z\). One may use real-root isolation and rational-function evaluation there, or arithmetic in the corresponding number field. The relevant polynomials have degree polynomial in \(d\) and coefficient bit lengths polynomial in \(d,h,\log H\). Real-root isolation, refinement and evaluation at any prescribed polynomial precision have polynomial bit cost; a nonzero denominator has an effective inverse bound from its resultant or the separation of the simple roots. [Sagraloff, *On the Complexity of Real Root Isolation*](https://arxiv.org/abs/1011.0344)

## Finding all small values at binary integer indices

List the active bases in increasing order \(0<\gamma_1<\cdots<\gamma_m=\Gamma\), with \(m\le d\). Distinct bases have relative gaps
\[
        1-\gamma_i/\gamma_j\ge g \quad(i<j),\qquad
        g=(2H^h)^{-(d^2+1)}.                                       \tag{4}
\]
Indeed each nonzero difference is an algebraic integer of degree at most \(d^2\), all of whose conjugates have absolute value at most \(2H^h\). Divide the norm bound by an upper bound for \(\gamma_j\). Any sharper certified common gap can replace \(g\).

Fix a class \(t\). Start with \(c_i^{(m)}=b_{\gamma_i}(t)\), and recursively define
\[
 F_r(j)=\sum_{i=1}^r c_i^{(r)}(\gamma_i/\gamma_r)^j,\qquad
 c_i^{(r-1)}=c_i^{(r)}(\gamma_i/\gamma_r-1)\quad(i<r).
\]
Then
\[
        F_r(j+1)-F_r(j)=(\gamma_{r-1}/\gamma_r)^j F_{r-1}(j).        \tag{5}
\]
In particular \(F_m(j)=s_{t+hj}/\Gamma^j\). At depth \(r\) the leading coefficient satisfies \(|c_r^{(r)}|\ge C^{1-d}g^{m-r}\); all coefficients are bounded above in absolute value by \(C\).

Put \(\tau=C^{1-d}(g/2)^m/64\). For every \(r\), no \(r\) consecutive integer sites can all have \(|F_r|\le4\tau\). Apply the forward shift polynomial \(\prod_{i<r}(S-\gamma_i/\gamma_r)\) to the sequence: it gives the constant \(c_r^{(r)}\prod_{i<r}(1-\gamma_i/\gamma_r)\), whereas its coefficient absolute sum is at most \(2^{r-1}\). The bound also holds when \(F_m\) is translated by either of the constants \(\pm\tau\), with a factor two of slack in the leading coefficient. In addition, a nonzero sum of \(r\) real exponentials with distinct real exponents has at most \(r-1\) distinct real zeros. Divide by the first exponential and use Rolle's theorem inductively. Hence a sufficiently small closed band about zero meets the real line in \(O(r)\) intervals or singleton components, using the two boundary equations; for \(r=1\) the leading coefficient already exceeds the band. The number of integer sites in that band is \(O(r^2)\), independent of how far out the indices lie.

On any finite integer interval within \([0,n]\), compute the signs on intervals, leaving individual sites unresolved if their computed interval contains zero with width at most \(\tau/8\). Start with \(r=1\). A sign partition for \(F_{r-1}\) gives monotone spans of \(F_r\) by (5), with an interval break at each unresolved edge. On a monotone span use binary search. A certified midpoint sign labels an entire left or right tail. At an unresolved midpoint \(j\), inspect the sites within distance \(r\) on both sides. Every farther site on the same span has the corresponding strict sign: otherwise monotonicity would force \(r\) consecutive values into the small band. This includes sites where an exact zero could have landed on the search threshold. Store adjacent equal signs together. There are \(O(r^2)\) genuinely unresolved sites by the preceding band estimate, and the real zero bound gives \(O(r)\) sign changes between them. Thus each pass has polynomially many intervals, probes and bisection steps, even when there are ties.

Use the \(m-1\) partition twice at the top, for \(F_m+\tau\) and \(F_m-\tau\). List all integer sites where neither comparison certifies \(F_m<-\tau\) or \(F_m>\tau\). This contains every \(|F_m|\le\tau\), and every listed site satisfies \(|F_m|\le9\tau/8\). It costs only \(O(m^2)\) sites per residue class. All sign decisions use ordinary absolute interval precision. For each base in \([0,1]\), the map \(x\mapsto x^j\) has Lipschitz constant at most \(j\) for \(j\ge1\). Binary powers with outward rounding and intervals clipped to \([0,1]\) therefore require only \(O(\log n+\log(1/\tau)+\log(2+mC))\) working bits, up to a polynomial allowance for constructing the algebraic coefficients and base ratios. The products defining \(c_i^{(r)}\) need only \(m\) factors. This avoids assuming an exact separation from a zero at any sampled integer.

## Turning the list into a divisor

Write \(p=t_p+h j_p,\ q=t_q+h j_q\), allowing the same unit class for both primes. Formula (3) gives \(|s_p|\le mC\,\Gamma^{j_p}\). Choose an integer
\[
                 K=h\bigl(3+\lceil\log_2((B+mC+1)/\tau)\rceil\bigr).
\]
If \(q-p\le K\), a scan of at most \(K+2\) integers immediately below \(\sqrt n\) contains \(p\). For a larger gap, \(j_q-j_p\ge(q-p)/h-1\). Since \(\Gamma\ge2\), the promise (2) gives
\[
               |F_m(j_q)|\le (B+mC)\Gamma^{-(j_q-j_p)}<\tau.
\]
Run the lists above for the unit classes and verify the candidates \(t+hj\) by gcd with \(n\), restricting to \(\lfloor\sqrt n\rfloor\le t+hj\le n/3\). This includes \(q\). The scan length \(K\) is polynomial in the stated numerical \(h\) and bit parameters, and there are at most \(h\) lists. On the constant branch the lift is public. On the other branch an input-uniform construction guaranteeing a small lift would already give an input-uniform factoring algorithm at the same polynomial overhead.

## A nonperiodic conjugate pair

Every integral \(2\)-by-\(2\) matrix is also covered by the following direct algorithm, including phases of infinite order. Real eigenvalues use the preceding theorem. For a nonreal pair write its members \(\lambda,\bar\lambda=\rho e^{\pm i\theta}\), \(0<\theta<\pi\), and put \(T=\operatorname{tr}A,\ D=\det A=\rho^2>0\). If \(T=0\), the odd traces vanish. If \(D=1\) then \(T=-1,0,1\) and the eigenvalues have order dividing 3, 4 or 6. A gcd with 6 or the corresponding constant trace on prime indices finishes. Otherwise \(\rho\ge\sqrt2\) and \(s_k=2\rho^k\cos(k\theta)\).

Choose \(K=4+2\lceil\log_2(128(H+1)n^2(B+2))\rceil\). Scan the short interval below \(\sqrt n\) as before. If \(q-p>K\), (2) gives
\[
       2|\cos(q\theta)|\le (B+2)\rho^{-(q-p)}
                       < 1/[128(H+1)n^2].
\]
The distance of \(q\theta/\pi\) to the nearest half-integer is at most \(|\cos(q\theta)|/2\), by the chord bound for sine. Thus \(\theta/\pi\) is close to \(a/(2q)\) for an odd integer \(a\). Its reduced denominator is \(2q\) or 2. In the latter case the nearby fraction must be \(1/2\). But \(|T|\ge1\) gives \(|\theta/\pi-1/2|\ge 1/(2\pi H)\), ruling this out. Compute a rational approximation to \(\theta/\pi\) with error \(1/(128n^2)\). Its distance to \(a/(2q)\) is less than \(1/(2(2q)^2)\), so this reduced fraction is a continued-fraction convergent. The gcd of its denominator with \(n\) is \(q\). Enumerating the convergents and verifying their gcds costs polynomial bit work. The required angle precision can be obtained from the quadratic formula, using interval square root and range-reduced arctangent; the positive discriminant magnitude \(4D-T^2\) is an integer. This uses neither a lower bound for a linear form in logarithms nor a promise that the observed phase avoids all other rational approximations.

The same argument applies in any rank when one nonreal conjugate pair, with equal multiplicities, alone has largest modulus \(\rho\), \(\lambda+\bar\lambda\ne0\), and a numerical \(G\ge1\) is supplied with \(\rho\ge1+1/G\) and every lower modulus at most \((1-1/G)\rho\). Then
\[
       2|\cos(q\theta)|\le (B+d)\rho^{-(q-p)}+d(1-1/G)^q.
\]
The nonzero algebraic integer \(\lambda+\bar\lambda\) has degree at most \(d^2\) and conjugates of modulus at most \(2H\), so \(|\theta/\pi-1/2|\ge(2H)^{-d^2}/\pi\). Taking the close-window length \(K=O(G(d^2\log(2H)+\log n+\log(2+B+d)))\), with a sufficiently large absolute constant, gives the same convergent test. Identifying the pair and approximating its angle costs polynomial work in the root data and the required precision. The cost includes the numerical \(G\); an unpriced near-tie in top radii is not covered by this extension.

## Weights and finite controls

Changing the ring can retain a small real number while losing the integer lift. The strictly positive scalar matrix \(A=[1/(n+1)]\) gives \(s_p+s_q=(n+1)^{-p}+(n+1)^{-q}\). Its exact reduced denominator is \((n+1)^q\); its residue in (1) is always 2. For algebraic coefficients a chosen embedding alone need not satisfy (1): with \(A=[i]\), \(n=21\), the two sides are \(2i\) and \(-2i\). Restricting scalars to an integer representation includes the other embeddings in the trace. For general complex spectra, even growth of the largest modulus does not force growth at a prime exponent. A doubled permutation 3-cycle has eigenvalues \(2,2\zeta_3,2\zeta_3^2\) and gives zero at every prime greater than three. The active-fiber argument with \(h=3\) detects this cancellation exactly. An integer matrix with eigenvalues \(2\pm i\) has no such \(h\), since \((2+i)/(2-i)=(3+4i)/5\) is not an algebraic integer and hence is not a root of unity. The continued-fraction test covers this last matrix.

The standard-library implementation exercises the signed diagonal case directly. On 224 small spectra it checked all 18,144 integer signs against rational powers, retaining all 48 exact zero ties. On a 150-bit semiprime a planted three-entry diagonal matrix made the larger prime the only near-zero integer found; the public search verified it by gcd and found no candidates on a separately prescribed interval. Planting used the grading prime to construct the matrix. This example tests large-index search and a proper factor exit; it makes no absolute-small-trace assertion about the planted matrix. Two other small semiprimes exercised the close-factor branch. The general algebraic-root preprocessing is part of the proof.


The second registered suite checked all 4,032 prescribed prime-pair/quadratic instances, including 512 true centered lifts and six centered lifts with nontorsion phase. At \(n=35,\ T=-1,\ D=2\), the actual prime traces are \(-11,13\), and the public residue gives the integer 2. On the undirected 103-cycle at \(n=101\cdot103\), the prime traces are 0 and 206; the modular matrix reading has gcd 103. That example uses 103 states. A second planted matrix on the 150-bit input let the certified arctangent/continued-fraction implementation recover the same 89-bit divisor; it tests normalized phase closeness only. There were also 360 exact checks of companion-matrix traces on unit classes of supplied powers. These operations leave open the construction of informative tame lifts for arbitrary inputs.
