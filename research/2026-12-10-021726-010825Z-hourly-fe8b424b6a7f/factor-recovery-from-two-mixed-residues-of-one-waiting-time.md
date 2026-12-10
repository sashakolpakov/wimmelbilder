# Factor recovery from two mixed residues of one waiting time

Let \(n\ge3\) be odd, \(B=\varphi(n)\), and \(L=\lceil\log_2(2n)\rceil\). In a sequence of independent native trials a uniformly drawn unit modulo \(n\) succeeds when it equals one. Write \(W\) for the time of the \(K\)-th success. Its mean is \(KB\) and its variance is \(KB(B-1)\). All the observations below use the same quota \(K\), including across changes of period. Each repeated observation takes a fresh waiting path. [Native unit trials and the waiting quota](native-unit-trials-and-finite-pilot-factor-recovery.md)

Take \(d\) to be the least power of two at least \(L^2\). For a concrete native quota use the standard even \(M=2\lceil n^{3/2}/2\rceil\), \(P=4M\), \(N=M^2\), scale \(r=d\), native period \(R=dP\), \(H=2d^2N+1\), and
\[
                 K=5^{16}[16nR(4H+1)]^8 .
\]
In particular \(K\) is a square, \(K\gg n^4\), and \(K,R\) are polynomial in the *numerical* input \(n\), with absolute exponents. Their binary descriptions have \(O(L)\) bits. There is a list of \(O(L)\) odd periods \(q_j\), each congruent to one modulo \(d\), all in one interval of length \(O(n^2/d+d)\) near \(64n\sqrt K/d\), with the following properties.

* For either period \(d\) or any written \(q_j\), the full residue of \(W\) at that period has an exact sampler in expected \(\operatorname{poly}(L)\) bit work. The same holds at the native period \(R\).
* An observation of just **two affine half-interval bits of the same timestamp** at periods \(d,q_j\) suffices for a complete verified factorization using \(O(L\log(2L))\) observations in expectation and polynomial additional bit work. Each bit has a written unit stride and a written rotation computed before the draw. Returning only whether the two bits agree suffices. The periods, two relative rotations per period, and trial counts can all be fixed before a batch.
* The bit at \(d\) is a function of the native anchor \([W]_R\). Thus one sufficient extension of the full native record is a single written affine half-interval bit at the second clock on its **existing anchor**. An independently restarted second clock has a different joint law.

Here \([x]_a\) is the representative in \([0,a)\). A half-interval bit of phase \(x\) records whether \([x]_1<1/2\). This convention defines the bit at both endpoints, including for odd clock periods. Finitely many small inputs can be handled directly throughout.

## A pair of clock periods for each dyadic frequency

Put \(t=\lfloor\sqrt K/(64n)\rfloor\). For \(1\le j\le L\), take \(q_j\) to be a nearest integer congruent to one modulo \(d\) to
\[
                  \frac K{d(t+2^{-j})},\qquad A_j=dq_j .
\]
Integer division computes each period. For large inputs \(32n\sqrt K\le A_j\le128n\sqrt K\). Rounding changes \(A_j\) by at most \(d^2/2\), whence
\[
        \left|K/A_j-t-2^{-j}\right|\le C d^2/n^2 .                    \tag{1}
\]
Over the whole range of \(j\), the unrounded second period changes by at most \(K/(dt^2)=O(n^2/d)\). Its distance from \(64n\sqrt K/d\) is also \(O(n^2/d+d)\) by the same estimate for the floor in \(t\).

For \(q=q_j\), write \(s=(q-1)/d\). Since \(q=ds+1\), \(s\) is a unit modulo \(q\). There is an exact identity on the circle,
\[
                    W/d-sW/q = W/(dq).                                 \tag{2}
\]
The circular distance between \(W/A_j\) and \(B/2^j\) therefore has expectation at most
\[
           \frac{\mathbb E|W-KB|}{A_j}
                 + B\left|K/A_j-t-2^{-j}\right|
             \le \frac1{32}+C d^2/n .                                  \tag{3}
\]
This uses \(tB\in\mathbb Z\), the variance bound, and \(B<n\). There is no pilot selection or favorable residue assumption.

## Reading the two half-intervals

Let \(f(x)\) be \(+1\) on the first half-circle and \(-1\) on the second, and put \(T(x)=1-4\|x\|_{\mathbb T}\). Choose \(\rho\in\{0,1/4\}\). Draw a public rotation \(H_0\) uniformly from the grid of denominator \(4dq_j\), independently of the waiting path. Return the product of the signs
\[
          f(W/d+H_0-\rho)\, f(sW/q_j+H_0).
\]
Each mark requires only its indicated timestamp residue. Conditional on \(W\), its mean over the rotation is exactly \(T(W/A_j-\rho)\). Indeed the two translated half-circles disagree on length twice the circular distance between their initial points. Every discontinuity of the product in the rotation lies on the written grid, and it takes its right-hand value at each grid point. Thus the finite average equals the circle integral. By (3) and the Lipschitz constant four, the mean is within \(1/8+O(d^2/n)\) of \(T(B/2^j-\rho)\), at most \(1/6\) for sufficiently large \(n\).

Estimate each of the two means at every \(j\) by \(C_0\log(2L)\) independent observations, with independent rotations. Hoeffding's inequality and a union bound give, simultaneously with probability at least \(0.95\), errors from the two true means at most \(1/8\). To recover the next bit of \(B\), suppose \(b=B\bmod 2^{j-1}\) is already known, starting with zero. The two possible phases at this step are \(x=b/2^j\) and \(x+1/2\). The two vectors of proposed readings are opposites since \(T(x+1/2)=-T(x)\). Also \(|T(x)|+|T(x-1/4)|=1\), by the piecewise linear formula on quarter intervals. One of the coordinates has absolute value at least \(1/2\), greater than the combined estimation and approximation errors. Choose the alternative whose sign in this coordinate matches the estimate. Induction recovers all of \(B<n<2^L\). The only adaptation here is in decoding stored estimates.

Restart a batch if its decoded candidate lies outside \(1\le B<n\). For an in-range candidate the usual modular squaring ladders with independent random units split every remaining composite of at least two distinct prime bases with constant probability per attempt if the candidate equals \(B\). Perfect powers and primality are handled directly. Use capped attempts at each node, verify every final prime and the product, and restart the batch on failure. With \(O(\log(2L))\) attempts per composite node the true candidate completes the tree with constant probability, giving the stated expected costs even if an inaccurate batch proposes a wrong exponent. [Verified complete factorization from a multiple of the totient](native-unit-trials-and-finite-pilot-factor-recovery.md#recovering-a-period-and-factoring-the-same-input)

## Exact separate clock laws

For \(a=d,q_j,R\), put \(p_a(z)=\Pr(W\equiv z\bmod a)\). Fourier inversion for a sum of \(K\) independent positive geometric variables gives
\[
 \max_z |a p_a(z)-1|
    \le \sum_{h=1}^{a-1}
       [1+4B(B-1)\sin^2(\pi h/a)]^{-K/2}
    \le a\exp[-cK\min(1,B^2/a^2)] .                                   \tag{4}
\]
The last inequality uses \(B\ge2\), the smallest nonzero circular frequency, and an absolute lower bound for \(\log(1+x)/\min(1,x)\). On every input \(B\ge n/(L+1)\), since the \(i\)-th distinct prime divisor is at least \(i+1\). For the largest period \(q_j\), the exponent in (4) is at least \(c' d^2/(L+1)^2\gg L^2\). The smaller choices \(d,R\) satisfy the same bound for large \(n\), since \(R\ll q_j\). Here \(a\) is polynomial in \(n\), so the right-hand side is at most \(\exp(-c''L^2)\).

Use a gate \(\eta=2^{-\lfloor L\sqrt L\rfloor}\), with the exponent obtained by integer square root. For large \(n\), (4) is at most \(\eta/2\). On closure return a uniform residue. On opening, completely factor by trial division and compute the table of the one-wait distribution in the cyclic ring of length \(a\): at \(z\) its mass is
\[
  \frac{(1-1/B)^{[z-1]_a}}{B[1-(1-1/B)^a]} .
\]
Its cyclic convolution power \(K\) gives exactly \(p_a\). The base table has a common denominator of \(O(a\log B)\) bits. Every convolution can use a common denominator, so all integer entries throughout exponentiation by squaring have \(O(Ka\log B+1)\) bits if the final unused squaring is omitted. The table, elementary factorization and exact rational categorical draw all cost at most a polynomial in numerical \(n\) in expectation. On this branch draw from the table with entries \(a^{-1}+(p_a(z)-a^{-1})/\eta\), all positive by (4). The mixture gives the exact physical marginal. The gate probability pays the numerical computation, leaving polynomial expected work in \(L\). Every requested affine half-interval bit follows by processing this single-clock output, including for a rotation supplied by the caller. Shared rotations can also be generated without hidden data.

For two freshly independent clocks with the same public rotation, (4) compares the respective timestamp laws to independent uniforms before either affine bit is evaluated. In the joint observation above, identity (2) instead retains the unknown mean phase to the error (3). The receiver identifies the additional same-timestamp operation precisely. Acquiring that operation within the quarter-exponent budget remains open.
