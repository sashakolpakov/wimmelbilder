# Interval bits of relative generator scales at a squared semiprime

Let \(n=M^2\), where \(M=pq\) is a squarefree product of two distinct odd primes, without a supplied factorization. Use the critical line and independent-generator experiment of the [quadratic bank](two-quadratic-observations-of-independent-generators-on-one-critical-line.md). The forms are \(Q_i=u_i^2+c_iv_i^2\), with \(c_1,c_2,c_1-c_2\) units modulo \(n\). Condition on the actual line count
\[
                 K=\#\{\ell\mid M:\ell\mid v\}=1.
\]
The pair \((Q_1,Q_2)\) under this condition is already acquired in polynomial expected bit work by the [count sampler](counting-positive-depth-components-in-a-quadratic-generator-bank.md). The two actual generators have a unique unit ratio \(z_2=\lambda z_1\). Put \(T=\lambda^2\bmod n\).

After seeing the entire pair, one may supply a unit \(A\bmod n\), an offset \(B\), and a cyclic interval \(I\) of canonical residues modulo \(n\). There is an exact polynomial-expected-bit algorithm returning the actual conditional bit
\[
                       \mathbf1_{[AT+B]_n\in I}.             \tag{1}
\]
Consequently the pair and this one chosen bit have their correct physical joint law. The same is true of a Bernoulli observation whose conditional success probability given the physical scale is \((1+\operatorname{Re}e_n(hT))/2\), or \((1+\operatorname{Im}e_n(hT))/2\), whenever \(\gcd(h,M)=1\). Here \(e_n(x)=\exp(2\pi i x/n)\). These are returned coins, not returned phase values. The interval or frequency may depend on the observed pair.

The proof uses the extra prime-power digit. It does not claim the same source at the squarefree modulus \(M\), nor an arbitrary nonunit affine multiplier, nor relative conditioning on a very rare returned bit. The two-output bank and count publications are unchanged.

## The exact local conditional law

First trial-divide \(M\) by all primes at most \(1024\). If a factor is found, both bases are known. Also compute \(\gcd(Q_i,M)\). In the middle sector a nonunit value occurs only at the depth-zero prime, because both quadratic values are unit squares at the positive-depth prime. A nontrivial gcd therefore gives a proper factor. Such inputs can be handled directly with the supplied-factor conditional law below, including its constant-sized exceptional primes. The rest of the proof assumes that both values are units and both primes exceed \(1024\).

Suppose the positive-depth prime is \(p\), and the depth-zero prime is \(q\). Write \(R=Q_2/Q_1\bmod n\). At the first component the line is \(R_p(1,t)^t\) with \(p\mid t\), so \(t^2=0\bmod p^2\). Hence
\[
                             T=R\pmod {p^2}.                \tag{2}
\]
At the other component the common line is \(R_q(s,1)^t\), with \(s\) uniform modulo \(q^2\). Let \(\sigma_i=\chi_q(Q_i)\). Conditional on the observed unit values, its allowed residue classes are
\[
 \mathcal A_q=\{s_0\bmod q:\chi_q(s_0^2+c_i)=\sigma_i, i=1,2\}.
\]
Its size \(N_q\) is exactly the four-sign count in the bank source, computed from the elliptic trace of \(y^2=x(x+c_1)(x+c_2)\). Every allowed slope has exactly four compatible pairs of unit generator scales, including all higher digits. Thus the posterior slope is uniform on the \(qN_q\) lifts of \(\mathcal A_q\). In this posterior,
\[
                  T=F_q(s):=R\frac{s^2+c_1}{s^2+c_2}\pmod {q^2}.
                                                                  \tag{3}
\]
All indicated denominators are units on the allowed classes.

For \(s_0\ne0\),
\[
                 F_q'(s_0)=\frac{2Rs_0(c_2-c_1)}{(s_0^2+c_2)^2}
                                \not\equiv0\pmod q.
\]
Consequently its \(q\) slope lifts produce a uniform coset \(T=F_q(s_0)\bmod q\) among the residues modulo \(q^2\). Combining this with (2) gives exactly \(q\) equally spaced residues modulo \(n\), a coset of step \(p^2q=n/q\). A unit affine transformation preserves this property. Let \(C_q(s_0)\) be the number of these residues whose transformed canonical value lies in \(I\). It is computed by a constant number of integer floor operations, also when the interval wraps. With \(s=|I|/n\),
\[
                       |C_q(s_0)/q-s|\le1/q.                \tag{4}
\]
For the possible allowed class \(s_0=0\), every lift has \(s^2=0\bmod q^2\), so (3) is the single residue \(Rc_1/c_2\bmod q^2\). CRT with (2) gives a known atom \(T_0\). Put \(z_q=\mathbf1_{0\in\mathcal A_q}\), and let \(b_q\) be the interval bit of this atom when \(z_q=1\).

## A bounded unbiased probability after factor discovery

The Hasse bound in the bank source gives \(N_q\ge q/4-3\sqrt q\ge q/8\) for \(q>1024\). Choose \(s_0\) uniformly among the nonzero members of \(\mathcal A_q\), by uniform residue sampling and the two Legendre tests. Acceptance is bounded below by an absolute constant. Return the rational number
\[
        W_q=\frac{N_q-z_q}{N_q}\frac{C_q(s_0)}q
                              +\frac{z_q}{N_q}b_q.          \tag{5}
\]
Its expectation is the exact interval probability for this orientation. Moreover
\[
                    0\le W_q\le1,\qquad |W_q-s|\le9/q.       \tag{6}
\]
The exceptional class is averaged exactly rather than sampled as a rare large score. This is why the bound is pointwise on the score. Computing \(N_q\), drawing one regular residue, counting an arithmetic progression, and forming (5) all have polynomial expected bit cost in \(\log n\).

Both orientations may be compatible with the unit output pair. Let \(N_p,N_q\) be the allowed sign counts at the respective primes. Their posterior orientation weights, before normalization, are exactly
\[
 \begin{split}
 w_{p\text{ planted}}&=(2p-1)N_q\,
                   \mathbf1_{\chi_p(Q_1)=\chi_p(Q_2)=1},\\
 w_{q\text{ planted}}&=(2q-1)N_p\,
                   \mathbf1_{\chi_q(Q_1)=\chi_q(Q_2)=1}.       \tag{7}
 \end{split}
\]
Indeed the local total line weight divided by \(p\) is \(3p-1\); its positive-depth mass is \((2p-1)/(3p-1)\), and its zero-depth mass is \(p/(3p-1)\). Conditional on positive depth a prescribed unit pair of square values has probability \(4/\phi(p^2)^2\). Conditional on zero depth a prescribed unit pair has probability \(4N_p/[p\phi(p^2)^2]\). Multiplication cancels the common factors in the two orientations and gives (7). A zero weight is discarded. For any pair of positive physical probability at least one weight is positive.

Choose an orientation with (7), then its score (5). The resulting \(W\) is a polynomial-cost, supplied-factor score for the actual conditional interval probability \(P\), satisfying
\[
             \mathbb E W=P,\qquad W\in[0,1],\qquad
             |W-s|\le 9/\min(p,q).                           \tag{8}
\]
All counts and interval scores here are rational with polynomial bit length. For known small primes one can instead sample the actual conditional scale directly, using the constant-sized residue list and uniform lifts.

For completeness, the previously excluded nonunit outputs also have a direct supplied-factor conditional sampler. They determine the outside prime, say \(q\), and exactly one quadratic, say the first, is nonunit there. Choose its unit scale \(U_1\) uniformly, solve \(s^2+c_1=Q_1/U_1^2\bmod q^2\) by selecting one of the two root classes and its unique lift, and choose one of the two roots of \(U_2^2=Q_2/(s^2+c_2)\). The second right-hand side is a unit square for a compatible pair. This is a uniform parametrization of the compatible generator configurations: \(U_1\) is free and the two root choices always have the same multiplicities. At the planted prime the ratio remains \(Q_2/Q_1\). CRT completes \(T\). The roots at a known odd prime and their lifts have polynomial expected cost. Interchange the indices when the second output is nonunit. No numerical list of lifts is required.

## Exact bits with paid factor discovery

Assume the initial small-prime and output-gcd checks found no factor. Set \(R_0=1024\); the least prime then exceeds \(R_0\). Empty or full intervals are immediate. For the other intervals draw one uniform binary tape \(V\in[0,1]\). At a stage with a certified lower bound \(\min(p,q)>R\), put
\[
       \ell_R=\max(0,s-16/R),\qquad u_R=\min(1,s+16/R).
\]
Equation (8) puts \(P\) in this interval. If \(V<\ell_R\), return one; if \(V>u_R\), return zero. Otherwise trial-divide \(M\) by all integers through \(2R\), stopping at its integer square root. If no factor is found, replace \(R\) by \(2R\) and continue with the same tape. The strips are nested. The search must eventually find the smaller prime.

On finding a factor, retain the **old** strip \([\ell_R,u_R]\). Before this search both primes exceeded \(R\), so every realization of the supplied-factor score in (8) lies in this strip as well. Conditional on reaching it, the tape is uniform on the strip. Replace its unresolved comparison by a fresh coin of parameter
\[
                         \frac{W-\ell_R}{u_R-\ell_R}.        \tag{9}
\]
This is a valid probability for every score draw, including for strips clipped at zero or one. Its expectation is \((P-\ell_R)/(u_R-\ell_R)\), exactly the desired conditional comparison probability. This proves exactness without computing the interval mass itself to high relative precision. The score tapes and the comparison tapes are independent.

The search through \(2R\) costs \(O(R\operatorname{poly}(\log n))\) even with ordinary trial division. It is reached with probability at most \(u_R-\ell_R\le32/R\). There are \(O(\log n)\) stages. Hence all searches together have polynomial expected bit cost. The initial checks, the supplied-factor score and rational comparisons also have polynomial expected cost. The strip widths used in (9) have polynomial-bit reciprocals, since the search ends by \(R=O(\sqrt M)\). Exact categorical draws and root-finding at the exposed primes retain their expected bounds after conditioning on the old strip. No prime factorization is performed on every call; its occurrence is paid by the strip probability.

## Primitive-frequency phase coins

For \(\gcd(h,M)=1\), the average of \(e_n(hT)\) on any regular \(q\)-point coset above is zero:
\[
 \frac1q\sum_{j=0}^{q-1}e_n(h(T_*+j n/q))
                       =e_n(hT_*)\frac1q\sum_{j=0}^{q-1}e_q(hj)=0.
\]
Thus for a fixed orientation the exact conditional character mean is simply
\[
                         \frac{z_q}{N_q}e_n(hT_0).           \tag{10}
\]
Choose the orientation by (7), and use \((1+\operatorname{Re}[(z_q/N_q)e_n(hT_0)])/2\), or the analogous imaginary expression, as a supplied-factor probability score. It lies in \([0,1]\), has the required mean, and differs from \(1/2\) by at most \(4/q\). The same strips, now centered at \(1/2\), prove the phase-coin assertions. Rational-angle trigonometric values have polynomial-bit absolute enclosures; the polynomial-bit strip denominator in (9) allows exact lazy coin comparisons with polynomial expected precision. This does not supply a fine numerical evaluation of the unconditional character mean.

The unit restrictions identify the smoothing used in the proof. A nonunit affine multiplier such as \(A=M\) collapses each regular \(q\)-lift coset. A frequency divisible by \(M\) likewise makes its character constant there. Neither case necessarily reveals a proper factor by gcd, and neither is covered by (4) or (10). At the squarefree modulus, the regular slope has no extra lift digit at all. The unpriced additive character sums described in the count corollary therefore remain a separate issue.

Finally, one returned bit per conditional draw is not a persistent access interface to a single hidden scale. Each call samples the stated conditional law afresh. Relative refinement after conditioning on an arbitrarily small previous interval, or supplying the full actual \(T\), is not obtained here. The latter immediately factors the middle sector by the contrast in the count corollary.

The squared-modulus lift argument and the exact nested-strip implementation were checked in discussion with ROOT; the earlier original-quadratic interval source motivated the probability-score interface.


