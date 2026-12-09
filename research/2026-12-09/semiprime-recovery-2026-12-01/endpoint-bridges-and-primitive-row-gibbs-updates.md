# Endpoint bridges and primitive-row Gibbs updates for cyclic ideals

Let \(b\ge3\) be odd and \(I_0\) a supplied cyclic norm-\(b\) Hurwitz ideal. Put \(L=\lceil\log_2(2b)\rceil\), and charge the written ideal basis. The [acquired quotient coordinates and prescribed-depth refresh](cyclic-ideal-coordinates-and-prescribed-depths.md) identify ideals with primitive rows \((u,v)\bmod b\), modulo unit scaling, with \(D(I)=\operatorname N(I+I_0)=\gcd(v,b)\). Every ideal has exactly \(\varphi(b)\) primitive generators. A uniform generator at any supplied depth \(D\mid b\) is acquired without factoring \(b\). Write
\[
 C_b(D)=\#\{I:D(I)=D\},\quad Z_\theta=\sum_{D\mid b}C_b(D)D^\theta,\quad
 \pi_\theta(I)=D(I)^\theta/Z_\theta.
\]
The operations below are exact. Their stated invoices do not give the all-input \(L_b[1/4,O(1)]\) factoring target.

## 1. An endpoint bridge without normalizer evaluations

The local counts imply
\[
 C_b(D)D^2=bC_b(b/D),\qquad Z_{2-\theta}=b^{1-\theta}Z_\theta.       \tag{1}
\]
Thus a \(\pi_\theta\) draw, followed by depth reflection and a uniform refresh, gives \(\pi_{2-\theta}\). For supplied rational \(0\le\theta\le1\), put \(a=1-\theta\). Choose either the original draw or its reflected refresh with equal probabilities. The resulting proposal density is
\[
 q_\theta(I)=\frac{D(I)}{2Z_\theta}
 \left(D(I)^{-a}+b^{-a}D(I)^a\right).
\]
Accept a proposal of depth \(D\) with probability
\[
 A(D)=\frac{2b^{-a/2}}{D^{-a}+b^{-a}D^a}\le1.                     \tag{2}
\]
Arithmetic--geometric mean proves the bound. The accepted ideal law is exactly \(\pi_1\), with acceptance
\[
                  \alpha_\theta=b^{-a/2}Z_1/Z_\theta.           \tag{3}
\]
No normalizer or totient is evaluated.

If an original draw has expected bit cost \(C_\theta\), the bridge costs
\[
 \alpha_\theta^{-1}
 [C_\theta+\operatorname{poly}(L,\operatorname{bits}\theta,
                                  \operatorname{bits}I_0)].     \tag{4}
\]
Indeed (2) is \(1/\cosh(a\log(D/\sqrt b))\), with argument bounded by \(L\). Certified real evaluation and lazy fair-bit comparison implement its exact coin in polynomial expected work. Fresh attempts give (4) by the renewal identity, even when attempt cost and acceptance are correlated.

The uniform \(\theta=0\) and reflected \(\theta=2\) sources use only polynomial-size operations and gcd rejection. Since \(Z_1\ge Z_0\), their bridge costs at most \(\sqrt b\,\operatorname{poly}(L,\operatorname{bits}I_0)\). The [fractional ideal source](fractionally-tilted-quaternion-ideal-intersections.md) supplies \(\theta=1/2\) in polynomial expected work, including rare long factor searches. Since \(Z_1\ge Z_{1/2}\), that bridge costs at most \(b^{1/4}\operatorname{poly}(L,\operatorname{bits}I_0)\).

For distinct primes \(b=pq\), exactly
\[
 \alpha_\theta=
 \frac{4b^{-(1-\theta)/2}}
 {(1+p^{-(1-\theta)})(1+q^{-(1-\theta)})}.                       \tag{5}
\]
At \(\theta=1/2\), balanced inputs need \(\Theta(b^{1/4})\) attempts. Under \(\pi_1\), depths \(1,p,q,b\) are equally likely. On every odd composite, proper-depth probability is at least \(1/4\): with at least two distinct primes failure is at most \(1/2\); for \(b=p^e,\ e\ge2\), success is
\[
             \frac{(e-1)(p-1)}{(e+1)p-(e-1)}\ge\frac14.
\]
The bridge is a useful sampler with this numerical invoice.

## 2. An exact Gibbs sweep at the critical tilt

Give the finite set
\[
 \Omega_b=\{(u,v,c)\bmod b:\gcd(u,v,b)=1,\ cv=0\bmod b\}
\]
its uniform law. Each primitive row has \(D=\gcd(v,b)\) choices of \(c\), so its marginal is proportional to \(D\). Equal generator multiplicity then gives ideal marginal \(\pi_1\).

Both conditional draws are acquired:
1. Given \((u,v)\), draw \(j\) uniformly in \(0,\ldots,D-1\), and put \(c=(b/D)j\bmod b\).
2. Given \(c\), put \(d=\gcd(c,b)\), \(B=b/d\). Draw \(t\bmod d\) and \(u'\bmod b\) uniformly, put \(v'=Bt\bmod b\), and reject unless \(\gcd(u',v',b)=1\). Keep \(c\) fixed during retries.

The second proposal is uniform on its additive set. A unit \(u'\) always passes, so acceptance is at least \(\varphi(b)/b\ge(1+\log_2 b)^{-1}\). A sweep therefore costs polynomial expected bit work without factoring. A rejected test exposing a proper factor may also be used.

The row chain is reversible: stationary flow between rows \(r,r'\) is
\[
                  \sum_c\Pr(c)\Pr(r\mid c)\Pr(r'\mid c).
\]
It is irreducible and aperiodic for every odd \(b\). The choice \(c=0\), of probability \(1/D>0\), permits any primitive next row, including the original one. This proves no mixing bound. The law of \(c\) depends on the old row only through its depth; conditional on \(c\) and a next depth, the next row is uniform on that fiber. Consequently the chain projects to ideals and depths, and after any positive number of sweeps its endpoint conditional on depth is uniform.

## 3. Squarefree dynamics and the powered local formula

For a prime \(p\mid b\), let the local bit be one when \(v=0\bmod p\). At squarefree \(b\), its transition is exactly
\[
                   T_p=\frac1{p+1}
                    \begin{pmatrix}p&1\\1&p\end{pmatrix}.       \tag{6}
\]
From bit zero, \(c=0\), and a uniform primitive row has bit one with probability \(1/(p+1)\). From bit one, \(c\) is uniform modulo \(p\); only \(c=0\), of probability \(1/p\), permits bit zero, whose conditional probability is \(p/(p+1)\). CRT makes the local updates independent. Global rejection does not change this: the accepted law is the product additive law conditioned on the product of local primitivity events.

For \(b=pq\) with distinct primes, starting at depth \(1\) or \(b\), the next-sweep probability of first reaching a proper depth is
\[
 \eta=\frac1{p+1}+\frac1{q+1}-\frac2{(p+1)(q+1)}
      =\frac{p+q}{(p+1)(q+1)}.
\]
Until that event only depths \(1,b\) occur, with the same hazard at either. Thus the first proper-depth hitting time is geometric with exact mean
\[
                         \frac{(p+1)(q+1)}{p+q}.               \tag{7}
\]
For balanced primes this is \(\Theta(\sqrt b)\) sweeps and gives a \(\sqrt b\,\operatorname{poly}(L,\operatorname{bits}I_0)\) bit-work upper bound. This depth-event statement is not a lower bound for other uses of intermediate arithmetic.

For binary \(T\ge0\),
\[
 T_p^T=\frac12
 \begin{pmatrix}1+\lambda_p^T&1-\lambda_p^T\\
                 1-\lambda_p^T&1+\lambda_p^T\end{pmatrix},
 \qquad \lambda_p=(p-1)/(p+1).                                  \tag{8}
\]
Given the factors, independent local bit draws and a uniform endpoint-depth refresh give the full row law for \(T\ge1\); for \(T=0\), return the original row. Dense rational output for \(\lambda_p^T\) may require \(\Theta(T\log p)\) bits. The compact exponent descriptor instead permits absolute \(2^{-r}\) evaluation by repeated squaring with \(O(\log(T+1))\) propagation guards and polynomial work in \(r+\log(T+1)+\log p\). Lazy exact coins give a polynomial expected-bit implementation in the supplied factorization, \(L,\log(T+1)\), and ideal basis. This is the squarefree two-state formula; repeated-prime chains are not silently replaced by it.

An unfactored binary-\(T\) endpoint sampler at target cost would already factor balanced semiprimes at target cost. Start at \(D=b\) and take \(T=\lceil\sqrt b\rceil\). For the smaller prime \(p\), its flip probability
\[
 a_p=(1-\lambda_p^T)/2\ge(1-e^{-1})/2
\]
because \(T\ge p\). The other flip probability \(a_q\) lies in \([0,1/2]\), so proper-depth probability \(a_p+a_q-2a_pa_q\ge a_p\). Total-variation error at most \((1-e^{-1})/4\) still leaves constant success. Verified gcds and repetition prove this conditional reduction. Formula (8) alone does not price a joint draw over unknown factors; an explicitly costed batching operation is treated separately.

The all-input \(L_b[1/4,O(1)]\) goal remains open. No target run or numerical experiment was used.


---

## 4. An acquired binary-time endpoint sampler on every odd modulus

Here \(b\ge3\) is any odd integer, \(L=\lceil\log_2(2b)\rceil\), and \(T\ge0\) is a binary integer. A supplied primitive row \(r_0=(u_0,v_0)\bmod b\) is enough; the row operation does not require an ideal seed. If an ideal output is wanted, charge the supplied quotient coordinates from the preceding sections. There is an exact sampler for the endpoint after \(T\) complete Gibbs sweeps with expected bit work
\[
 \boxed{\bigl(1+\min\{\sqrt T,b^{1/4}\}\bigr)
       \operatorname{poly}(L,\log(T+1),\operatorname{bits}I_0).}   \tag{9}
\]
Omit the ideal-basis term for row output. This samples the endpoint, not the intervening trajectory or its first hitting time. For \(T=0\), return the supplied row. The rest of this section assumes \(T\ge1\).

### Local prime-power kernels

Write \(p^a\Vert b\), and let \(j=\min(v_p(v),a)\). The first Gibbs draw is \(c=p^{a-j}z\), with \(z\) uniform modulo \(p^j\). If \(G\) has probabilities \(\Pr(G=t)=(1-1/p)p^{-t}\), then
\[
       \ell=\min(v_p(c),a)=a-j+\min(G,j).                       \tag{10}
\]
For \(j=0\), this says \(c=0\). If \(\ell<a\), put \(r=a-\ell\ge1\). A primitive row with \(cv'=0\) has \(u'\) a unit and \(v'\) uniform among multiples of \(p^r\). Its next depth is
\[
                 j'=r+\min(G',a-r),                           \tag{11}
\]
where \(G'\) is an independent geometric variable. If \(\ell=a\), the next row is uniformly primitive, so its depth probabilities are
\[
 \Pr(j'=t)=\frac{c_{p,a}(t)}{p^{a-1}(p+1)},\qquad
 c_{p,a}(0)=p^a,\quad
 c_{p,a}(t)=(p-1)p^{a-t-1}\ (0<t<a),\quad c_{p,a}(a)=1.          \tag{12}
\]
These formulas give an explicit positive rational stochastic matrix \(K_p\) of size \(a+1\le L+1\), constructed with polynomial bit work. They agree with (6) when \(a=1\).

There is also a closed form. Set
\[
 w_0=w_a=\frac p{p+1},\qquad w_t=\frac{p-1}{p+1}\quad(0<t<a).
\]
Summing the geometric terms in (10)--(12) gives
\[
                    K_p(j,t)=w_t p^{-|j-t|}.                 \tag{12a}
\]
For an interior \(t\), the sum factors as
\(p^{-j-t}[w_t+(1-1/p)^2\sum_{r=1}^{\min(j,t)}p^{2r}]
 =w_t p^{-|j-t|}\); the two endpoints follow from the same geometric sum. Reflection \(j\mapsto a-j\) therefore commutes with \(K_p\). Its bottom row is the local uniform-ideal depth law, and its top row is the local \(\theta=2\) law. Thus one Gibbs sweep from the public row \((1,0)\) is another exact gate-free implementation of the \(\theta=2\) row law for every odd \(b\).


For an interior depth, taking the minimal value in both (10) and (11) stays at that depth with probability \((1-1/p)^2\). At \(j=0\), the stay probability is \(p/(p+1)\ge1-1/p\); at \(j=a\), a unit \(c\), of probability \(1-1/p\), forces the same depth. Therefore
\[
 K_p(j,j)\ge(1-1/p)^2,\qquad
 \theta_p:=\sum_{t\ne j}(K_p^T)_{jt}\le\min\{1,2T/p\}.          \tag{13}
\]
The second inequality uses the union bound for leaving the initial state at some step. Endpoint equality does not assert that no intervening change occurred.

Every entry is also bounded away from zero at binary scale. In one step choose \(c=0\), of probability \(p^{-j}\), then use (12). This gives
\[
      K_p(j,t)\ge\tfrac12p^{-2a},\qquad
      (K_p^T)_{jt}\ge\tfrac12p^{-2a}\quad(T\ge1).               \tag{14}
\]
The powered bound follows by stochastic averaging against the final step. In particular, both a specified endpoint depth and an off-diagonal endpoint event have nonzero probabilities with \(O(L)\)-bit logarithmic guards.

CRT makes these local endpoint laws independent. Moreover, after every positive number of sweeps the endpoint conditional on its complete depth is uniform on that depth fiber, as proved in Section 2. Consequently sampling the independent prime-power endpoint depths and then using the acquired prescribed-depth refresh gives the full endpoint row law, including for a nonuniform deterministic initial row.

### Revealing factors only on selected ranges

The [prime-size sampling source](../sampling-product-congruences-by-prime-size.md) supplies the following deterministic opened-range operation. For a dyadic range \([R,2R)\), all prime divisors of \(b\) in that range, with their full exponents, can be found in
\[
                 \min\{\sqrt R,b^{1/4}\}\operatorname{poly}(L)  \tag{15}
\]
bit work. Its factorial product/remainder trees find every prime divisor up to \(2R-1\) in \(\sqrt R\operatorname{poly}(L)\); alternatively, running through \(\lfloor\sqrt b\rfloor\) factors all of \(b\) in \(b^{1/4}\operatorname{poly}(L)\). Removing prime powers and restarting at most \(L\) times is charged. A range search may reveal smaller primes as well; this extra information is not used to change any other range's random draw.

Compute \(D_0=\gcd(v_0,b)\). For each \(R=2^w\), \(1\le w\le\lfloor\log_2 b\rfloor\), independently open a rational gate with probability
\[
                   h_R=\min\{1,2LT/R\}.                        \tag{16}
\]
On a closed gate all local depths in the range remain at their initial values, without identifying those primes. On an open gate run (15), and let the revealed primes be \(p_1,\ldots,p_s\). Compute their exponents, initial depths \(j_i=v_{p_i}(D_0)\), and the powered rows from (10)--(12). The desired probability of some endpoint change in this range is
\[
             w_R=1-\prod_{i=1}^s(1-\theta_{p_i})
                 \le\min\{1,2LT/R\}=h_R.                      \tag{17}
\]
Use the positive first-change expansion to evaluate \(w_R\). With probability \(w_R/h_R\), sample the independent endpoint depths conditional on at least one change; otherwise leave the range unchanged. An empty revealed range returns unchanged exactly. For a nonempty range, choose its first changed prime with weights
\[
       \theta_{p_i}\prod_{h<i}(K_{p_h}^T)_{j_hj_h}.
\]
Earlier primes stay fixed, the selected prime uses its off-diagonal categorical row, and later primes use their full powered rows independently. This is a direct conditional draw, with no rejection until a rare change.

The unconditional range law is precisely the product endpoint law, including its unchanged outcome. Independent gates give the correct law across ranges. Form the written divisor
\[
                 D_T=D_0\prod_{p\ {\rm changed}}p^{j'_p-j_p},   \tag{18}
\]
using exact integer divisions when an exponent decreases. Finally draw a uniform primitive row at depth \(D_T\), holding that depth fixed during retries. This last operation is polynomial expected work without factoring: with \(E=b/D_T\), draw \(t\in U(E)\) and \(u\bmod b\) with \(\gcd(u,D_T)=1\), and put \(v=D_Tt\bmod b\). When \(E=1\), take \(t=0\). Each unit rejection costs polynomial expected work. The output consists of two \(O(L)\)-bit residues; an ideal basis is reconstructed through the supplied fixed-dimensional coordinates if requested.

### Certified powering, exact coins, and the expected invoice

No dense rational denominator of \(K_p^T\) is formed. Round the nonnegative entries of \(K_p\), and each matrix product, downward to a dyadic grid. The rounded matrices are substochastic. In maximum row \(\ell_1\) norm, product error is at most the sum of operand errors plus \((a+1)\) rounding units. Binary powering therefore has error at most \(C T(a+1)2^{-q}\), while using only \(O(\log(T+1))\) matrix products. Taking
\[
 q=r+\lceil\log_2(T+1)\rceil+\lceil\log_2(a+1)\rceil+O(1)       \tag{19}
\]
provides absolute \(2^{-r}\) enclosures in work polynomial in \(L,\log(T+1),r\). Downward bounds plus the proved error give certified upper bounds. Compute each change probability as the sum of off-diagonal entries, rather than subtracting a nearly-one diagonal entry.

The product of the local floors in (14) is at least \(2^{-\omega(b)}b^{-2}\). Thus positive first-change weights, their normalizing sums, and off-diagonal categorical probabilities require only \(O(L)\) extra guard bits. Exact comparisons with independent uniform binary expansions implement all resulting coins by successive refinement. Their ambiguity probabilities decrease geometrically, so the expected bit work is polynomial. The factor-search gates themselves are rational coins. This is an exact sampler with expected work, not a deterministic worst-case running-time bound.

Put \(A=2LT\) and \(B=b^{1/4}\). The expected search cost in one range is bounded by its gate probability times (15). The elementary inequality
\[
 \min\{1,A/R\}\min\{\sqrt R,B\}
                  \le\min\{\sqrt A,B\}                         \tag{20}
\]
holds by separating \(R\le A\) and \(R>A\). There are \(O(L)\) ranges. Polynomial factors absorb the \(\sqrt L\) in \(\sqrt A\), the local matrix work, and all exact-coin guards, proving (9). Every long opened search is counted even when it produces an unchanged endpoint.

At binary time \(T\asymp\sqrt b\), this invoice is \(b^{1/4}\operatorname{poly}(L)\), not the all-input subexponential quarter-exponent target. It is nevertheless an acquired endpoint batching operation on unfactored moduli. It does not acquire a whole path, a survival scalar, or an endpoint conditioned on useful factor exposure. The rare-range batching was independently identified by the analytic supplier reviewer and the companion; the root and beta support reviewer checked the prime-power extension and endpoint-fiber reduction. No arithmetic target run was used.


## 5. An all-input conditional fast-forward receiver

This receiver needs no ideal seed. Preprocess even inputs and primes, and start at the public row \((1,0)\). For \(p^a\Vert b\), put \(n=a+1\). Local stationary weights are proportional to \((1,1-1/p,\ldots,1-1/p,1)\). The kernel is positive semidefinite because it is a two-block Gibbs kernel. Every neighboring transition is at least \(4/(9p)\), by (12a), and every stationary probability is at least \(2/(3n)\). Its Dirichlet form dominates
\[
 \frac{8}{27pn}\sum_{j=0}^{a-1}(f(j+1)-f(j))^2.
\]
The variance is at most \(n/2\) times this sum without its prefactor, by telescoping pairwise differences. The gap is at least \(16/(27pn^2)\), hence at least \(1/(100pn^2)\).

The kernel is monotone. Couple it by first taking \(r=\max(j-G,0)\); for \(r\ge1\), output \(\min(r+G',a)\). At \(r=0\), output zero with probability \(p/(p+1)\), otherwise \(\min(1+G',a)\). This is below the \(r=1\) output with shared variables. The top-started chain therefore dominates stationarity at every time.

Take the binary integer
\[
                 T=100\lceil\sqrt b\rceil(L+1)^3.              \tag{21}
\]
Let \(p\) be the least prime divisor. Then \(p\le\sqrt b\), \(n\le L+1\), and the \(L^2\)-to-total-variation estimate bounds this marginal's error by
\(\tfrac12\sqrt n\,e^{-T/(100pn^2)}<1/16\); odd composite inputs have \(L\ge4\). If \(a\ge2\), stationary interior mass is at least \(1/4\), so an interior depth occurs with probability at least \(3/16\), forcing a proper global divisor. If \(a=1\), depth zero at \(p\) has probability at least \(7/16\). Another prime exists, and its depth stays positive with probability at least \(1/2\), by monotonicity and its stationary endpoint weight. CRT independence gives proper global depth with probability at least \(7/32\).

Thus every odd composite has proper-depth probability at least \(3/16\) at (21). Endpoint total-variation error at most \(1/32\) preserves constant success. Verify the gcd, repeat, and recurse with primality testing. An endpoint supplier with all-input \(L_b[1/4,O(1)]\) cost at this binary time would give factoring at that cost up to polynomial factors. The acquired source (9) instead costs \(b^{1/4}\operatorname{poly}(L)\) in expectation here; this receiver does not improve that invoice.

ROOT proposed this all-input refinement; the beta support and convex-integer reviewers independently checked the comparison, coupling and success bound. The exact batch, bridge and Gibbs sweep are acquired; the all-input subexponential quarter-exponent target remains open.
