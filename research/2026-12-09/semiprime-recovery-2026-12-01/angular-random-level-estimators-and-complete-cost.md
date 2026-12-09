# Random levels for the acquired angular readings

This note tests expected-work randomization on the actual primitive angular reading. It proves a limitation for one precisely specified sampled-increment estimator. It also records a different, still-open possibility using deterministically evaluated local integrals. Neither conclusion is a general lower bound for randomized factoring.

Use the notation and the rational-node evaluator of [the primitive angular source](primitive-angular-readings-and-the-factor-coefficient.md):
\[
 H=\lceil\sqrt N\rceil,\quad
 a_h=(h/H)W(h/H),\quad
 F_h(u)=\mathbf1_{(\lfloor hu\rfloor,h)=1}e(N\lfloor hu\rfloor/h),
 \qquad P_H(u,z)=\sum_{h\ge1}a_hF_h(u)e(hz).
\]
Here \(N=pq\) is an odd balanced semiprime, and \(C_H(z)=\int_0^1P_H(u,z)\,du\). The source proves that \(C_H\) has bounded size and nonvanishing coefficients at the factors. Its rational-angle evaluator costs polynomial work in the *numerical* denominator, as well as the precision and input bit lengths. That cost remains part of every construction below.

## What single-term randomization actually requires

The general device is classical; see Rhee and Glynn, *Unbiased Estimation with Square Root Convergence for SDE Models*, §2, especially (10), for the single-term estimator and its distinction from a coupled sum. [Primary paper](https://web.stanford.edu/~glynn/papers/2015/RheeG15.pdf)

Suppose an actual sequence of finite approximations has increments \(\Delta_\ell\), complete expected evaluation costs \(K_\ell\ge1\), and **uncentered** second moments \(V_\ell=\mathbb E|\Delta_\ell|^2\). Independently choose a level with probabilities \(p_\ell>0\), and return \(\Delta_L/p_L\). Then
\[
 \mathbb E K_L=\sum_\ell p_\ell K_\ell,
 \qquad
 \mathbb E|\Delta_L/p_L|^2=\sum_\ell V_\ell/p_\ell.
\]
Both quantities can be finite exactly when
\[
 S=\sum_\ell\sqrt{V_\ell K_\ell}<\infty.
\]
Cauchy--Schwarz proves necessity on finite partial sums. For sufficiency, omit identically zero increments and set
\(A=\sum\sqrt{V_\ell/K_\ell}\), \(p_\ell=A^{-1}\sqrt{V_\ell/K_\ell}\). Since \(K_\ell\ge1\), \(A\le S\); the two expectations are \(S/A\) and \(AS\). Also \(\sum\mathbb E|\Delta_\ell|\le S\), justifying interchange. Unbiasedness still requires the approximation means to converge to the intended integral. Rounded finite computations must be included in those approximations with errors tending to zero.

This is an existence criterion, not an acquired sampler for probabilities involving unknown moments. Computable bounds and an explicit, paid level distribution are needed. Finite \(S\) alone says nothing about its dependence on \(N\). For instance, the usual sufficient mean-square invoice includes \(\epsilon^{-2}S^2\), plus the initial and level-sampling work. A random *sum* of increments has additional covariance terms and requires a separate analysis.

## Dyadic means and sampled increments

Set \(\mu_\ell(z)=2^{-\ell}\sum_{j=0}^{2^\ell-1}P_H(j/2^\ell,z)\). For a grid denominator \(q\), the coefficient multiplying \(a_he(hz)\) is exactly
\[
 m_q(h)=\frac1q\sum_{n=0}^{h-1}
 \left(\left\lceil\frac{q(n+1)}h\right\rceil-
       \left\lceil\frac{qn}h\right\rceil\right)
 \mathbf1_{(n,h)=1}e(nN/h).
\]
Each counting discrepancy from \(q/h\) has magnitude at most one. Hence
\[
 |m_q(h)-c_h(N)/h|\le h/q,
 \quad \|\mu_\ell-C_H\|_\infty\ll H^2/q,
 \quad \|\mu_\ell-C_H\|_2^2\ll H^3/q^2.
\]
The weighted sums converge absolutely, so these imply convergence for each fixed input. They do not give quarter-cost convergence at a quarter-sized denominator.

For \(Q=2^\ell\), take \(J\) uniform modulo \(Q\) and \(K\) uniform modulo \(Q/2\), with **any joint distribution fixed across the outer labels \(z\)**. Consider
\[
 D_\ell(z)=P_H(J/Q,z)-P_H(2K/Q,z).
\]
Its mean is \(\mu_\ell-\mu_{\ell-1}\). No independence between the two angles is imposed. The floor-parent choice \(K=\lfloor J/2\rfloor\) is included.

We claim, uniformly over these couplings,
\[
 \int_0^1\operatorname{Var}(D_\ell(z))\,dz
 \ge cH/Q-CQ^4\sqrt H. \tag{1}
\]
To prove this, project onto odd Fourier rows \(h\ge3\), which can only decrease the integrated variance. For nodes \(j,k\), let
\[
 G_{jk}=\sum_{\substack{h\ge3\\h\text{ odd}}}
 a_h^2F_h(j/Q)\overline{F_h(k/Q)}.
\]
The node zero contributes nothing. All diagonal entries are nonnegative, and
\[
 G_{Q/2,Q/2}=\sum_{\substack{h\ge3\\h\text{ odd}}}a_h^2=\Theta(H),
\]
since \(\gcd((h-1)/2,h)=1\).

The off-diagonal entries are small enough uniformly in the nodes. Fix distinct nonzero \(j,k\) and an odd residue \(h\equiv u\pmod Q\). The residues \(r_j=ju\bmod Q\), \(r_k=ku\bmod Q\) are nonzero and distinct. Because \(\gcd(h,Q)=1\),
\[
 \gcd(h,\lfloor jh/Q\rfloor)=\gcd(h,r_j).
\]
Both primitive gates are therefore constant on progressions of modulus
\(M=\operatorname{lcm}(Q,r_j,r_k)\), with \(Q\le M\le Q^3\). Across all initial residues there are at most \(Q^3\) progression classes. Apart from a constant phase, a class contributes the phase \(e(\beta N/h)\), where
\(\beta=(r_k-r_j)/Q\) and \(Q^{-1}\le|\beta|<1\).

On \(Y\le h<2Y\), parameterize a class by \(h=h_0+Mv\). The second-derivative estimate used in the [quotient evaluator's Gram calculation](integer-quotient-phases-and-optimal-signed-filter.md) gives
\[
 \ll \sqrt{|\beta|N/Y}
       +\frac{Y^{3/2}}{M\sqrt{|\beta|N}}+1.
\]
Partial summation applies because \(a_h^2\), and its variation on a dyadic block, have a fixed polynomial factor times exponential decay in \(Y/H+H/Y\). The sum of the displayed bounds against these weights is \(O(\sqrt H)\) per progression: use \(N\asymp H^2\), \(M\ge Q\), and \(|\beta|\ge Q^{-1}\) in the second term. Thus \(|G_{jk}|\ll Q^3\sqrt H\). We retain the weaker convenient bound \(E_Q=O(Q^4\sqrt H)\) in (1).

Write the increment's node coefficients as \(c_j=\mathbf1_{J=j}-\mathbf1_{2K=j}\). For \(Q\ge4\), the half-angle node has fine probability \(1/Q\) and parent probability \(2/Q\). Every coupling consequently satisfies
\[
 \mathbb E c_{Q/2}^2\ge1/Q,
 \qquad \operatorname{Var}(c_{Q/2})\ge1/Q-1/Q^2.
\]
Also \(\|c\|_1\le2\) and \(\|\mathbb Ec\|_1=1\), so
\[
 \sum_{j,k}|\operatorname{Cov}(c_j,c_k)|\le4+1=5.
\]
In the covariance--Gram expression for integrated variance, retain the half-angle diagonal. Every other diagonal contribution is nonnegative; all off-diagonals together have magnitude at most \(5E_Q\). This proves (1).

For \(Q=2\), the parent is zero and the half-angle coefficient is Bernoulli with variance \(1/4\). Directly, for odd \(N\),
\[
 \mu_1-\mu_0=-\frac{a_2}2e(2z)
 -\frac12\sum_{\substack{h\ge3\\h\text{ odd}}}
 a_he(hz-N/(2h)),
\]
whose squared norm is \((a_2^2+\sum_{h\ge3,\,h\text{ odd}}a_h^2)/4=\Theta(H)\). The row \(h=2\) is included; the row \(h=1\) cancels.

If \(Q=o(H^{1/10})\), (1) is at least \(c'H/Q\). In particular this holds for every \(Q=\exp(O(Q_N))\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). Even a deterministic coarse-grid baseline does not remove this variance from a following *sampled* increment. For the standard single-term estimator
\[
 X(z)=\mu_{\ell_0}(z)+D_L(z)/p_L,\qquad L>\ell_0,
\]
conditional variance implies
\[
 \int\operatorname{Var}X\ge
 \sum_{\ell>\ell_0}p_\ell^{-1}
 \int\operatorname{Var}D_\ell.
\]
Its first random increment therefore retains the lower bound. Independent repetitions reduce this mean-square error by their number, so quarter many repetitions do not give bounded label-averaged mean-square error. This statement grants the point evaluations and coarse baseline their existing paid algorithms; making expensive levels rare cannot remove the displayed variance.

The calculations can be made with finite row cutoffs \(T=CH(b+\log H+1)\) and sufficiently accurate rational readings. The exponentially decaying tails and polynomial guard bits make the errors negligible relative to (1). No exact real-number or integration oracle is being used. The argument does **not** cover couplings depending on \(z\), deterministic-level roulette, arbitrary control variates, correlated sums of levels, or recovery guarantees that do not require this mean-square approximation.

## Deterministically computed local integrals remain a different case

The source also pays for the mean \(I_V(z)\) under the wrapped exponential density
\[
 \rho_\lambda(u)=\frac{\lambda e^{-\lambda u}}{1-e^{-\lambda}},
 \qquad \lambda=H/V.
\]
For \(V\ge H\), \(\|\rho_\lambda-1\|_\infty=O(\lambda)\). Since \(\sum a_h=O(H)\) and \(\sum a_h^2=O(H)\), this gives
\[
 \|I_V-C_H\|_\infty=O(H^2/V),\qquad
 \|I_V-C_H\|_2=O(H^{3/2}/V).
\]
The removable value of \(\rho_\lambda\) at zero is one, and it is analytic for \(|\lambda|<2\pi\), uniformly for \(0\le u\le1\). Fixed-order Richardson combinations at widths \(V,2V,\ldots\) can therefore cancel successive powers of \(\lambda\). Order \(r\) has pointwise bias \(O_r(H(H/V)^r)\).

Starting at \(V\asymp H\), choose \(r\) large enough relative to the fixed polynomial degree in the acquired numerical-\(V\) evaluator. Geometric random levels then meet the finite-work, finite-variance criterion, with summable rounding errors. This observation is not an improved factoring bound: the certified invoice still contains a numerical power of \(H\), including the initial range of widths. Finiteness for each fixed \(N\) is insufficient for the desired asymptotic complexity.

It would be incorrect to exclude extrapolation at \(V\ll H\) merely because individual readings have large second moments. The exact coefficient of row \(h\) in \(I_V\), before its factor \(a_he(hz)\), is
\[
 c_{V,h}=(1-q_h)\sum_{d\mid h}\frac{\mu(d)}{1-(q_ht_h)^d},
 \qquad q_h=e^{-H/(Vh)},\quad t_h=e(N/h).
\]
This follows by expanding the primitive gate in the absolutely convergent geometric series. It is an identity, not a supplied factorization algorithm for \(h\). For prime \(h\), it becomes
\[
 c_{V,h}=\frac{(1-q_h)(q_ht_h-q_h^h)}
 {(1-q_ht_h)(1-q_h^h)}.
\]
Away from the resonances, these coefficients have genuine cross-level cancellations. Near \(t_h^d=1\), the expansion is nonuniform. For any finite combination, the exact squared error is
\[
 \sum_{h\ge1}a_h^2
 \left|\sum_j\alpha_jc_{V_j,h}-c_h(N)/h\right|^2.
\]
An adequately small bound for this complete expression, together with an explicit expected-work schedule, has not been obtained at quarter-sized widths. No cross-level terms have been dropped. That is the remaining question for this particular deterministic-integral alternative, not an asserted obstruction to all randomized methods.

The calculations above used no factoring instances or empirical source runs. The expected all-fixed-input \(L_N[1/4,O(1)]\) goal remains unmet.
