# A bounded Pell search and the height it needs on balanced inputs

Fix a product $N=pq$ of distinct odd primes. Call a root of one modulo $N$ mixed if it has opposite signs at the two primes. The arguments below concern the existence of mixed Pell solutions for a fixed input. Only the density estimate uses a primary counting theorem.

## A deterministic existence criterion

Let $B,T$ be positive integers. For every $1\le c\le B$, put $D=cN$, skip squares, and inspect the convergents of $\sqrt D$. For each positive numerator and denominator $x,y$, test

$$
x^2-Dy^2=1,\qquad x+y\sqrt D\le 2^T,\qquad 1<\gcd(x-1,N)<N .
$$

This finds a factor through the specified test if and only if such a triple $c,x,y$ exists. Indeed a Pell solution in positive integers is reduced and satisfies

$$
\left|x/y-\sqrt D\right|=\frac1{y^2(x/y+\sqrt D)}<\frac1{2y^2}.
$$

It is therefore a convergent. Its denominator is less than $2^T$. The Fibonacci lower bound for convergent denominators makes $2T+2$ a sufficient upper index, with indices starting at zero. Stop a run when its numerator exceeds $2^T$. The partial quotients are at most $2\lfloor\sqrt D\rfloor$, so the final overshoot still has $O(T+\log(2D))$ bits. The height test is an integer comparison obtained by checking $x\le2^T$ and squaring $2^T-x$. All failures are included in the bound

$$
 B(T+1)\operatorname{poly}(T+\log(2BN))
$$

on bit work. There is no restriction on the factorization of $c$, or on $cN\bmod 8$. In particular, for $n=\log N$, $Q=n^{1/4}(\log n)^{3/4}$, numerical caps $B,T\le\exp(O(Q))$ fit the quarter budget. A uniform existence proof at these caps would suffice on this semiprime domain.

Equivalently one seeks a mixed integer $x>1$ with $x+\sqrt{x^2-1}\le 2^T$ and $\operatorname{sf}((x^2-1)/N)\le B$, where sf denotes the positive squarefree part after removing a maximal square. This equivalence follows by taking that squarefree part as $c$. It is a criterion for the proof. The continued-fraction search does not compute squarefree parts of candidate traces. For instance, if $p\equiv5\pmod{24}$ and $q=(4p+1)/3$ is also prime, $c=3, x=8p+1, y=4$ works because $x-1=8p, x+1=6q$. This identity gives no coverage estimate.

For the narrower previously used prime sampler, a single supported good helper below a chosen regulator cap also gives a quantitative probability. With the notation $P=(10^6(n'+3))^{64}$, $b_P=\lceil\log_2P\rceil$ and $n'=\lceil\log_2N\rceil$ of the mixed-sign helper note, a prescribed eligible prime strictly below $P$ is drawn and accepted on its first raw proposal with probability at least $d=(P-1)/(b_P P^3)$. This follows directly from the rational acceptance coin and the uniform integer draw. For any supported helper, the first proposals of its one or two samplers and the prescribed branch consequently have joint probability at least $d^2/2$. For ordinary field goodness and a regulator cap, existence on that support therefore gives inverse-polynomial mass. Existence for every input remains the arithmetic question. Adding a ray-modulus gate requires its separate conditional estimate. The deterministic search above needs only the ordinary mixed sign.

## How short can the search horizon be?

Let $X\to\infty$, $n=\log X$, and $Q=n^{1/4}(\log n)^{3/4}$. Consider products of distinct primes in $[\sqrt X,\sqrt{2X})$. Fix $A>0$, let $B=\lfloor e^{AQ}\rfloor$, and let $E$ be the set of these products for which some $c\le B$ has a positive, nontrivial Pell solution of natural logarithmic height $\log(x+y\sqrt{cN})\le T$. This counts all signs.

For large enough $X$, $B<\sqrt X$. Write $c=s^2u$ with $u$ squarefree. The integer $w=uN\in[X,2BX)$ is squarefree, and a solution for $cN$ yields $x^2-w(sy)^2=1$ at exactly the same height. Its least positive Pell unit $\varepsilon_w>1$ thus satisfies $\varepsilon_w\le e^T$. The two primes of $N$ are precisely the prime divisors of $w$ at least $\sqrt X$. Hence a single $w$ can arise from only one input $N$. This injectivity after selecting one witness per input permits a count in one range of radicands.

Use the stated Proposition 8.1 of [Diao's preprint](https://arxiv.org/html/2610.28001v1#S8.SS1). On a dyadic interval $[Y,2Y)$ it bounds the number of squarefree $w$ with $\varepsilon_w\le w^\theta$ by $O(Y^{1-2c_0/\theta^2})$, uniformly for $3\le\theta\le c_0\sqrt{\log Y/\log\log Y}$. Choose $\theta=\max(3,T/n)$. Then $e^T\le w^\theta$ throughout the range. If the upper parameter restriction holds at $X$, it holds on all the required dyadic blocks. Summing the bounds for $Y=X,2X,\dots<2BX$ gives

$$
 |E|\ll BX\exp(-2c_0 n/\theta^2).
$$

The prime number theorem gives $\gg X/n^2$ distinct input pairs. Take $T=k_A n^{3/2}/\sqrt Q$ with $0<k_A^2\le c_0/(A+1)$. The parameter restriction holds eventually because $\log n/Q\to0$. The fraction of inputs in $E$ is at most

$$
 O\!\left(n^2\exp\big((A-2c_0/k_A^2)Q\big)\right)
 = \exp(-\Omega_A(Q)).
$$

This extends the earlier polynomial-multiplier estimate to all multipliers through $e^{AQ}$, including nonsquarefree ones. At this particular logarithmic height almost every input in the stated balanced family has no witness even before imposing the mixed-sign condition. The full quarter budget allows the much larger logarithmic height $e^{O(Q)}$. Existence or an effective substitute in that range remains open. The density statement imports Proposition 8.1 and does not independently prove it.

Previous local arguments supply the mixed-sign helper law, the dense Pell readout and the polynomial-multiplier comparison. [Helper sampler](/Users/sasha/rumor/wimmelbilder/notes/real-fundamental-unit-mixed-sign-helper-source.md) · [Constructive Pell bounds](/Users/sasha/rumor/semiprime-recovery-2026-12-01/halving-large-regulator-continuation-2026-12-03/evidence/9f0c97d17005-constructive-helper-pell-caps-and-good-field-gates.md) · [Prior density estimate](/Users/sasha/rumor/semiprime-recovery-2026-12-01/low-regulator-prevalence-2026-12-03/polynomial-helper-global-upper.md)
