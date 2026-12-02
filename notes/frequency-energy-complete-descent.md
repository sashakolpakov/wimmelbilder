# Expected bit work of the broad-band descent at cutoff ratio 41/10

Let $`n=\operatorname{bitlength}(N)`$, $`m_b=\operatorname{bitlength}(n)`$,
$`D=\log N/\log\log N`$, and $`\Lambda=D^{1/3}\log\log N`$.
On the arithmetic inputs of the [pinned joint descent](joint-parameter-complete-descent.md) and the [bounded small-prime recovery argument](bounded-smooth-complete-descent.md), one fixed algorithm on input $`N`$ has expected bit cost

```math
 \exp\!\left[\left(\frac{15}{\sqrt[3]{24}}+o(1)\right)\Lambda\right].
```

The expectation includes the private shape attempts, the public search trees that fail, field setup, reconstruction and verification. The coefficient is $`5.20021`$ to five decimal places. There is no conductor residue among the inputs. All section and equation numbers below refer to the [multilevel manuscript of November 26](https://raw.githubusercontent.com/ai4crypt/factoring/784d1a914539d4abb0645e9971f4a8d620c8d1b8/factoring.pdf), SHA-256 2b534eaf77fb2b9712018879059d8d4667c40c0a4adf2fff90efc22fb356cfc9.

## Parameters and density estimates

Use the exact rational constants

```math
 (T,\kappa,b,\epsilon,a,q,R,v)=(24,13,4.68,.47,14.48,4.1,2.11,10.32).
```

Here $`b`$ sets the bottom smoothness bound $`B_0`$. Let $`d\ge3`$ be the least odd integer with $`Td^3m_b\ge n`$, let $`k=\kappa d`$, and let $`\Lambda_b=(\log 2)dm_b\sim\Lambda/\sqrt[3]{24}`$. Set

```math
 \begin{split}
 e_B&=\lceil bdm_b\rceil,\quad B_0=2^{e_B},\quad
 e_0=\lfloor(n-5)/(2k)\rfloor-1,\\ e_{i+1}&=\max\{e_B,\lceil(e_i+adm_b)/q\rceil\},\quad
 Y_i=2^{e_i},\quad V_i=Y_i^6.
 \end{split}
```

Stop at the first $`e_j=e_B`$. Retain the broad pool $`J=2^{m_b^2}`$, $`M=\lfloor N^{1/d}\rfloor`$, $`E=2^{\lceil\epsilon d^2m_b\rceil}`$, the consequent $`W,H`$ coefficient windows, the near-$`k`$ private schedule and the deterministic checks. Use the value envelope $`6ad^2m_b+6de_i`$ in base-two logs. Use $`2(6ad^2m_b+6de_0)\le n-1`$ for the initialization guard and $`\lceil\sqrt N\rceil`$ for the raw value cutoff. The ratio of the envelope to $`n`$ tends to $`3/\kappa<1/2`$. The estimated probability of at least one successful row or verified factor in a raw private attempt in a good pool is inherited from the broad-shape count. [Construction and private schedule](broad-band-descent-ledger.md)

For coefficient and root-conditioned total variation the positive margins are $`4\epsilon-T/\kappa=11/325`$ and $`6a-8\epsilon-T(3+6/\kappa)=14/325`$. For the rational environment $`8b-R>0`$, and $`R>T(1+3/\kappa)/(3b)`$ pays the rational Dickman loss. For the algebraic mean, $`q e_{i+1}\ge e_i+adm_b`$ gives $`u\le 6qd`$ on every transition. Thus $`2q+o(1)`$ pays the algebraic loss, in $`\Lambda_b`$ units. The actual one-point estimate includes its parity restriction, and the rough-denominator density costs only $`\exp(o(\Lambda_b))`$. The point-law estimates use $`V_0^2/M=o(1)`$, a consequence of $`1-6/\kappa>0`$. The diagonal in B.12 and B.13 has log mean-to-largest-summand ratio at least $`(11b-R-2(a+b)/b-o(1))\Lambda_b>41\Lambda_b`$.

The [analytic appendix](recentered-descent-proxy.md) proves the concentration and backward deletion estimates with $`q=41/10`$. It applies B.26–B.29 first after division by the specified pattern $`s`$, and averages the error over the remaining avoidance factors before moving the common density back. The squared logarithmic loss gives $`D^{-1/3+2\eta+o(1)}`$, $`\eta=\log 2/(3\log q)`$. Taking $`A=2^j(j+10)^2`$, the ordinary sieve depth from that appendix and moment $`\lceil2^{21}A\rceil`$ pays every level and the final pool. The positive gap $`1/3-2\eta>1/246`$ is used before the backward square-root losses. Since $`e_1/e_0\to10/41<1/4`$, the first child cutoff lies below every broad parent band. For the remaining C.11 rational-character estimate we use the next calculation.

### A common Fourier energy for small values

On a denominator block $`R'<r\le2R'`$, reduced fractions $`\theta`$ are separated by $`1/(4R'^2)`$ on the circle. For $`4R'^2\le x`$ center disjoint intervals of length $`1/x`$ on them. If

```math
 S(t)=\Psi(x,y)^{-1}\!\!\sum_{a\le x,\;P^+(a)\le y} c_a e^{2\pi iat},
 \qquad |c_a|\le1,
```

then the fundamental theorem of calculus applied to $`|S|^2`$, followed by integration on each interval, gives

```math
 \sum_\theta |S(\theta)|^2
 \le x\|S\|_2^2+2\|S\|_2\|S'\|_2
 \le (1+4\pi)x/\Psi(x,y).
```

The last step is Parseval. This works for every common bounded coefficient sequence, including the random block signs used to estimate endpoint maxima. For any fixed $`\nu>2`$ the part of the $`\nu`$-moment with $`|S|\le x^{-1/1000}`$ is bounded by $`(1+4\pi)x^{-(\nu-2)/1000}x/\Psi(x,y)`$. On the rational side $`y=B_0`$, $`\log x\gg d\Lambda_b`$, and $`x/\Psi(x,y)\le\exp(O(\Lambda_b))`$ by the global smoothness estimate and $`u=O(d)`$. This part is $`o(1)`$, uniformly.

For $`\nu=8/3`$, Harper's actual large-value bound above the cutoff gives $`O((\log x)^4)`$ for the rest by layer cake, since its distribution exponent is at most $`221/100<8/3`$. The frequency-spacing test holds. C.11 is used for the internal active targets $`i\ge1`$, where $`K_{\max}\le4Y_i^{12}\le4Y_1^{12}`$, and even the common rational endpoint lower bound is $`x_{-,r}\gg M/Y_0^7`$. Thus

```math
 \frac{2\log K_{\max}}{\log x_{-,r}}
 \le \frac{12}{q(\kappa-7/2)}+o(1)<1.
```

The top pool uses B.13 and its two-point estimate, including the geometric treatment of thin pairs, in each predetermined broad band. It requires no C.11 conductor block at $`Y_0`$. The rational endpoints have $`(\log x)^{21}\le B_0\le x^{1/100}`$ eventually and saddle tending to one. Hölder and character orthogonality give the same multiplicative energy $`O((\log x)^4 (R')^{-1/2})`$ on each rational block. The binary endpoint maximum, its logarithmic loss, the truncated weighted sum and the algebraic $`12/5`$-moment with its small-conductor saving are as in the separate-range proof. The analytic appendix checks the algebraic endpoints. [Harper, Proposition 2](https://arxiv.org/pdf/1408.1662#page=23) · [Character and convolution estimates](rational-character-range-retuning.md) · [Top pool counts](broad-band-top-parent-pool.md)

## Paid small-prime tests

Use the corrected small-prime method in the preceding complete proof. Trial-divide through $`n`$; at dyadic bound $`2^j`$ use $`t_j=\lceil\sqrt{(j+1)\operatorname{bitlength}(j+1)}\rceil`$ and $`(n+1)^4 2^{\lceil1.05t_j\rceil}`$ raw trials. Each trial costs $`2^{(1+o(1))t_j}\operatorname{poly}(n)`$. At the dyad of a remaining least prime $`p>n`$ the small-prime-side probability is at least $`2^{-(1+o(1))t_j}`$. The second-prime probability loss is covered by the $`n^4`$ allowance, including the squared logs in LPP's curve count. The excess factor $`2^{(.05-o(1))t_j}`$ gives a constant split probability uniformly for all large $`n`$. Repeat the sweeps and check the returned lists, multiplicities, primality and divisibility as in the previous proof. Its bounded binary recognizer therefore works with cap

```math
 n^{40}2^{\lceil 2.1\,t_y\rceil},\qquad
 t_y=\lceil\sqrt{\operatorname{bitlength}(y)\operatorname{bitlength}(\operatorname{bitlength}(y))}\rceil .
```

The dyadic overshoot and fixed polynomial work fit the margin $`2.1-2.05`$, since $`\log n=o(t_y)`$ at every large-program cutoff. On any invocation it recovers the whole small-prime list with probability at least $`1/2`$, and exact certification prevents invented prime divisors. The coordinate, algebraic, denominator-roughness, discriminant, and immediate input-gcd predicates are exactly those of the previous proof. The rational cofactor and denominator tests use $`B_0`$. [Small-prime acquisition, coupling and four cases](bounded-smooth-complete-descent.md) · [Zhou, companion manuscript](https://raw.githubusercontent.com/OctopusTide/hyperelliptic-curve-method/1bc6e25591a3465725a9bd8251af59bab1b9f73b/paper/tex/main.tex) · [LPP, Theorem 1.1](https://math.dartmouth.edu/~carlp/PDF/paper129.pdf)

Count hard call positions by the broad tree ceiling, its raw cap and two coordinate tests per raw attempt. Amplify each test by $`n+\operatorname{bitlength}(512K_0)`$ independent calls for a deterministic bound $`K_0`$ on all positions. Conditional on its inputs each test agrees with the exact predicates except with probability $`2^{-n}/(512K_0)`$. This also controls a false pass of denominator roughness. The total worst-case work per epoch, including these repetitions, is $`\exp(O(\Lambda_b))`$; the repetition count is polynomial in $`n`$. Complete predicate discrepancies therefore have negligible expected cost as well as probability.

## Counting expensive searches among the raw private attempts

Here a coefficient $`c`$ denotes an upper bound of $`\exp((c+o(1))\Lambda_b)`$.
The broad schedule has column ceiling $`\mathscr C`$ with coefficient $`b`$, raw private cap $`R_{\rm broad}`$ with coefficient $`b+2\kappa/3`$, and tree size at most
$`4k(q_sM_c+1)^{j+2}=\exp(o(\Lambda_b))`$ per accepted attempt. The private bits are fresh conditional on the field pool and all earlier public data.

Let $`X=\lceil\sqrt{2N}\rceil`$. Whenever such an attempt launches a search, both normalized absolute coordinates $`u,w\le X`$ are $`2Y_0`$-smooth. A proper gcd exits immediately. Otherwise the primitive pair consists of units: its congruence with the unit private square and its primitiveness force this at every prime dividing $`N`$. Dividing the original shortest vector by its checked unit content preserves the congruence. For each signed pair the square is therefore specified, and the number of possible private residues is at most $`2^{\omega(N)}`$ on odd $`N`$. The raw bit block assigns mass $`O(1/N)`$ to each residue. Consequently the conditional probability of launching a search is at most

```math
 O(2^{\omega(N)}\Psi(X,2Y_0)^2/N).
```

Here $`w_0=\log X/\log(2Y_0)=(\kappa+o(1))d`$. B.26 and the Dickman identity $`w\rho(w)=\int_{w-1}^w\rho(t)\,dt`$ give $`\rho(w_0)\le 1/\lfloor w_0\rfloor!`$. Thus the two smooth-coordinate factors together cost $`\exp(-(2\kappa/3+o(1))\Lambda_b)`$ after division by $`N`$. This is an upper bound on *all* passing pairs, independently of which ones succeed and which pool was chosen.

For a semiprime the fiber factor is at most four. For arbitrary odd inputs put $`D_0=d\max(1,\lfloor\sqrt{m_b}\rfloor)`$. After primality and perfect-power preprocessing, perform $`n`$ independent bounded small-prime recoveries on $`N`$ through $`2^{\lceil n/D_0\rceil}`$; return any verified proper prime factor. This screen costs $`\exp(o(\Lambda_b))`$, since its $`t_y/(dm_b)=O(m_b^{-1/4})`$. If $`\omega(N)>D_0`$ there is such a prime, so reaching the rest of the epoch has probability at most $`2^{-n}`$ on those inputs. Charge the whole hard worst-case budget on such a miss. Otherwise $`2^{\omega(N)}=\exp(o(\Lambda_b))`$. Summing over the $`R_{\rm broad}`$ attempted positions, setting unused positions to zero, now gives an expected number of launched searches with coefficient **$`b`$**. This cancellation uses the private shape sampler's actual probabilities. It requires no typical-input or independent-children assumption.

## A local cap after rational acceptance

Retain the raw cap with coefficient $`v`$ and the candidate cap $`q_s`$ of the broad program. Add a cap

```math
 r_A=4096\,2^{\lceil(2q+.01)dm_b\rceil}\operatorname{bitlength}(64kM_c)
```

on algebraic tests in each Search, incremented after rational eligibility and before the invocation. Overflow returns local failure. A failed child uses its budget and permits the parent to try another candidate. This cap also applies to every bad state.

For a good internal request write $`Z,D_c`$ for its candidate and good-child candidate counts, $`\mathcal R`$ for its rationally eligible set. The count bound $`D_c\ge\tau/4`$ and the one-point lower estimate $`\tau=\sum_{P\in\mathcal R}a_P\ge|\mathcal R|e^{-(2q+o(1))\Lambda_b}`$ imply the needed fraction at a rational opportunity. For a covered top request the good count summed across accepted slots is at least $`J\tau_p/2`$ and the eligible count at most $`J|\mathcal R_p|`$. B.56 gives the same pointwise lower density for $`\tau_p/|\mathcal R_p|`$. A.3 gives equal mass to each legal point, and at the top equal joint mass to each slot and point. Rejected field slots consume the raw budget.

More explicitly, write $`\lambda_0`$ for that common proposal mass, $`D'`$ for the good count and $`R'`$ for the eligible count in the relevant experiment. An opportunity includes any verified proper factor outside the latter set, of mass $`s`$. Conditional completion or factor probability at an opportunity is at least

```math
 \frac{(7/8)\lambda_0D'+s}{\lambda_0R'+s}
 \ \ge\ (7/8)D'/R'.
```

Backward induction pays the children's $`1/8`$ loss by a union bound. The old good-to-candidate fraction and the raw density $`\exp(-(R+2q+o(1))\Lambda_b)`$ still pay their respective caps. As in H.4, continue the virtual sequence with successes after an absorbing stop. The probability of exhausting $`r_A`$ unsuccessful opportunities is at most $`(1-c\exp(-(2q+o(1))\Lambda_b))^{r_A}`$. This is below the local error allowance, even after adding the old two cap tails, for large $`n`$. Thus the exact program retains the broad schedule's conservative epoch success $`1/128`$. Coupling all approximate tests and the character setup gives at least $`1/256`$ eventually.

## Closing the cost bound

At $`2Y_0`$ the recognizer's coefficient is $`g_0=2.1\sqrt{T/(3\kappa)}<1.65`$. At $`Y_1`$ this is $`g_1=g_0/\sqrt q<.82`$. At $`B_0`$ its coefficient is zero. The per-search raw and algebraic caps therefore contribute separate terms.

Use bounded sampler H.6 in every accepted field for the E.3 prime probes. Each field's prime bit bound is at most $`S^*=(2d)!(T^*)^4`$, of coefficient $`2/3`$; $`T^*,t^*`$ are polynomial in $`n`$, with $`t^*`$ including the simultaneous $`\log J`$ allowance of E.3. Include the $`\operatorname{bitlength}(64Jt^*+2)`$ factor in every per-probe trial cap. True distinct linear roots are split by the capped finite-field sampler with a uniform index among all $`d`$ positions. On composite tapes every division and loop has its H.6 guard. The probability of any false prime, exhausted finite-field split, or scalar sampling discrepancy across the $`J`$ fields is bounded by the H.25 union bound multiplied by $`J`$, with the new caps. This tends to zero since the position count is $`\exp(O(\Lambda_b))`$ and the repetition count is $`n^2`$. The true probe-exhaustion tails and E.3 simultaneous separation have the original multi-field allowances. Setup costs $`J\operatorname{poly}(n)(S^*+1)^4`$, and retained character evaluations cost $`J\operatorname{poly}(n)A_{\rm occ}(S^*+1)^3`$.

The original short-record tape layout charges failed trees as they occur and writes completed rows to a separate tape. The base, column ceiling, retained occurrences and reconstruction precision each have coefficient at most $`b`$. Keep dense elimination. Build each E.16 target explicitly, then apply H.7 to the expanded polynomial. The occurrence bound controls every partial product by E.16–E.18. The cubic bit-height dependence in H.7, including output verification, suffices in each of at most $`J=\exp(o(\Lambda_b))`$ fields. Field acceptance, initialization primality checks and the environment consist of polynomial-bit arithmetic per slot, with the source's bounded proposals; the degree-$`d`$ irreducibility seed modulo 2 can be found by enumerating at most $`2^d`$ monic polynomials with polynomial-time tests. Enumerating or sieving the bottom base and testing its gcds costs at most $`\operatorname{poly}(n)(B_0+1)^2`$. The selected verified field roots give the same checked public square root and private comparison.

| Work including failed attempts | Coefficient in $`\Lambda_b`$ |
|---|---:|
| Base, expanded square roots and dense elimination | $`3b=14.04`$ |
| Character setup and retained evaluations | $`\max(8/3,b+2)`$ |
| All private-coordinate tests | $`b+2\kappa/3+g_0<15`$ |
| Raw point searches and rational eligibility | $`b+v=15`$ |
| Local algebraic tests | $`b+2q+.01+g_1<15`$ |

Geometric restarts charge every failed epoch using the uniform conditional success lower bound and the uniform conditional expected cost upper bound. At most $`O(n)`$ verified factors and subproblems enter the final worklist. A nondecreasing upper envelope at smaller inputs preserves the leading coefficient. The persistent backup and finite input guards are as in the joint descent. This yields $`15/\sqrt[3]{24}`$ in $`\Lambda`$ units. The exponent $`1/3`$ and the need for a faster relation source for a polynomial or $`n^{O(\log^\ast n)}`$ algorithm remain.

The five Lean checks cover the finite small-moment comparison, rational parameter guards, recognizer inequalities, cost maxima and final cube comparison. The source estimates, analytic appendix and expected-cost argument above are ordinary mathematics on the stated inputs. [Lean source](../formalization/complete-descent/FrequencyEnergyCompleteDescent.lean) · [Reproduce the finite checks](../formalization/complete-descent/README.md)
