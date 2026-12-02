# Complete descent with boxes of exponent 41/10

On the arithmetic inputs of the frequency-energy descent, complete factorization of each integer $`N`$ has expected bit cost

```math
 \exp\!\left[\left(\frac{263/25}{(47/4)^{1/3}}+o(1)\right)
       (\log N)^{1/3}(\log\log N)^{2/3}\right].
```

The leading constant is $`4.627394`$ to six decimal places. The gain comes from shrinking the box of integer pairs in every search. The conditional density estimate then charges a smaller smoothness loss for the algebraic value. The lower bounds for the number of rational points, including the simultaneous estimates for cells and individual roots, still apply to the smaller boxes.

The inputs are the unconditional arithmetic estimates used in Appendices A–F of the pinned November 26 multilevel manuscript, the recentered smoothness-proxy and rational Fourier-energy arguments, and the bounded small-prime recovery input used in the preceding complete proof. We use its H.6 and H.7 bounded sampling and reconstruction arguments with the same hypotheses as that proof. All claims below are relative to those inputs. Section and equation numbers refer to the pinned manuscript, SHA-256 `2b534eaf77fb2b9712018879059d8d4667c40c0a4adf2fff90efc22fb356cfc9`. [Multilevel manuscript](https://raw.githubusercontent.com/ai4crypt/factoring/784d1a914539d4abb0645e9971f4a8d620c8d1b8/factoring.pdf) · [Frequency-energy descent and bit-cost model](frequency-energy-complete-descent.md) · [Recentered finite proxy](recentered-descent-proxy.md) · [Bounded small-prime recovery](bounded-smooth-complete-descent.md)

## Scales and executed bounds

Put $`n=\operatorname{bitlength}(N)`$, $`m_b=\operatorname{bitlength}(n)`$, $`D=\log N/\log\log N`$, $`\lambda=\log\log N`$, and $`\Lambda=D^{1/3}\lambda`$. The following constants are rational:

```math
 (s,q,T,\kappa,b,\epsilon,a,R,v)=
 (41/10,41/10,47/4,8,7/2,37/100,54/5,141/100,351/50).
```

Here $`s`$ controls box width, $`q`$ controls the cutoff ratio, and $`R`$ bounds the rational density loss. Choose the least odd $`d\ge3`$ with $`Td^3m_b\ge n`$. Set $`k=8d`$ and $`\Lambda_b=(\log 2)dm_b\sim\Lambda/T^{1/3}`$. Execute

```math
 \begin{split}
 e_B&=\lceil bdm_b\rceil,\quad B_0=2^{e_B},\quad
 e_0=\lfloor(n-5)/(2k)\rfloor-1,\\ e_{i+1}&=\max\{e_B,\lceil(e_i+adm_b)/q\rceil\},\quad
 Y_i=2^{e_i},\quad V_i=2^{\lceil s e_i\rceil}.
 \end{split}
```

Every box satisfies $`Y_i^s\le V_i<2Y_i^s`$. Use B.23's actual intervals, the same proposal and field distribution, and the original $`M=\lfloor N^{1/d}\rfloor`$, $`J=2^{m_b^2}`$. Use $`E=2^{\lceil\epsilon d^2m_b\rceil}`$, $`W=M^2V_0^2E^4`$, $`H=2^{d+20}d^{10}WE^4`$, $`h_0=2H+1`$. Write $`X_i=16(d+2)h_0 M V_i^d`$. Use $`sd(e_i+adm_b)`$ as the base-two log envelope for $`2X_i`$. The finite guards evaluate inequalities on actual integers, or by clearing the fixed denominators. Keep the guard $`2sd(e_0+adm_b)\le n-1`$, the raw value cutoff $`\lceil\sqrt N\rceil`$, the finite backup and all strict-decrease checks.

The leading part of $`\log_2(32(d+2)h_0M)`$ is bounded by $`8\epsilon d^2m_b+3\log_2 M+2s e_0+O(d+\log d)`$. Using $`e_0\le T d^2m_b/(2\kappa)`$, the coefficient margin $`sa-8\epsilon-T(3+s/\kappa)=77/1600`$ pays all rounding errors, including $`d`$ from the box edge. The top log envelope divided by $`n`$ tends to $`s/(2\kappa)=41/160<1/2`$. The source's field-acceptance size guards $`8MH<N`$ and $`2H+1<N`$ hold eventually. On each good numerical value, its at most $`n+1`$ prime incidences are accounted for by the existing tree bound.

The affine fixed point $`adm_b/(q-1)`$ lies strictly below the floor, since $`b(q-1)-a=1/20`$. The rounding error in any number of iterations above the floor is $`O(1)`$, by summing a geometric series. Thus $`j=\log D/(3\log q)+O(1)`$ at the first bottom index and $`e_1/e_0\to10/41<1/4`$. In the private schedule the number of factors per coordinate is the even integer $`m=2\lceil(k+\lceil k/\operatorname{bitlength}(k)\rceil)/2\rceil=k+o(k)`$. All its guards follow as before from $`e_0/\operatorname{bitlength}(k)\to\infty`$ and the strict first-cutoff comparison. The original lower probability for an attempted private shape, including its exact rational computable cap, retains inverse coefficient $`2\kappa/3`$ in $`\Lambda_b`$. [Private schedule and counted shapes](near-k-band-private-shapes.md)

## Rational supply and conditional value laws

At an internal level write $`Y=Y_i`$, $`y=Y_{i+1}`$, $`V=V_i`$. The hypotheses in the proof of B.1 depend on the actual $`Y,V,B_0`$. For the cell mesh $`K=\lceil\exp(D^{1/6}\lambda^2)\rceil`$, $`K\le B_0^{1/4}`$ eventually. In the denominator sieve B.17 the remainder is $`O(B_0^3)`$ on a cell of length comparable to $`V/K`$ in a unit progression of modulus at most $`Y`$. Its required comparison follows from

```math
 KYB_0^3\log B_0/V\le K\log B_0/B_0^{s-4}=o(1).
```

The numerator-cell relative length $`\gg1/K`$ exceeds $`B_0^{-5/12}`$. For $`x=MV/8`$, $`\log x/\log B_0\asymp d`$, uniformly, which is in the B.1 short-interval range. The proof of B.18–B.21 therefore gives the same $`V^2\rho/(\ell\log B_0)`$ count per internal label, the same $`K^{-2}`$ cell upper bound, and the thin-pair bound with parameter $`K`$. The raw A.3 sampler remains uniform on legal points and has its $`1/64`$ geometric lower bound since $`V/\ell\to\infty`$. Geometry and denominator roughness are charged separately.

The maximal rational logarithm is at most $`\log M+s\log Y_0+O(1)`$. The sharp Dickman lower estimate gives rational density at least $`\exp(-(R+o(1))\Lambda_b)`$ at all the internal and broad top endpoints, since

```math
 R-\frac{T(1+s/(2\kappa))}{3b}=\frac{47}{11200}>0 .
```

Within each top band the aggregate factor $`1/\log P`$ costs $`\exp(o(\Lambda_b))`$. In B.8 the terms $`Y^4/V^2+Y^4/M`$ are bounded by $`O(Y^{4-2s})`$, since $`V_0^2/M=o(1)`$ by $`s/\kappa<1`$. Including the cell mesh, logarithms and all levels, the exponential margin on the floor scale is $`(2s-4)b-R=1329/100>0`$. For a top band $`P\ge Y_0^{1/4}`$ the individual and aggregate error terms are proportional to $`P^2/V_0^2+P/M`$ and $`y^4/V_0^2+y^4/M`$; its primitivity error is proportional to $`1/P+y/V_0+yP/V_0^2`$. Since $`P,y\le Y_0`$ and $`\log Y_0/\Lambda_b\to\infty`$, each term remains exponentially small on the $`\log Y_0`$ scale after its inverse-density and logarithmic factors. This pays the union over all broad bands and gives the simultaneous rational environment before fields are drawn. [Broad top-parent supply](broad-band-top-parent-pool.md)

B.3 and B.4 estimate the actual law using $`V,W,H`$. Their remainders $`M^2V^2/W`$ and $`Wd^3 2^d/H`$ are $`O(E^{-4})`$. The largest losses from conditioning and summing at the top are absorbed by $`4\epsilon-T/\kappa=9/800>0`$, also implying $`4\epsilon-T/(2\kappa)>0`$. The resulting exponentially small errors on the $`d^2m_b`$ scale survive each inverse-density normalization. In B.10 the lower value endpoint has logarithm at least $`\log(h_0M)+(sd-1)\log Y-O(d)`$. Keeping $`K,\vartheta\le4Y^{12}`$ as an upper bound for the two-point moduli and inverse determinant angle gives the original padding estimate with $`sd-26-C_X`$ in place of $`6d-26-C_X`$. This tends to infinity for any fixed central-strip constant $`C_X`$. The odd lattice, its exact direct and transposed pair laws, the rare root events and the ratios within each full incoming prime band are preserved.

## Means, concentration and backward deletion

The ceiling recursion gives $`qe_{i+1}\ge e_i+adm_b`$ even on a last clamped transition. The algebraic smoothness parameter is at most $`sqd`$, by the executed envelope. The lower $`\gg d`$ bound follows from the term $`V_i^d`$ in the actual lower endpoints; subtraction of a fixed multiple of $`\log Y`$ and the $`O(d)`$ endpoint factors preserves it. The resulting algebraic density loss in $`\Lambda_b`$ units is at most $`sq/3+o(1)`$. The raw-cap margin $`v-R-sq/3=1/150`$ absorbs the denominator-roughness loss and the other subleading factors.

For $`\xi=e_i/(dm_b)\ge b`$ the same-level reference population is bounded below using $`V^2/\ell\ge Y^{2s-1}`$. B.12 and B.13 each require just one smallest algebraic density after dividing by the largest summand. Its loss is at most $`s(a+\xi)/(3b)+o(1)`$ using the floor, or $`sq/3+o(1)`$ uniformly. Consequently the incoming mean has lower log ratio on its own level with coefficient at least

```math
 (2s-1)\xi-R-\frac{s(a+\xi)}{3b}
 \ \ge\ (2s-1)b-R-\frac{s(a+b)}{3b}
 =\frac{38233}{2100}>18 .
```

Equivalently one may use the fixed $`sq/3`$ bound whenever $`\xi`$ diverges. This avoids multiplying an unbounded $`\xi`$ by the uniform Dickman error. The diagonal, the true mean C.60 and the incoming second moments therefore have the required positive exponential margins.

Keep the recentered proxy proof's $`A=2^j(j+10)^2`$, moment $`\lceil2^{21}A\rceil`$, and $`z=D^{8A}`$. Its exponent $`\eta=\log2/(3\log q)`$ and gap $`1/3-2\eta>1/246`$ are the same as at cutoff ratio $`41/10`$. In that proof $`\log y\gg\Lambda`$, $`u\asymp d`$, $`\log Y=O(\log y)`$, and the retained divisors $`s'`$ satisfy $`\log(s'E_{\rm cut})=o(\log x)`$. They still do here because $`\log x\gg d\log Y`$ on the algebraic endpoints. The C.4 relative sieve and moment errors are again $`D^{-1/3+2\eta+o(1)}`$. The recentered proof's Bonferroni depth still has $`\log B_\nu=o(d\log Y)`$, while its tail absorbs the modulus and inverse-density factors. The local mean constants, $`C_U,C_{\rm cut},C_X`$, may be chosen afresh with fixed sufficient margins. Its actual-mean correction then gives the same growing-moment estimate. The thin and geometric bounds use $`D^{1/6}\lambda^2\gg A(\log D)^2`$ and are unaffected.

For clarity, in C.51 use the actual $`V^d`$ in both algebraic envelopes, with the same lower padding losses as the source. They cost a factor at most $`Y^{14}y^{C_X}2^{O(d)}\operatorname{poly}(d)`$. For the upper endpoint the log coefficient relative to $`d\log Y`$ is at most $`s(1+a/b)+o(1)<18`$, using the actual height and $`Y\ge B_0`$. This replaces the source’s smaller bound on $`\log(HM)`$ in Appendix C.5. The term $`(sd-14)\log Y-C_X\log y-O(d)`$ in the lower endpoint eventually exceeds $`4d\log Y`$. Both endpoint logs equal $`\log(h_0 M)+sd\log Y`$ up to $`O(d+\log Y+C_X\log y+\log d)`$. The ratio between their logarithms tends to one, and $`2\log(4Y^{12})/\log x_{-,F}=O(1/d)`$. Also $`(\log y)^2/\log x_{+,F}\gg(\log y)/d\gg\lambda`$. The algebraic C.10 and C.11 spacing, small-conductor and small-value hypotheses hold. Keep the rational endpoints $`M/(64Y_0^7)`$ and $`2MV`$. For the actual determinant moduli one may keep $`4Y^{12}`$ since $`V^2<4Y^{2s}`$ and $`2s<12`$. C.11 is used at internal levels, so the rational conductor-spacing ratio is at most $`12/[q(\kappa-7/2)]+o(1)<1`$. The rational small-value common Fourier energy and large-value bound of the preceding proof thus apply to the entire endpoint range; $`B_0\ge(\log x)^{21}`$, $`B_0\le x^{1/100}`$, and $`x/\Psi(x,B_0)\le\exp(O(\Lambda_b))`$ hold there. The C.63–C.64 cancellation uses the actual $`n_0=V^2/\ell`$: for any nonzero fixed determinant there are $`O(n_0)`$ admissible pairs at a given root, and $`V^2/n_0=\ell`$. The same $`t\le V^2/U_0`$ upper limit stays inside the retained conductor cutoff. No factor of $`Y^{12}/V^2`$ is incurred. [Recentered proxy proof](recentered-descent-proxy.md) · [Common Fourier energy and bounded tests](frequency-energy-complete-descent.md)

It follows from C.69 that the baseline failure probability is at most $`D^{-3A}`$. The incoming density comparison and the D.1 mean bound give $`D^{-2A}`$ under the required measures. With $`T_0=D^{O(j+1)}`$, (4.4) gives $`\delta_1\le4T_0^2D^{-8(j+10)^2}`$. The broad pool $`J=2^{m_b^2}`$ pays the simultaneous top second moments and the union over bands. The top count-to-mean bound has log $`O(\Lambda_b)`$, whereas field rejection without a factor has probability at most $`1/(2H+1)`$. Thus the same covered-prime pool supplies the near-$`k`$ shapes with probability $`1-o(1)`$.

## Complete expected work

Use the same bounded small-prime recognizer with binary cap $`n^{40}2^{\lceil2.1t_y\rceil}`$, and the predecessors' bit budgets for sampler discrepancies. Apply the two point tests at their actual rational and algebraic cutoffs. Set the cap after rational eligibility to $`4096\,2^{\lceil(sq/3+.01)dm_b\rceil}\operatorname{bitlength}(64kM_c)`$, with $`M_c=n+1`$. For a good internal request the good count divided by the rationally eligible count is at least a constant times $`\exp[-(sq/3+o(1))\Lambda_b]`$. This follows by summing the one-point lower bound over eligible points. For each covered top request the corresponding bound follows by summing over its accepted field slots. The common probability per legal point, the old candidate cap, and the raw cap of coefficient $`v`$ give the same local failure allowance; including early proper factors can only improve the conditional success fraction. Thus every failed field, unsuccessful proposal, rejected opportunity and aborted child search remains charged. Amplification over the deterministic ceiling on hard calls preserves the preceding proof's $`1/256`$ eventual lower bound on epoch success.

Every launched search came from a private shape whose two primitive unit coordinates of size at most $`\lceil\sqrt{2N}\rceil`$ are $`2Y_0`$-smooth. The upper bound on shape probability by $`O(2^{\omega(N)}\Psi(\lceil\sqrt{2N}\rceil,2Y_0)^2/N)`$ cancels the $`2\kappa/3`$ private loss in the expected number of launches. For all odd inputs, the paid preliminary capped small-prime screen with $`D_0=d\max(1,\lfloor\sqrt{m_b}\rfloor)`$ still costs $`\exp(o(\Lambda_b))`$. If $`\omega(N)>D_0`$ it misses an available small prime with probability at most $`2^{-n}`$; the worst-case hard epoch budget on a miss is $`\exp(O(\Lambda_b))`$. Otherwise $`2^{\omega(N)}=\exp(o(\Lambda_b))`$. The expected number of launched searches therefore has coefficient at most $`b`$, while all raw private attempts have coefficient at most $`b+2\kappa/3`$.

The recognizer coefficients on the private coordinates and on child algebraic values are respectively $`g_0=2.1\sqrt{T/(3\kappa)}<1.47`$ and $`g_1=g_0/\sqrt q<.73`$. At $`B_0`$ the coefficient is zero. The tree overhead per accepted shape is $`\exp(o(\Lambda_b))`$. With $`c`$ meaning at most $`\exp((c+o(1))\Lambda_b)`$ bit operations, the executed bounds are

| Work over an epoch | Coefficient |
|---|---:|
| Bottom base, dense elimination, expanded roots by H.7 | $`3b=10.5`$ |
| Bounded H.6 character preparation and retained evaluations | $`\max(8/3,b+2)=5.5`$ |
| Every raw private-coordinate test | $`b+2\kappa/3+g_0<10.31`$ |
| Every raw point and rational-eligibility test | $`b+v=10.52`$ |
| Every capped algebraic test | $`b+sq/3+.01+g_1<9.85`$ |

The field count, bottom column count, occurrence bounds, and exact expanded square-root schedules depend on $`d,B_0,k,J`$ as in the preceding proof. Their stated bit-height bounds use the enforced envelope. All field sampling and reconstruction discrepancies are included in the same uniform error allowance. A restart has fresh coins; the uniform conditional expected cost and uniform constant success probability pay every failed epoch. The $`O(n)`$ proper splits or prime outputs and the persistent finite backup preserve the leading coefficient. Dividing by $`T^{1/3}`$ converts from $`\Lambda_b`$ to $`\Lambda`$, as asserted. The power of $`\log N`$ in the complete bound is still $`1/3`$.

Five finite Lean theorems verify the source margins, the same-level and endpoint comparisons, the squared recognizer inequalities, the maximum of the five cost terms, and rounding the scaled coefficient to six decimal places. The analytic supply and the expected-work arguments are the ordinary proofs above. [Lean source](../formalization/complete-descent/NarrowBoxCompleteDescent.lean) · [Reproduce the finite checks](../formalization/complete-descent/README.md)
