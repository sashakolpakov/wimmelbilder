# Complete factoring descent with a lower denominator-sieve level

Put $`\Lambda=(\log N)^{1/3}(\log\log N)^{2/3}`$. Under the multilevel descent, character estimates and bounded small-prime recovery inputs of the [frequency-energy proof](frequency-energy-complete-descent.md), one fixed classical algorithm on $`N`$ has expected bit cost

```math
 \exp\!\left[\left(\frac{178/25}{(121/25)^{1/3}}+o(1)\right)\Lambda\right].
```

The coefficient is $`4.209186864\ldots`$. Sections B and C below refer to the November 26 multilevel manuscript, SHA-256 `2b534eaf77fb2b9712018879059d8d4667c40c0a4adf2fff90efc22fb356cfc9`. The program and its conditional field, root and point distributions are those of the [narrow-box proof](narrow-box-complete-descent.md). This note changes the denominator sieve used in its supply proof and the upper limit of its rational character sum. The final section identifies a constraint on optimizing the same numerical work estimate.

## Program and scale

Write $`n=\operatorname{bitlength}(N)`$, $`m_b=\operatorname{bitlength}(n)`$, $`D=\log N/\log\log N`$, and $`\lambda=\log\log N`$. Use the exact rational tuple

```math
(s,q,T,\kappa,b,\epsilon,a,R,v)
=(3.05,4.01,4.84,6,2.03,.202,6.1,1,5.09).
```

Take the least odd $`d\ge3`$ with $`Td^3m_b\ge n`$, $`k=\kappa d`$, $`\Lambda_b=(\log 2)dm_b\sim\Lambda/T^{1/3}`$. The exponents are $`e_B=\lceil bdm_b\rceil`$, $`e_0=\lfloor(n-5)/(2k)\rfloor-1`$, $`e_{i+1}=\max(e_B,\lceil(e_i+adm_b)/q\rceil)`$. Set $`B_0=2^{e_B}`$, $`Y_i=2^{e_i}`$, $`V_i=2^{\lceil s e_i\rceil}`$ and stop at the first bottom level. Retain the same broad prime bands, near-$`k`$ private shape, $`J=2^{m_b^2}`$ field slots, $`\sqrt N`$ raw-value cap, finite-input backup, and capped H.6–H.7 operations. All proposed factors are checked by division.

The coefficient windows are $`M=\lfloor N^{1/d}\rfloor`$, $`E=2^{\lceil\epsilon d^2m_b\rceil}`$, $`W=M^2V_0^2E^4`$, $`H=2^{d+20}d^{10}WE^4`$, $`h_0=2H+1`$. For $`X_i=16(d+2)h_0 M V_i^d`$, the height bound $`\log_2(2X_i)<sd(e_i+adm_b)`$ and the variation errors of B.3–B.4 follow from

```math
 4\epsilon-T/\kappa=1/750,\qquad
 sa-8\epsilon-T(3+s/\kappa)=13/1500.
```

Indeed the leading constant-height contribution is $`8\epsilon d^2m_b+3\log_2 M+2s e_0+O(d+\log d)`$, and the conditional errors before normalization are $`O(E^{-4})`$. The first margin pays both incoming prime labels at the top. We have $`s/\kappa<1`$, so $`V_0^2/M=o(1)`$, and $`s/(2\kappa)<1/2`$ enforces the raw-value cap eventually. Since $`b(q-1)-a=.0103>0`$, the affine fixed point lies below the floor by $`\gg dm_b`$. Summing the rounding errors as a geometric series gives $`j=\log D/(3\log q)+O(1)`$ levels. Also $`e_1/e_0\to1/q<1/4`$ puts the first child below all broad top bands.

## Simultaneous rational and conditional algebraic supply

For a denominator cell of length $`L\asymp V/K`$, let $`K=\lceil\exp(D^{1/6}\lambda^2)\rceil`$. For a unit residue modulo an active prime $`\ell\le Y`$, $`\ell>B_0`$, the count in the cell also divisible by any squarefree product $`h`$ of primes at most $`B_0`$ is $`L/(\ell h)+O(1)`$, uniformly. Apply the dimension-one linear sieve at $`z=B_0+1`$ and fixed level $`z^\sigma`$ with $`\sigma=81/40=2.025`$. The lower function $`2e^\gamma\log(\sigma-1)/\sigma`$ is positive. The upper function is bounded and the absolute remainder is $`O(z^\sigma)`$. Here the density is exactly $`1/h`$, so the sieve product is $`\asymp1/\log B_0`$. The same argument at modulus one covers the whole denominator cell. [Montgomery–Vaughan, Theorem 21.9 and the dimension-one sieve functions](https://personal.science.psu.edu/rcv4/571s25/montgomery-vaughanII.pdf#page=270)

The necessary uniform ratio is

```math
 \frac{K Y B_0^\sigma\log B_0}{V}
 \ll K\log B_0\,B_0^{1+\sigma-s}
 =K\log B_0\,B_0^{-1/40}=o(1).
```

Thus the cell lower bound is $`\gg V/(K\ell\log B_0)`$ in **every** required class. The other half of B.18 is the numerator short-interval estimate; $`\log K=o(\log B_0)`$, so the relative lengths exceed $`B_0^{-5/12}`$. Applying B.18–21 with the actual width gives the same whole-box lower count, cell upper counts and thin-pair bounds. The smooth-rational density loss is at most $`(R+o(1))\Lambda_b`$ since $`R>T(1+s/(2\kappa))/(3b)`$. The internal exceptional probability in B.8 tends to zero after summation: the factor $`Y^4/V^2+Y^4/M`$ costs at most $`O(Y^{4-2s})`$, with $`(2s-4)b-R>3`$ at the floor. The broad top probabilities also vanish, since their primitivity and large-sieve terms decay on the $`\log Y_0`$ scale and $`V_0^2/M=o(1)`$. This establishes the simultaneous environment before drawing the fields.

For algebraic values $`qe_{i+1}\ge e_i+adm_b`$ gives $`u\le sqd`$ for the smoothness parameter. B.10 uses the actual $`V^d`$ in the value and $`O(Y^{12})`$ for the pair-modulus envelope. At the worst processed C.37 endpoint

```math
 \log x_{-,F}\ge \log(h_0 M)+(sd-14)\log Y-C_X\log y-O(d+\log d)\ge3d\log Y .
```

Here $`y\le Y`$, $`C_X`$ is fixed and $`s-3=.05>0`$. Upper and lower endpoint logs have the common leading terms $`\log(h_0M)+sd\log Y`$, differing by $`O(d+\log Y+C_X\log y)`$. In particular $`u\asymp d`$, $`x_{-,F}\ge x_{+,F}^{1/2}`$ eventually and $`(\log y)^2/\log x_{+,F}\gg(\log y)/d\gg\lambda`$. These give the retained small-conductor and algebraic spacing conditions. The value density loss is at most $`sq/3+o(1)`$ in units of $`\Lambda_b`$, while $`v-R-sq/3>0`$. For the true incoming means in B.12–13 the lower coefficient at $`\xi=e_i/(dm_b)`$ is $`(2s-1)\xi-R-s(a+\xi)/(3b)`$ up to $`o(1)`$ for bounded $`\xi`$. It exceeds 5 at $`\xi=b`$ and increases thereafter. For unbounded $`\xi`$ use the uniform $`sq/3+o(1)`$ density loss instead. This is sufficient for the diagonal and the actual-mean normalizations. The comparisons use the parent and child roots in their original joint law.

## Character sum on the actual determinants

In C.51–C.64 only, truncate the character energies at $`K_i=\lceil2V_i^2\rceil+2`$. Originally $`|\det(P_1,P_2)|=\ell t<V_i^2`$. Even after extending $`t`$ to $`\lfloor V_i^2/U_0\rfloor`$ for a complete band $`U_0<\ell\le2U_0`$, both $`\ell t`$ and $`2t`$ are at most $`2V_i^2`$. Every conductor from the content, induction divisor and primitive character divides one of these moduli. In the positive majorant C.58 all added conductor entries outside this range may be extended by zero. The exceptional-prime divisor bound is valid with the smaller upper limit. In C.63–64 retain $`n_0=V_i^2/\ell`$, giving precisely $`V_i^2/n_0=\ell`$. B.10 and the finite proxy C.4 continue to use their original $`4Y^{12}`$ envelope.

C.11 on the rational side occurs only on internal levels $`i\ge1`$. With $`x_{-,r}=M/(64Y_0^7)`$ and $`x_{+,r}=2MV_i`$,

```math
 \frac{2\log K_i}{\log x_{-,r}}\ \le
 \frac{2s}{q(\kappa-7/2)}+o(1)=\frac{244}{401}+o(1)<1 .
```

This follows from $`\log Y_0/\log M\to 1/(2\kappa)`$ and $`e_1/e_0\to1/q`$. Thus $`4R'^2\le x`$ on each dyadic conductor block $`R'<r\le 2R'`$ in this range. The common Fourier-energy argument gives $`\sum_\theta |S(\theta)|^2\ll x/\Psi(x,B_0)`$ on the separated fractions. The small-value contribution to the $`8/3`$-moment is $`O(x^{-1/1500}x/\Psi(x,B_0))=o(1)`$, since $`\log x\gg d\Lambda_b`$ and $`x/\Psi(x,B_0)\le\exp(O(\Lambda_b))`$. Harper's large-value estimate, with the common bounded coefficients used for endpoint maxima, covers the remaining values. The algebraic conductor ratio is $`O(1/d)`$ even with the larger $`4Y^{12}`$ envelope. This proves the multiplicative energy bounds and the required nonprincipal determinant estimate. The top uses B.13's unconditioned pair law. [Fourier-energy proof](frequency-energy-complete-descent.md) · [Harper, Proposition 2](https://arxiv.org/pdf/1408.1662#page=23)

For the [recentered proxy](recentered-descent-proxy.md) keep $`A=2^j(j+10)^2`$, $`z=D^{8A}`$ and moment $`\lceil2^{21}A\rceil`$. The exponent of $`A`$ is $`\eta=\log2/(3\log q)<1/6`$, with

```math
 1/3-2\eta=\frac{\log(401/400)}{3\log(401/100)}>1/2406 .
```

Consequently the relative moment error $`D^{-1/3+2\eta+o(1)}`$ is eventually at most $`D^{-1/2407}`$, and $`2^{21}/2407>10`$ pays Markov's inequality at threshold $`1/4`$. The elementary bound above uses $`\log(1+1/400)>1/401`$ and $`\log(401/100)<2`$. The Bonferroni and retained-divisor budgets still satisfy $`\log B_\nu=o(d\log Y)`$ and $`\log(s'E_{\rm cut})=o(\log x)`$, and $`D^{1/6}\lambda^2\gg A(\log D)^2`$. Thus the same C.69 baseline loss $`D^{-3A}`$, $`D^{-2A}`$ under the incoming measures and (4.4) backward deletion bounds apply. The top pool size and field-rejection margin are unchanged in order. This pays for failed seeds and all broad top bands.

## Total expected bit work

The bounded small-prime tests, amplification and processed-input tree use the schedules of the [bounded smoothness proof](bounded-smooth-complete-descent.md) and the [narrow-box proof](narrow-box-complete-descent.md). The inverse per-epoch success bound is at most 256 eventually. The raw private attempt coefficient is $`b+2\kappa/3`$, while the expected number of launched searches has coefficient $`b`$, by counting both passing smooth coordinates. For arbitrary odd inputs the preliminary small-prime screen pays $`\exp(o(\Lambda_b))`$ work and the bad high-$`\omega(N)`$ event costs at most $`2^{-n}\exp(O(\Lambda_b))`$. Each launched search tree has only $`\exp(o(\Lambda_b))`$ positions even when descendants fail. At each local request the raw proposal cap has coefficient $`v`$ and the algebraic test cap after rational acceptance has coefficient $`sq/3+.01`$. The original good-count estimates relative to the rationally eligible set pay both caps.

The coordinate and child smoothness recognizer coefficients are $`g_0=2.1\sqrt{T/(3\kappa)}<1.09`$ and $`g_1=g_0/\sqrt q<.545`$. At the bottom the coefficient is zero. In units of $`\Lambda_b`$, the five total cost bounds are

```math
 3b,\qquad \max(8/3,b+2),\qquad b+2\kappa/3+g_0,\qquad
 b+v,\qquad b+sq/3+.01+g_1 .
```

These include dense elimination and expanded H.7 roots, H.6 setup and evaluations, every raw coordinate test, every attempted rational point, and the more costly algebraic tests. Their maximum is $`b+v=7.12`$. A fresh restart conditional on the previous history has the same uniform expected-work and success bounds. The final worklist uses at most $`O(n)`$ verified splits and primality decisions. The monotone envelope of the bound through smaller inputs preserves its leading coefficient. Dividing $`7.12`$ by $`T^{1/3}`$ proves the displayed result. [Finite parameter checks in Lean](../formalization/complete-descent/SievedBoxCompleteDescent.lean) · [Reproduce the finite checks](../formalization/complete-descent/README.md)

## A limit of this parameter optimization

For every fixed tuple in this proof, $`s>3`$ pays the positive lower sieve and $`q>4`$ gives the retained moment gap. Set $`z=sq/3>4`$. The height and floor margins require $`3T<sa<sb(q-1)`$, so $`T<bz`$. The executed raw-cap coefficient is at least $`b+z`$. Since

```math
 4(b+z)^3-27bz^2=(2b-z)^2(b+4z)\ge0 ,
```

we have $`(b+z)^3>27T`$. Thus this particular upper-bound calculation yields a scaled coefficient strictly above 3 for every admissible fixed tuple. It is a restriction on the certificate, not a running-time lower bound for factoring. To reach polynomial or $`n^{O(\log^\ast n)}`$ total work requires a change to the search, its analysis or a different factoring method.
