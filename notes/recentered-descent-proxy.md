# Recentring the finite smoothness proxy at cutoff ratio 41/10

Let $`D=\log N/\log\log N`$, $`\lambda=\log\log N`$, $`\Lambda=D^{1/3}\lambda`$ and $`\Lambda_b=(\log 2)dm_b`$, where $`m_b`$ is the bit length of the input bit length. Use the ordinary unconditional input from Appendix B, the intervals and root-conditioned laws of Appendix C, and the corrected actual-mean estimate at C.34. The numbering refers to the source PDF with SHA-256 2b534eaf77fb2b9712018879059d8d4667c40c0a4adf2fff90efc22fb356cfc9. All logarithms are natural. [Pinned multilevel factoring paper](https://raw.githubusercontent.com/ai4crypt/factoring/784d1a914539d4abb0645e9971f4a8d620c8d1b8/factoring.pdf) · [C.34 correction](multilevel-concentration-input-review.md)

## Levels and margins

Take $`(T,\kappa,b,\epsilon,a,q,R_{\rm rat},v)=(24,13,4.68,0.47,14.48,4.1,2.11,10.32)`$, where the decimals are exact rationals. Choose the least admissible odd $`d`$ with $`Td^3m_b\ge n`$. Thus $`d\sim D^{1/3}/T^{1/3}`$ and $`\Lambda_b\asymp\Lambda`$. The actual cutoff has $`e_B=\lceil bdm_b\rceil`$ and

```math
 e_{i+1}=\max\left\{ e_B,\left\lceil
              \frac{10(e_i+a d m_b)}{41}\right\rceil\right\}.
```

Rounding the additive shift separately to an integer also introduces only a bounded error per step. Above the floor, subtract the affine fixed point $`adm_b/(q-1)`$. After $`i`$ divisions the accumulated rounding error is $`O(\sum_{h\ge0}q^{-h})`$. The fixed point lies below the floor by a positive constant times $`dm_b`$, because $`b(q-1)-a=7/250`$. The top value satisfies $`e_0/(d m_b)\asymp D^{1/3}`$. Consequently

```math
 j=\frac{\log D}{3\log q}+O(1),\qquad
 \frac{e_1}{e_0}\longrightarrow\frac{10}{41},\qquad
 \frac14-\frac{10}{41}=\frac1{164}.
```

Every complete broad top band is therefore strictly above the first child cutoff. Put

```math
 A=2^j(j+10)^2,\quad m=\lceil2^{21}A\rceil,\quad z=D^{8A},\quad
 \eta=\frac{\log 2}{3\log(41/10)},\quad
 \delta=\frac13-2\eta=\frac{\log(41/40)}{3\log(41/10)}.
```

Here $`z`$ is also the base used for the small-prime valuation caps in C.2. We have $`A=D^{\eta+o(1)}`$, $`\eta<1/6`$, and $`\delta>1/246`$ because $`\log(1+1/40)>1/41`$ and $`\log(41/10)<2`$. These are analytic parameters.

## Finite pattern density

In C.4 a retained marginal divisor $`s`$ satisfies $`s\le U`$ for the small-prime proxy or $`s\mid K`$ for the full-gcd marginal. Across both uses $`K\le4Y^{12}`$, $`\log y\gg\Lambda`$, $`\log Y/\log y=O(1)`$, and $`\log K=O(\log Y)=D^{O(1)}`$. If $`s`$ has a prime factor greater than $`y`$, its smooth numerator is zero. For other $`s`$, divide out $`s`$ and let $`\mathcal P`$ be the primes with prohibited further divisibility. Include 2 for oddness and omit primes greater than $`y`$ from the smooth numerator. The ordinary integer denominator retains its avoidance factors even for primes greater than $`y`$.

Put $`x_s=x/s,\ L_s=L/s,\ \beta_s=\beta(x_s,y)`$ and $`\beta=\beta(x,y)`$. Choose

```math
 \log U=C_U\log(2z)(\Lambda+A\log D),\qquad
 \log E_{\rm cut}=C_{\rm cut}\log(2z)(\Lambda+A\log D).
```

Uniformly, $`\log(sE_{\rm cut})=o(\log x)`$. For $`s\le U`$ use $`\log x\gg d\log y`$ and $`A\log D=o(d)`$; for $`s\mid K`$ use $`\log K=O(\log y)`$. Hence $`u_s=\log x_s/\log y\asymp d`$, $`0\le1-\beta_s\ll1/d`$, and $`\phi_2\asymp\log x\log y`$ at all the intermediate endpoints in B.28. Dividing by $`se`$ preserves the relative interval length. The grid in C.2 has $`\log(x/L)=O(A\log D+D^{1/6}\lambda^2+\log d)=o(\log y)`$, so B.26 applies directly for $`e\le E_{\rm cut}`$.

For a squarefree product $`e\le E_{\rm cut}`$ of primes of $`\mathcal P`$, iterate B.27 from the smaller endpoint, using B.28 for the change in saddle. Applying C.18 with initial endpoint $`x_s`$ gives

```math
 \#(\mathcal S_y\cap I/(se))
 =L_s\,\widehat\rho(x_s,y)\frac{1}{e^{\beta_s}}
   (1+O(H(e))),\qquad
 H(e)\ll E_H+\frac{(1+\log(e)/\log y)^2}{d}
             +(1+\log(e)/\log y)\frac{\log y}{y}.
```

For each term C.19 takes its actual $`\log e`$. The iteration uses at most $`1+\log e/\log y`$ steps of size at most $`y`$; $`E_H=\log(u_s+1)/\log y\ll1/d`$. The error is $`o(1)`$ uniformly even at the cutoff, since $`A^2(\log D)^2/d=o(1)`$.

Normalize the absolute weights $`1/e^{\beta_s}`$ over all squarefree products of $`\mathcal P`$. Prime inclusions are independent with probabilities $`1/(1+p^{\beta_s})`$. Writing $`Z=\log e`$, one has

```math
 \mathbb E Z\ll\log(2z),\qquad \mathbb E Z^2\ll\log^2(2z).
```

Indeed $`(1-\beta_s)\log z=o(1)`$, and partial summation of the prime Chebyshev bound yields $`\sum_{p\le z}(\log p)^i/p\ll(\log(2z))^i`$ for $`i=1,2`$. Independence bounds the variance by the sum with $`i=2`$. Extra primes $`p\mid K,\ z<p\le y`$ contribute $`o(1)`$ to both sums, since their count and their squared logarithms are $`D^{O(1)}`$ and $`p^{-\beta_s}\le z^{-3/4}`$. Taking the nonnegative error majorant also bounds the truncated sum with $`e\le E_{\rm cut}`$.

The ratio of the absolute and signed Euler products satisfies

```math
 \prod_{p\in\mathcal P}\frac{1+p^{-\beta_s}}{1-p^{-\beta_s}}
 \ll\log^2(2z).
```

For $`p\le z`$, the change from exponent one in the logarithm of the quotient is $`O((1-\beta_s)\sum_{p\le z}\log p/p)=O(1)`$. Mertens' product at exponent one supplies the square, and the extra primes dividing $`K`$ cost a bounded factor. Since $`\log z=o(\log y)`$, averaging $`H(e)`$ with the two moments above bounds the relative error of the truncated C.18 terms by $`O(\log^2(2z)/d)`$.

For $`e>E_{\rm cut}`$, bound the interval count by the global smooth count through $`(x_s+L_s)/e`$. Apply B.29 at $`x_s+L_s`$ if $`e\le x_s+L_s`$; larger $`e`$ give zero. The global smooth count through $`x_s+L_s`$ is $`O(x_s\widehat\rho(x_s,y))`$ by B.27. Rankin's inequality at $`1/\log(2z)`$ bounds the sum of absolute tails, including the main product tail, relative to the signed main term by

```math
 O\left(\frac{x}{L}\log^{O(1)}(2z)
          \exp[-\log E_{\rm cut}/\log(2z)]\right).
```

Here $`x_s/L_s=x/L`$. Shifting the exponent at $`p\le z`$ by $`1/\log(2z)`$ changes the absolute Euler product by a bounded factor by the same partial summation. Primes of $`K`$ above $`z`$ remain negligible after this shift, including at the saddle for $`x_s+L_s`$. The tail is exponentially small on the $`\Lambda`$ scale.

Transfer the common factor $`\widehat\rho(x_s,y)`$ and the signed product back to $`x`$. Applying B.27–B.28 once to the divisor $`s`$ gives

```math
 L_s\widehat\rho(x_s,y)
 = L\widehat\rho(x,y)s^{-\beta}
  \left(1+O\left(\frac{(1+\log s/\log y)^2}{d}
               +(1+\log s/\log y)\frac{\log y}{y}\right)\right).
```

For the signed product, the logarithm of the ratio between saddles $`\beta_s`$ and $`\beta`$ has absolute value at most

```math
 |\beta_s-\beta|\sum_{p\in\mathcal P}
          \frac{\log p}{p^{\min(\beta_s,\beta)}-1}
 \ll\frac{\log s\log(2z)}{\log x\log y}.
```

Both errors multiply a common main term after the alternating sum. Dividing by the ordinary pattern count in C.17 or its full-$`K`$ analogue now yields C.15–C.16 with

```math
                 \eta_{\rm FO}\le D^{-1/3+2\eta+o(1)}
                                  =D^{-\delta+o(1)},
```

since $`\log s/\log y=O(1+A\log D)`$. The separate relative arithmetic counting error in C.14 is estimated below.

## Bonferroni, higher moments and the signed residual

Set the ordinary counting depth to

```math
 \nu=\left\lceil(\log Y/\lambda) A(\log D)^4\right\rceil .
```

Thus $`\log B_\nu=O((\log Y/\lambda) A^2(\log D)^5)=o(d\log Y)`$. Also $`-\log E_\nu\gg\nu\log D`$ by $`\nu!\ge(\nu/\mathrm e)^\nu`$, $`\log\nu\gg\log D`$ and $`\sum_{p\le z}1/p=O(\log\log(3z))`$. The ratio $`(-\log E_\nu)/(mC_\rho\Lambda+\log K)`$ tends to infinity. The smallest cell has $`\log L_{\min}\gg d\log Y`$. Both $`UK^2B_\nu/L_{\min}`$ in C.14 and $`K\epsilon_D/c_{\min}^2`$ in C.50 are negligible even after the specified density and modulus costs.

First choose $`C_\rho`$ such that $`c_{\min}^{-1}\le\exp(C_\rho\Lambda)`$ uniformly on the actual schedule. Then choose $`C_U,C_{\rm cut}`$ large relative to $`C_\rho`$ and $`C_X`$ with $`C_X\log y>(2C_\rho+2)\Lambda`$ uniformly. In C.34 apply the actual-mean correction, paying $`c_{\min}^{-1}`$ on absolute discarded-pattern and near-zero probabilities. Its relative error is $`O(D^{-9A}+\exp(-c\Lambda))`$. The $`U`$-tail, endpoint and near-zero probabilities inside the $`m`$-th roots of C.31 decay exponentially at least on scale $`\Lambda`$, and $`\Lambda/m\gg\log D`$. The one-point value-law error is $`\exp[-\Omega(D^{2/3}\lambda)]`$; it stays negligible after an $`m`$-th root and a factor $`c_{\min}^{-1}`$. The valuation score bound C.22 applies because $`4m\gamma_{\max}\log(2z)=D^{-1/3+2\eta+o(1)}=o(1)`$. Equations C.27–C.34 and Jensen's inequality now bound the normalized $`L^m`$ norm about the actual conditional mean by $`D^{-1/247}`$ eventually. At threshold $`1/4`$, Markov gives $`D^{-10A}`$, since $`2^{21}/247>10`$ with strict slack.

The full-gcd moment C.25 and the comparison C.43 use the same finite products and fixed fourth moment. In C.69 the leading principal error is $`D^{-4A+O(1)}`$ from $`z=D^{8A}`$; C.50 includes the separate factor $`K`$ already priced above. For the geometric, thin-pair and character terms,

```math
 D^{1/4}\gg D^{1/6}\lambda^2\gg A(\log D)^2,\qquad
 A\log D=o(\Lambda).
```

The thin-pair supremum $`\exp(C A(\log D)^2)`$ is absorbed by $`\Theta=\exp(D^{1/6}\lambda^2)`$. Given B.10 and the required C.10–C.12 character estimates for the tuple, this proves baseline failure $`D^{-3A}`$. Equation (3.7) changes it to $`D^{-2A}`$, since $`L_i\le D^{C(i+1)}`$ and $`A\gg j`$. This last implication uses a rational character estimate at the actual $`\kappa`$. The $`1/375`$ conductor comparison for $`\kappa=4504`$ does not cover $`\kappa=13`$; a proof for the latter belongs to the character estimate.

## Backward deletion and initial pool

For $`T_0=\max_i(1,4M_iK_i)=D^{O(j+1)}`$, (4.4) gives

```math
 \delta_1\le4T_0^2(D^{-2A})^{1/2^{j-2}}
      =4T_0^2D^{-8(j+10)^2}.
```

Hence $`\theta_N=M_0K_0\sqrt{\delta_1}=o(D^{-a'})`$ for every fixed $`a'`$. The reduced pool $`J=2^{m_b^2}`$ pays the polynomial top-count second moment. In (4.6), $`\log U_{\rm top}=O(\Lambda)`$, while the rejection factor is at most $`(2H+1)^{-1}`$ with $`\log H\gg d\Lambda`$. Multiplying these bounds by the $`O(n)`$ predetermined broad bands still gives $`o(1)`$. The rational common-environment estimate is checked separately below. [Broad top bands](broad-band-top-parent-pool.md) · [Reduced pool](reduced-pool-bootstrap-cost.md)

## Actual bottom and top density

For the tuple above the coefficient-spread margin is $`4\epsilon-T/\kappa=11/325>0`$. The height margin $`6a-8\epsilon-T(3+6/\kappa)=14/325>0`$ absorbs bounded rounding and $`O(d+\log d)`$ errors in the windows. Consequently $`\log_2(2X_i)<6d(e_i+adm_b)`$, and division by root or parent primes decreases its logarithm. On every transition, including the last clamped one, $`q e_{i+1}\ge e_i+adm_b`$. Thus each algebraic density has $`u\le6qd`$, a fixed multiple of $`d`$, and $`\log y\ge b\Lambda_b`$. At a retained endpoint C.37 gives $`\log x\gg d\log Y`$: the $`C_X\log y`$ subtraction costs $`o(d\log Y)`$, even for the enlarged fixed $`C_X`$ needed above. The $`O(\log Y)`$ algebraic root, conductor and content divisions also preserve this range. Since $`y\le Y`$ at an active level, $`u\gg d`$. The same upper and lower exponent ranges hold after taking $`x_s`$. In particular the floor $`b=4.68`$ supports the uniform range (C.36) and the short intervals just used.

On the algebraic character side the primary endpoints $`x_{+,F}`$ and $`x_{-,F}`$ have the same leading logarithmic terms $`\log(h_0 M)+6d\log Y`$; their logarithms differ by $`O(d+\log Y+C_X\log y)`$. Hence $`x_{-,F}\ge x_{+,F}^{1/2}`$ eventually. The upper envelope gives $`(\log y)^2/\log x_{+,F}\gg(\log y)/d\gg\lambda`$, while $`u\gg d`$ implies $`y\le x_{+,F}^{1/100}`$ and $`u\gg(\log\log x_{+,F})^5`$. Also $`2\log K_{\max}/\log x_{-,F}=O(1/d)`$ since $`K_{\max}\le4Y^{12}`$. These verify the C.10 algebraic low-conductor range and the C.11 algebraic spacing and small-value conditions on all bands. All constants here may depend on the fixed tuple.

The sharp Dickman loss from the joint-parameter argument is at most $`(2q+o(1))\Lambda_b`$ on the algebraic side. On the rational side $`R_{\rm rat}-T(1+3/\kappa)/(3b)=931/152100>0`$. The conditional reference mean divided by the size of its geometric box is therefore at least $`\exp[-(R_{\rm rat}+2q+o(1))\Lambda_b]`$, including the $`1/\log B`$ denominator-roughness factor. The chosen cap pays this loss since $`v-R_{\rm rat}-2q=1/100`$.

For the incoming B.12–B.13 diagonals let $`\xi=e_i/(dm_b)\ge b`$. Applying the floor alone to the same height gives $`u/d\le6(a+\xi)/b`$. The same-level estimate with one smallest algebraic density has lower coefficient

```math
 11\xi-R_{\rm rat}-2(a+\xi)/b-o(1)
 \ \ge\ 11b-R_{\rm rat}-2(a+b)/b-o(1)
 \ =\ 481829/11700-o(1)>41
```

in $`\Lambda_b`$ units, eventually. The coefficient of $`\xi`$ is positive. B.11 uses $`1+v_{\max}/\mu=O(1)`$, B.13 uses the corresponding top ratio, and D.1/C.69 use a reciprocal true mean negligible on the $`D^{-4A}`$ scale. The value 1000 attained in the original B.12 calculation can therefore be replaced throughout these applications by 41. The same source rational environment bound has margin $`8b-R_{\rm rat}=3533/100>0`$. Its internal terms obey $`KYB^3\log B/V\le K\log B/Y^2=o(1)`$ at or above the floor, for $`V=Y^6`$ and its mesh $`K=\lceil\exp(D^{1/6}\lambda^2)\rceil`$; $`\log K=o(\log B)`$. At the top $`V_0^2/M`$ decays exponentially on the $`d\Lambda_b`$ scale since $`1-6/\kappa=7/13>0`$. These checks concern the true means and the unconditional environment before rejection or field sampling. [Same-level means, §4](joint-parameter-complete-descent.md)
