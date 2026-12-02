# A canonical smooth divisor for the rational-point proposal

Fix one actual descent environment, field and incoming target. The following one-shot proposal gives every rationally eligible point exactly the same mass. Its lower bound improves the rational loss in the **raw proposal budget** to $`T/(3b)`$ in $`\Lambda_b`$ units. The field coverage and concentration arguments use their original rational-density lower bounds. [Sieved-box descent](sieved-box-complete-descent.md) · [Bounded small-prime tests](bounded-smooth-complete-descent.md) · [Multilevel manuscript, Appendix A.3 and B.1–B.14](https://raw.githubusercontent.com/ai4crypt/factoring/784d1a914539d4abb0645e9971f4a8d620c8d1b8/factoring.pdf)

## 1. The divisor selected by an eligible point

Use the notation $`n=\operatorname{bitlength}(N)`$, $`m_b=\operatorname{bitlength}(n)`$, $`B=2^{e_B}`$, $`e_B=\lceil b d m_b\rceil`$, $`M=\lfloor N^{1/d}\rfloor`$, and $`\Lambda_b=(\log 2) d m_b`$. Let $`Q>B`$ be the environment prime, $`r`$ its integer parameter, and $`\tau>B`$ the incoming prime, different from $`Q`$. Write $`h`$ for the denominator coordinate. At an internal request, preserve the incoming congruence $`a\equiv uh\bmod\tau`$ for its supplied root $`u`$ and put $`t=rh-Qa`$. At a top request use $`u=rQ^{-1}\bmod\tau`$ and $`t=(rh-Qa)/\tau`$. In both cases the original geometric box has $`V/2<h\le3V/4`$ and $`MV/16\le rh-Qa\le MV/8`$, implying $`0<a<h<V`$. Keep its primitivity, unit and rough-denominator checks. Rational eligibility requires $`t`$ to be $`B`$-smooth.

Set $`W=\lfloor V^2/\tau\rfloor`$. On the active internal levels $`\tau\le Y`$, $`V\ge Y^s`$ and $`Y\ge B`$. At the top $`\tau\le2Y_0`$, $`V\ge Y_0^s`$. Thus $`W\ge B`$ in both cases eventually. Also $`V=o(M)`$ uniformly and $`\tau\le V`$. For $`16V\le M`$, every eligible $`t`$ is at least $`W`$, including the top cofactor. The public program can enforce these finite guards and use the existing finite backup on failure.

Given the full prime factorization of $`t`$, order its prime factors nondecreasingly with repetitions. Let $`w(t)`$ be the longest prefix product at most $`W`$. Then $`W/B<w(t)\le W`$. If the whole product is included, it equals $`W`$. Otherwise the first excluded factor is at most $`B`$ and would push the product above $`W`$. This rule assigns exactly one divisor to each eligible point.

## 2. One unconditional harmonic trial

Set $`j=\lfloor\log_2 d\rfloor`$, $`\theta=j/e_B`$, $`\alpha=1-\theta`$, so $`d/2<B^\theta\le d`$. Eventually $`1/2\le\alpha\le1`$; this too is an integer-checkable guard. For $`Z_\alpha=\prod_{\ell\le B,\ \ell\ {\rm prime}}(1-\ell^{-\alpha})^{-1}`$, generate a smooth integer $`w`$ together with its factors with unconditional probability $`w^{-\alpha}/Z_\alpha`$. For $`W/B<w\le W`$ retain it with probability $`(W/(Bw))^\theta`$, otherwise reject. Every retained $`w`$ then has raw probability

```math
                     c/w,\qquad c=(W/B)^\theta/Z_\alpha .
```

A rejection consumes the proposal. The program never evaluates $`c`$, runs a search for the saddle point, or restarts this source until a divisor falls in range.

The product sampler is the exact Poisson thinning construction for a fixed rational tilt. Generate mean $`4\int_1^B x^{-\alpha}dx`$ integer-cell marks; for a prime cell $`\ell`$ with integral weight $`w_\ell=\int_{\ell-1}^\ell x^{-\alpha}dx`$, draw a geometric jump $`J\ge1`$ with continuation probability $`\ell^{-\alpha}`$. Retain it with probability $`\ell^{-\alpha}/[4w_\ell J(1-\ell^{-\alpha})]`$. Independent retained multiplicities of $`(\ell,J)`$ then have means $`\ell^{-\alpha J}/J`$, giving independent geometric prime exponents and exactly the stated law. Each mark receives a deterministic primality test. Once the accepted product exceeds $`W`$, the proposal can reject. The mark mean is at most $`4d\log B`$. Integer indices and retained products have polynomial bit length, and the rational power has polynomial denominator $`e_B`$. Sampling and thinning through certified intervals cost polynomial expected bit work uniformly per proposal. The precision tail for a uniform fraction compared with integer cell boundaries is at most $`2B2^{-k}`$ beyond $`k`$ bits. Poisson generation by integer-rate thinning, early abort, and geometric-jump guards are as in the detailed construction. [Smooth-shell source, §§1–2 and 5](tilted-smooth-shell-source.md)

For the normalizer, $`\log Z_\alpha\ll\sum_{\ell\le B}\ell^{-1+\theta}`$ for $`\alpha\ge1/2`$. Chebyshev's prime-count upper bound and partial summation bound this by

```math
 O\left(1+\frac{B^\theta}{\log B}
       +\int_{\log 2}^{\log B}\frac{e^{\theta v}}{v}\,dv\right)
       =O(1+\log\log B+d).
```

Split the integral at $`v=1/\theta`$; above this, put $`z=\theta v`$ and bound $`\int_1^{\log d}e^z/z\,dz\le d`$. Thus $`\log Z_\alpha=o(\Lambda_b)`$. Since $`W\le V^2`$, $`\log W/\log B=O(d)`$ uniformly, and $`|\theta\log B-\log d|\le\log2`$. It follows that

```math
                \log c\ \ge\ \frac{\log W}{\log B}\log d-o(\Lambda_b).
```

This holds also when $`W`$ is only a bounded power of $`B`$. It needs no lower bound for the probability that a trial survives; its exact unconditional mass at individual divisors already accounts for every failed draw. Indeed the total survival probability is $`c\sum_{W/B<w\le W,\ P^+(w)\le B}1/w`$, at most one by construction.

## 3. Exact sampling in the constrained point lattice

For a surviving $`w`$ use the lattice

```math
 \mathcal L_w=\{(a,h):a\equiv uh\bmod\tau,\ Qa\equiv rh\bmod w\}.
```

Because $`Q,\tau>B`$ are distinct primes, $`(Q\tau,w)=1`$. CRT gives a basis $`(D,0),(u',1)`$ with determinant $`D=\tau w\le V^2`$. The second congruence imposes $`w\mid t`$ on both kinds of requests. On a top request $`\tau\mid rh-Qa`$ is already enforced by the first congruence.

Gauss-reduce to a basis $`v_1,v_2`$. Write $`\lambda=\|v_1\|`$, $`H=D/\lambda`$. Reduction gives $`|\langle v_1,v_2\rangle|\le\lambda^2/2`$, $`\|v_2\|\ge\lambda`$, hence $`\lambda\le2H/\sqrt3`$ and $`\|v_2\|\le2H/\sqrt3`$. All legal vectors have norm at most $`2V`$. If $`H>2V`$, only vectors with zero second coefficient fit in this ball. Ambient primitivity leaves only the two candidates $`\pm v_1`$; both will fail if $`v_1`$ has nontrivial content.

Otherwise take the implicit integer coefficient rectangle

```math
   |i|\le\lfloor 2V\|v_2\|/D\rfloor,\qquad
   |j|\le\lfloor 2V\lambda/D\rfloor .
```

The two determinant coordinates prove coverage. Its first side length is at most $`4V\|v_2\|/D+1\le(12/\sqrt3)V/\lambda`$, and its second at most $`4V/H+1\le6V/H`$, since $`H\le2V`$. Thus the number $`L`$ of candidate positions is at most $`42V^2/D`$. In the thin case $`L=2`$. The bounds are computable by integer square roots.

Draw uniformly from the two candidates or the rectangle, keep the result with probability $`LD/(64V^2)`$, and check the original geometry and ambient primitivity. The coin is valid since $`D\le V^2`$. Every legal primitive point of $`\mathcal L_w`$ has exact mass $`D/(64V^2)`$, independent of its coordinates. The algorithm samples a pair of coefficient indices and carries out polynomial bit work, without listing the points in this box. A finite sanity check compared this proposal's support with literal enumeration on 1,212 small lattices (9,365 primitive points and 493 thin lattices). The mass identity follows from the preceding proof.

Use the predecessor's bounded tests to check denominator roughness and factor the rational cofactor when smooth. Keep that cofactor only if $`w=w(t)`$, before counting any algebraic-test opportunity. Inspect all required factor-or-unit gates. Every rationally eligible point has exactly one surviving representation. Its unconditional raw mass, excluding the independent top slot choice, is therefore

```math
                   \lambda_*=(c/w(t))\,\tau w(t)/(64V^2)
                              =c\tau/(64V^2).
```

In particular it is the same for all rationally eligible points of this request. The root, field and environment keep their original values. Each accepted top slot and eligible point gets the same joint mass $`\lambda_*/J`$, since all slots use the same public target, $`W`$, $`B`$ and $`V`$; a rejected slot consumes its proposal.

## 4. Uniform raw rate and complete work

The old A.3 common mass on geometric points was $`\lambda_0=1/(|I_h|\lceil V/\tau\rceil)\asymp\tau/V^2`$, for $`I_h=(V/2,3V/4]`$. At every active target the change multiplies point mass on the eligible set by $`\lambda_*/\lambda_0\asymp c`$. Set $`x=MV/8`$ internally and $`x=MV/(8\tau)`$ at the top. The original good-environment rational count gives rational probability at least $`\exp[-u_x\log d-o(\Lambda_b)]`$, $`u_x=\log x/\log B\asymp d`$, uniformly on these ranges. This is its sharp Dickman lower loss $`u_x(\log u_x+O(\log\log(3u_x)))`$; fixed band and denominator logarithms are negligible. The original environment probability and count-to-mean estimates are retained with their own upper loss $`R_{\rm env}>T(1+s/(2\kappa))/(3b)`$.

Multiplying the rational probabilities by the point-mass ratio, the new negative log is at most

```math
             \frac{\log(x/W)}{\log B}\log d+o(\Lambda_b).
```

Internally $`x/W\ll M\tau/V\ll M`$; at the top $`x/W\ll M/V\ll M`$. As $`\log d=(1/3+o(1))(\log 2)m_b`$, $`\log M=(T+o(1))(\log2)d^2m_b`$ and $`\log B=(b+o(1))(\log2)d m_b`$, this proves raw rational loss at most $`(T/(3b)+o(1))\Lambda_b`$. In particular when $`\log W=o(d\log B)`$, the possible mass gain is subleading and the original numerator already satisfies $`\log x\le\log M+o(d\log B)`$. No estimate at such a small $`W`$ is extrapolated from the top band.

On a good internal request the predecessor good candidate count is at least its certified fraction of the reference mean. Every counted point has the new mass above. The number of good candidates summed over accepted fields at a covered top target is treated likewise with the common extra $`1/J`$. The raw budget coefficient can therefore be any $`v>R_{\rm raw}+sq/3`$, with $`R_{\rm raw}>T/(3b)`$. Conditional on rational eligibility the good fraction still has the old lower bound with algebraic loss $`sq/3+o(1)`$; the algebraic-opportunity cap with coefficient $`sq/3+.01`$ still suffices. Likewise the good-to-candidate fraction for the candidate cap is unchanged. Any proper-factor exit is an absorbing success; every good row counted before is present in the new law. No success bound requires reproducing a factor exit from an ineligible point. The induction, finite child caps and uniform epoch success follow from these three comparisons.

Every unsuccessful divisor draw, rejected geometry, failed primality or roughness test, noncanonical divisor, rejected field and unsuccessful child consumes the appropriate raw or child budget. No additional costly algebraic test is made before a matching canonical divisor and all rational predicates. The raw count has its deterministic cap; the harmonic trial and lattice operations have polynomial conditional expected cost at every reached position. In particular one can sum conditional costs **before** each raw draw. Every launched search, even in a bad field, has a uniform worst-input expected-cost bound from its capped number of positions. The upper bound on the expected number of launched searches continues to follow from the original private-coordinate sampler. If the input has too many prime divisors, its preliminary screen failure is decided before all subsequent fresh draws and may multiply their uniform expected budget. Approximate numeric predicates retain the previous independent amplification and union bound on their discrepancy probabilities; a discrepancy cannot increase the hard position counts. These observations charge the full expected work without conditioning time already spent on a rare future result. Geometric epoch restarts and the verified proper-factor worklist are as in the complete proof.

## 5. A complete parameter instance

Use the exact decimals

```math
 (s,q,\sigma,T,\kappa,b,\epsilon,a,R_{\rm env},R_{\rm raw},v)
 =(3.005,4.01,2.0025,5.38,5,2.386,.27,7.174,.979,.753,4.771).
```

The positive differences $`4\epsilon-T/\kappa`$, $`sa-8\epsilon-T(3+s/\kappa)`$, $`b(q-1)-a`$, $`R_{\rm env}-T(1+s/(2\kappa))/(3b)`$, $`R_{\rm raw}-T/(3b)`$, and $`v-R_{\rm raw}-sq/3`$ are respectively

```math
  1/250,\quad 2449/100000,\quad 393/50000,\quad 229/149125,
  \quad 4987/3579000,\quad 79/60000.
```

Here $`s-1-\sigma=.0025`$, $`q(\kappa-7/2)-2s=1/200`$, and $`3<s<\kappa`$. The original environment margin $`(2s-4)b-R_{\rm env}`$ is positive. The same-level mean margin $`(2s-1)b-R_{\rm env}-s(a+b)/(3b)`$ exceeds $`6.96`$; the slope $`2s-1-s/(3b)`$ is positive. The algebraic endpoint coefficient $`s(1+a/b)<13`$. The recentered moment uses the same $`q=4.01`$ as the lower-sieve proof. The recognizer bounds are $`2.1\sqrt{T/(3\kappa)}<1.26`$ and $`2.1\sqrt{T/(3\kappa q)}<.63`$. The maximum of the five resulting epoch cost coefficients

```math
  3b,\quad \max(8/3,b+2),\quad b+2\kappa/3+1.26,\quad b+v,
  \quad b+sq/3+.01+.63
```

is $`3b=7.158`$, with $`b+v=7.157`$. On the arithmetic inputs of the sieved-box proof the resulting total expected bit bound is $`\exp[(7.158/\sqrt[3]{5.38}+o(1))\Lambda]`$, where $`\Lambda=(\log N)^{1/3}(\log\log N)^{2/3}`$. Its leading constant is $`4.085052122\ldots`$. The remaining algebraic smoothness condition still contributes its full cost.
