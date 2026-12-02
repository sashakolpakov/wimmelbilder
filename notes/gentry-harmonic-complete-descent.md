# Complete descent with small modular squares and a canonical rational divisor

Let $`n=\operatorname{bitlength}(N)`$ and $`\Lambda=(\log N)^{1/3}(\log\log N)^{2/3}`$. Under the arithmetic inputs of the preceding complete descent, a fixed classical algorithm given $`N`$ has total expected bit complexity

```math
 \exp\!\left[\left(\frac{7.29}{\sqrt[3]{6.06}}+o(1)\right)\Lambda\right].
```

The coefficient is $`3.9985572664\ldots`$. The work includes rejected proposals, unsuccessful epochs, construction of the square relation and processing of all verified divisors. The arithmetic inputs include the rational and algebraic supply and concentration estimates for the shared field pool, bounded small-prime recovery, and the H.6–H.7 operations for characters and algebraic square roots. Section numbers refer to the November 26 multilevel manuscript with SHA-256 2b534eaf77fb2b9712018879059d8d4667c40c0a4adf2fff90efc22fb356cfc9. [Sieved-box descent](sieved-box-complete-descent.md) · [Bounded small-prime recovery](bounded-smooth-complete-descent.md) · [Multilevel manuscript](https://raw.githubusercontent.com/ai4crypt/factoring/784d1a914539d4abb0645e9971f4a8d620c8d1b8/factoring.pdf)

The proof uses three estimates at different points in the algorithm. The [bounded recognizer](bounded-smooth-complete-descent.md) recovers small prime factors with a verified output and a capped probability of missing one. The [field-pool argument](frequency-energy-complete-descent.md), [recentered moment estimate](recentered-descent-proxy.md), [narrow search boxes](narrow-box-complete-descent.md) and [denominator sieve](sieved-box-complete-descent.md) give simultaneous coverage for the sampled fields. The [small-square sampler](gentry-private-product-proposal.md) and [canonical divisor sampler](harmonic-divisor-proposal.md) determine the two raw proposal probabilities used below.

## Schedule and environment

Use the following exact rational parameters.

```math
\begin{aligned}
 (s,q,\sigma,T,\kappa,b,\epsilon,a)&=(3.01,4.01,2.005,6.06,8,2.43,.19,7.31),\\ (R_{\rm env},R_{\rm raw},v)&=(1,.833,4.86).
\end{aligned}
```

Set $`m_b=\operatorname{bitlength}(n)`$, choose the least odd $`d\ge3`$ with $`Td^3m_b\ge n`$, and put $`\Lambda_b=(\log 2)d m_b\sim\Lambda/T^{1/3}`$. Use $`k=\kappa d`$, $`e_B=\lceil bdm_b\rceil`$, $`e_0=\lfloor(n-5)/(2k)\rfloor-1`$, $`e_{i+1}=\max(e_B,\lceil(e_i+adm_b)/q\rceil)`$, $`B_0=2^{e_B}`$, $`Y_i=2^{e_i}`$ and $`V_i=2^{\lceil s e_i\rceil}`$. The field slots, coefficient windows, broad prime bands and bottom stopping rule are specified in the sieved-box proof. Draw the common public pool before the private attempts.

The margins for coefficient variation, height and reaching the bottom are

```math
 4\epsilon-T/\kappa=1/400,\qquad
 sa-8\epsilon-T(3+s/\kappa)=921/40000,\qquad
 b(q-1)-a=43/10000.
```

The lower denominator sieve has $`2<\sigma<3`$ and $`s-1-\sigma=1/200`$. The rational character range satisfies $`q(\kappa-7/2)-2s=481/40>0`$. In C.37 the fixed excess $`s-3=.01`$ pays the $`O(\log Y)`$ endpoint terms as $`d\longrightarrow\infty`$. We have $`s<\kappa`$ and $`s(1+a/b)<13`$. The recentered moment uses $`q=4.01`$ and the same $`O(1)`$-accurate level count as in the preceding proof.

Use $`R_{\rm env}`$ in B.8, the incoming mean estimates and the field-pool argument. Its margin above $`T(1+s/(2\kappa))/(3b)`$ is $`2399/194400`$. The exceptional-count margin $`(2s-4)b-R_{\rm env}`$ exceeds $`3.90`$. The value of $`(2s-1)\xi-R_{\rm env}-s(a+\xi)/(3b)`$ exceeds $`7`$ at $`\xi=b`$, and the slope is positive. For unbounded $`\xi=e_i/(dm_b)`$ the uniform algebraic loss is $`sq/3+o(1)`$. These are the hypotheses of the simultaneous coverage and backward deletion argument with the original joint laws for roots and fields. [Environment and endpoint estimates](sieved-box-complete-descent.md) · [Recentered proxy](recentered-descent-proxy.md)

## Two probability estimates at different stages

**One private row.** Write $`H_s=4\lceil N^{1/3}\rceil^2`$. Draw one Vallée half representative whose centered square lies in $`[-H_s,H_s)`$, correct its actual proposal mass down to $`1/(10n^2H_s)`$ for all sufficiently large inputs, then choose a fair sign after excluding zero. Reject nonpositive squares. The public row starts from $`h^2\equiv A/1\bmod N`$, where $`0<A<H_s<N`$ is squarefree with at most $`2k`$ factors in the permitted bands. One bounded test through $`2Y_0`$ recognizes $`A`$. A launch starts a top job for each prime in $`A`$. Raw algebraic values elsewhere in the descent have their separate $`\sqrt N`$ guard. [Private-product proposal and finite schedule](gentry-private-product-proposal.md) · [Gentry, pp. 411–416](https://www.ionica.nl/wp-content/uploads/2019/04/the-LLL-Algorithms.pdf#page=419)

Conditional on any covered pool, count $`m`$-prime products of size at most $`2^{\lfloor\log_2(H_s-1)/2\rfloor}`$ across the covered bands, with $`m\sim2k/3`$. Among equal-squareclass pairs, remove pairs with a repeated prime and divide by at most $`4^m`$ ordered decompositions of their product. The loss $`1/2^{\omega(N)}`$ from matching squareclasses cancels against the number of roots per good unit square, also for odd moduli with repeated prime factors. The explicit lower bound $`p_{\rm new}`$ in the private-product calculation has $`\log(1/p_{\rm new})\le(4\kappa/9+o(1))\Lambda_b`$. Each rejected draw counts against the private attempt ceiling $`\lceil32(\mathscr C+1)/p_{\rm new}\rceil`$, where $`\mathscr C`$ is the original column bound with log coefficient $`b`$. A launch requires a positive $`2Y_0`$-smooth unit below $`H_s`$. Its probability, including shapes outside the lower count, is at most $`2^{\omega(N)}\Psi(H_s,2Y_0)/(20n^2H_s)`$ in the ideal sampler. The smooth-number upper bound supplies the matching loss $`4\kappa/9`$ after the high-$`\omega(N)`$ screen. Thus the expected number of launched trees has coefficient at most $`b`$. Private tapes use the padded schedule.

**One rational point in a launched tree.** Fix an actual incoming prime $`\tau`$, root and field. At the top take the root of the rational linear polynomial modulo $`\tau`$. Write $`M=\lfloor N^{1/d}\rfloor`$, $`V=V_i`$ and $`W_*=\lfloor V^2/\tau\rfloor`$. Each rationally eligible cofactor $`t`$ has a uniquely selected divisor $`W_*/B_0<w\le W_*`$, the longest prefix of its prime factors in nondecreasing order whose product is at most $`W_*`$. A single tilted smooth draw followed by thinning assigns raw mass $`c/w`$ to each possible $`w`$. Sampling a primitive point from the determinant-$`\tau w`$ lattice assigns common mass $`\tau w/(64V^2)`$ to each legal point. This includes the case where all short lattice points lie on one line. Verify the rational predicates and the canonical divisor before consuming an algebraic-test opportunity. Every eligible point has raw mass $`c\tau/(64V^2)`$, with the additional common factor $`1/J`$ for the top slot. [Harmonic divisor, lattice sampling and exact raw mass](harmonic-divisor-proposal.md)

Relative to the earlier sampler the gain on the eligible set is $`\asymp c`$, with

```math
 \log c\ \ge\ \frac{\log W_*}{\log B_0}\log d-o(\Lambda_b).
```

The rational-density upper size is $`x=MV/8`$ internally and $`x=MV/(8\tau)`$ at the top. In both cases $`x/W_*\ll M`$, giving sampled rational loss at most $`(T/(3b)+o(1))\Lambda_b`$. Use $`R_{\rm raw}`$ for the raw proposal count. Its margin above $`T/(3b)`$ is $`419/243000`$, and $`v-R_{\rm raw}-sq/3=109/30000`$. The common point mass preserves the algebraic opportunity and good-candidate fractions at each request, including across top slots. The backward induction therefore applies to each job launched from a retained private row, with its conditional success allowance. It requires no independence assumption for sibling fields.

The verified public relations represent the factors of $`A`$. Their product represents $`h^2`$, with the denominator record empty. Conditional on the public decisions of the ideal sampler up to root comparison, each retained row has an independent uniform root in its full square fiber. A public nonzero parity dependency gives factor probability $`1-2/2^{\omega(N)}`$ on operands needing a split, including in the presence of repeated public squares.

## Finite work on the harmonic tape

Use $`e=e_B`$, $`j=\lfloor\log_2d\rfloor\ge1`$, $`\theta=j/e`$ and $`\alpha=1-\theta\ge1/2`$. The tilted mark mean is

```math
 4\int_1^{B_0}x^{-\alpha}\,dx=4e(2^j-1)/j .
```

Generate $`H_0=4e(2^j-1)`$ independent $`{\rm Pois}(1)`$ counts and keep each event with rational probability $`1/j`$. Put $`P=n+e+d+\operatorname{bitlength}(W_*)+\operatorname{bitlength}(V)+20`$, $`L=16P`$. Reject the raw trial on a count or geometric jump exceeding $`L`$, or on a comparison unresolved at $`L`$ random bits. A mean-one count exceeds $`L`$ with probability at most $`\exp(1)2^{-L}`$; its truncated cumulative probabilities are $`\exp(-1)\sum_{i=0}^u1/i!`$. Each geometric jump has continuation probability $`\ell^{-\alpha}\le2^{-1/2}`$ at its prime $`\ell`$, hence tail at most $`2^{-L/2}`$.

The mark distribution has cumulative probabilities $`(a^\theta-1)/(2^j-1)`$ at integer boundaries $`1\le a\le B_0`$. Binary search locates its cell in $`O(e)`$ comparisons. Compare rational powers by integer powers or by certified bisection. In the retention probability the cell weight $`\int_{\ell-1}^\ell x^{-\alpha}dx`$ is at least $`1/B_0`$, and $`1-\ell^{-\alpha}>1/4`$. Computing powers to $`L+4e+2\lceil\log_2(e+1)\rceil+20`$ fractional bits gives the retention probability within $`2^{-L-3}`$. An ambiguity at any cell boundary costs $`O(B_0\,2^{-L})`$ per decision; a single threshold costs $`O(2^{-L})`$. For uniform rectangle indices in a range of cardinality $`U`$, use fixed blocks of $`L+\operatorname{bitlength}(U)`$ bits and reduction modulo $`U`$, with total variation at most $`2^{-L}`$. Deterministic primality testing, capped products and Gauss reduction all cost polynomial bit work on this tape. [Exact tilted construction, §§2 and 5](tilted-smooth-shell-source.md)

The conditional discrepancy per harmonic trial is

```math
 O\!\left(H_0 L^2(B_0+1)2^{-L}+H_0 2^{-L}+H_0L2^{-L/2}\right)\le2^{-4n}
```

eventually. An epoch has at most $`\exp(O(\Lambda_b))`$ raw positions. The private source has its separate $`2^{-2n+o(n)}`$ epoch coupling error. Both implementations have deterministic caps, and the previously amplified small-prime tests keep their own caps. These errors preserve a fixed positive epoch success probability and contribute negligible expected work. A miss by the preliminary high-$`\omega(N)`$ screen costs at most $`2^{-n}\exp(O(\Lambda_b))`$ in expectation.

## Expected bit cost

The private coordinate and child recognizer coefficients satisfy $`g_0=2.1\sqrt{T/(3\kappa)}<1.056`$ and $`g_1=g_0/\sqrt q<.528`$. Work per epoch has the following upper log coefficients in units of $`\Lambda_b`$, up to $`o(1)`$.

| Operations charged | Upper coefficient |
| --- | ---: |
| Bottom factor base, dense elimination and expanded H.7 square roots | $`3b=7.29`$ |
| Field setup and H.6 evaluations | $`\max(8/3,b+2)=4.43`$ |
| All private attempts and coordinate tests | $`b+4\kappa/9+1.056=31687/4500`$ |
| Raw proposals in all launched trees | $`b+v=7.29`$ |
| Algebraic tests after rational acceptance | $`b+sq/3+.01+.528=209741/30000`$ |

The maximum is $`7.29`$. Each new epoch has a fixed success lower bound conditional on reaching it. Summing over geometric restarts and the $`O(n)`$ operands in the verified factor worklist preserves the leading coefficient. Primality, perfect powers, finite guards and the persistent trial-divisor backup are as in the complete descent. Finally $`6.06\cdot4^3-7.29^3=.419511>0`$. Lean checks the finite mass identity, parameter margins, work maximum and final coefficient comparison. The field-count estimates and the probability and complexity arguments above are ordinary mathematical proofs relative to the cited inputs. [Lean certificate](../formalization/complete-descent/GentryHarmonicCompleteDescent.lean) · [Reproduce the finite checks](../formalization/complete-descent/README.md)
