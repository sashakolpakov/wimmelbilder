# Exact aggregate powering during a sign-only birth epoch

Use the full-word source 1ef5003c4da73e95800a6f8053216352c9019489f339092ee3932ab204294107, the sign-only policy 246d6ab7c7b36f0657c6b10d86c6309b1b7e7159e47b24dddd4ad7d30a967eae, and the saturation-before-insertion implementation 7442da2e14ebf6d816a3bfccc16574560da615ffffb4c3cdf26be18422afc0f6. Work in their explicit maximal quadratic order. At state $`t`$ denote the product of the actual **chosen oriented integral HNF atoms, each once**, by $`A_t`$, its positive ideal norm by $`a_t`$, and $`A_t/\bar A_t`$ by $`K_t`$. All current dual coordinates are nonzero. The source is $`P=A_t^e`$; write $`q=2e+1`$. On a living step it supplies a primitive ideal $`J`$, $`m=\mathrm NJ\le Y<N`$, and

```math
J=(\gamma_t)A_t^{2e},\qquad
 \gamma_t=\beta_t/a_t^e,\qquad
 f_t=\mathrm{Nm}\beta_t,\quad |f_t|=m,\quad
 \theta_t=\beta_t^2/m.
```

The source gives $`(\theta_t)=K_t^{-2e}(J/\bar J)`$. Equivalently, $`\gamma_t/\bar\gamma_t=\operatorname{sgn}(f_t)\theta_t`$, so its principal ideal is that of $`\theta_t`$. The supplied $`\theta_t`$ is totally positive, has norm one and strictly positive phase, and its scalar modulo $`N`$ is $`\operatorname{sgn}f_t`$.

## A detectable clean power step

After the proper norm-gcd gate, put $`d=\gcd(m,c)`$. The ramified component $`R_c=(d,\sqrt D)`$ satisfies $`\bar R_c=R_c`$ and $`R_c^2=(d)`$. Compute the old-supported part $`g`$ of $`m_0=m/d`$ by saturation against the old norm product, and the fresh part $`r=m_0/g`$. The special case $`g=1`$ is already detected by $`\gcd(m_0,a_t)=1`$. Split 2 belongs to the unramified support test.

Assume $`g=1,\ r>1`$. The old atoms are untouched. The implementation inserts the entire fresh part $`J/R_c`$ as one oriented atom, in the child's orientation. The sign-only update preserves each old chosen orientation. Consequently

```math
A_{t+1}=A_t(J/R_c),\qquad
 \boxed{\ K_{t+1}=(\theta_t)K_t^q\ }.
```

This is an equality of fractional norm-one ideals with an acquired positive generator for the principal factor. It holds for every hidden prime-power profile of $`r`$. For ordinary integral ideals there are also the exact identities

```math
A_{t+1}R_c=(\gamma_t)A_t^q,\qquad
 A_{t+1}^2=(\gamma_t^2/d)(A_t^2)^q.
```

The cochain $`\gamma_t^2/d`$ is totally positive. The unsquared formula in ordinary ideal classes retains the known ramified class; the squared formula is valid in narrow classes. Detecting these identities uses the norm gcd, the ideal records, and one coprimality test, without testing squarefreeness of $`r`$.

## The correction on a general birth step

On $`r>1`$, write every old chosen HNF $`Q_i^{\rm ch}`$ in the newly refined **persistent chosen orientations** as $`\prod_{j\in D_i}U_j^{k_j}`$, with disjoint daughter sets and $`k_j\ge1`$. This is an equality of integral ideals: daughter choices implement both the old dual sign and the stored substitution sign. Define

```math
A_{\rm old}'=\prod_{j}U_j,\qquad
 W_{\rm old}=\prod_jU_j^{k_j-1},\qquad A_t=A_{\rm old}'W_{\rm old}.
```

A mere orientation split with all $`k_j=1`$ contributes no multiplicity loss. Factor the child *by acquired coprime norm components* as $`J=R_cJ_{\rm ov}J_{\rm fr}`$, where $`\mathrm N J_{\rm ov}=g`$ and $`\mathrm N J_{\rm fr}=r`$. Equivalently $`J_{\rm ov}`$ is a product of the matching $`U_j`$ or $`\bar U_j`$ with the actual positive child exponents; opposite orientation is retained as such. Both component HNFs are obtained by reduction of the unramified child root modulo $`g,r`$, or by ideal gcd/splitting. These operations use no prime factorization.

For the one-opaque-block insertion of 7442da2e, set $`A_{\rm fr}'=J_{\rm fr}`$ and $`W_{\rm fr}=O`$. More generally, **if an explicitly acquired insertion policy** writes $`J_{\rm fr}=\prod_\ell V_\ell^{h_\ell}`$ on fresh pairwise coprime norm blocks in child orientations, set $`A_{\rm fr}'=\prod_\ell V_\ell`$, $`W_{\rm fr}=\prod_\ell V_\ell^{h_\ell-1}`$. This variant describes its own next source. The sign-only update gives $`A_{t+1}=A_{\rm old}'A_{\rm fr}'`$.

With $`V_t=W_{\rm old}J_{\rm ov}W_{\rm fr}`$, multiplication now gives the full correction

```math
\boxed{\quad A_{t+1}R_c V_t=(\gamma_t)A_t^q,\qquad
 K_{t+1}(V_t/\bar V_t)=(\theta_t)K_t^q.\quad}
```

The ramified correction drops out of the norm-one equation exactly. Its ordinary class counterpart is $`[A_{t+1}]=[A_t]^q[R_cV_t]^{-1}`$. Its squared integral-ideal counterpart has principal factor $`\gamma_t^2/d`$ and correction $`V_t^2`$ on the left. All actual signed split multiplicities, including dyadic ones, are present through $`V_t/\bar V_t`$.

The multiplicity bookkeeping has a separate telescoping check,

```math
\mathrm N(W_{\rm old}W_{\rm fr})=a_t r/a_{t+1},\qquad
 \sum_{t<k}\log_2\mathrm N(W_{\rm old}W_{\rm fr})
 =\log_2a_0+\sum_{t<k}\log_2 r_t-\log_2a_k.
```

Old-overlap norms $`g_t`$ must be charged separately in $`V_t`$. An opaque atom of norm $`p^2`$, for example, contributes the actual oriented prime ideal squared to $`A_t`$. Replacing it by its primitive prime base would change $`A_t`$; such a replacement contributes $`W_{\rm old}`$ when it is genuinely acquired. Thus the recurrence applies to the specified representation, not to a hypothetical radical of every atom.

## Iteration and cost

Over $`k`$ consecutive birth steps with persistent signs let $`U_0=1,\ U_{t+1}=\theta_t U_t^q`$. Then

```math
K_k\prod_{t<k}(V_t/\bar V_t)^{q^{k-1-t}}
             =(U_k)K_0^{q^k}.
```

On consecutive clean steps the entire correction product is the unit ideal. In that case $`[K_k]_+=[K_0]_+^{q^k}`$ even in the narrow class group. In every case $`U_k`$ is a totally positive norm-one **element**, whose full ideal is specified by this equation. A class equality alone does not show it is a unit. Its scalar is the known product of $`\operatorname{sgn}f_t`$, since $`q`$ is odd. With source phase $`T=n+6`$ and error $`E=2+\frac14\log_2D`$, its phase for $`k>0`$ lies between $`2(T-E)(q^k-1)/(q-1)`$ and $`2(T+E)(q^k-1)/(q-1)`$.

The worker stores actual HNFs and the compact product/power program; it need not expand a power of numerical size $`q^k`$. Each displayed binary exponent has $`O(1+k\log q)`$ bits. A phase upper bound has polynomial bit length, and evaluating the sum of logarithms to a fixed absolute error costs $`O(k\log q+\log(k+1))`$ extra bits per atom plus its written height. Modular evaluations use $`N`$-unit denominators on the living branch. The stepwise HNFs for $`W_{\rm old}`$, $`J_{\rm ov}`$, and $`W_{\rm fr}`$ have log norms at most $`\log a_t,\log Y,\log Y`$, respectively; $`e\log a_t`$ is already charged by the source. Full ideal-column checks can use exact common refinements and binary exponent sums. Work is polynomial in the recorded input and the paid number of steps.

If $`r=1`$, these one-step identities still hold for the *provisional* post-refinement product that keeps the old chosen signs and inserts no fresh atom. The sign-only epoch ends there. If a newly computed nonzero-coordinate dual flips a set of daughter choices, the realized next aggregate is the provisional one times $`\prod_{\rm flipped}\bar U_j/U_j`$; that fractional factor must be included before continuing. None of these formulas supplies a frequency for the clean gate, a unit from a class-power orbit, or a bound on useful stopping before the support cap.
