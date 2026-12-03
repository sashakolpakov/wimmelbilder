# Sampling a real quadratic ideal phase with the original tag

Fix $`D=c_0M\equiv1\bmod8`$, $`M=pq`$ an odd semiprime, $`c_0\le73`$ an odd prime coprime to $`M`$, and $`O=\mathbb Z[\sqrt D]`$. Start with a supplied invertible integral cyclic ideal $`I=(a,r+\sqrt D)`$ of norm $`a\le\sqrt D`$, an $`M`$-unit, and a signed label $`v=\pm a`$. The original protected root satisfies $`h^2=\kappa v\bmod M`$, with finite signed helper key supported on $`2,c_0`$. All choices below use public data and independent coins.

For $`x\in\mathbb Q(\sqrt D)^\times`$ put

```math
 s(x)=\tfrac12\log_2|\sigma_1(x)/\sigma_2(x)|,\qquad
 \sigma_1(\sqrt D)=\sqrt D,\quad\sigma_2(\sqrt D)=-\sqrt D .
```

Multiplication by $`\alpha`$ from $`I`$ to $`J=\alpha I`$ preserves primitivity in the respective rank-two lattices and preserves every absolute normalized norm $`|\mathrm{Nm}(\alpha x)|/\mathrm{Nm}J=|\mathrm{Nm}x|/\mathrm{Nm}I`$. Absolute square/helper residuals are class invariants. Changing the representative changes the coordinate cost of finding them.

## Computing a binary phase

For any nonnegative integer $`T\le X`$, compute a factor or a bounded primitive cyclic ideal $`J=\alpha I`$ with $`\mathrm{Nm}J\le8\sqrt D`$ and $`|s(\alpha)-T|=O(1+\log D)`$. Work and storage are polynomial in $`\log D+\log(2+X)`$, including modular evaluation of the multiplier as a product and squaring program.

For one reduction take an invertible integral $`L`$ of norm $`a_L`$ and an integer $`w=O(1+\log D)`$ in absolute value. The inverse ideal $`L^{-1}`$ has embedding covolume $`2\sqrt D/a_L`$, and a rational basis is obtained by HNF from the defining linear containment $`\lambda L\subset O`$. Apply two-dimensional LLL to this basis in the metric

```math
 Q_w(x)=2^{-2w}\sigma_1(x)^2+2^{2w}\sigma_2(x)^2 .
```

The diagonal scaling has determinant one. A rational Gram approximation within a factor two in each direction suffices for $`Q_w(\lambda)\le16\sqrt D/a_L`$: the ordinary $`3/4`$-LLL squared-length bound in dimension two is $`\sqrt2`$ times the square root of its Gram determinant. The exact Gram determinant before rounding is $`4D/a_L^2`$. Its least eigenvalue is at least this determinant divided by its trace. The rational basis and trace bound have polynomial bit size for $`a_L=D^{O(1)}`$, so rational interval approximation of $`\sqrt D`$ to polynomial bit precision gives the asserted relative bounds.

Now $`L'=(\lambda)L`$ is integral, so $`1\le a_L|\mathrm{Nm}\lambda|\le8\sqrt D`$, and

```math
 2^{2|s(\lambda)-w|}\le Q_w(\lambda)/|\mathrm{Nm}\lambda|\le16\sqrt D .
```

Since $`a_LO\subset L`$, $`a_L\lambda\in O`$. When $`a_L`$ is an $`M`$-unit the evaluation $`\sqrt D\mapsto0\bmod M`$ has a legal denominator. For $`M>64c_0`$ the new integral norm is less than $`M`$, hence gives a proper gcd or is a unit; in the latter case $`\lambda(0)`$ is a unit too. Smaller inputs allow bounded trial division.

Read $`T`$ in binary. Maintain an integral principal $`B_i=(\alpha_i)`$ of norm at most $`8\sqrt D`$, starting at $`O`$. For the next prefix $`t'=2t_i+b`$, reduce $`L=B_i^2`$ with $`w`$ within two of $`t'-2s(\alpha_i)`$. Set $`\alpha_{i+1}=\lambda\alpha_i^2`$. The bound above restores phase error $`O(1+\log D)`$ independently at each step, so $`w`$ has the necessary size. Compute phase by summing logs of the short multipliers with the indicated doubling. In particular take absolute log errors at most $`1/[32(2+X)]`$ per fresh term. Their accumulated error remains below one since the sum of all their doubling coefficients is $`O(2+X)`$. Each fresh multiplier has polynomial bit size, with both nonzero embeddings of log magnitude $`O(1+\log D)`$ by its norm and metric bounds. Computing these logs to the required precision costs polynomial bit work. Only the compact representation of $`\alpha_i`$ is used.

Finally reduce $`L=I B_{\rm final}`$ at $`w`$ within two of $`T-s(\alpha_{\rm final})`$. Divide the resulting integral ideal by its actual positive integer content to obtain primitive cyclic HNF $`(a',r'+\sqrt D)`$. In fact for HNF basis $`(A,0),(B,C)`$, stability under $`\sqrt D`$ gives $`C\mid A,B`$. Division by $`C`$ has phase zero and an $`M`$-unit denominator. Every intermediate $`a_L`$ is $`D^{O(1)}`$ and is an $`M`$-unit on a living branch. Including this content correction in the final $`\alpha`$, take $`v'=\mathrm{Nm}(\alpha)v=\pm a'`$ and $`h'=\alpha(0)h\bmod M`$. The sign of the norm is available from the program, and $`\alpha(0)^2=\mathrm{Nm}\alpha\bmod M`$.

## Counting the acquired phases

Fix $`K\ge1`$. Write $`\mathcal W_I(K)`$ for the set of primitive $`x\in I`$ with $`0<f=|\mathrm{Nm}x|/a=\delta z^2\le K\sqrt D`$, for $`\delta\in\{1,2,c_0,2c_0\}`$ and integer $`z`$. Let $`R=\log_2\epsilon`$ for the least unit $`\epsilon>1`$ of norm $`+1`$ in the written order with positive first embedding. Its unit powers preserve $`f`$, shifting phase by integer multiples of $`R`$. The sampler needs neither $`\epsilon`$ nor $`R`$.

Draw $`T`$ uniformly from the integers in $`[0,X]`$ for $`X=100(D+2)^3`$. This exceeds $`4R`$. Indeed the continued fraction of $`\sqrt D`$ has fewer than $`4(D+2)`$ complete quotients by the pairs $`0\le m_i\le\sqrt D,\ 1\le d_i\le2\sqrt D`$. At most two periods give a norm-one Pell unit; its partial quotients are at most $`2\sqrt D`$. The convergent recurrence gives $`R\le 8(D+2)\log_2(2\sqrt D+2)+\log_2(2\sqrt D+2)`$, sufficient for the stated $`X`$.

For $`H`$ larger than a sufficiently large absolute constant times $`1+\log D`$, let $`\mu_I(H)`$ be the **fraction of the period** covered by the intervals of radius $`H/2`$ about $`-s(x)`$, $`x\in\mathcal W_I(K)`$, modulo $`R`$. This is invariant under a change of representative, since it translates every interval equally. The chance that the sampled integer $`T`$ lies in this periodic union is at least $`c\mu_I(H)`$ for an absolute $`c>0`$. In the nonempty, non-full case cut the circle at a complementary point. Each occupied component is an interval of length at least $`H`$, hence contains at least half its length in integers under any shift when $`H\ge2`$. The range $`[0,X]`$ contains at least $`X/(2R)`$ whole periods cut at that point since $`X\ge4R`$. If the circle is full every sample works. Any one witness thus gives $`\mu_I(H)\ge\min(1,H/R)`$, while additional separated witnesses can raise it.

For a sample in this union there is a unit translate with $`|s(x)+T+jR|\le H/2`$. After the actual principal phase shift, $`\xi=\alpha x\epsilon^j\in J`$ satisfies $`|s(\xi)|\le H`$. Since $`|\mathrm{Nm}\xi|=a'f\le8KD`$, the expression $`\xi=a'k+(r'+\sqrt D)y`$ has $`\log_2(1+|y|)\le H+O(\log(2KD))`$.

## Recognizing the witness

Test $`y=0`$ directly, and otherwise negate the primitive vector if needed so $`y>0`$. For the nearer of $`\theta=(\pm\sqrt D-r')/a'`$, factorization of $`(a'k+r'y)^2-Dy^2`$ gives $`y|k-\theta y|\le K`$. For its convergents $`p_i/q_i`$, write $`(k,y)=r(p_i,q_i)+s(p_{i-1},q_{i-1})`$ with $`q_i\le y<q_{i+1}`$. Let $`u=y/q_i,\ V=q_{i-1}/q_i,\ W=[a_{i+1};\ldots]+V`$. The error is $`u|s-u/W|\le K`$, with $`1\le u<W`$. Thus $`|s|\le K+1`$. For $`s=0`$ primitivity forces $`r=1`$. For $`s=1`$, $`u\le2K`$ or $`W-u\le2K`$. In all other cases $`u\le K`$. Since $`u=r+sV`$, there are $`O((1+K)^2)`$ possible pairs per convergent even for a large partial quotient. There are $`O(H+\log(2KD))`$ convergents per slope before the denominator cutoff; quadratic complete quotients and candidate coordinates take polynomial bit work in $`n=\lceil\log_2 M\rceil,H,K`$.

Test $`\gcd(k,y)=1`$ and verify the helper-square shape by integer square root. For a hit, writing $`\xi=x_0+y\sqrt D`$ gives $`x_0^2-Dy^2=\pm a'\delta z^2`$. If $`p\mid z,M`$ then $`p\mid x_0`$; as $`v_p(D)=1`$, the equation implies $`p\mid y`$. Since $`a'`$ is a unit at $`p`$, $`x_0=a'k+r'y`$ would give $`p\mid k`$, contradicting primitivity. Thus $`z`$ is an $`M`$-unit. The public root $`x_0/z\bmod M`$ of $`\pm a'\delta`$ gives a helper-key row for the retained tag. Independent original seeds can use the finite helper-key reader.

This factor-or-terminal algorithm costs $`\operatorname{poly}(n,H,K)`$ in addition to the paid source. Its success probability is at least $`c\,\mathbb E_\rho[\mu_{I_\rho}(H)]`$ when failed source proposals are counted as zero and previous factor exits as successes. A supplied class distribution can be used in this expectation without a stationary distribution of reduced representatives. No lower bound of inverse quarter-exponent size for that class average is established here.
