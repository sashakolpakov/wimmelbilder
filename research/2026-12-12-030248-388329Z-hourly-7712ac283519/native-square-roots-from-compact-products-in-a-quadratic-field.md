# Reading native square roots from compact products in a quadratic field

Alexander Kolpakov — Thanksgiving 2026

Let $N\ge3$ be odd, let $Z$ be a nonsquare integer coprime to $N$, and write $K=\mathbb Q(\sqrt Z)$. A compact multiplicative expression has explicit nonzero leaves $a_i+b_i\sqrt Z$ with rational coefficients. It permits products, quotients, conjugation, nonzero rational scalings, and integer powers given in binary. Arbitrary sharing of subexpressions is allowed. For a nonzero output take the canonical projective coefficient pair $[a:b]$ by reducing to coprime integers up to simultaneous sign. This conceptual normalization may involve integers too large to write.

**A root or a factor from the leaves.** Suppose the normalized output satisfies $N\mid a^2-Zb^2$. From the leaves alone one can find a proper factor of $N$ or a square root of $Z\bmod N$, in deterministic time polynomial in the written data. Moreover suppose a unit $t$ with $t^2=Z\bmod N$ is separately available. If the output root $a/b\bmod N$ differs from both $t$ and $-t$, the same inspection, with comparisons to $t$, finds a proper factor. The result holds for arbitrary powers in $N$. It applies equally to an unbounded family of expressions on the same inspected leaves.

## Inspection

Normalize each explicit leaf to a coprime integral pair $(a_i,b_i)$, discarding its rational scalar. Its integer norm $w_i=a_i^2-Zb_i^2$ is nonzero because $Z$ is nonsquare. Divide $|w_i|$ by $N$ as long as the division is exact, recording the number $j_i$ of successful divisions. Take the gcd of the remaining integer with $N$. Any gcd greater than one is a proper factor and is returned. If every residual gcd is one, then for every prime power $p^e\mathbin\Vert N$ one has
$$
                       v_p(w_i)=e\, j_i .
$$
The division loop is bounded by the bit length of the explicit leaf norm. In particular it has no numerical dependence on any exponent in the expression.

When $j_i>0$, the denominator $b_i$ is a unit modulo $N$. A prime dividing both $b_i$ and $N$ would divide $a_i$ as well. Thus $s_i=a_i/b_i\bmod N$ is an explicit square root. If a comparison root $t$ is available, compute $\gcd(s_i-t,N)$. At every odd native prime exactly one of $s_i-t,s_i+t$ is a unit, and the other vanishes modulo the entire prime power. Hence either this gcd is a proper factor or $s_i$ equals one globally fixed choice of $t,-t$. In the latter case record that sign. Inspect all leaves if a mixed output root is promised.

## Why products preserve the sign comparison

Fix $p^e\mathbin\Vert N$. The promised primitive output norm implies $b$ is a native unit, so $Z$ is a square modulo $p^e$. Take the two embeddings given by $\sqrt Z\mapsto \pm t_p$ over $\mathbb Q_p$, where $t_p$ is the Hensel lift of the comparison root when supplied. For a nonzero field element $\alpha$ with its two local components $\alpha^+,\alpha^-$ put
$$
       d_p(\alpha)=\big(v_p(\alpha^+)-v_p(\alpha^-)\big)/e .
$$
Rational scaling leaves this difference unchanged. It adds on multiplication and changes sign under either inversion or conjugation. On a primitive integral pair the two component valuations are nonnegative and at least one is zero: if both were positive, the sum and difference would force both coefficients to vanish modulo $p$, using that $2t_p$ is a unit.

If all $j_i=0$ and inspection returned no factor, all component differences vanish on every leaf. Therefore they vanish on the output, contradicting its primitive norm being divisible by $N$. This proves the first assertion without a supplied comparison root.

If a comparison root is supplied and no inspected leaf gives a factor, then $d_p(\alpha_i)$ is the same signed integer for every $p\mid N$. It is zero for $j_i=0$. For $j_i>0$ it is $-j_i$ when $s_i=t$ globally and $+j_i$ when $s_i=-t$ globally. Consequently every expression has a single common value of $d_p$ across all the native prime powers. At a normalized output with norm divisible by $N$ this value is nonzero. Its sign selects a component of valuation at least $e$ at every prime power, so the output root equals $t$ globally or equals $-t$ globally. This proves the comparison assertion, including cases with cancellation of large positive and negative valuations at intermediate nodes.

## Application to small-norm equations

For a Pell-type witness $a^2-Zb^2=kN$ with coprime $a,b$, a supplied compact product representing its projective pair suffices. With a protected root $t$ uniformly distributed among the roots given the public compact certificate, any public root splits an odd $N$ with probability $1-2^{1-\omega(N)}$ by a single gcd comparison. Ordinary norm-one units can make the written integer coefficients of a witness large. The preceding procedure extracts the required information without evaluating those coefficients. A useful certificate must still be generated on the actual input. The argument uses multiplicativity of the two valuations. A circuit that adds two previously computed field elements can create new native norm divisibility at that addition.

There is also an elementary constraint on a proposed search by unit translations. Suppose $Z>0$, and $u+v\sqrt Z=\epsilon>1$ is an integral unit of norm one. Multiplication by $\epsilon$ acts by an integral matrix of determinant one, preserving primitivity and norm. For any primitive solution of nonzero norm $kN$, use an integral power of $\epsilon$ to place the absolute value in the positive real embedding between $\sqrt{|k|N/\epsilon}$ and $\sqrt{|k|N\epsilon}$. The conjugate has absolute value at most the latter endpoint too. Subtract the embeddings to obtain a solution with
$$
                    1\le |b'|\le \sqrt{|k|N\epsilon/Z}.
$$
The denominator cannot vanish, because a primitive rational integer has norm one. Each component of $\epsilon$ is a unit at a native prime, so the translated solution has the same local root choices. This statement bounds a representative of an existing orbit. It does not supply a second orbit or a procedure for constructing the original witness.

## Exact check

At $N=15$ and $Z=19$, the held root is 2. Both leaves $152+\sqrt{19}$ and $137+\sqrt{19}$ give that same root modulo 15. Their quotient has primitive pair $[-1387:1]$ and gives the mixed root 8. Removing one factor of 15 from the first leaf norm leaves an integer with gcd 3 with 15. Checking just the initial roots of the leaves would miss this split. Across six test moduli, including prime powers in a composite, the verifier checked 11,952 outputs of norm divisible by the modulus. All 672 outputs with a mixed root gave a proper factor on leaf inspection. The fixtures use the known factors to plant the valuation differences. The inspection itself uses only the stated leaves, modulus and held root. [Verifier](check-compact-quadratic-product-sheets.py) · [Recorded output](check-compact-quadratic-product-sheets.json)
