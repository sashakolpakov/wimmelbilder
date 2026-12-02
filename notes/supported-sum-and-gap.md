# Factoring from prime powers dividing the sum or difference of the factors

Let $`N=pq`$ for distinct odd primes $`p<q`$. Put $`m=(q-p)/2`$ and $`A=(q+p)/2`$.
Choose $`B>1`$ with known factorization into powers of primes $`\ell\equiv3\pmod4`$.
Test each such prime against $`N`$ by gcd. In what follows $`(B,N)=1`$.

**Theorem.** From $`N`$ and the listed prime powers, a deterministic classical algorithm finds a proper factor of $`N`$ in

$$
\operatorname{poly}(\log(NB))
\left(1+\frac{\min(m,\sqrt N)}{N^{1/4}}
\exp\!\left(-\frac{(\log G)^2}{2\log B}\right)\right),
\qquad G=\gcd(B,mA).
$$

The exponential uses natural logarithms. The algorithm computes its polynomial from $`N`$ and $`B`$. The parameters $`m`$ and $`G`$ occur only in the work bound. For example, if $`\log B`$ is polynomial in the bit length of $`N`$ and $`(\log G)^2\ge(\log N)(\log B)/2`$, the algorithm takes polynomial time for every factor ratio. A large $`B`$ alone gives no lower bound on $`G`$.

## One quadratic for both signs

For each $`\ell^a\parallel B`$ compute the Legendre symbol $`s_\ell=(N/\ell)`$ and use CRT to obtain $`0\le c_0<B`$ with $`c_0\equiv s_\ell N\pmod{\ell^a}`$. Put $`F(X)=X^2-c_0`$. Then

$$
\gcd(B,F(p))=G.
$$

Indeed, $`p^2-N=-2pm`$ and $`p^2+N=2pA`$. If $`\ell\mid m`$, then $`q\equiv p\pmod\ell`$ and $`s_\ell=1`$. If $`\ell\mid A`$, then $`q\equiv-p\pmod\ell`$ and $`s_\ell=(-1/\ell)=-1`$. These cases are disjoint because $`\ell\nmid 2p`$. The corresponding identity gives the exact valuation truncated at $`a`$. If $`\ell\nmid mA`$, neither sign gives a zero modulo $`\ell`$. Multiplication over the prime powers proves the equality.

## Searching one interval

Use a lower bound $`P\ge2`$ on $`p`$ with $`P\le\sqrt N`$ and a public threshold $`1\le g\le B`$. Write $`\beta=\log_N P`$, $`\gamma=\log_B g`$. If $`g\le G`$, one polynomial-time test around an integer $`c`$ covers a number of consecutive integers at least a constant times

$$
\min\!\left(P,\;P^\beta\exp\!\left(\frac{(\log g)^2}{2\log B}\right)\right).
$$

Choose the smallest even dimension $`d\ge32(2+\lceil\log_2(NB)\rceil)`$. Put $`u=\lfloor d\beta\rfloor`$ and $`v=\lfloor d\gamma/2\rfloor`$. Compute both floors by integer power comparisons. For $`0\le i<d`$ write $`j=\lfloor i/2\rfloor`$ and form two polynomials of degree $`i`$ in $`Z`$,

$$
B^vN^{\max(0,u-i)}(c+Z)^i,\qquad
N^uB^{\max(0,v-j)}Z^{i-2j}F(c+Z)^j .
$$

At $`z=p-c`$ both values are divisible by $`p^uG^v`$. This uses $`p\mid N`$, $`G\mid B`$, $`G\mid F(p)`$ and $`(p,G)=1`$. For each pair take an integer Bézout combination on its leading coefficients. Their gcd is $`N^{\max(0,u-i)}B^{\max(0,v-j)}`$ since $`(N,B)=1`$. Scale column $`k`$ of the resulting coefficient matrix by $`X^k`$ for an integer radius $`X\ge1`$. The matrix is triangular with determinant

$$
\mathcal D=X^{d(d-1)/2}N^{u(u+1)/2}B^{v(v+1)} .
$$

Apply LLL with parameter $`3/4`$. Its first vector has length at most $`2^{(d-1)/4}\mathcal D^{1/d}`$. Undo the column scaling to obtain a nonzero integer polynomial. At $`|z|\le X`$ the absolute value of that polynomial is at most $`\sqrt d`$ times the length. If this bound is strictly below $`P^u g^v`$, divisibility forces the value at the sought root to vanish. Factor the polynomial over the rationals, enumerate its integer roots and check their shifted values by division of $`N`$. Both LLL and univariate rational factorization take polynomial bit time in their input encodings. [Lenstra, Lenstra and Lovász, Proposition 1.6 and Section 3](https://ir.cwi.nl/pub/9304/9304D.pdf)

For the interval length, the strict upper threshold for $`\log_2 X`$ in the determinant test is

$$
\frac{(2du\beta-u(u+1))\log_2 N+
(2dv\gamma-2v(v+1))\log_2 B}{d(d-1)}
-\frac12-\frac{\log_2 d}{d-1}.
$$

Completing the squares gives $`\beta^2\log_2 N+(\gamma^2/2)\log_2 B-O(1)`$. Indeed, the losses in the numerators relative to $`d^2\beta^2`$ and $`d^2\gamma^2/2`$ are at most $`u+1`$ and $`2v+2`$, respectively. The chosen dimension gives an absolute bound on their contribution after division. Select the largest integral radius up to $`P`$ satisfying the strict inequality by raising the determinant test to the power $`4d`$. If no positive radius passes, test a singleton by division. The coefficients, Bézout multipliers and determinant comparisons have polynomial bit length in $`\log(NB)`$ for centers in the search range $`[0,\lceil 2\sqrt N\rceil]`$. This proves the interval claim and charges tests on empty intervals.

## Charging all thresholds and intervals

Run the searches for $`g=2^j\le B`$ in round-robin order. One of them satisfies $`g\le G<2g`$. The derivative of $`x^2/(2\log B)`$ on $`[0,\log B]`$ is at most one, so this threshold's interval gain is within a factor of two of $`W=\exp((\log G)^2/(2\log B))`$.

Scan dyadic bands $`P\le p<2P`$ up to $`\sqrt N`$. Each band needs $`O(1+P^{1-\beta}/W)`$ intervals at the matching threshold. Since $`P^{1-\beta}=N^{\beta(1-\beta)}\le N^{1/4}`$, the complete scan costs $`\operatorname{poly}(\log(NB))(1+N^{1/4}/W)`$.

In parallel search downward from $`\lfloor\sqrt N\rfloor`$ with $`P=\lfloor\sqrt N/2\rfloor`$. For $`p\ge\sqrt N/2`$, $`P^\beta\gg N^{1/4}`$, and the search travels at most $`m`$ since $`\sqrt{pq}\le (p+q)/2`$. If the interval width is capped at $`P`$, a bounded number of intervals covers this whole range. For $`p<\sqrt N/2`$, $`m>3\sqrt N/4`$ and the complete scan suffices. Constant-sized inputs can be handled by division. Interleaving both searches and every threshold proves the bound. An all-input polynomial result would additionally require sufficiently large support on every input or a bound for the complementary cases.

## Partial prime powers in a lattice computation

Take $`N=1772125019839`$ and $`B=3^6 7^5=12252303`$. The Legendre symbols at 3 and 7 are $`+1`$ and $`-1`$, respectively, giving $`c_0=3547531`$. A 16-dimensional instance of the row construction with public center $`c=\lfloor 3\lfloor\sqrt N\rfloor/4\rfloor=998408`$ and radius 3500 recovered the integer root $`z=2481`$ at threshold $`g=16384`$. The computation checked the strict short-vector bound using the actual reduced row. Exact division gave

$$
N=1000889\cdot1770551,\qquad m=384831,\qquad A=1385720,\qquad G=3^4 7^3=27783.
$$

Both prime powers contributed only part of their public exponent caps. The search computed its signs and tried its thresholds before using the factors to check $`G`$. The larger dimension in the theorem gives its guaranteed interval width. This smaller computation verifies one interval on a constructed input. The replay verifies the integer LLL row transformation and checks divisibility of the recovered factor. [Executable replay using python-flint](../code/check_supported_sum_and_gap.py)
