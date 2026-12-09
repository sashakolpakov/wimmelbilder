# Recovering a divisor from the rank of translated readings

For \(N=pq\) with distinct odd primes, a matrix of the additive defects from the [two-address experiment](what-two-address-readings-can-detect.md) can have different ranks at the two factors. Unit-pivot elimination then produces an actual divisor. For \(q=p+h\), small \(h\), this gives a high-probability recovery where an individual defect rarely vanishes. The input class already admits fast Fermat factoring. The question for the quarter exponent is whether a joint measurement covers the remaining inputs.

## A public rank test with paid samples

Let \(M>0\), take distinct shifts \(j=1,\ldots,r\), and put

\[
 F_M(x,j)=(x+j)^M-x^M-j^M\pmod N,\qquad
 d_\ell=1+((M-1)\bmod(\ell-1)).
\]

For \(r<\ell\) the column rank over *all* scalar rows \(x\in\mathbb F_\ell\) is exactly \(\min(r,d_\ell-1)\). As functions, the powers reduce to exponent \(d_\ell\), including at zero. Expanding the middle terms gives monomials \(x^i\), \(1\le i<d_\ell\), with coefficients \(\binom{d_\ell}{i}j^{d_\ell-i}\). All binomial coefficients are nonzero modulo \(\ell\); the powers of the distinct nonzero shifts form a Vandermonde matrix up to diagonal factors. Evaluation on the field is injective in these degrees.

The full-rank side can be detected without scanning its field. Assume \(4(r+1)\le\min(p,q)\) and one local rank is \(r\) while the other is smaller. Use the fixed rows \(-1,\ldots,-r\) and fresh uniform rows modulo \(N\). On the full-rank side:

- When \(d_\ell=\ell-1\), the fixed rows give \(-I-\mathbf1\mathbf1^{\mathsf T}\), with determinant \((-1)^r(r+1)\ne0\).
- Otherwise write \(k=\ell-1-d_\ell>0\). For any nonzero column combination its representing polynomial is nonzero of degree at most \(d_\ell-1\). If \(k\ge\ell/(4(r+1))\), a random row gives a nonzero value with probability at least \(1/(4(r+1))\).
- For smaller \(k\), away from \(0,-1,\ldots,-r\), the same combination has terms \((x+j)^{-k}-x^{-k}-j^{d_\ell}\). The pole at \(-j\) isolates every nonzero coefficient. Clearing the denominator gives a nonzero numerator of degree at most \((r+1)k\), so at least half the rows give nonzero values.

Until the sampled rows span, apply this bound to one nonzero vector perpendicular to their span. Giving each of at most \(r\) rank increases \(O(r\log(r/\eta))\) fresh rows suffices for probability \(1-\eta\). This charges \(O(r^3\log(r/\eta))\) entries, \(O(\log(2M))\) modular multiplications per power and polynomial elimination work. A nonzero nonunit pivot gives a proper gcd. If every pivot is a unit, the same pivot steps apply at both primes, so elimination cannot finish with unequal ranks without having found a divisor.

For \(M=N\), \(q=p+h\), \(r=h+1\) and \(4(h+2)\le p\), the local ranks are \(h\) and \(h+1\). An a priori bound \(h\le H\) also works with \(r=H+1\) and the corresponding size condition. In contrast, the single uniform-square defect test has probability \(O(h/p)\) of a proper gcd. [Single-reading bound](what-two-address-readings-can-detect.md#direct-divisor-test-for-the-additive-defect)

The [public arithmetic check](check_power_reading_rank.py) pays for each entry. It uses the fixed rows and just \(r\) seeded random rows for these examples. The high-confidence bound above allows more rows. Known factors enter only the separate rank check.

| \(N=M\) | Shifts | Entries | Modular powers | Local ranks | Divisor returned |
|---:|---:|---:|---:|---:|---:|
| 14,039 | 39 | 3,042 | 3,159 | 38, 39 | 101 |
| 67,591 | 7 | 98 | 119 | 6, 7 | 257 |

The control \(M=5\) gave ranks \((4,4)\) and no divisor in both runs.

## What extension fields can change

First suppose the readings range over an entire field \(K=\mathbb F_{\ell^e}\) in both variables. For any \(M>0\) write \(D=1+((M-1)\bmod(|K|-1))=\sum_i D_i\ell^i\). The exact full additive-defect rank is

\[
 R=\prod_i(D_i+1)-2 .
\]

Indeed, \((x+y)^D=\prod_i(x^{\ell^i}+y^{\ell^i})^{D_i}\). Its coefficient matrix on the powers of \(x,y\) has one nonzero antidiagonal entry per no-carry choice. Removing the two endpoint terms gives the formula, and evaluation on \(K\) is injective in each variable. Consequently \(s=\sum_i D_i\le R+1\) and \(M\equiv s\pmod{\ell-1}\). If \(M>R_0+1\) and even one such full rank is at most \(R_0\), a scalar algorithm can try all positive \(M-j\) for \(1\le j\le R_0+1\). One is a multiple of \(\ell-1\). For a random unit \(a\), if the other prime's group order does not divide that multiple, \(\gcd(a^{M-j}-1,N)\) gives a proper divisor with probability at least one half. If both orders divide it, write the multiple as \(2^t u\) with odd \(u\) and take gcds along the squaring chain starting at \(a^u\). The two independent local 2-parts of the order of \(a\) have different orders with probability at least one half: each atom of either distribution has mass at most one half. Unequal orders give a proper gcd along the chain. This comparison charges all \(R_0+1\) candidates and uses no extension oracle.

There is a stronger conclusion for **two projective lines inside an extension**, even when its representation or its full field of elements would be large. Suppose \(p<q<Cp\), \(q=ap+b\), \(1\le b<p\), with \(p>C+2\). At each prime consider any finite residue extension, and allow nonconstant fractional-linear maps \(x(t),y(s)\) with coefficients in that extension. Take all base-field parameters independently, deleting any poles of the respective maps. The measured entries are \(F_N(x(t),y(s))\).

At \(q\) the full defect rank is at least \(p-1\). At \(p\), if \(n=a+b<p\), the full defect rank is at least \(\max(a,b)-1\). Here is a proof for arbitrary orientations of the two lines.

1. Apply the inverse characteristic Frobenius entrywise, which preserves rank. The effective power in the original sums is now the partner prime. For the sum-power part, clear the two nonzero row and column denominators raised to that power. The numerator of \(x(t)+y(s)\) is a nondegenerate bilinear form \(L\) in homogeneous coordinates, since each fractional-linear map is invertible. The two separated terms of the defect cost at most two in rank.
2. At \(p\) the evaluated sum-power numerator is \(L^b(L^{(p)})^a\), with coefficientwise Frobenius in the second factor, since the parameters lie in the base field. Its bidegree is \((n,n)\). The integer \(n\) is odd, so \(n<p\) ensures \(n\le p-2\). After deleting a finite pole there are still at least \(p-1\) distinct parameters on each side. Interpolation identifies the evaluation rank with the rank of the coefficient matrix.
3. Work over the algebraic closure on that coefficient matrix. The zero loci of the two nondegenerate forms meet: each is the graph of a projective automorphism, and their relative automorphism has a fixed point. Independent coordinate changes can send this common point to \((\infty,\infty)\). Such changes act invertibly on the homogeneous degree-\(n\) spaces. After dehomogenizing, both forms are affine linear with nonzero slopes in both variables. Thus their product has total degree at most \(n\). Up to nonzero diagonal rescalings, its top homogeneous coefficients are those of \((1+z)^b(1+\rho z)^a\) for \(\rho\ne0\).
4. Divide the coefficient at \(z^i\) by \(\binom ni\), nonzero for \(0\le i\le n<p\). The result is the value at \(i\) of the polynomial \(\sum_{j=0}^{a}\binom aj(\rho-1)^j(i)_j/(n)_j\), with falling factorials and constant value 1 at \(i=0\). This follows by expanding the special \(a\) factors around \(1+z\). At most \(a\) of the \(n+1\) top coefficients vanish. Pair each surviving row \(i\) with column \(n-i\): total degree at most \(n\) gives a triangular minor with nonzero diagonal. The sum-power rank is at least \(b+1\); interchanging the two factors gives at least \(a+1\) too.
5. At \(q\) the sum-power numerator is simply \(L^p\). In suitable homogeneous coordinates its coefficient matrix has all \(p+1\) binomial entries nonzero since \(p<q\). There are enough base parameters after deleting a pole. Subtracting the separated terms proves the stated bound.

In particular, if a *whole* defect rank is at most \(r<p-1\), then \(q=kp+h\) with \(k\le C+1\) and \(|h|\le\max(C,r+1)\). In the preceding \(n<p\) case take \(k=a,h=b\). If \(n\ge p\), take \(k=a+1,h=b-p\), whose magnitude is at most \(a\). These inputs can already be factored by trying the indicated integers and checking the quadratic equation \(kp^2+hp=N\). At quarter-size \(C,r\) all trials are paid within the quarter scale. The result concerns the full lines with their finite poles removed. Restricting parameters to a different source can change its rank and its sampling cost.
