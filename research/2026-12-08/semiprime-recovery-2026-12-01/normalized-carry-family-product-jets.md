# Normalized carry family product jets

A whole rectangular family of integral carry polynomials admits a polynomial-bit evaluator for its normalized product through any supplied numerical degree. A subfamily gives a product whose first nonconstant coefficient modulo \(N\) exposes the least prime factor. The evaluator pays the numerical degree of that coefficient, so this readout leaves a coefficient acquisition problem at the required scale.

## Aggregate the normalized product

Let \(D(U)\) be the binary digit polynomial of \(N>1\), and take a rectangular box of integral coefficient choices \(\mathbf c=(c_0,\ldots,c_{r-1})\), each coordinate in a supplied finite integer interval. Set

\[
P_{\mathbf c}(U)=D(U)+(2-U)\sum_{i=0}^{r-1}c_iU^i.
\]

For any positive modulus \(M\) and degree bound \(d\ge0\), the normalized product

\[
Q(T)=\prod_{\mathbf c}\frac{P_{\mathbf c}(2+NT)}{N}
\]

is evaluable through degree \(d\) modulo \(M\) in bit time polynomial in \(d,r,\log(N+1),\log(M+1)\), and the written interval endpoints. This includes \(M=N\) and does not enumerate the box. To see integrality, put

\[
g(T)=D(2+NT)/N,\qquad
L_{\mathbf c}(T)=\sum_i c_i(2+NT)^i.
\]

Every factor is \(g-TL_{\mathbf c}\), and \(g\) is an integer polynomial of constant coefficient one. Its other coefficients are integral by the binomial expansion, since every positive power of \(T\) brings a factor \(N\). Thus \(Q(0)=1\) and division by \(g\) is a formal power-series operation over any coefficient ring. An empty box gives \(Q=1\).

Write \(A=T/g\) and \(H=\#\{\mathbf c\}\). Formal logarithmic differentiation gives, modulo \(T^d\),

\[
\frac{Q'}{Q}
=H\frac{g'}{g}
-\sum_{j=0}^{d-1}\left(A^j A' M_{j+1}+A^{j+1} W_j\right),
\quad
M_j=\sum_{\mathbf c}L_{\mathbf c}^{\,j},\quad
W_j=\sum_{\mathbf c}L_{\mathbf c}^{\,j}L_{\mathbf c}'.
\tag{1}
\]

This follows by differentiating each factor \(g(1-AL_{\mathbf c})\) and expanding \(1/(1-AL_{\mathbf c})\) geometrically. The factor \(A\) has zero constant coefficient, so truncation at \(j<d\) is exact through degree \(d-1\).

Compute the two moments one coefficient interval at a time. If the next coefficient is \(c\) with corresponding polynomial \(\ell=(2+NT)^i\), put \(S_j=\sum_c c^j\) for its interval. The ordinary binomial rule gives the updates

\[
\begin{aligned}
M_j^{\rm new}
&=\sum_{a=0}^{j}\binom ja\ell^a S_a M_{j-a}^{\rm old},\\
W_j^{\rm new}
&=\sum_{a=0}^{j}\binom ja\ell^a
  \bigl(S_aW_{j-a}^{\rm old}+\ell' S_{a+1}M_{j-a}^{\rm old}\bigr).
\end{aligned}
\tag{2}
\]

Initialize \(M_0=1\), the other \(M_j=0\), and all \(W_j=0\). Interval power sums through degree \(d\) take polynomial bit work at binary endpoints. For an interval starting at zero, compute the sums at doubled lengths by splitting into two halves and translating the second half with the binomial rule, adding one term for an odd length. Then translate to the actual starting endpoint by the same rule. This uses logarithmically many levels and works modulo the coefficient modulus.

Finally put \(a_j=j![T^j]Q\) and \(b_j=j![T^j](Q'/Q)\). From \(Q'=(Q'/Q)Q\),

\[
a_0=1,\qquad
a_{j+1}=\sum_{i=0}^j\binom ji a_i b_{j-i}.
\tag{3}
\]

Compute (1)–(3) modulo \(M d!\). The only inverse series in (1) has constant coefficient one. For \(j\le d\), the exact integer \(a_j\) is a multiple of \(j!\), and \(j!\mid M d!\). Dividing its least residue by \(j!\) therefore determines \([T^j]Q\bmod M\), with no modular inverse of \(j!\). The guard adds \(O(d\log(d+1))\) coefficient bits. Computing \(g,\ell,\ell'\), the binomial coefficients, and the truncated products throughout (1)–(3) uses polynomially many operations with the stated bit sizes. In particular the interval sizes and product degree do not enter as numerical-length loops.

## The complete slope product and its first informative coefficient

Modulo \(N\), every normalized factor is \(1+(D'(2)-\sum_i c_i2^i)T\). Take \(r=n=\lceil\log_2(N+1)\rceil\), and retain just the binary vectors \(\mathbf c\) whose values \(\sum_i c_i2^i\) lie in \([0,N)\). This interval is a disjoint union of at most \(n\) aligned binary blocks, each giving a rectangular box of digit choices. Multiplying the jets from those boxes gives, modulo \(N\), the prefix of

\[
E(T)=\prod_{a=0}^{N-1}(1+aT)=\sum_{j\ge0}e_jT^j.
\tag{4}
\]

The constant \(D'(2)\) only permutes the slope residues modulo \(N\). This use of binary vectors defines an aggregate subfamily. It does not require those vectors to be the actual carries of factor pairs.

Suppose \(N\) is odd and \(p^e\Vert N\). For \(1\le j<p-1\), the power sum \(S_j(N)=\sum_{a=0}^{N-1}a^j\) vanishes modulo \(p^e\). Multiplication by a unit \(u\bmod p^e\) whose reduction satisfies \(u^j\ne1\bmod p\) permutes the residue classes, so \((u^j-1)S_j(N)=0\bmod p^e\) with a unit prefactor. For \(j=p-1\),

\[
S_{p-1}(N)\equiv-N/p\pmod{p^e}.
\]

Indeed, at modulus \(p\) the sum over one complete residue block is \(-1\bmod p\). Lifting from modulus \(p^{f-1}\) to \(p^f\), with \(f\ge2\), multiply the sum by \(p\) modulo \(p^f\). This follows by expanding \((a+b p^{f-1})^j\) over \(0\le b<p\). Quadratic and higher terms vanish modulo \(p^f\), and the linear term also vanishes since \(p\) is odd and \(\sum_b b\) is divisible by \(p\). There are \(N/p^e\) complete blocks at the final modulus.

Newton's elementary symmetric identities now give \(e_j\equiv0\bmod p^e\) for \(1\le j<p-1\). At \(j=p-1\) they give

\[
(p-1)e_{p-1}\equiv -S_{p-1}(N)\pmod{p^e},
\qquad e_{p-1}\equiv-N/p\pmod{p^e}.
\]

All the divisors \(j\le p-1\) used in this argument are units modulo \(p^e\). For the least prime \(p\mid N\), every larger prime power dividing \(N\) still gives a zero coefficient at degree \(p-1\). Hence the first nonconstant nonzero coefficient of (4) modulo \(N\) is at degree \(p-1\), and \(\gcd(e_{p-1},N)=N/p\). This is a proper-divisor readout for every odd composite, including prime powers, once that coefficient is available.

The paid jet algorithm grows polynomially with the numerical degree \(d\). Reaching \(p-1\) this way exceeds the \(L_N[1/4,O(1)]\) budget for general large least prime factors. This construction gives a compact prefix evaluator and an exact receiver for its first nonzero term. It leaves open a sufficiently cheap way to acquire that term or an alternate informative statistic from the aggregate.
