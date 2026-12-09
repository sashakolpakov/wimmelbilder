# Divisor sums on the complete dyadic inverse permutation

Let \(N\ge3\) be odd and \(L=\operatorname{bitlen}N\). For a power of two \(M>N\), write \(U_M=\{1,3,\ldots,M-1\}\) and \(y_x=[Nx^{-1}]_M\) for the **positive canonical** residue. This is a permutation of \(U_M\). On its entire graph one fixed separable rational weight, summed to \(O(L)\) absolute precision bits, suffices for complete factorization in expected polynomial additional work. Individual graph entries and even an exact sample from the normalized weight have polynomial bit algorithms. The cost of acquiring the specified global precision remains open.

## One scalar with fixed powers

Take \(M=2^{3L+6}\) and set
\[
 S=\sum_{x\in U_M}\frac{1}{x^3y_x}.
\]
Every positive divisor \(x\mid N\) occurs with \(y_x=N/x\), including \(1,N\) and a square-root divisor when it exists. Its contribution to \(N^3S\) is \(y_x^2\). At every other address \(xy_x=N+kM\) for an integer \(k\ge1\), because \(M>N\). Therefore
\[
 0\le N^3 S-\sigma_2(N)
   = \sum_{x:\,xy_x\ne N}\frac{N^3}{x^2(xy_x)}
   <\frac{N^3}{M}\sum_{x=1}^{\infty}\frac1{x^2}
   <\frac1{32}.
\]
Here \(\sigma_j(N)=\sum_{d\mid N}d^j\). Thus an absolute \(1/(4N^3)\) estimate of \(S\) recovers the integer \(\sigma_2(N)\) by rounding after scaling. A multiplicative error of at most \(1/(16N^2)\) also suffices, since \(\sigma_2(N)<2N^2\). The query has a modulus of \(3L+7\) bits and powers \(3,1\), with no intervals or feature parameters to select. The existing one-value divisor-sum reduction gives the complete factorization from \(N,\sigma_2(N)\) in expected polynomial bit work, including repeated prime powers. Powers of two can first be removed from an even input. [Bach, Miller and Shallit, §5](https://www.cs.cmu.edu/~glmiller/Publications/Papers/BMS86.pdf#page=7) · [Fixed-\(k=2\) receiver and the full-powered-piece condition](semiprime-recovery-2026-12-01/one-linear-moment-of-symmetric-grades-and-factorization.md#the-single-value-factor-receiver-and-its-cost)

A second choice is \(M=2^{4L+8}\) and \(S_1=\sum_{x\in U_M}x^{-2}y_x^{-1}\). At true addresses \(N^2/(x^2y_x)=y_x\); the false contribution is at most \(N^2(1+\log M)/M<1/32\). This gives \(\sigma_1(N)\) at absolute input accuracy \(1/(4N^2)\). The full canonical address range is used in both versions. A modular inverse of the weight or a reciprocal of a least signed representative measures a different scalar.

**Fixed affine denominator formulation.** For \(k=2,3\) and positive \(x,y\),
\[
 k\int_0^\infty (x+ty)^{-k-1}\,dt=\frac1{x^k y}.
\]
There is a finite positive, polynomial-bit version. Substitute \(s=1/(1+t)\); the expression is \(k\int_0^1 s^{k-1}[sx+(1-s)y]^{-k-1}\,ds\). This is the asymmetric beta quadrature with its exponent parameter \(k\), physical mark \(v^{k-1}\) at \(v=y\), and the \(y^{1-k}\) factor canceled. Its error estimate is termwise on positive coordinates bounded by \(M\), so it applies after summing over this complete graph. With \(b=O(L)\) relative accuracy bits and \(\operatorname{bitlen}M=O(L)\), it gives \(O(L^2)\) rational parameters \(s\), positive coefficients of polynomial encoding length, and polynomial additional bit work. In particular an algorithm for the complete permutation sum of an **unmarked inverse cubic** of \(sx+(1-s)y\) at these parameters and precision suffices for the \(\sigma_1\) receiver. The fourth power gives the \(\sigma_2\) receiver. This uses the previously priced one-dimensional quadrature and still charges each complete-permutation call. [Fine asymmetric beta quadrature, including rational nodes and accuracy](semiprime-recovery-2026-12-01/fine-asymmetric-beta-quadrature.md)

## An exact sample and a relative approximation

For the first scalar put \(e_1=1\), and \(e_x=2^{-2j}\) on odd addresses \(2^j\le x<2^{j+1}\) for \(j\ge1\). Since \(M\) is dyadic, \(C=\sum_{x\in U_M}e_x=3/2-1/M\). Draw \(x\) with probability \(e_x/C\) by choosing a dyadic block according to its explicit mass and then a uniform odd member. Compute \(y=y_x\) by modular inversion and accept with probability \(N/(x^3y e_x)\). This is at most one since \(N\le xy\) and \(x^{-2}\le e_x\). Drawing bounded integers and sampling these rational Bernoulli probabilities uses expected polynomial bit work.

The acceptance probability is \(NS/C\ge1/C>2/3\) because the word \((1,N)\) contributes \(1/N\) to \(S\). Restart on rejection. The resulting output probabilities are exactly \((x^3y)^{-1}/S\). For balanced distinct primes \(p,q\asymp\sqrt N\), the combined probability of the two nontrivial true words is
\[
 \frac{p^2+q^2}{\sigma_2(N)+O(1)}=\Theta(1/N).
\]

There is also a deterministic relative-\(\epsilon\) approximation. Sum the odd addresses \(x\le T=\min(M-1,\lceil1/\epsilon\rceil)\) by modular inversion. When \(T<M-1\), the omitted weight is at most \(N^{-1}\sum_{x>T}x^{-2}\le1/(NT)\le\epsilon S\). The finite sum can be formed exactly with denominator bit length polynomial in \(T,L\), or accumulated using certified rounding with extra guard bits. The bit work is polynomial in \(L,1/\epsilon\). The integer-rounding receiver above needs relative error of order \(N^{-2}\), which charges a numerical \(1/\epsilon\) at that precision.

## An absolutely convergent multiplicative-character identity

Another equivalent kind of sufficient reading uses \(M=2^{2L+6}\) and only even characters \(\chi\) of the odd unit group modulo \(M\). Extend each by zero on even integers and write \(L(s,\chi)=\sum_{n\ge1}\chi(n)n^{-s}\). Character orthogonality in the quotient by \(\{\pm1\}\) gives
\[
 D=N^4\,\underset{\chi(-1)=1}{\operatorname{avg}}\,
       \overline{\chi(N)}\,L(4,\chi)L(2,\chi)
   =N^4\sum_{\substack{n\ge1\\n\equiv\pm N\bmod M}}
                  \frac{\sigma_2(n)}{n^4}.
\]
Indeed the two factors use the same character, so multiplication enforces the residue of the product. Absolute convergence justifies rearranging, and both progressions contain only odd integers. The \(n=N\) term gives \(\sigma_2(N)\). All remaining terms are on \(kM+N,kM-N,\ k\ge1\), with \(n\ge kM/2\). As \(\sigma_2(n)<2n^2\), their total contribution is below \(32N^4/M^2<1/32\). Thus an absolute \(1/4\) reading of \(D\) suffices. The two \(L\)-values use the same even character and are evaluated at positive even integers. The expanded average has a numerical number of characters.

Equivalently put \(W_j(x)=\sum_{a\in\mathbb Z}(x+aM)^{-j}\), \(j=2,4\). Then
\[
 D=\tfrac12 N^4\sum_{x\in U_M}W_4(x)W_2(y_x).
\]
To see the factor \(1/2\), expand both absolutely convergent periodizations. Each positive pair whose product is \(N\) or \(-N\bmod M\) has exactly two sign choices that put its signed product in \(N\bmod M\). This gives another complete-permutation formulation, in which the individual coordinate functions are even and periodic. A complete scalar additive-character sum can be written and evaluated through the dyadic stationary equations at its specified frequencies. Applying that operation termwise to a Fourier expansion of these real weights still charges the expansion or a separate joint contraction. [Earlier sharp-section Kloosterman calculation and residual inverse-carry sum](semiprime-recovery-2026-12-01/sharp-witt-sections-and-kloosterman-alias-contraction.md)

## Exact degree of the normalized trigonometric sum

Fix any dyadic \(M\ge64\) in this paragraph. For odd \(r\) put \(A_r=\sum_{x\in U_M}W_4(x)W_2([r/x]_M)\), and \(T_r=(M/\pi)^6 A_r\). The degree of the algebraic number \(T_r\) over \(\mathbb Q\) is exactly \(M/8\).

Indeed for \(\theta=\pi x/M\), one has \((M/\pi)^2 W_2(x)=\csc^2\theta\). Differentiating twice gives \((M/\pi)^4W_4(x)=\csc^4\theta-\tfrac23\csc^2\theta\). These are rational functions of \(\zeta_M^x\), with \(\sin^2\theta=(2-\zeta_M^x-\zeta_M^{-x})/4\). Thus \(T_r\in\mathbb Q(\zeta_M)\) and the automorphism \(\zeta_M\mapsto\zeta_M^a\) sends \(T_r\) to \(T_{a^2r}\) by the substitution \(x\mapsto ax\). The possible keys \(a^2r\) are exactly the \(M/8\) residues congruent to \(r\bmod8\). In fact every odd square is one modulo eight and the square map on the odd units has kernel of size four by factoring \((a-1)(a+1)\). [Cosecant partial fractions, NIST DLMF (4.22.4)](https://dlmf.nist.gov/4.22.E4)

There is a unique maximum among the values indexed by each such key orbit. Write \(D_r=A_r/2=\sum_{n>0,\ n\equiv\pm r\bmod M}\sigma_2(n)/n^4\) and \(b_r=\min([r]_M,[-r]_M)\). In a given orbit precisely one key has \(b_r=1\) or \(3\), and its leading term gives \(D_r\ge1/9\). For every other key \(b_r\ge5\), so its leading term is at most \(2/25\). The remaining integers are \(kM\pm b_r\), \(k\ge1\), hence the tail is less than \(32/M^2\). At \(M\ge64\) the resulting bound \(2/25+32/M^2\) is strictly below \(1/9\).

Equality between two conjugate values is preserved by every Galois automorphism. Transitivity on the key orbit gives the same number of keys in every equality class, and the unique maximum makes that number one. This proves the exact degree. The stabilizer consists of the four square roots of unity modulo \(M\); its fixed field is \(\mathbb Q(\zeta_{M/2})^+\), since the involutions \(a=-1\) and \(a=1+M/2\) fix just the real subfield of conductor \(M/2\) jointly. A dense minimal-polynomial output for \(T_N\) consequently requires a numerical number of coefficients. The divisor receiver uses one approximated real value and does not ask for that output.

The large dyadic modulus guarantees a numerical gap in the integer products. The canonical representation, the unequal fixed reciprocal powers, and the accuracy after multiplication by \(N^3\) or \(N^2\) are what expose a divisor sum. The rank-one tensor \(x^{-3}y^{-1}\) is explicit on the two coordinate sets. Contracting it through the specified inverse permutation is the remaining operation.
