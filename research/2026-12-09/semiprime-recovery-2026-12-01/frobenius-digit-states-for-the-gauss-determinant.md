# Frobenius digit states for the Gauss determinant

The Gauss determinant has an exact norm recurrence in the odd cyclic ring, and a binary digit description by canonical idempotents. Its first idempotent is the existing quadratic quotient projector for the unit two. The later ranks specify weighted counts of denominator residue classes. Frobenius invariance gives these state identities without evaluating the ranks. [The determinant source target](dyadic-resultant-receivers-for-the-cyclic-quotient.md) · [Idempotent precision lifting](dyadic-group-ring-involutions-and-coefficient-cost.md)

Let \(N>1\) be odd and write \(\mathcal R=\mathbb Z_2[X]/(X^N-1)\), \(P=P_1=\sum_{y\bmod N}X^{y^2}=1+2B\), and \(D_0=\det M_P\), where \(M_F\) denotes cyclic multiplication by \(F\). Write \(\operatorname{Tr} F=\operatorname{tr}(M_F)=N[X^0]F\). The public automorphism \(\sigma(X)=X^2\) is a lift of Frobenius on \(\mathcal R/2\mathcal R\). It preserves the trace since it permutes nonconstant exponents and fixes zero.

## Norm recurrence and the first two residues

Set
\[
 K=(P^2-1)/4=B+B^2.
\]
At a root of order \(m\mid N\), with an odd complete Gauss sum at the reduced denominator, one has
\[
 P(\xi)^2=(-1/m)\frac{N^2}{m}.
\]
This shows \(P^2\), and hence \(K\), invariant under every unit substitution, including \(\sigma\). If \(\ell_2\) denotes the 2-adic logarithm of odd units with \(\ell_2(-1)=0\), then
\[
 \ell_2(D_0)=\tfrac12\operatorname{Tr}\log(1+4K)
            =\sum_{j\ge1}(-1)^{j+1}\frac{2^{2j-1}}{j}
                         \operatorname{Tr}(K^j).                \tag{1}
\]
Indeed, over a splitting extension the trace is the sum of the logarithms of the squared eigenvalues. This equality concerns \(1+4\) units, where the series converges coefficientwise.

At precision \(2^k\), a term in (1) can be discarded if \(2j-1-v_2(j)\ge k\). For the remaining terms, divide the odd part of \(j\) by modular inversion and use the indicated power of two. The sign of \(D_0\) modulo four is separate from the logarithm. Let \(L=\#\{y\bmod N:y^2=0\}=\prod_{p^e\parallel N}p^{\lfloor e/2\rfloor}\). Expansion of the determinant at the identity gives
\[
            D_0\equiv 1+2\operatorname{Tr}B
                 =1+N(L-1)\equiv L\pmod4.
\]
For squarefree \(N\), \(L=1\) and \(\operatorname{Tr}B=0\). At the next modulus the second elementary symmetric function gives
\[
 D_0\equiv1-2\operatorname{Tr}(B^2)\pmod8,\qquad
 \operatorname{Tr}(B^2)=\frac N4
       \left(\#\{(x,y)\bmod N:x^2+y^2=0\}-1\right).
\]
The trace identity follows by expanding \(P^2=1+4B+4B^2\) at exponent zero. Locally the binary count is \(2p-1\) for \(p\equiv1\bmod4\) and one for \(p\equiv3\bmod4\). Thus on squarefree inputs
\[
                  D_0\equiv \prod_{\substack{p\mid N\\p\equiv1\bmod4}}p
                                  \pmod8.                       \tag{2}
\]
For a distinct-prime semiprime \(N\equiv3\bmod4\), let \(p\) be the prime \(1\bmod4\). The mod-eight bit in (2) is precisely \((2/p)\). It is a quadratic-residuosity decision on the Jacobi-positive input \(2\) when \((2/N)=1\), and on \(-2\) when \((2/N)=-1\). In the latter case the factor \(q\equiv3\bmod4\) reverses its local sign under multiplication by \(-1\), and the \(p\)-sign is unchanged. These are tests that an evaluator would have to pay, without a hardness assertion for this particular residue decision.

In (2), expanding \(\prod_{p\equiv1\bmod4}(1+2(p-1))\) modulo sixteen leaves \(1+2\sum_{p\equiv1\bmod4}(p-1)\). The factor \(-N\) on this sum in \(D_0\bmod8\) acts as one, since every summand is divisible by four and \(-N\) is odd.

With dense cyclic coefficients, (1) uses \(O(k)\) cyclic products. Computing \(B\) from the square list and writing its array take \(N\) coefficient positions. Its constant coefficient provides the mod-four sign. Polynomial arithmetic in the binary precision then inverts the scalar logarithm on \(1+4\mathbb Z_2\). This gives cost \(\widetilde O(Nk(k+\log N))\) for \(k=O(\log N)\) using packed integer convolution, where the length of the packed input to a cyclic product is \(O(N(k+\log N))\) bits. The mod-eight calculation gives a specific missing count at the first nontrivial squarefree step.

## Frobenius congruence and the first projector

For any \(F\in\mathcal R\), the two elements \(F^2\) and \(\sigma(F)\) agree modulo two. Squaring two elements that agree modulo \(2^j\), \(j\ge1\), makes them agree modulo \(2^{j+1}\). Raising to \(2^{r-1}\) and using trace invariance gives
\[
          \operatorname{Tr}(F^{2^r})
            \equiv\operatorname{Tr}(F^{2^{r-1}})\pmod{2^r}
            \qquad(r\ge1).                                     \tag{3}
\]
The two sides are congruent at the displayed precision. To use a lift one still needs the difference divided by \(2^r\), or other information about the next bit.

For \(F=K\), at an order-\(m\) root the residue of \(K\) modulo two is
\[
 \frac{(-1/m)N^2/m-1}{4}\bmod2
       =\frac{1-(2/m)}2\bmod2.
\]
This follows by testing \(m\equiv 1,3,5,7\pmod8\), using \(N^2\equiv1\pmod8\). For any unit \(u\), the complete Gauss ratio \(R_u=P_u/P_1\) takes value \((u/m)\) at roots of order \(m\), so \(E_u=(1-R_u)/2\) is an integral idempotent. The equality at all roots modulo two implies \(K\equiv E_2\pmod2\) coefficientwise by inverse Fourier transform in a splitting ring with \(N\) invertible. Iterating the squaring of \(K\) converges to this lift, since its odd eigenvalues tend to one and its even eigenvalues tend to zero. For example, for a squarefree semiprime \(pq\) with \((2/p)=-1\) and \((2/q)=1\), the rank of \(E_2\) is \(N-q\), as it selects exactly the orders divisible by \(p\). [Gauss ratios and idempotents](one-constant-coefficient-for-all-odd-inputs.md)

Another norm identity is \(\det M_{\sigma(P)/P^2}=D_0^{-1}\). Its argument still has depth one in general, since \(\sigma(P)/P^2\equiv1+2\sigma(B)\pmod4\). On a squarefree semiprime \(pq\), the coefficient of \(\sigma(B)\) at \(2q^2\bmod N\) is one. The congruence \(2y^2=2q^2\) has two roots by the Chinese remainder theorem, and \(2q^2\) is nonzero modulo \(N\).

## Binary logarithm states and rank costs

For odd \(a\in\mathbb Z_2^\times\) write \(d(a)=\ell_2(a)/\ell_2(5)\in\mathbb Z_2\), since \(v_2(\ell_2(5))=2\). Define the Frobenius-invariant element
\[
            Z=2d(N)\cdot1-\frac{\log(P^2)}{\ell_2(5)}.
\]
Its eigenvalue at each root of order \(m\) is \(d(m)\) by the Gauss square formula. Start with \(Z_0=Z\), take the unique idempotent lift \(Q_i\) of \(Z_i\bmod2\), and set \(Z_{i+1}=(Z_i-Q_i)/2\). The seed is idempotent because \(Z_i\) is Frobenius-invariant. For approximate idempotents the map \(e\mapsto 3e^2-2e^3\) doubles the precision, as its error factors as a multiple of \((e^2-e)^2\). Two idempotents with the same reduction agree, since \((e-f)(1-e-f)=0\) and the second factor is a unit. This uniqueness preserves Frobenius invariance at each step.

Write \(\epsilon_i(d(m))\in\{0,1\}\) for the \(i\)-th binary digit of the 2-adic integer \(d(m)\). The scalar recurrence at roots gives \(Q_i(\xi)=\epsilon_i(d(m))\) for \(\xi\) of order \(m\). Thus the exact scalar state is
\[
 \begin{split}
 r_i&=\operatorname{Tr}Q_i
       =\sum_{m\mid N}\varphi(m)\epsilon_i(d(m)),\\
 \frac{\ell_2(D_0)}{\ell_2(5)}
     &=N d(N)-\tfrac12\sum_{i\ge0}2^i r_i .                     \tag{4}
 \end{split}
\]
The idempotent \(Q_0\) is \(E_2\) because \(d(m)\bmod2\) is one for \(m\equiv3,5\pmod8\). Each \(r_i\) is even because \(d(1)=0\) and \(\varphi(m)\) is even for every other odd \(m\). It equals the rank of binary cyclic multiplication by \(Q_i\bmod2\). In fact the integral idempotent splits the free module over \(\mathbb Z_2\) into two free direct summands, and their ranks survive reduction. The trace taken in characteristic two is zero, so it alone gives no higher rank bits. Augmentation also vanishes for \(Z\) and each \(Q_i\) because it is evaluation at order one.

For \(k\ge3\), it is sufficient to compute \(\operatorname{Tr} Z\bmod 2^{k-1}\), together with the sign modulo four, to recover \(D_0\bmod2^k\) from (4). This precision includes the bit lost to division by two. With the dense representation, log construction uses \(O(k)\) cyclic products at precision \(k+O(1)\). Lifting each of \(O(k)\) digit states by the above iteration adds \(O(k\log(k+1))\) such products. There are \(N\) coefficient positions per state and no improvement over (1) in this implementation. An evaluator working through the scalar ranks in (4) would need to acquire their weighted sum to the displayed precision. Formula (3) and the invariance of the digit states leave that operation unpaid. These costs apply to the given dense implementation.

For verification, a fixed toy check on \(N=9,15,21,35,45,51,63\) computed cyclic determinants by modular elimination, compared (1) and the first residues, and compared five binary digit states against the explicit divisor sums in (4). It does not give a growing-input evaluation method.
