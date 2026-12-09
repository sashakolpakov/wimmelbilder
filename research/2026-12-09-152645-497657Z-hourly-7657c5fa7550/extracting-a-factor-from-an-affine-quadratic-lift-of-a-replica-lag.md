# Factoring from a sparse affine quadratic lift of a replica lag

Let \(W_n=2(J_1-J_2)\bmod n\) denote the globally normalized, all-low two-replica lag at power \(m=1\), on an odd modulus \(n>1\). Supply an integer \(h\ge1\), affine quadratic polynomials \(P_1,\ldots,P_S,Q_0\) on \((\mathbb Z/n)^h\), and a nonzero nonnegative weight
\[
                  H(x)=\sum_{j=1}^S c_j e_n(P_j(x)),
        \qquad e_n(t)=\exp(2\pi i t/n).
\]
Draw \(x\) proportionally to \(H\). Assume the law of \(Q_0(x)\bmod n\) has total variation distance at most \(1/50\) from the law of \(W_n\).

**Theorem.** A deterministic algorithm recovers the complete factorization of \(n\) from this one list in polynomial bit work in the written phase polynomials, \(h,S,\log n\). It uses only their modular coefficients. The scalar coefficients \(c_j\) and the normalizing constant can be absent. The theorem includes coordinate and affine-linear readouts. Its hypothesis requires a nonnegative weight on the full space of the lift and approximation of one scalar output.

## Fourier coefficients preserved by removing known primes

At a whole prime power \(D=p^e\parallel n\), the normalized characteristic of the local difference \(\delta_D\) equals one at zero modulo \(D\), \(1/4\) at either sign of one, and zero elsewhere. Indeed the three cosine coefficients at \(0,\pm1\) are \(1/2,1/4,1/4\). Their residues are distinct for every odd \(D\ge3\), and the characteristic is the squared coefficient divided by \((1/2)^2\). The differences are independent, with
\[
 W_n=\sum_{D\parallel n}(n/D)\delta_D\bmod n,\qquad
 \mathbb E\, e_n(kW_n)=\prod_{D\parallel n}\mathbb E\, e_D(k\delta_D),
\]
where the indices in these products and sums are whole prime powers. In particular \(\delta_D\) has density \(1+\tfrac12\cos(2\pi\delta_D/D)\) relative to uniform residues. [All-low replicas, equations (2)–(4)](all-low-replicas-and-their-folded-binomial-characteristics.md#exact-aliases-and-the-unit-subtraction)

Trial divide through \((64S)^2\), recording all discovered bases with their full exponents. Write \(n=bM\), where \(b\) is the product of the removed powers and \(\gcd(b,M)=1\). If \(M=1\) the list of factors is complete. Otherwise the target \(b^{-1}W_n\bmod M\) has exactly the law of \(W_M\), by the displayed representation. Write \(x=(x_b,x_M)\) in CRT coordinates. Average the full normalized input density over uniform \(x_b\). The resulting density \(g(x_M)\) is nonnegative and has uniform-input mean one. Its readout is \(Q=b^{-1}Q_0\bmod M\), since \(Q_0(x)\bmod M\) depends only on \(x_M\). Total variation contracts under this reduction, so \(Q(x_M)\) under \(g\) approximates \(W_M\) within \(1/50\).

The CRT identity for \(e_n(P_j)\) gives the \(M\)-component \(e_M(b^{-1}P_j)\); integration over the \(b\)-component contributes a scalar. Symmetrize all quadratic matrices using \(2^{-1}\bmod M\). Absorb constants into the coefficients and group identical pairs of quadratic matrix and linear row. Thus
\[
                 g(y)=\sum_{j=1}^s a_j\chi_j(y),\qquad
                 \chi_j(y)=e_M(y^\mathsf T B_jy+\ell_j^\mathsf T y),
                 \qquad s\le S .
\]
The listed pairs are distinct and can be retained even if their scalar coefficients vanish. Constructing the pairs requires no evaluation of the removed-component averages.

## A matching pair for each whole power

For two distinct pairs the normalized complete inner product of their phases has modulus at most \(p_{\min}^{-1/2}\), where \(p_{\min}\) is the least prime dividing \(M\). A nonzero purely linear difference averages to zero. For nonzero quadratic difference matrix \(B\), square the magnitude and write the two arguments as \(y+z,y\). Averaging over \(y\) kills all \(z\) except those with \(2Bz=0\). The squared magnitude is therefore at most \(1/|\operatorname{im} B|\le1/p_{\min}\). This applies for arbitrary powers of the primes in \(M\). [Quadratic inner products on odd moduli](exact-sampling-for-affine-quadratic-phase-sums-with-certificates.md#a-rational-gram-test-and-direct-rejection)

The Gram matrix \(G_{ij}=\mathbb E\,\overline{\chi_i}\chi_j\) differs from the identity by at most \(S/\sqrt{p_{\min}}<1/64\) in maximum absolute row-sum norm. Also \(Ga=d\), with \(|d_i|=|\mathbb E\,\overline{\chi_i}g|\le1\) by nonnegativity. It follows that \(\|a\|_\infty\le2\).

For each whole prime power \(D\parallel M\), consider the residue \(k_D=1\bmod D,\ 0\bmod (M/D)\). Its characteristic on \(W_M\) equals \(1/4\). Hence
\[
         |\mathbb E\,g(y)e_M(-k_D Q(y))|\ \ge\ 1/4-2/50.
\]
If the quadratic matrix and linear row of \(k_D Q\) differ from every listed pair, each inner product contributing on the left has modulus at most \(1/\sqrt{p_{\min}}\). The upper bound \(2S/\sqrt{p_{\min}}<1/32\) contradicts the display. Consequently at least one listed pair equals the nonconstant coefficient pair of \(k_D Q\) modulo \(M\), for each \(D\). This argument uses every prime power only as a proof index.

## Reading the factors from the supplied coefficients

Flatten the symmetrized matrix and linear row of \(Q\) into the vector \(v\). Then \(\gcd(M,v_1,v_2,\ldots)=1\). Indeed if a prime \(p\mid M\) divided all entries, the readout would be constant modulo \(p\). At \(D=p^e\parallel M\), reduction of \(W_M\bmod p\) retains just \((M/D)\delta_D\bmod p\). This unit multiple of the reduced difference has point masses at most \(3/(2p)\), by the local density bound. A constant output would therefore give total variation at least \(1-3/(2p)>1/50\).

Compute a Bézout row \(t\) with \(t v=1\bmod M\). For every listed vector \(v_j=(B_j,\ell_j)\) flattened in the same order, form \(k=t v_j\bmod M\) and the integer \(\gcd(k-1,M)\). Whenever \(v_j=k_Dv\), this gcd is exactly \(D\). Keep prime powers among the gcds greater than one, using integer root and deterministic primality tests. Each retained base divides \(M\); recover its full exponent by division of \(M\). Every base of \(M\) occurs, including the single-base case \(k_D=1\bmod M\). This completes the factorization using ordinary polynomial-bit arithmetic after the numerical \(O(S^2)\) trial range.

The full-space Gram argument and the extension to a quadratic readout and all odd inputs were developed in discussion with ROOT and the all-low replica reviewer.
