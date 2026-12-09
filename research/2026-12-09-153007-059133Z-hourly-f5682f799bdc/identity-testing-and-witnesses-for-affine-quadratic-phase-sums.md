# Identity testing and witnesses for affine quadratic phase sums

Let \(n>1\) be odd, \(r\ge1\), and \(e_n(t)=\exp(2\pi i t/n)\). Given Gaussian-rational coefficients and affine quadratic polynomials \(P_j(x)=x^{\mathsf T}M_jx+\ell_j^{\mathsf T}x+d_j\) modulo \(n\), consider the function
\[
                 H(x)=\sum_{j=1}^{S}c_j e_n(P_j(x)),
                 \qquad x\in(\mathbb Z/n)^r .
\]
A deterministic algorithm decides whether \(H\equiv0\) and, whenever \(H\) is nonzero, returns an \(x\) with \(H(x)\ne0\) in polynomial bit work. There is also an exact randomized witness construction using the squared magnitudes of Galois conjugates. Both algorithms allow complex-valued \(H\), variable rank, binary \(n\), and an input omitting the prime factors of \(n\).

Symmetrize the matrices using \(2^{-1}\bmod n\), and multiply \(H\) by a positive common denominator. Write \(a_j\in\mathbb Z[i]\) for the resulting coefficients, \(F\) for the cleared function and \(U=\max(2,\sum_j(|\Re a_j|+|\Im a_j|))\). Thus \(\log U\) is polynomial in the written input. Drop zero coefficients and accept the empty list as an identity.

## Separating the rough cofactor

By trial division through \(4S^2\), write \(n=bm\), where \(b\) is the product of the full powers at the primes found, and \(m\) is coprime to \(b\). In CRT coordinates \(x=(x_b,x_m)\), the \(j\)-th character factors into the phase with polynomial \(m^{-1}P_j\bmod b\) and the phase with polynomial \(b^{-1}P_j\bmod m\). A modulus-one component contributes the constant one.

Group terms with identical quadratic and linear coefficients modulo \(m\). The resulting distinct nonconstant parts, including the zero polynomial when present, give linearly independent phase functions on \(x_m\). Indeed, for two different parts the absolute squared inner product is zero if the quadratic difference is zero, since the linear difference is then nonzero. For a nonzero symmetric quadratic difference matrix \(B\), squaring the inner product and substituting \(x=y+z\) shows that only \(z\in\ker(2B)\) can contribute after averaging over \(y\). The squared magnitude is at most \(1/|\operatorname{im} B|\). The image has order divisible by a prime of \(m\), greater than \(4S^2\). The Gram matrix has unit diagonal and each off-diagonal row sum is less than \(1/2\), hence is positive definite. For \(m=1\) there is just one group.

Fix \(x_b\). Independence means that vanishing for every \(x_m\) requires the coefficient of each group to vanish. Within a group collect equal rough constant phases. Its coefficient takes the form \(\sum_{k=1}^s h_k(x_b)\xi_k\) for distinct \(m\)-th roots \(\xi_k\), with \(h_k(x_b)\in\mathbb Q(i,\zeta_b)\) and \(s\le S\). For \(m>1\), every \(t=1,\dots,s\) is a unit modulo \(m\). CRT on \(4bm\) gives an automorphism fixing \(i,\zeta_b\) and sending \(\xi_k\) to \(\xi_k^t\). Applying these automorphisms to a zero coefficient gives the matrix \((\xi_k^t)_{1\le t,k\le s}\), an invertible Vandermonde matrix times an invertible diagonal matrix. Thus each \(h_k(x_b)\) must vanish. The converse follows by substitution. The algorithm forms these sublists by modular comparisons. It remains to test each sublist as a function on the factored modulus \(b\).

## An exact rational test on the factored part

Write such a sublist as \(h(x)=\sum_j a_j e_b(f_j(x))\), with the CRT multipliers already included in \(f_j\). For \(b=1\) test the sum of its coefficients directly. Otherwise compute
\[
          V_h=\mathbb E_{u\in(\mathbb Z/b)^\times,\ x\in(\mathbb Z/b)^r}
                    \left|\sum_j a_j e_b(u f_j(x))\right|^2 .
\]
All averages are uniform. At each \(x\) the sums are Galois conjugates over \(\mathbb Q(i)\), so \(V_h=0\) exactly when \(h\equiv0\). Expansion yields ordered terms \(a_j\overline{a_k}\) times a product of local factors at \(q=p^e\parallel b\). The factor is \(\mathbb E_{u,x}e_q(u f(x))\) on local units and local vectors, with \(f=(b/q)^{-1}(f_j-f_k)\bmod q\).

Diagonalize the quadratic matrix of \(f\) by invertible congruences modulo \(q\), applying all substitutions to its linear term as well. A pivot of least \(p\)-valuation divides every entry in the remaining block. If only an off-diagonal entry realizes this valuation, the sum of its two basis vectors gives a diagonal pivot of that valuation since \(p\) is odd. Row and column elimination using that pivot continues in the smaller block. For a diagonal entry \(p^v d\), with \(d\) a unit and \(v<e\), a linear coefficient indivisible by \(p^v\) forces zero by translation. A zero diagonal entry requires its linear coefficient to vanish modulo \(q\). Otherwise complete the squares, retaining the new constant \(c\bmod q\).

For each nonzero diagonal entry let \(m_i=e-v_i\) and let \(d_i\) be its unit part. Put \(T=\sum_i m_i\), \(K=\#\{i:m_i\text{ odd}\}\), \(\chi=(\cdot/p)\), and take \(\epsilon_p=1\) for \(p\equiv1\bmod4\), \(i\) for \(p\equiv3\bmod4\). The classical quadratic Gauss sum gives the inner vector average at a fixed unit \(u\) as
\[
     C\,\chi(u)^K e_q(uc),\qquad
     C=p^{-T/2}\epsilon_p^K\prod_{m_i\ {\rm odd}}\chi(d_i).
\]
Indeed, the sum of \(e_{p^m}(a y^2)\) for a unit \(a\) reduces by two powers of \(p\) at a time, with the ordinary field Gauss sum at odd \(m\). [One-variable Gauss sum formulas, Cai–Chen–Lipton–Lu, Appendix A](https://arxiv.org/pdf/1005.2632#page=17)

For even \(K\), multiply \(C\) by \((p^e{\bf1}_{p^e\mid c}-p^{e-1}{\bf1}_{p^{e-1}\mid c})/\varphi(q)\). This follows by subtracting the nonunits from the complete additive sum. For odd \(K\), summing lifts of each nonzero digit modulo \(p\) gives zero unless \(p^{e-1}\mid c\), and the character sum is also zero if \(c=0\bmod q\). At \(v_p(c)=e-1\) the multiplier is \(\epsilon_p\chi(c/p^{e-1})\sqrt p/(p-1)\), by the field Gauss sum. In either parity the resulting factor is rational since \(T\equiv K\bmod2\). Its denominator divides \(q^r\varphi(q)\), also seen by summing the integer Ramanujan sums over \(x\) before dividing. All prime powers are supplied by the initial trial division, and the computed rational products have common denominator dividing \(b^r\varphi(b)\). There are at most \(S^2\) ordered terms across the sublists. The eliminations, exact averages and zero comparisons take polynomial bit work.

## Constructing a witness deterministically

The sublists above group the terms by their full rough polynomials, including their constants. Choose one for which the factored test found \(h\not\equiv0\). To find \(x_b\) with \(h(x_b)\ne0\), maintain a residue \(z_i\bmod q_i\) of every coordinate, initially \(q_i=1,z_i=0\). The current product of congruence classes is parameterized by \(x_i=z_i+q_i t_i\bmod b\), \(t_i\in\mathbb Z/b\). For a prime \(p\mid b/q_i\), the \(p\) refinements are \(z_i+q_i j\bmod pq_i\), \(0\le j<p\). Substitute each refinement and the other current parameterizations in the original list for \(h\). The resulting polynomials are still affine quadratic, and the same exact test on \(b\) decides whether the restricted function is identically zero. The children cover the parent, so at least one child is nonzero. Keep the first such child. After at most \(r\log_2 b\) steps all coordinates are specified modulo \(b\). Each step tests at most \(4S^2\) children and may reduce all polynomial coefficients modulo \(b\). At \(b=1\) take its unique word.

It remains to choose \(x_m\) so that the other sublists cannot cancel the chosen one. At \(m=1\) its word is already specified. For \(m>1\), let \(g_1,\ldots,g_s\) be the distinct formal polynomials \(b^{-1}P_j\bmod m\), with cross terms collected, and put \(J=s(s-1)\). Assign coordinates successively, preserving the invariant that all the specialized polynomials are distinct as formal polynomials in the unassigned variables. For the next coordinate \(T\), test each integer \(t=0,\ldots,J\) by substitution and comparison of the remaining coefficient lists modulo \(m\).

To prove that some trial succeeds, fix one nonzero pair difference. As a polynomial in the variables after \(T\), it has a coefficient \(A(T)=a_0+a_1T+a_2T^2\) that is nonzero modulo \(m\). This includes the constant coefficient when \(T\) is the last variable. Take integer representatives, put \(g=\gcd(m,a_0,a_1,a_2)\), and choose any prime \(p\mid m/g>1\) for the proof. The polynomial \(A/g\) is nonzero modulo \(p\) since its coefficients together are coprime to \(m/g\). If this pair becomes identical after \(T=t\) modulo \(m\), then \(p\mid(A/g)(t)\). Its at most two roots exclude at most two trials, since \(p>4S^2>J\) makes the trials distinct modulo \(p\). The \(\binom{s}{2}\) pairs therefore exclude at most \(J\) of the \(J+1\) trials. The algorithm uses only coefficient comparisons modulo \(m\). There are \(r\) stages, each with polynomially many trials and coefficients.

At the resulting \(x_m\), the \(s\) roots \(e_m(g_j(x_m))\) are distinct. Their coefficients are the sublist values at \(x_b\), at least one of which is nonzero. The Vandermonde argument over \(\mathbb Q(i,\zeta_b)\) now shows that their sum with these coefficients is nonzero. Coordinatewise CRT of \(x_b,x_m\) returns the claimed witness.

## Sampling a witness using a Galois conjugate

Suppose the deterministic test declares \(F\) nonzero. For a uniform unit \(v\bmod n\) set
\[
   F_v(x)=\sum_j a_j e_n(v P_j(x)),\qquad
   Z_v=\mathbb E_x |F_v(x)|^2,\qquad
   \delta=n^{-r}U^{-2}.
\]
At least half of the units satisfy \(Z_v\ge\delta\). To see this, fix any \(x_*\) with \(F(x_*)\ne0\). The product of \(F_v(x_*)\) over the units is the relative norm of a nonzero algebraic integer from \(\mathbb Q(i,\zeta_n)\) to \(\mathbb Q(i)\), hence a Gaussian integer of modulus at least one. Every factor has modulus at most \(U\). If more than half had modulus below \(U^{-1}\), their product with the remaining factors would have modulus less than one. Each unit with \(|F_v(x_*)|\ge U^{-1}\) gives the claimed lower bound through the single input \(x_*\).

Draw uniform residues and use a gcd test until obtaining a unit. This takes at most \(1+\log_2 n\) draws in expectation, since the \(j\)-th distinct prime divisor is at least \(j+1\), giving \(n/\varphi(n)\le1+\omega(n)\). Evaluate \(Z_v\) to absolute error at most \(\delta/8\) using its expansion into at most \(S^2\) complete affine quadratic sums. Accept \(v\) when the computed real value is at least \(3\delta/4\), otherwise draw a fresh unit. Every \(v\) with \(Z_v\ge\delta\) passes, and every passing \(v\) satisfies \(Z_v\ge5\delta/8\). There are at most two unit trials in expectation. The bit precision is polynomial since \(\log(1/\delta)=r\log n+2\log U\).

At the accepted \(v\), apply exact prefix sampling to the nonnegative weight \(|F_v(x)|^2\), using the lower bound \(\delta/2\) for its mean. Its expanded coefficients are \(a_j\overline{a_k}\) and its affine quadratic phases are \(v(P_j-P_k)\). The prefix computation and its lazy comparisons give the entire vector with conditional probability \(|F_v(x)|^2/(n^r Z_v)\) in expected polynomial bit work. Every point drawn with positive probability satisfies \(F(x)\ne0\), because the automorphism defining \(F_v\) fixes the coefficients and preserves the zero set at each input. This gives a witness also when the original nonnegative weight has a very small positive mean at its written embedding. [Prefix sampling with a normalization bound](exact-sampling-for-affine-quadratic-phase-sums-with-certificates.md#prefix-sampling-with-a-normalization-bound)

The cofactor separation, rational average and both witness constructions were developed with ROOT. The randomized witness law uses the accepted conjugate's squared magnitude. Sampling proportional to a specified nonnegative \(H\) at the written embedding requires its own normalization argument.
