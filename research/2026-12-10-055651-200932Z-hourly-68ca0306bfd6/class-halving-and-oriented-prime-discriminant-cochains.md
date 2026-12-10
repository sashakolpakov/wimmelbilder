# Class halving and oriented cochains at a prime discriminant

Varying the prime discriminant does not itself make class halving unpriced. This note gives a deterministic polynomial-bit contractor for a SUPPLIED invertible ideal, including its principal-equivalence certificate. It then distinguishes that input from an ideal which would have to be acquired from a public modular square.

## 1. Declared input and output

Let \(\ell\equiv7\pmod8\) be a known prime, put \(s=\sqrt{-\ell}\), and use the explicit order
\[
 K=\mathbb Q(s),\qquad O=\mathbb Z[s],\qquad
 O_K=\mathbb Z[(1+s)/2].
\]
The order \(O\) has conductor \(2\) and discriminant \(-4\ell\). The input ideal \(I\ne0\) is an invertible fractional \(O\)-ideal, supplied by a rational rank-two lattice in the basis \(1,s\). Its basis bitlength is charged. Invertibility can also be checked by rational ideal arithmetic and an HNF equality.

There is a deterministic algorithm, polynomial in this bitlength and \(\log\ell\), returning an integral invertible ideal \(J\) and \(\gamma\in K^\times\), with polynomial-bit coordinates, such that
\[
                         I=J^2(\gamma).                 \tag{1}
\]
The output includes exact rational HNF verification of (1). No factorization of the integer norm of \(I\), no class-number computation, and no class-group enumeration is an input to this contractor. It does require the actual lattice \(I\).

## 2. Odd class group and the primary halving algorithm

The order class-number formula gives
\[
 h(-4\ell)
 =h(-\ell)\,2\left(1-\frac{(\frac{-\ell}{2})}{2}\right)
 =h(-\ell).                                               \tag{2}
\]
Here the unit index is \(1\), and \(-\ell\equiv1\pmod8\). Equivalently, \(O_K/2O_K\simeq\mathbb F_2\times\mathbb F_2\) has trivial unit group, so the conductor exact sequence makes \(\operatorname{Pic}(O)\to\operatorname{Cl}(O_K)\) an isomorphism. See Cox, *Primes of the Form \(x^2+ny^2\)*, Theorem 7.24 and its preceding order-ideal discussion, [primary book](https://www.math.utoronto.ca/~ila/Cox-Primes_of_the_form_x2%2Bny2.pdf).

The fundamental discriminant \(-\ell\) has one ramified finite prime. Genus theory therefore gives \(\operatorname{Cl}(O_K)/2\operatorname{Cl}(O_K)=1\); a modern statement is [Kedlaya, Hilbert class field, Section 2.1, Exercise 1](https://kskedlaya.org/cft/sec_hilbert.html). Thus \(\operatorname{Pic}(O)\) has odd order. Every class has a unique half. This proves existence, not the runtime assertion.

For runtime use J. C. Lagarias, *Worst-case complexity bounds for algorithms in the theory of integral quadratic forms*, J. Algorithms **1** (1980), 142--186, [DOI](https://doi.org/10.1016/0196-6774(80)90021-8), [primary full text](https://www.academia.edu/60479831/Worst_case_complexity_bounds_for_algorithms_in_the_theory_of_integral_quadratic_forms). Section 6B, Theorem 6.8 and Corollary 6.9 supply a reduced square root under composition for a properly primitive form in the principal genus, given the factorization of its determinant and nonresidues at the odd determinant primes. The paper uses \([a,2b,c]\) with determinant \(b^2-ac\), hence our determinant is \(-\ell\), not \(-4\ell\). The factorization is supplied by the known primality of \(\ell\); \(-1\) is an explicit nonresidue because \(\ell\equiv3\pmod4\). There is no ERH or nonresidue-search assumption in this application.

Convert \(I\) to its primitive positive norm form and reduce it, tracking the basis change. Corollary 6.9 then costs
\[
                 O((\log\ell)^3 M(\log\ell))              \tag{3}
\]
after reduction, where \(M\) denotes integer multiplication cost. Convert the returned reduced form to its corresponding ideal \(J\), with one consistent choice of the form--ideal orientation. It has \(O(\log\ell)\)-bit coordinates. In the usual reduced-form convention its leading coefficient, hence its ideal norm, is at most \(\sqrt{4\ell/3}\). The primary algorithm also produces a bilinear composition certificate; the following fixed-rank construction makes the element in (1) explicit without relying on an untracked class equality.

## 3. Acquiring the principal cochain

Compute \(K_0=I J^{-2}\) by rational lattice products and inverses. Its class is principal by construction. Choose a positive integer \(c\) clearing its denominators, and set \(K_1=cK_0\subset O\). If \(b_1,b_2\) is an oriented integral basis, its normalized norm form is
\[
 q_{K_1}(x,z)=
 \frac{\operatorname N_{K/\mathbb Q}(xb_1+zb_2)}
      {[O:K_1]} .                                        \tag{4}
\]
For an invertible integral ideal this is a primitive positive integral form of discriminant \(-4\ell\), including when the ideal has rational integer content. Since \(K_1\) is principal, it is properly equivalent to the principal form \([1,0,\ell]\).

Reduce (4) with the actual integral unimodular transformation. Lagarias Theorems 4.2 and 4.4 give polynomial-time definite reduction/equivalence with polynomial-bit transformations. In particular they acquire integers \(x,z\) with \(q_{K_1}(x,z)=1\). Put \(\beta=xb_1+zb_2\). Then
\[
 (\beta)\subseteq K_1,\qquad
 [O:(\beta)]=\operatorname N(\beta)=[O:K_1],
\]
so equality holds. Setting \(\gamma=\beta/c\) proves (1). This uses principality of \(K_0\), which has already been acquired by halving; it does not assert polynomial-time principalization of arbitrary input classes.

All this arithmetic has fixed rank two. Products, inverses, contents, norms, clearing denominators, and the final equality are exact polynomial-bit integer/rational operations. The transformation bound and the positive-definite norm bound also give polynomial output height; no exponentially long real-quadratic Pell generator is being requested.

## 4. Which modular-root input is actually available?

Let \(N>1\) be odd, \(\gcd(N,\ell)=1\), and let a supplied unit \(Y\bmod N\) satisfy \(Y^2\equiv-\ell\pmod N\). Then
\[
 I_Y=(N,Y+s),\qquad
 Q_Y=[N,2Y,(Y^2+\ell)/N]                                  \tag{5}
\]
give an invertible norm-\(N\) ideal and its primitive norm form. Thus (1) is paid for \(I_Y\), even when \(N\) is unfactored.

But the lattice (5) specifies \(s\mapsto-Y\) in \(O/I_Y\simeq\mathbb Z/N\mathbb Z\). Its HNF recovers this residue. Supplying \(I_Y\) therefore supplies the orientation \(Y\); it is not a construction of that orientation from only \((N,\ell,y=Y^2\bmod N)\).

The distinction matters for the [prime supplier](prime-suppliers-from-a-fixed-zero-free-half-plane.md): its public prime depends on \(y\), while the saved \(Y\) is conditionally uniform in the root fiber. Feeding \(I_Y\) into halving feeds that saved root into the contractor. Any output law must retain this dependence. Unique class halving in the odd class group provides no extra class-group \(2\)-torsion fiber to compare.

For a literal clean readout, let \(I_Y=J^2(\gamma)\) be the result and suppose \(\gcd(N,\operatorname N J)=1\). Then \(J\) is a unit ideal locally above every prime of \(N\), so \(\gamma\) is integral there and generates \(I_Y\) there. Write
\[
                    \gamma=(x+zs)/c,\quad
                    x,z,c\in\mathbb Z,\quad \gcd(c,N)=1.
\]
At an odd prime \(p\mid N\), the two roots \(\pm Y\) are distinct. On the selected branch the valuation of \(\gamma\) is \(v_p(N)\); on the conjugate branch it is zero. If \(p\mid z\), vanishing on the selected branch forces \(p\mid x\), contradicting the zero conjugate valuation. Consequently \(\gcd(z,N)=1\), and
\[
                         xz^{-1}\equiv Y\pmod N.           \tag{6}
\]
The sign follows from \(s\mapsto-Y\) in (5). The norm identity is
\[
 \operatorname N(\gamma)=N/(\operatorname N J)^2.
\]
A proper gcd with \(\operatorname N J\) is a factor, but a gcd equal to \(N\) is neither a split nor permission to invert. No frequency of that incidental factor event is supplied here. Equation (6) covers only the stated unit branch and returns the same orientation, consistent with the [earlier rational-norm orientation audit, Section 5](rational-norm-source-acquisition.md).

The unoriented product \(I_Y\overline{I_Y}=(N)\) is public, but halving its principal class does not orient its split local factors. Acquiring a norm-\(N\) ideal of the form (5) from the public square alone would already acquire a modular root. The positive contractor in Sections 1--3 starts after that ideal has been supplied; it does not furnish an independent-root sampler or an all-input \(L_N[1/4,O(1)]\) factoring algorithm.

This also distinguishes the present determinant \(-\ell\) from the earlier endpoint-half interface with determinant \(D=cN\). In a ternary completion of \([a,2b,c_0]\), an explicit auxiliary scalar must satisfy \(r^2\equiv a\pmod D\); factoring a separate ideal norm does not supply that root modulo the hidden-factor part of \(D\). Here the determinant has only the known prime \(\ell\), so this step is paid. The classical completion interface is described by [Bosma and Stevenhagen, Section 6, Lemma 6.1 and Theorem 6.7](https://www.numdam.org/item/JTNB_1996__8_2_283_0.pdf#page=24). Its availability does not alter which oriented ideal was supplied.
