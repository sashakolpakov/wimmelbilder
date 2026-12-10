# All absolute-unit residues at a ramified nonmonic parameter

For every sufficiently large odd \(N\) one can construct a marked number field in which a finite calculation either factors \(N\) or determines a character image of the **full group of absolute units** of the maximal order. For squarefree \(N\) this is the image of the actual ring reduction modulo \(N\). Its exponent divides \(4h\), where the field degree is \(2h\). On the cyclic branch the algorithm returns generators and can list every residue. A noncyclic additive quotient, or a unit with different multiplicative orders at different primes dividing \(N\), gives a verified factor. The proof supplies the field and the computation. Whether the factor-producing alternatives can be forced on every composite input remains open.

The new ingredient is a quadratic unit coming from the single complex pair. Together with the real affine factors it provides the absolute logarithmic rank missing from the [original nonmonic construction](nonmonic-fields-with-complete-all-height-unit-sign-images.md). The determinant argument below works also for repeated prime factors of \(N\). It uses the [growing-order construction](growing-orders-and-complete-maximal-unit-sign-images.md) and the [full-rank saturation method](variable-degree-supplied-unit-saturation.md). The partner thread supplied the starting pencil and canonical quotient. The abundance and quadratic reviewers independently checked the absolute rank and the determinant filtration.

## Choosing the field

Let \(h\ge7\) be odd, \(m=h-1\), \(d=2h\), \(b_i=2i-1\) for \(1\le i\le m\), and \(N>(16h)^{1600h}\) odd. Choose a positive integer \(k\equiv3\bmod4\) for which the polynomial
\[
             \Phi(y)=1+N(y+k)\prod_{i=1}^{m}(y-b_i^2)
\]
is irreducible. Such a \(k\) is acquired at the cost of the original construction: take its good prime \(q\nmid2N\) and irreducible parameter class \(c_0\bmod q\). By the Chinese remainder theorem choose \(k\equiv c_0/N\bmod q\), \(k\equiv3\bmod4\), with \(1\le k\le4q\). Then \(c=Nk\) has the required irreducible reduction. The same argument permits every positive lift of this \(k\)-class at the cost of its written bit length.

Take \(z^2=y\), \(K=\mathbb Q(z)\), \(U=(z+1)/(z-1)\), and \(O=\mathbb Z[U]\). This is the original field in reciprocal variables. Its monic polynomial \(\mu\) has degree \(d\), constant one, and \(\mu(1)=2^dN\). There are real nodes \(z\) within \(1/8\) of each of the \(2m\) signed integers in \(\mathcal S=\{\pm b_i\}\), and one pair \(z=\pm i\sqrt s\) with \(s>k\). Indeed at every positive node \(|y_i-b_i^2|<1/8\), and at the negative node \(N(s-k)\prod_i(s+b_i^2)=1\). These brackets also follow directly from the [reciprocal-site estimates](unit-signs-for-arbitrarily-spaced-integer-slopes.md).

For each \(a\in\mathcal S\setminus\{1\}\) take
\[
             A_a=\frac{z-a}{z-1}=\frac{(1-a)U+1+a}{2}.
\]
Add the unit
\[
 C_k=\frac{z^2+k}{(z-1)^2}
     =\frac{(1+k)U^2+(2-2k)U+1+k}{4}.
\]
All these are integer polynomials in \(U\) and take value one at \(U=1\). The monic polynomial of \(z\) is \(\Phi(z^2)/N\). Evaluating it at \(a\), at one, and at \(\pm i\sqrt k\) shows that every displayed element has absolute norm one: \(\Phi(a^2)=\Phi(1)=\Phi(-k)=1\). For \(C_k\) the numerator and denominator each have norm \(1/N^2\). Hence the elements and their inverses belong to \(O\).

## Absolute logarithmic rank

There are \(2m\) units and \(2m\) independent logarithmic coordinates. Use as rows all real nodes except the one near \(1\), together with one complex node. The complex row can use the ordinary logarithm of the modulus since the conventional factor two scales the entire row.

At the real node near \(a\ne1\), write \(y=z^2\). The other distances \(|z-a'|\), including \(|z-1|\), are greater than one and at most \(4h\). The identity
\[
             N(y+k)\prod_{a'\in\mathcal S}|z-a'|=1
\]
gives \(-\log|A_a|\ge\log N+\log(y+k)\). Each other affine logarithm has modulus at most \(\log(4h)\), and \(|\log|C_k||\le\log(y+k)+2\log(4h)\). Thus the real rows are strictly diagonally dominant under the displayed guard, uniformly in positive \(k\).

At the complex node all \(|A_a|\ge1\), since \(|A_a|^2=(s+a^2)/(s+1)\). Direct multiplication gives
\[
        |C_k|\prod_{a\in\mathcal S\setminus\{1\}}|A_a|
                         =\frac{1}{N(1+s)^{h}}<1.
\]
The complex row is strictly diagonally dominant as well. The logarithmic matrix is invertible. The signature is \((2m,1)\), so the \(2m\) independent units have full absolute rank. The only torsion units are \(\pm1\) because the field has real embeddings.

## Why the residue exponent is bounded

Put \(T=U-1\). At the chosen parameter \(\mu(1+T)=T^d+N B(T)\) for an integer polynomial \(B\) with \(B(0)=2^d\). Let \(O\subseteq A\subseteq O_K\) be any integral overorder, where \(O_K\) denotes the maximal order. Multiplication by \(T\) has absolute determinant \(2^dN\) on the additive lattice \(A\); hence the additive group of \(A/(N,T)A\) has order \(N\). If it is noncyclic, a proper Smith invariant divides \(N\). If it is cyclic, its identity element generates the additive group and there is a unique unital isomorphism with \(\mathbb Z/N\). Denote the resulting mark by \(\psi_A\).

For \(p^e\parallel N\), write \(A_p=A\otimes\mathbb Z_p\). The class of \(T\) in \(A_p/pA_p\) is nilpotent, so \(B(T)\) is a unit in \(A_p\). Consequently
\[
                       T^d A_p=p^e A_p .
\]
The \(d\) successive quotients \(T^j A_p/T^{j+1}A_p\) are isomorphic to \(A_p/T A_p\) by multiplication by \(T^j\), since multiplication by \(T\) is injective on \(A_p\). On the cyclic branch each quotient is free of rank one over \(\mathbb Z/p^e\). The resulting filtration of \(A_p/p^e A_p\) splits as a filtration of modules over that ring. In an adapted basis, multiplication by an element \(\eta\in A\) has diagonal entries all equal to \(\psi_A(\eta)\bmod p^e\). Its determinant, followed by the Chinese remainder theorem, therefore gives
\[
                   \mathrm N_{K/\mathbb Q}(\eta)
                      \equiv\psi_A(\eta)^d\pmod N .
\]
In particular an absolute unit has residue of exponent dividing \(2d=4h\). The argument requires no factorization of \(N\) in the algorithm.

## Computing the entire image

Let \(E=O_K^\times\), let \(H_0\) be generated by \(-1\), the \(A_a\) and \(C_k\), and put \(n_0=4h\). The logarithmic rank proof gives finite index. Compute
\[
 H=\{u\in E:u^j\in H_0\text{ for some }j\ge1
                    \text{ whose prime factors divide }n_0\}.
\]
The elementary factorization of \(n_0\) only involves integers of size \(4h\). For each prime \(\ell\mid n_0\), enumerate the nonzero vectors in \((\mathbb Z/\ell)^{2m}\) on the current basis and the two torsion signs. Test \(X^\ell-v\) over \(K\) for a root, with \(v\) the signed product. A root of an integral unit is an integral unit, as is its inverse. Each such root enlarges the lattice of acquired units by index \(\ell\). With torsion included, an unfinished \(\ell\)-part of the index always yields such a root. Repeat to exhaustion. The final lattice is canonical, \([E:H]\) is coprime to \(4h\), and adjoining a root \(u\) extends the stored order by the module \(\sum_{j=0}^{\ell-1}u^j A\). Its final value is the canonical order \(A=O[H]\).

For completeness, the index and intermediate sizes can be bounded without the numerical index as a work factor. Let \(\Delta=|\operatorname{disc}\mu|\); every algebraic integer has power-basis coordinates in \(\Delta^{-1}\mathbb Z^d\) by the trace Gram matrix. All conjugate logarithms of the written unit generators have absolute values polynomial in \(h,\log N,\log(2k)\), by the polynomial formulas, the monic root bound and norm one. Subtracting integral multiples of their log vectors gives a representative of every coset of \(H_0\) in a fixed box of conjugate logarithms of polynomial size. The inverse power-basis Vandermonde, whose determinant has modulus at least one, gives a coefficient cap of polynomial bit length. Counting the rational grid with denominator \(\Delta\) bounds the logarithm of the unit-group index by a polynomial in the same inputs.

Thus only polynomially many enlargements occur. Rational lattice coordinates are maintained exactly. To realize changes of unit basis one reduces powers and products after each binary operation by the original generators, recording the subtracted integral coordinates. This keeps conjugate and power-basis bit lengths polynomial. A Hermite basis of the scaled exponent lattice has coordinates in \([0,1]^{2m}\) after undoing the common scale, since the unscaled lattice contains \(\mathbb Z^{2m}\). Any bounded integral part of a target column is restored at the end. Roots are tested by polynomial factorization over the presented number field. Order-lattice updates use integer linear algebra within the fixed discriminant denominator. These are the bounded-basis operations in the full-rank and growing-order sources cited above. Enumerating at most \(2\ell^{2m}\) tests per prime per pass gives total cost
\[
        (4h)^{O(h)}\operatorname{poly}(\log(2N)+\log(2k))
\]
after the original field setup.

Apply Smith reduction to \(A/(N,T)A\). On the cyclic branch the image of \(H\) has exponent dividing \(n_0\). There is a unique extension as a group homomorphism from \(E\) to the \(n_0\)-torsion of \((\mathbb Z/N)^\times\). For any \(j\ge1\) coprime to \(n_0\) with \(u^j\in H\), its value is \(\psi_A(u^j)^{j^{-1}\bmod n_0}\). A common multiple of any two such exponents proves well-definedness, multiplicativity and uniqueness. The image equals \(\psi_A(H)\) and is given by the acquired basis. It can be listed within the same work bound. For squarefree \(N\), even \(O_K/(N,T)O_K\) is cyclic by its order; consequently the character on all units agrees with the maximal-order ring marking. For other odd inputs the algorithm asserts the group character on the cyclic branch.

One may check \(\gcd(r-1,N)\) for each listed \(r\). For example, if this never gives a proper factor, the image injects into \(\mathbb F_p^\times\) for every \(p\mid N\): a nonidentity kernel element would give a proper gcd unless \(r=1\bmod N\). Therefore the image must be cyclic of order dividing \(4h\) and every \(p-1\). This test includes differences of local orders because every power of a listed residue is listed too. A common nontrivial residue order is a possible outcome of the test.

At native \(h\asymp(\log N/\log\log N)^{1/4}\) and polynomial written parameter length, the full calculation has expected work \(L_N[1/4,O(1)]\). Here the supplied object is an absolute-unit group image with an exact factor test. Full logarithmic rank by itself gives no lower bound on the size of that image.

## The original absolute residues

Every absolute unit of the equation order has residue in \(\{1,-1\}\) for every admissible \(k\) under the stated size guard. This applies before enlarging the order, including when its full unit group is larger than the group generated by the displayed units.

Indeed, let \(\eta\in O^\times\). The real log vectors of the displayed units form a basis, so multiplication by integral powers of those units brings all its log coordinates in that basis into \([0,1)\). This preserves its residue. Use \(\alpha_a,\beta\) for the reduced coordinates. At *every* conjugate node the modified unit has modulus \(\prod_{a\ne1}|A_a|^{\alpha_a}|C_k|^\beta\), by the product formula also at the omitted row. Write the modified unit as an integer polynomial \(f(U)\) of degree less than \(2h\). Its mark has the integer representative \(r=f(1)\). For interpolation from the conjugates \(U(z)\), the weight at one for node \(z\) is
\[
               L_z=\frac{(z-1)^{2h-1}}{\prod_{z'\ne z}(z-z')}.
\]
Here \(U(z)=(z+1)/(z-1)\), and a factor in the usual Lagrange weight simplifies to \((z-1)/(z-z')\).

For a real row, the numerator of \(|L_z f(U(z))|\) is bounded by
\[
      \prod_{a\ne1}\max(|z-1|,|z-a|)
             \max(|z-1|^2,|z^2+k|).
\]
There are \(2h-3\) factors in the first product, each at most \(4h\). All the real-node gaps in the denominator exceed one. The complex pair contributes the denominator \(z^2+s\), which absorbs the last maximum with factor at most two since \(s>k\ge3\). At either complex node, \(|C_k|<1\) and every \(|A_a|\ge1\). The two absolute contributions together are at most
\[
        \sqrt{(1+s)/s}\prod_{i=1}^{h-1}\frac{s+b_i^2}{s+y_i}<2.
\]
In fact the log of the product is at most \(\sum_{i\ge1}1/(8b_i^2)<1/4\) by the root brackets and \(s>3\), with the sum taken over positive odd sites. Thus \(|r|\le K_h=4h(4h)^{2h-3}+2\), uniformly in \(N,k\). Apply the same bound to the square of the unit. Its representative is congruent to \(r^2\bmod N\) and has modulus at most \(K_h\). Since \(K_h^2+K_h<N\), it equals \(r^2\) as an integer. Repeating the argument bounds every \(r^{2^j}\) by \(K_h\), so the unit condition gives \(r=\pm1\).

## Counting successful inputs for a fixed parameter menu

Fix \(k\equiv3\bmod4\), positive, on a dyadic input interval \([X,2X]\). Let \(h\) also be fixed on that interval and satisfy the field size guard there. Success here means that on an eligible irreducible field the canonical saturation gives a noncyclic quotient, or its listed residues give a proper gcd. Either outcome requires at least one enlargement of \(H_0\). Without one the order stays \(O\), its marked quotient is cyclic, and the original residues are global signs. Thus a necessary condition is an \(\ell\)-th root in \(K\) of one of the initial signed products
\[
              W=\pm C_k^{e}\prod_{a\ne1}A_a^{r_a},
       \qquad \ell\mid4h\ \text{prime},\quad 0\le e,r_a<\ell ,
\]
where the exponent vector is nonzero.

Use a variable \(T\) for the input and extend constants to \(\overline{\mathbb Q}\). The field of the original cover is \(\overline{\mathbb Q}(z)\) with
\[
                T=-1/[(z^2+k)\prod_i(z^2-b_i^2)].
\]
The rational map has degree \(2h\). If some \(r_a\ne0\), the order of \(W\) at \(z=a\ne1\) equals \(r_a\). If all such exponents vanish, it has order \(e\ne0\) at \(z=\sqrt{-k}\). Thus \(W\) is a geometric nonpower and adjoining \(\theta^\ell=W\) gives degree \(2h\ell\) over \(\overline{\mathbb Q}(T)\). The generators \(U,\theta\) separate all embeddings as an ordered pair. Some \(1\le j\le1+\binom{2h\ell}{2}\) therefore makes \(U+j\theta\) primitive. One can find such a \(j\) by testing the discriminant in \(Y\) of the integer polynomial
\[
      H_j(T,Y)=\operatorname{Res}_U\big(\mu_T(U),
                              (Y-U)^\ell-j^\ell W(U)\big).
\]
The polynomial \(W(U)\) uses the integral expressions already displayed. The polynomial \(\mu_T\) is monic in \(U\) and linear in \(T\), by the fractional linear substitution for \(z\). The resultant is monic in \(Y\) of degree \(2h\ell\), and it is geometrically irreducible by the choice of \(j\). Its \(T\)-degree is positive and \(O(h\ell)\). The Sylvester determinant bounds its coefficient bit lengths by a polynomial in \(h,\ell,\log(2k)\). An actual root at \(T=N\) places \(U+j\theta\) in a field of degree \(2h\). Thus \(H_j(N,Y)\) is reducible over \(\mathbb Q\), including at any specialization where roots coincide.

The quantitative Hilbert irreducibility bound used in the [polynomial-policy count](polynomial-parameter-policies-for-square-roots-of-nonmonic-units.md) gives at most \(2^{O(h^2)}\operatorname{poly}(\log(2X),\log(2k))\sqrt X\) eligible successful inputs for this \(k\), after summing over all initial masks and primes. The number of signed masks is at most \((4h)^{O(h)}\); the exponential factor of the theorem is \(2^{25\deg_Y H_j}\). [Paredes and Sasyk, Theorem 1.1](https://iam.conicet.gov.ar/wp-content/uploads/sites/222/2025/04/614.pdf#page=2)

At native \(h\), for a prespecified menu of \(X^{o(1)}\) parameter values of polynomial bit length in \(\log X\), the fraction of balanced semiprimes near \(X\) giving a successful field anywhere on that menu is at most \(X^{-1/2+o(1)}\). Here balance means any fixed upper ratio greater than one, and the denominator is \(\gg X/(\log X)^2\) by the prime number theorem. A choice from the menu may depend on the input. In particular the original good-prime search uses \(q\le\exp(O(h\log h))\operatorname{poly}(\log(2X))\) uniformly on the dyadic interval, so the estimate includes every least positive CRT representative \(k\le4q\) in that search. Input-dependent choices outside a prespecified small menu remain available in the held-field construction.
