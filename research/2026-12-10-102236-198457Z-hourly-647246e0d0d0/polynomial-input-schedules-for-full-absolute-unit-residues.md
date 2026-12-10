# Polynomial input schedules for full absolute-unit residues

Fix an odd \(h\ge7\), put \(d=2h,\ m=h-1,\ r=2m\), and write \(\mathcal S=\{\pm(2i-1):1\le i\le m\}\), \(Q(y)=\prod_{i=1}^m(y-(2i-1)^2)\). Let \(k(T)\in\mathbb Z[T]\) be a written nonzero polynomial of degree \(n\). In the constant case take it positive. At a positive integer input \(N\), use \(k=k(N)\) in the [full absolute-unit construction](all-absolute-unit-residues-at-a-ramified-nonmonic-parameter.md). Count only its eligible inputs, with \(N\) odd, \(k(N)>0,\ k(N)\equiv3\bmod4\), the stated large-input guard, and the required irreducible field. A successful input means a noncyclic exit in the canonical order or a proper gcd from its listed residues. Other uses of the coefficients do not enter this count.

For \(N\in[X,2X]\) balanced semiprime, the number of successful inputs on this schedule is at most
\[
       2^{O(h^2)}(n+2)^{O(h)}\,\operatorname{poly}(S)\sqrt X,\qquad
       S=2+h+n+\log(2X)+\log(2+\|k\|_1).                             \tag{1}
\]
Balance allows any fixed ratio bound between the two primes. All polynomial exponents in the estimate are absolute. One can construct the generic unit generators, finite excluded-denominator data and the irreducible Hilbert test polynomials within \(2^{O(h\log(2h))}(n+2)^{O(h)}\operatorname{poly}(S)\) bit operations. The count of integer specializations of those polynomials uses a quantitative theorem. At native \(h\asymp(\log X/\log\log X)^{1/4}\), a prespecified bank of \(X^{o(1)}\) schedules of degree and coefficient bit lengths polynomial in \(\log X\) has successful fraction at most \(X^{-1/2+o(1)}\) among balanced semiprimes. A selector may use \(N\) to choose any member of that bank. The construction extends the fixed-parameter argument of the full absolute-unit source. ROOT supplied the valuation test at infinity for comparison in the joint discussion; the argument below uses all signed sites and the integral place at input zero.

## The finite generic lattice

Take \(K=\mathbb Q(T,U)\) with
\[
 z=(U+1)/(U-1),\qquad 1+T(z^2+k(T))Q(z^2)=0 .
\]
Its defining equation \(\mu_T(U)\) is monic of degree \(d\) in \(U\). Explicitly \(\mu_T(1+t)=t^d+T B(T,t)\), where \(B(T,0)=2^d\), by clearing denominators in the displayed equation. Eisenstein at \(T\) applies even over \(\overline{\mathbb Q}(T)\). In particular \(K\) has constant field \(\mathbb Q\). Set
\[
 A_a=(z-a)/(z-1)\quad(a\in\mathcal S\setminus\{1\}),\qquad
 C=(z^2+k(T))/(z-1)^2 .
\]
These \(r\) functions are polynomials in \(U\) over \(\mathbb Q[T]\) and take value one at \(U=1\). Write \(G_1,\ldots,G_r\) for them and \(H_0=\langle-1,G_1,\ldots,G_r\rangle\). We acquire its saturation in \(K^\times\), consisting of all elements some positive power of which lies in \(H_0\).

Over \(T=\infty\) there is a rational unramified branch with \(z\to a\) for every \(a\in\mathcal S\), and \(v_a(z-a)=n+1\) for the normalized valuation there. Indeed, for \(x=1/T\) the equation becomes
\[
 [x^n z^2+x^n k(1/x)]Q(z^2)=-x^{n+1}.
\]
The bracket has a nonzero value at \(x=0,z=a\), also for \(n=0\) since \(k>0\) in that case. The simple root of \(Q(z^2)\) lifts as a unique formal series. Thus the valuations of a product \(C^f\prod A_b^{e_b}\) are
\[
 (n+1)e_a-nf\quad(a\ne1),\qquad
 -(n+1)\sum_{a\ne1}e_a-(3n+2)f\quad(a=1).                         \tag{2}
\]
The absolute determinant of this \(r\)-row integer matrix \(V\) is
\[
                      J=(n+1)^{r-1}(dn+2).                          \tag{3}
\]
The functions are multiplicatively independent modulo constants. Any saturated element has rational exponent coordinates \(\lambda\) in this basis, with \(V\lambda\in\mathbb Z^r\). The kernel of these coordinates consists of roots of unity, namely \(\pm1\). Modulo integer powers there are only \(J\) candidates, the representatives of \(V^{-1}\mathbb Z^r/\mathbb Z^r\) in \([0,1)^r\). Their coordinates have denominators dividing \(J\), and Smith reduction enumerates them uniformly in the written matrix and the numerical list length.

For each representative test the two equations
\[
                     E^J=\pm\prod_i G_i^{J\lambda_i},\qquad E\in K. \tag{4}
\]
They suffice: any element with these fractional coordinates, after the integer shift, has its \(J\)-th power equal to the displayed monomial up to a root of unity. Conversely, a solution belongs to the saturation. Form the rational exponent lattice from the successful entries and the integer vectors. Its Hermite basis can be taken with entries in \([0,1]\), by scaling by \(J\) and using containment of \(J\mathbb Z^r\). Look up each column's fractional part in the acquired catalogue and restore its integral factors. This gives an actual function for every column, and together with \(-1\) they generate the full generic saturation \(H\).

Here are details on the cost of a root test over \(K\). For \(b>0\) and a written nonzero \(W\in K\), separate the \(db\) geometric pairs \((U,E)\) with \(E^b=W\) by \(U+jE\) for some integer \(1\le j\le1+\binom{db}{2}\). After using the reduced polynomial \(W=W(T,U)\) in \(U\) with rational function coefficients, its resultant is
\[
      \operatorname{Res}_U\big(\mu_T(U),(Y-U)^b-j^b W(T,U)\big).
\]
It is monic in \(Y\) over \(\mathbb Q(T)\). Test squarefreeness in \(Y\) to select \(j\), then clear \(T\)-denominators, take the primitive part and factor over \(\mathbb Q[T,Y]\). Each factor over \(\mathbb Q(T)\) has degree \(d[K(E):K]\), since the separating element generates the field of the pair. For a degree-\(d\) factor \(H_*(T,Y)\), a gcd of \(H_*(T,U+jZ)\) with \(Z^b-W\) in \(K[Z]\) is linear and gives the root over the specified \(U\). These deterministic operations cost polynomially in the numerical degrees and coefficient bit lengths. Dense rational polynomial factorization in a fixed number of variables has that bit bound; the gcd and resultant operations can use subresultant determinants in the given power basis. [Kaltofen, *Polynomial-Time Reductions from Multivariate to Bi- and Univariate Integral Polynomial Factorization*](https://doi.org/10.1137/0214035)

In (4) all powers are numerical \(O(J)\). Direct products and monic reductions have degrees and coefficient bit lengths bounded by \(\operatorname{poly}(J,S)\): powers before reduction have \(U\)-degree \(O(rJ)\), and each reduction by \(\mu_T\) adds at most its \(T\)-degree and its log coefficient norm plus a logarithmic summation cost. The resultant and its factors and extracted roots have polynomial written sizes in the same parameters. This pays numerical \(J\), not \(2^J\). The Hermite lookup keeps the same size bound for the basis and its inverses.

## Where generic roots specialize

The ring \(\mathbb Q[T]_{(T)}[U]\) is the unique local integral closure above \(T=0\). It is a finite domain over the base DVR with special fiber \(\mathbb Q[U]/(U-1)^d\), hence local. The equation at \(T=0,U=1\) expresses \(T\) as a unit times \((U-1)^d\). Its maximal ideal is principal, so it is a DVR with residue field \(\mathbb Q\). [Stacks Project, Lemma 10.119.7](https://stacks.math.columbia.edu/tag/00PD)

Every generic generator and inverse is a unit at this place: a power belongs to \(H_0\) and the initial units have residue \(\pm1\). Its residue is itself \(+1\) or \(-1\), since a rational root of unity is a global sign. For each of these finitely many functions, write its reduced power-basis coefficients with a common integer polynomial denominator \(D_i(T)\). The denominator can be chosen with \(D_i(0)\ne0\), because the just-proved DVR is the whole original local power-basis order. Cancel powers of \(T\) and clear rational constants to obtain these choices. With \(P_i(T,U)\) the corresponding integer numerator, there is a global sign \(\epsilon_i\) with \(P_i(0,1)=\epsilon_iD_i(0)\). The fixed nonzero integer \(D_*=\prod_i D_i(0)\) and the written denominators have polynomial size in \(J,S\).

Exclude the finitely many roots of the denominators. At an eligible specialization the generic generators and their inverses are algebraic integers, since powers up to sign are products of the original specialized units. They still contain the original group, by the generic identities. This specialized group \(H_N\) has its full rank \(r\) because the contained original generators have that rank in every eligible field. When \(\gcd(N,D_*)=1\), at each \(p^e\parallel N\) all \(D_i(N)\) are \(p\)-adic units. Thus \(H_N\) lies in the original local equation order, and each generator has its common sign modulo \(p^e\): \(P_i(N,1)-\epsilon_iD_i(N)\) is divisible by \(N\). In particular any order between \(O\) and \(O[H_N]\) agrees with \(O\) at every \(p\mid N\). Its marked quotient is cyclic and all the generators of \(H_N\) have global signs there. On balanced semiprimes the number sharing any prime with \(D_*\) is \(O(\sqrt X\log(2+|D_*|))\): each such prime must itself have size comparable to \(\sqrt X\).

## Detecting new roots after specialization

For each prime \(\ell\mid4h\), take every nonzero exponent vector modulo \(\ell\) on the acquired basis and both choices of a sign. Its monomial \(W\) has no \(\ell\)-th root in \(K\), by saturation and basis independence. Hence \(Z^\ell-W\) is irreducible there: the signed constant coefficient of a proper degree-\(j\) factor would have \(\ell\)-th power \(W^j\), and \(\gcd(j,\ell)=1\). The same separating-resultant construction gives an irreducible bivariate rational polynomial of \(Y\)-degree exactly \(d\ell\), primitive over \(\mathbb Z[T,Y]\) after clearing denominators. Its \(T\)-degree and log coefficient height are at most \(\operatorname{poly}(J,S)\). Its \(T\)-degree is positive: otherwise the separating element would be algebraic over the constants and could not generate a field containing \(U\) over \(\mathbb Q(T)\) whose degree comes in part from the totally ramified geometric cover at zero. Equivalently, a constant extension of \(\mathbb Q(T)\) is unramified at zero and cannot contain \(K\).

Away from the polynomially many poles and vanished leading coefficients per test, a new root in the specialized field places \(U+jE\) in a number field of degree \(d\), and the test polynomial specializes reducibly over \(\mathbb Q\). For a polynomial irreducible over \(\mathbb Q[T,Y]\) the Paredes–Sasyk bound over \(\mathbb Q\) is
\[
 \ll 2^{25d_Y}d_Y^{26}d_T^{21}(1+\log H)^{6}\sqrt{2X}
\]
on \([-2X,2X]\), with \(H\) the coefficient height of the primitive polynomial. Its hypotheses are arithmetic irreducibility and positive degrees. Applying it to the final tests costs \(2^{O(h^2)}\operatorname{poly}(J,S)\sqrt X\) after summing the \((4h)^{O(h)}\) masks. The much larger \(J\)-th root tests only enter the generic construction. [Paredes and Sasyk, Theorem 1.1](https://arxiv.org/pdf/2202.10420#page=2)

Outside these exceptional sets the index of \(H_N\) in the full number-field unit group is coprime to \(4h\); otherwise an initial signed \(\ell\)-th root on this basis would exist. The canonical \((4h)\)-primary saturation of the original units is therefore contained in \(H_N\). Its order and image have neither of the two success properties by the local comparison above. This proves (1) using (3). The fixed-ratio balanced-semiprime denominator is \(\gg X/(\log X)^2\), for example by choosing two disjoint prime intervals at scale \(\sqrt X\) inside the given ratio and product ranges.

## Two direct nonpower tests

If \(\gcd(n+1,d)=1\), every initial mask is already a geometric nonpower. In (2), divisibility by \(\ell\mid4h\) forces \(e_a=nf/(n+1)\bmod\ell\) at all \(a\ne1\). At \(a=1\) the valuation is then \(-2f\bmod\ell\), excluding the remaining choice for odd \(\ell\). At two, \(n\) is even and every \(e_a\) vanishes. The only candidate is \(C\). In \(F=\overline{\mathbb Q}(T,y)\) and \(K_{\rm geom}=F(\sqrt y)\), a square root of \(C\) requires \(y+k\) or \((y+k)/y\) to be a square in \(F\). Their norms to \(\overline{\mathbb Q}(T)\) are respectively
\[
             -1/T,\qquad \frac{1}{1+Tk(T)\prod_i b_i^2}.
\]
The odd degree \(n+1\) in the second denominator excludes it too. Fixed phases \(\pm1\) do not affect geometric powers.

For \(k(T)=uT+b\), \(u>0\), the odd-prime argument also applies. At two, the first set of valuations forces \(f=0\). The remaining nonempty monomial in the \(A_a\) already belongs to \(\overline{\mathbb Q}(z)\) and has a simple zero at a named site. The extension obtained by adjoining \(T\) is quadratic, with discriminant
\[
          (z^2+b)^2-4u/Q(z^2).
\]
It has simple poles at the named sites. A square root of the monomial in this extension would require its ratio with the discriminant to be a square in \(\overline{\mathbb Q}(z)\). The monic polynomial \((z^2+b)^2Q(z^2)-4u\) has no zeros at any site and takes the negative value \(-4u\) there, while it is positive for large real \(z\). It has an odd-multiplicity zero away from the sites, which rules out the ratio. These schedules can use the initial masks directly. The generic saturation argument handles possible new units on all remaining polynomial schedules without requiring either direct test.

## A direct geometric test in every degree at least three

In fact every schedule of degree \(n\ge3\) can use the initial generators without computing a generic saturation. This strengthens the cost of constructing the tests to \((4h)^{O(h)}\operatorname{poly}(S)\) and the exceptional count to \(2^{O(h^2)}\operatorname{poly}(S)\sqrt X\) on **all** eligible integers, without a denominator-prime exclusion.

Work over \(k_0=\overline{\mathbb Q}\). The polynomial \(1+T(z^2+k(T))Q(z^2)\) is irreducible over \(k_0(T)\) in \(z\) by the degree-\(d\) Eisenstein calculation in \(U\) and the invertible fractional linear change. Its leading \(z\)-coefficient is \(T\), and its reduction at \(T=0\) is one, so it is primitive over \(k_0[T]\). It is also primitive as a polynomial in \(T\) over \(k_0[z]\), since its constant coefficient in \(T\) is one. Gauss's lemma now gives
\[
            [k_0(T,z):k_0(z)]=n+1 .
\]

For a prime \(\ell\mid4h\) not dividing \(n+1\), the first direct test above applies prime by prime. For odd \(\ell\) the valuations at the signed sites suffice, and for \(\ell=2\) the second norm has odd degree \(n+1\). Suppose instead that \(\ell\mid n+1\). At every named site other than one, (2) now implies \(f=0\bmod\ell\). A surviving nontrivial mask would consequently be an \(\ell\)-th root of a product \(W(z)=\prod_{a\ne1}A_a^{e_a}\) already in \(k_0(z)\), disregarding a constant sign. At a site with \(e_a\ne0\) its valuation is not divisible by \(\ell\), so its Kummer extension over \(k_0(z)\) has degree \(\ell\). At \(z=\infty\), however, \(W\) tends to one. Hensel lifting its \(\ell\) distinct residue roots shows that this place splits completely in the Kummer extension. If the extension were contained in \(k_0(T,z)\), each place over \(z=\infty\) would thus have ramification index at most \((n+1)/\ell\).

An actual place violates this bound. Put \(1/z=\pi^n,\ T=\pi^{-2}v\) in
\[
      T k(T)+z^2T+1/Q(z^2)=0 .
\]
After multiplication by \(\pi^{2(n+1)}\), the equation at \(\pi=0\) becomes \(u v^{n+1}+v=0\), where \(u\ne0\) is the leading coefficient of \(k\). Each nonzero root is simple, with derivative \(-n\). Hensel lifting gives a branch where \(T\) has valuation \(-2/n\) for the normalization \(v_\infty(1/z)=1\). Its ramification index is at least \(n/\gcd(n,2)\). For odd \(n\ge3\) this exceeds \((n+1)/2\); for even \(n\ge4\) the prime \(\ell\) is odd and \(n/2>(n+1)/3\). This contradiction excludes every initial mask, with no restriction on the leading coefficient of the schedule. The separating resultants of those masks now directly bound any first specialized enlargement, exactly as in the fixed-parameter construction.

In the two low degrees the same proof leaves only \(n=1,\ell=2\) or \(n=2,\ell=3\). For a linear schedule one may test the square class of \((z^2+b)^2Q(z^2)-4u\) directly, including for negative \(u\). A nonconstant squarefree part suffices by the calculation above. For \(k(T)=uT^2+bT+c_0\), the remaining test is relevant only when \(3\mid h\). The extension over \(k_0(z)\) is cubic, with equation \(uT^3+bT^2+(z^2+c_0)T+1/Q(z^2)=0\). If it contained a cubic Kummer extension of \(k_0(z)\), it would itself be cyclic. Its cubic discriminant must then be a square in \(k_0(z)\), equivalently the following polynomial must be a square up to a nonzero constant:
\[
  \big[b^2(z^2+c_0)^2-4u(z^2+c_0)^3\big]Q(z^2)^2
   +\big[18ub(z^2+c_0)-4b^3\big]Q(z^2)-27u^2 .
\]
Testing its squarefree part therefore often suffices here too. For instance \(u<0\) gives a negative value at a site and positive leading term on the real line. After normalizing the leading coefficient a polynomial square has no such sign change. The full generic construction covers any low-degree case left by these sufficient tests.

On schedules using the generic saturation, the balanced restriction in (1) pays for the inputs sharing a prime with \(D_*\). Without balance, first compute \(\gcd(N,D_*)\). A proper gcd returns a verified factor. A semiprime dividing \(D_*\) belongs to a set of at most \(O((1+\log(2+|D_*|))^2)\) integers, since its two prime factors come from this fixed integer. On all other semiprimes the same \(\sqrt X\) count holds without balance, excluding the successful preliminary gcd exits. It does not bound the number of those exits on unbalanced inputs.

## Integral transfer at every odd input prime

For the integer-coefficient schedules of this theorem, the generic saturation also gives the count (1) on **all eligible integers**, unconditionally. The fixed denominator-prime term and its preliminary gcd can be removed, including in degrees one and two. The following local argument supplies the additional information about \(D_*\) used here.

At any odd prime \(p\), take the two-dimensional regular local base \(B_p=\mathbb Z[T]_{(p,T)}\) and \(A_p=B_p[U]\). The monic equation, irreducible over the fraction field, makes \(A_p\) a finite free domain of rank \(d\) in its power basis. Every maximal ideal contracts to the maximal ideal of \(B_p\), and the special fiber is \(\mathbb F_p[U]/(U-1)^d\). Thus \(A_p\) is a local ring with maximal ideal \((p,T,U-1)\). In \(\mu_T(1+t)=t^d+TB(T,t)\), \(B(T,t)\) is a unit there because \(B(0,0)=2^d\). Consequently the maximal ideal is generated by \(p,t\). Integral extension gives dimension two, so this Noetherian local domain is regular and integrally closed. [Stacks Project, regular local rings are UFDs](https://stacks.math.columbia.edu/tag/0AG0)

Over \(\mathbb Z[1/2][T,U]\) the explicit initial generators are units. Their displayed polynomial expressions have only powers of two in the denominators, and their generic norms equal one by evaluation at the sites and at \(z^2=-k(T)\); the multiplication adjugates give their inverses in the same ring. Hence every generic saturated unit and its inverse are integral over \(A_p\). Normality puts them in \(A_p\), so their reduced \(U\)-basis coefficients lie in \(B_p\). This reasoning works simultaneously for every odd \(p\).

For clarity, write a nonzero coefficient as \(P(T)/D(T)\) with coprime integer polynomials, including their contents. If an odd prime divides \(D(0)\), some irreducible factor of \(D\) belongs to \((p,T)\). It remains a nonunit prime in the UFD \(B_p\) and cannot divide \(P\) there: otherwise it would divide \(sP\) in \(\mathbb Z[T]\) for some \(s\notin(p,T)\). This contradicts membership of \(P/D\) in \(B_p\). The reduced denominator therefore has \(D(0)=\pm2^j\) for some \(j\ge0\). The same holds for a common denominator formed by products. The residue at \(T=0,U=1\) is still the rational global sign found above.

For every odd \(N>1\), \(D(N)\equiv D(0)\pmod N\) implies \(\gcd(D(N),N)=1\) and \(D(N)\ne0\). Thus each specialized basis element remains in the original local order at every \(p\mid N\), with its common sign modulo the entire \(p^e\parallel N\). This proves the all-input transfer and leaves only the final Hilbert specializations and their polynomial degree exceptions in (1). The stronger direct test for \(n\ge3\) still gives the smaller construction cost and count stated there.
