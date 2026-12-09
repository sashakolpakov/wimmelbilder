# Divisor windows for polynomial residue rows

Supply an integer \(N>1\), integers \(a,B\ge1,c\), and a written integer polynomial \(P\) of degree at most \(d\ge0\). Charge its numerical degree and its coefficient heights. Consider the following family of candidate pairs:
\[
       x=c+az,\qquad y\equiv P(z)\pmod B,\qquad z\in\mathbb Z.
\]
Assume \(\gcd(aB,N)=1\). A **proper** gcd with \(N\) would already give a factor. The theorem here assumes coprimality if the gcd is not proper. It applies in particular to odd \(N\) and dyadic strides and periods.

One can compute a scale \(S\ge\max(a,B^{1/(d+1)})\) and find a verified divisor whenever the supplied family contains a proper pair \(xy=N\), in deterministic
\[
       (1+N^{1/4}/S)\operatorname{poly}
                    (L,\log(aB+1),d,\text{written heights}),\qquad
                    L=\operatorname{bitlen}(N),                \tag{1}
\]
bit operations. The scale may be represented by a product of rational powers. The algorithm requires no factorization of \(B\). Each further real interval restriction on the proposed \(x\) can be intersected with the search bands. The algorithm proves no distributional assertion about which families contain true pairs.

For an affine \(P\) there is already a direct solver including a geometric treatment of the noncoprime large-index case. The extension here treats variable polynomial degrees and makes the primitive local equations monic over coprime **composite** rings. The radius proof combines differing degrees in one triangular lattice without taking the least common multiple of those degrees. May and Ritzenhofen's theorem for known coprime moduli gives the corresponding product of root radii for monic polynomials. Here one additional equation holds only modulo a divisor of \(N\). [Affine case and the degree-two mixed lattice](divisor-search-in-an-affine-lattice-with-unfactored-period.md) · [May and Ritzenhofen, Theorem 3](https://www.iacr.org/archive/pkc2008/49390038/49390038.pdf#page=7)

## Finding monic equations without factoring the modulus

At a true word put \(F(Z)=(c+aZ)P(Z)-N\). The condition is exactly \(F(z)=0\bmod B\) for a divisor \(x=c+az\), as \(x\mid N\) implies \(x\) is a unit modulo \(B\). Let \(g\) be the gcd of \(B\) and all coefficients of \(F\), \(C=B/g\), and \(f=F/g\). Then \(g\mid a^{d+1}\). Indeed the integer \(a^{d+1}F(-c/a)=-Na^{d+1}\) is a sum of multiples of \(g\) by coefficient evaluation and \(\deg F\le d+1\). As \(\gcd(g,N)=1\), the claim follows. The coefficients of \(f\) together with \(C\) have gcd one. If \(C=1\), use no remaining equations.

Write \(f_i\) for the coefficient of \(Z^i\), appending zeros through degree \(d+1\). Partition \(C\) into pairwise coprime factors \(M_j>1\), using only gcds and modular powers. Start with remainder \(n=C\) and inspect coefficients \(f_j\) in decreasing order. For \(n>1\), compute
\[
         n'=\gcd(n,f_j^{\operatorname{bitlen}(n)}\bmod n).
\]
Assign \(M_j=n/n'\) when it exceeds one, and continue with \(n=n'\). At every prime in \(M_j\), \(j\) is the highest index of a unit coefficient. The remaining coefficients above \(j\) therefore generate an ideal \(I\) of \(\mathbb Z/M_j\) contained in every prime ideal of this ring. In particular \(I^{\operatorname{bitlen}(M_j)}=0\), as seen by valuations at the prime divisors. The construction exhausts \(C\) by primitivity. A block \(j=0\) is insoluble: every value of \(f\) is a unit there. Reject in that case.

Fix a remaining block. Normalize \(f\) by multiplying by the inverse of \(f_j\bmod M_j\); call the result \(f^*\). Let \(Q\) initially be its degree-\(j\) truncation, monic. To compute a monic degree-\(j\) constraint equivalent to \(f^*=0\bmod M_j\), divide \(f^*\) by \(Q\) by ordinary monic polynomial division:
\[
                    f^*=TQ+R,\qquad \deg R<j .
\]
Always \(Q\) agrees with that initial truncation modulo \(I\), so \(T\equiv1\bmod I\) and \(R\equiv0\bmod I\), coefficientwise. Replace \(Q\) by \(Q+R\). If the coefficients of \(R\) belonged to \(I^e\), the identity \(f^*=T(Q+R)+(1-T)R\) shows that the next remainder belongs to \(I^{e+1}\); monic remainder reduction preserves that ideal coefficientwise. The new \(Q\) is still monic and still has the required reduction modulo \(I\). After at most \(\operatorname{bitlen}(M_j)+1\) divisions one has \(f^*=TQ_j\) in the polynomial ring, with \(T-1\) nilpotent. At every integer input \(T\) has unit value. Thus \(Q_j(z)=0\bmod M_j\) gives exactly the desired condition, and \(\deg Q_j=j\). All ring coefficients can be reduced after each operation. This is polynomial bit work in the stated parameters.

Define
\[
                         S=a\prod_j M_j^{1/j}.
\]
As \(j\le d+1,\ \prod_j M_j=C\), this is at least \(a(B/g)^{1/(d+1)}\ge B^{1/(d+1)}\), and it is also at least \(a\). The blocks may have different degrees, even if the supplied polynomial has a single fixed degree.

## A uniform mixed radius

For each exact operand length \(h+1\) with \(1\le h<L\), set \(D\) to the least multiple of \(L\) at least \(4(L+\operatorname{bitlen}(B)+d+2)\) and set \(m=Dh/L\). Choose a block start \(z_0\). At a desired index \(t=z-z_0\) the monic linear lift \(J(t)=t+z_0+c a^{-1}\bmod N\) vanishes modulo \(p=x\mid N\). Translate each monic \(Q_j\) by \(z_0\), and denote its translated monic integer lift by \(G_j(t)\).

Use degree indices \(0\le i<D\). The unknown-divisor row has degree \(i\), leading coefficient \(N^{(m-i)_+}\), and value divisible by \(p^m\) at the target, as in the affine solver. For each \(j\) let \(v_j=\lfloor D/j\rfloor,\ e_{ij}=\lfloor i/j\rfloor\). Choose its local degree-\(i\) row to be
\[
                   M_j^{v_j-e_{ij}}G_j(t)^{e_{ij}}t^{i-je_{ij}} .
\]
It has value divisible by \(M_j^{v_j}\). Multiply the local rows by the products of the other local leading coefficients, so every leading coefficient is the same product. Fix that coefficient exactly. For all lower coefficients use CRT modulo \(N^m\) and the \(M_j^{v_j}\). These moduli are pairwise coprime. Consequently every resulting degree-\(i\) row evaluates to a multiple of \(p^m\prod_j M_j^{v_j}\) at the target. With column scales \(X^i\), its triangular basis has determinant
\[
             X^{D(D-1)/2}\, N^{m(m+1)/2}
                         \prod_j M_j^{jv_j(v_j+1)/2}.            \tag{2}
\]
For each \(j\), write \(D=jv_j+r_j,\ 0\le r_j<j\). The first \(jv_j\) rows repeat each positive modulus exponent \(j\) times and the final \(r_j\) rows have exponent zero. This proves (2).

Choose a power-of-two width \(X\) within constant factors of
\(2^{h^2/L}\prod_j M_j^{1/j}\), subject to
\[
          \log_2 X\le h^2/L+\sum_j(\log_2 M_j)/j-5 .
\]
For instance enclose the sum to absolute error \(1/4\), take the floor of its lower endpoint plus \(h^2/L\), subtract five and use the resulting binary exponent. If that exponent is nonpositive, take \(X=1\) and check the singleton by division. Logs of the written positive integers to \(O(\log(d+2))\) fractional bits per term suffice. These constants give a common absolute lower factor even when the numerical radius is small.

For the other blocks apply LLL. At a target \(|t|<X\), bound the absolute value of its output polynomial as usual by \(\sqrt D\,2^{(D-1)/4}\det^{1/D}\). Compare with the guaranteed divisor \(p^m\prod_j M_j^{v_j}\). After inserting the cutoff, the coefficient of \(\log_2 M_j\) in this comparison's log is
\[
    \frac{D-1}{2j}+\frac{jv_j(v_j+1)}{2D}-v_j
         =\frac{v_j(j-1)+(r_j^2-r_j)/j}{2D}\le\frac12.
\]
Thus all local endpoint losses cost at most \((\log_2 B)/2\) in this log comparison. The \(N\)-dependent contribution after including \(h^2/L\) is at most \(h/2-h^2/(2L)\), using \(p\ge2^h\). The total log of the ratio is bounded above by
\[
 \tfrac12\log_2 D+\tfrac{D-1}{4}-\tfrac52(D-1)
          +\tfrac h2+\tfrac12\log_2 B<0
\]
by the dimension choice. The nonzero LLL polynomial must vanish at the true integer \(t\). Factor it over the rationals, extract and check integer roots and original guards. All modulus powers, CRT products, shifts, coefficients and root computations have polynomial bit cost in the written inputs and \(d\).

An interval of physical length \(\ell\) in this band costs \(O(1+\ell/(S\,2^{h^2/L}))\) blocks. Using the full band and \(h-h^2/L\le L/4\) gives (1). An insoluble local condition or a search with no candidate can report a miss. No auxiliary roots modulo the prime powers of \(B\) are enumerated.

## Exact inverse pieces on dyadic addresses

The generic scale \(B^{1/(d+1)}\) is attained in the reduction. For coprime units \(c,N\bmod m\), take \(a=m,\ B=m^{d+1}\), and choose \(P\) as the degree-\(d\) truncation modulo \(B\) of \(N(c+mZ)^{-1}\). The product \((c+mZ)P-N\) has every coefficient divisible by \(B\). Thus \(g=B,\ S=m\) and the sole restriction on actual divisors is the original residue \(x=c\bmod m\). The inverse-series construction also gives the known small cover of a modular inverse graph by polynomial pieces. [Polynomial covers of a dyadic inverse graph](polynomial-covers-of-a-dyadic-inverse-graph.md)

There is a useful endpoint for interpreting any proposed fine summation on those rows. For odd \(N\) choose \(c=1,\ a=2,\ B=2^J>N^2\), with the least such \(J=O(L)\), and write \(P=N\sum_{i=0}^{J-1}(-2Z)^i\). Its written size is polynomial in \(L\). Every positive pair on these rows satisfies \(xy\equiv N\bmod B\), and conversely an odd divisor pair meets the row condition. On the proper box \(2\le x,y<N\) the product congruence is exactly \(xy=N\). For an odd nonsquare composite the ordered half therefore has a true word and every positive profile has true fraction one there. A polynomial-cost witness receiver from that visibility alone on all these higher-degree rows would give polynomial-time factoring. The present receiver still pays (1): here \(S=2\). The availability of a short description of the full inverse graph supplies no further restriction on the actual divisor coordinates.
