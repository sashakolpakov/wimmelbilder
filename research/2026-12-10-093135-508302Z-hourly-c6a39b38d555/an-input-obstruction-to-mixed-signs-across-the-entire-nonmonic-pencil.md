# Why the nonmonic pencil gives only the two global unit signs

For every odd \(h\ge7\), every odd \(N>(16h)^{1600h}\), and every positive integer \(c\) for which the polynomial \(R_c\) below is irreducible, the image of the relative norm-one units of \(\mathbb Z[U]\) at \(U=1\bmod N\) is exactly \(\{1,-1\}\). This includes \(N\) with repeated prime factors and arbitrarily large choices of \(c\) depending on \(N\). In particular, the list of parameters giving a proper factor by this sign test is empty for every input in the stated range.

The proof multiplies a unit by an integral element with residue one before taking its trace. The multiplier and the choice of a representative bound both conjugate terms at every real place. Interpolation cancels the multiplier's largest denominator. The quadratic audit in the joint discussion supplied the multiplier. The abundance review observed that rounding in a half-open interval makes the same multiplier work for every unit. The field, unit basis and root locations come from the [single-parameter construction](nonmonic-fields-with-complete-all-height-unit-sign-images.md).

## The order and the marked residue

Write \(m=h-1\), \(b_i=2i-1\) for \(1\le i\le m\), and
\[
 P(v)=\prod_i(1-b_i^2v),\qquad R_c(v)=v^h+(N+cv)P(v).
\]
For a root \(v\) of the irreducible \(R_c\), let \(F=\mathbb Q(v)\), \(w^2=v\), \(K=F(w)\), and \(\iota(w)=-w\). Put
\[
 U=\frac{1+w}{1-w},\qquad \mathcal O=\mathbb Z[U],\qquad
 t=U+U^{-1}=2+\frac{4v}{1-v},\qquad
 V_i=\frac{1+b_iw}{1-b_iw}.
\]
The monic minimal polynomial of \(U\) has degree \(2h\), constant one, and value \(2^{2h}N\) at one. Thus evaluating \(U\) at one defines a map \(\widetilde\phi:\mathcal O\to\mathbb Z/(2^{2h}N)\), with reduction \(\phi:\mathcal O\to\mathbb Z/N\). Both maps fix the residue under \(\iota\). Each \(V_i\) is a unit of relative norm one and \(\widetilde\phi(V_i)=1\).

There is one negative root \(v_0\) and there are \(m\) positive roots \(0<v_j<1\), with \(|v_j-b_j^{-2}|\le N^{-1/2}\). Set \(B=64h^4\). Distinct positive roots have gap at least \(1/B\), since distinct \(b_j^{-2}\) have gap at least \(1/(16h^4)\). At \(w_j=\sqrt{v_j}>0\), the vectors \((\log|V_i(w_j)|)_{j=1}^m\) form a real basis of the logarithmic space of relative units. These facts hold for every \(c\) under the stated guard.

Let \(\gamma\in\mathcal O\) have \(\gamma\gamma^\iota=1\). Subtracting integer multiples of the basis coefficients amounts to multiplying \(\gamma\) by powers of the \(V_i\). This preserves its residue and gives a representative, still denoted by \(\gamma\), satisfying
\[
 \log|\gamma(w_j)|=\sum_i\alpha_i\log|V_i(w_j)|,\qquad
              0\le\alpha_i<1 .
\]
The same coefficients, with opposite logarithms, describe the conjugate at \(-w_j\). At the negative root the two conjugates have modulus one.

## An integral multiplier for both conjugates

Use the fixed multiplier
\[
 M=\prod_i\frac{1-b_iw}{1-w}.
\]
Each factor belongs to \(\mathcal O\) and has residue one. Indeed it is the integer affine polynomial \(((1-b_i)U+1+b_i)/2\). The element \(M^\iota\) has the same residue.

For \(w=w_j>0\), let \(A_i=|(1+b_iw)/(1-b_iw)|\ge1\). None of the \(v_j\) is a pole since \(R_c(b_i^{-2})=b_i^{-2h}\). In the two orientations the numerator satisfies
\[
\begin{aligned}
 |\gamma(w)|\prod_i |1-b_i w|
    &=\prod_i(1+b_iw)A_i^{\alpha_i-1}\le\prod_i(1+b_iw),\\
 |\gamma(-w)|\prod_i |1+b_i w|
    &=\prod_i(1+b_iw)A_i^{-\alpha_i}\le\prod_i(1+b_iw).
\end{aligned}
\]
The two denominators of \(M\) at the conjugate places have absolute values \((1-w)^m\) and \((1+w)^m\). Consequently
\[
 |(\gamma M+(\gamma M)^\iota)(w_j)|
       \le \frac{2\prod_i(1+b_i)}{(1-w_j)^m}.
\]
At \(w=\sqrt{v_0}\), with \(s=-v_0>0\), the squared modulus of each multiplier factor is \((1+b_i^2s)/(1+s)\le b_i^2\). The trace has modulus at most \(2\prod_i b_i\) there.

## Interpolation and the two signs

The invariant subring \(\mathcal O^\iota\) equals \(\mathbb Z[t]\). Indeed \(U^2=tU-1\) and \(U^{-1}=t-U\) give \(\mathcal O=\mathbb Z[t]\oplus U\mathbb Z[t]\), with directness following from \([K:\mathbb Q(t)]=2\). Invariance then forces the coefficient of \(U\) to vanish. Since \(t\) is integral of degree \(h\), there is a unique \(Y\in\mathbb Z[T]\) of degree less than \(h\) representing \(\gamma M+(\gamma M)^\iota\). In particular \(r=Y(2)\) is an integer.

Let \(t_j=2+4v_j/(1-v_j)\) and \(L_j\) be the Lagrange basis for these \(h\) nodes. Direct substitution gives
\[
 L_i(2)=(1-v_i)^{h-1}\prod_{j\ne i}\frac{v_j}{v_j-v_i}.
\]
For \(i>0\), the factor indexed by \(0\) in the product has modulus at most one, and each other factor has modulus at most \(B\). Also \(|L_0(2)|\le1\) since \(t_0<2<t_j\) for \(j>0\). As \(m=h-1\), the pole bound at the positive site cancels exactly up to \((1+w_i)^m\le2^m\). Therefore
\[
 |r|\le 2\prod_i b_i+2mB^{h-2}2^m\prod_i(1+b_i)
       \le B^{2h}=:K_h<\sqrt N .
\]
For the second inequality use \(b_i+1\le2h\), \(4h\le B\), and \(2m+2\le B\). The final inequality follows from the large-input guard. The bound is uniform in the integer parameter \(c\).

Under \(\widetilde\phi\), the trace gives \(r\equiv2\widetilde\phi(\gamma)\pmod{2^{2h}N}\). Thus \(r\) is even and \(x=r/2\) represents \(\phi(\gamma)\) modulo \(N\). Relative norm one gives \(x^2\equiv1\pmod N\). As \(0\le x^2<N\), necessarily \(x=1\) or \(x=-1\). Both values occur for the constant units. This proves the asserted image, at every unit height and throughout every positive parameter window.

## Orders with a bounded common denominator

The same bound applies to the interpolation over \(F\) for a relative unit in an \(\iota\)-stable overorder \(\mathcal O'\). Suppose \(D\ge1\) satisfies \(D\mathcal O'\subseteq\mathcal O\) and \(\gcd(D,N)=1\), and the marking extends to an \(\iota\)-invariant map \(\phi':\mathcal O'\to\mathbb Z/N\). Rounding still uses the original units \(V_i\). For the uniquely reduced rational polynomial \(Y\) representing the multiplied trace, \(D\,Y\in\mathbb Z[T]\) by the invariant-ring computation. Hence \(s=D\,Y(2)\) is integral,
\[
       |s|\le D K_h,\qquad s\equiv 2D\,\phi'(\gamma)\pmod N .
\]
If \(D^2(K_h^2+4)<N\), the congruence \(s^2\equiv4D^2\pmod N\) forces integer equality. Since \(2D\) is invertible modulo \(N\), every such unit again has global sign. This gives an explicit denominator range for the extension. The theorem concerns the marked unit-sign readout in these orders. The general factoring target remains open.
