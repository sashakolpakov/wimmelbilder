# Consecutive evaluations in a quadratic norm field of exact value \(N\)

Given a balanced factorization \(N=UV\) of an odd integer, there is a monic integer polynomial \(F\) of degree \(2k\) and height \(O_R(ks^6)\) with the **exact** evaluation \(F(-s(s+1))=N\). Here \(R\ge1\) is a public bound with \(\max(U,V)\le R\sqrt N\), and \(s\) is an even integer with \((s(s+1))^k\ge\sqrt N\). A root \(\alpha\) of this \(F\) has \(C^2+4\alpha\) square in \(\mathbb Q(\alpha)\), where \(C=2s+1\). The resulting two integer evaluations are the factors \(U,V\) themselves.

The hidden factorization proves support. Using only \(N\) and public parameters, we also give an exact uniform sampler over the entire ambient coefficient-height box with fixed binary reduction and this exact evaluation. At the native radix it takes expected polynomial bit work. At radix six there is also deterministic exact counting at the prescribed numerical height. This construction arose in discussion with ROOT and the independent reciprocal-field team. Earlier constructions impose two values on a replacement polynomial or use a reciprocal square substitution at a padded multiple. [Two prescribed values on a monic replacement field](monic-radix-replacement-fields-with-two-prescribed-values.md) · [Reciprocal square substitution](reciprocal-radix-fields-and-global-square-factor-tests.md)

## The binary norm and the two integer evaluations

Put \(d=2k\), \(k\ge2\), \(b=s(s+1)\), \(t_0=-b\) and \(P(X)=X^2-CX\). Then \(P(s)=P(s+1)=t_0\), and \(C^2+4t_0=1\). Prescribe a monic irreducible binary polynomial \(h\) of degree \(d\) such that \(h(X+1)\ne h(X)\). Write it uniquely as
\[
 h(X)=\bar A(X^2+X)+X\bar B(X^2+X)
\]
over \(\mathbb F_2\). Comparing leading terms, or reducing \(X^2\) to \(Y+X\), gives \(\bar A\) monic of degree \(k\), and \(\deg\bar B\le k-1\). Since \(h(0)=h(1)=1\), we have \(\bar A(0)=1,\ \bar B(0)=0\). The public binary target for \(F\) is
\[
 f_h(Y)=\bar A(Y)^2+\bar A(Y)\bar B(Y)+Y\bar B(Y)^2,\qquad
 f_h(X^2+X)=h(X)h(X+1).
\]
For a root \(\zeta\) of \(h\), the element \(\gamma=\zeta^2+\zeta\) has degree \(d\). Otherwise the extension from \(\mathbb F_2(\gamma)\) to \(\mathbb F_2(\zeta)\) would be quadratic and its nontrivial automorphism would send \(\zeta\) to \(\zeta+1\), forcing \(h(X+1)=h(X)\). This proves irreducibility of the degree-\(d\) polynomial \(f_h\).

Every reciprocal binary irreducible of degree \(d>2\) qualifies. The map \(\zeta\mapsto\zeta^{-1}\) induces the unique involution of the finite field. If translation also preserved the conjugacy orbit it would induce that same involution. Then \(\zeta+1=\zeta^{-1}\) would force degree at most two. An explicit choice for \(k=3^j>1\) is \(h=X^{2k}+X^k+1=\Phi_{3^{j+1}}\). A primitive \(3^{j+1}\)-th root has binary degree \(2\cdot3^j\), since \(v_3(4^t-1)=1+v_3(t)\) for positive \(t\).

For integral lifts \(A,B\) of \(\bar A,\bar B\) of these degrees, with \(A\) monic, define
\[
 G(X)=A(P(X))+X B(P(X)),\qquad F(Y)=A(Y)^2+C A(Y)B(Y)-YB(Y)^2 .
\]
The identity \(F(P(X))=G(X)G(C-X)\) follows from \(X(C-X)=-P(X)\). Both \(F\) and \(G\) are monic of degree \(d\), and reduce to \(f_h,h\), respectively. For the hidden split prescribe
\[
 B(t_0)=V-U,\qquad A(t_0)=(s+1)U-sV .
\]
They give \(G(s)=U,\ G(s+1)=V\), and their product gives the desired \(F(t_0)\). The two targets have exactly the required parities because \(s,U-1,V-1,t_0\) are even.

## Height and integral interpolation

Start with the zero-one lifts \(A_0,B_0\). For each target let \(z\) be half its difference from the starting evaluation. Expand \(z\) in radix \(-b\) by using centered integer digits of absolute value at most \(b/2\) at positions \(0,\ldots,k-2\), then use the entire signed quotient at position \(k-1\). This last coefficient has absolute value at most \(|z|/b^{k-1}+1\), since the earlier digits contribute less than one after division by \(b^{k-1}\). Add twice this polynomial to the starting lift. The last quotient is allowed for both polynomials and the fixed coefficient of \(Y^k\) in \(A\) is preserved.

The absolute target values for \(A,B\) are at most \(R(s+1)b^k,Rb^k\), respectively. The starting evaluations have absolute values at most \(b^k/(1-1/b)\) and \(b^{k-1}/(1-1/b)\). As \(b\ge6\), safe bounds for the coefficient heights are \(A_*=4R(s+1)b\) and \(B_*=4Rb\). A public integer height for the whole ambient family is therefore
\[
 H=\left\lceil(k+1)(A_*^2+C A_* B_*+ B_*^2)\right\rceil=O_R(ks^6).
\]
The factor \(s^3\) in the bound on \(A\) allows cancellation between the consecutive evaluations even for unequal balanced operands. For a root \(\beta\) of the constructed \(G\), the element \(\alpha=P(\beta)\) is a root of \(F\). The two irreducibility statements give \(\mathbb Q(\alpha)=\mathbb Q(\beta)\). Thus \(C^2+4\alpha=(2\beta-C)^2\) in this same field.

## Uniform sampling over the entire height box

The ambient law is uniform on monic integer \(F\) of degree \(d\) with \(F\bmod2=f_h,\ F(t_0)=N,\ \|F\|_\infty\le H\). Construct a public feasible point \(F_0\) from the zero-one lift of \(f_h\) without the hidden operands. Its constant coefficient is odd because \(f_h(0)=1\). Expand half the even discrepancy at \(t_0\) in the same radix with a free final quotient at degree \(d-1\). Since \(N\le b^d\), the result has height \(H_0\le4b+3\). Before the height cut, all fields occur exactly once as
\[
 F(Y)=F_0(Y)+2(Y-t_0)E(Y),\qquad E\in\mathbb Z[Y],\quad \deg E\le d-2.
\]
This follows by monic division of the even difference. The largest coefficient of \(E\) and its neighbor give
\[
 (b-1)\|E\|_\infty\le \|(Y-t_0)E\|_\infty\le(b+1)\|E\|_\infty .
\]
Every eligible coordinate vector lies in the cube of radius \(U_0=\lfloor(H+H_0)/(2(b-1))\rfloor\), and the cube of radius \(V_0=\lfloor(H-H_0)/(2(b+1))\rfloor\) lies wholly inside the height cut. Draw all \(d-1\) free coefficients uniformly on \([-U_0,U_0]\) and reject on the actual height. For \(b\ge100d\) and \(H\ge100d\max(H_0,b)\), the ratio \((2V_0+1)/(2U_0+1)\) is \(1-O(1/d)\), with an absolute positive lower bound on its \((d-1)\)-st power. This accounts for both floors. The sampler consequently has constant expected proposals and polynomial bit work. The displayed choice of \(H\) can always be increased to meet this guard within \(O_R(ks^6)\).

At a fixed radix one may instead count by a carry table. For instance take \(s=2\), \(b=6\), and the least \(k\ge2\) with \(6^{2k}\ge N\), so \(H=O_R(k)\). With \(c_0=N\), choosing the coefficient \(f_i\) in its prescribed interval and parity gives the next carry \(c_{i+1}=(c_i-f_i)/t_0\) if integral. Require \(c_d=1\) for monicity. All reachable \(c_i\) differ from \(N/t_0^i\) by at most \(H/(b-1)\), by summing the preceding digits. There are \(O(1+H/(b-1))\) states per level. Exact completion counts and one uniform integer rank give the uniform field law, or certify an empty box. Work is polynomial in \(d,H,\log N\), hence polynomial in \(\log N\) at fixed \(R,s\). The same recurrence permits further written coefficient restrictions by testing them in the transition.

## The dyadic branches and what a global square returns

For every field in this entire family, \(F(P(X))\bmod2=h(X)h(X+1)\) has two distinct coprime irreducible factors. Simple coprime-factor Hensel lifting gives a unique ordered pair extending them to every dyadic precision. In the unramified degree-\(d\) completion of \(\mathbb Q(\alpha)\) at two, the roots of \(Z^2-CZ-\alpha\) likewise lift from the two distinct solutions of \(z^2+z=\bar\alpha\), since the derivative is odd. Thus \(C^2+4\alpha\) is locally square at two throughout the ambient field law.

Over \(\mathbb Q\), a square root of \(C^2+4\alpha\) in \(\mathbb Q(\alpha)\) gives \(\beta=(C+\sqrt{C^2+4\alpha})/2\) in that field. The monic equation for \(\beta\) gives integrality, and \(P(\beta)=\alpha\) gives degree \(d\). Its monic minimal polynomial \(G\) yields \(F(P(X))=G(X)G(C-X)\). Conversely a rational irreducible factor of degree \(d\) gives such a root in \(\mathbb Q(\alpha)\) by degree comparison. The two factors of a global split can therefore be computed by rational polynomial factorization. At the consecutive sites their values multiply to \(N\).

There is a height guard for **every** such split. For a conjugate \(\alpha_i\) of \(\alpha\), either choice of \(\beta_i\) and either \(e=s,s+1\) gives
\[
 |e-\beta_i|\le\tfrac12(1+\sqrt{C^2+4|\alpha_i|})
 \le L_s\max(1,\sqrt{|\alpha_i|}),\qquad L_s=(1+\sqrt{C^2+4})/2 .
\]
Multiplying and using Mahler measure gives \(|G(e)|\le L_s^d\,\mathcal M(F)^{1/2}\le L_s^d(d+1)^{1/4}\sqrt H\). If the final bound is less than \(N\), both absolute evaluation values are proper divisors of \(N\). At the native choice \(k\asymp(\log N/\log\log N)^{1/4}\), take the least even \(s\ge2\) with \(b^k\ge\sqrt N\). Then \(b^k\le\sqrt N\exp(O(k))\), \(b\ge100d\) eventually, and \(L_s^2/b\) is bounded by an absolute constant. Hence the guard is at most \(\sqrt N\,N^{o(1)}<N\). At the fixed radix, \(L_2=(1+\sqrt{29})/2<6\), so it is \(O_R(N^{\log_6 L_2}(\log N)^{3/4})<N\) for large inputs. [Mahler coefficient and norm bounds](coefficient-height-census-for-reciprocal-global-squares.md#3-height-and-the-total-number-of-candidates)

For an unpadded balanced odd input use \(N=n\). Every global split in the guarded ambient box then gives a proper factor of the original input. For arbitrary odd composite \(n\) coprime to three, set \(a=\lceil\log_3 n\rceil\), \(N=3^a n\). For any hidden nontrivial split \(n=pq\) with \(p\le q\), one can take \(U=3^j p,\ V=3^{a-j}q\) of ratio in \([1/3,3]\), since successive ratios increase by nine and the endpoints straddle one. Thus \(R=2\) suffices, and the planted evaluation has \(\gcd(G(s),n)=p\), even if \(p,q\) share a prime. Inputs divisible by two or three have immediate elementary preprocessing. For the general padded ambient box, the height guard verifies a proper divisor of \(N\) on each global split, and the planted construction guarantees a proper original gcd on its specified member. The uniform sampler does not determine how often that member or another useful global split is drawn.
