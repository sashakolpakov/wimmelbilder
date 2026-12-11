# Three quadratic unit frames on one base, with a prescribed local branch

Local discussion, 10 December 2026. A construction with integer roots of a product polynomial supplies small independent integral units in each of the three quadratic subfields of a biquadratic extension. The same polynomial can prescribe a simple base branch at every odd prime of a supplied integer \(N\). Over that branch one square root splits and the other generates \(\mathbb Q_p(\sqrt{-N})\). The third-field units use a single common integer \(B\) to control all finite valuations. The three auxiliary congruences use an identity supplied by the abundance reviewer. The partner thread suggested studying the three fields together and is studying a separate construction with constant term perturbation \(N\).

## Sites and the local prescription

Let \(m\ge1\) be odd, \(h=m+3\), \(k=100h^2\), and \(N\ge3\) odd. Set \(B=N+2\), \(a=2B^k\). At the \(m\) exterior sites put
\[
 b_i=B^{k+i}+B^{k-i},\quad c_i=B^{k+i}-B^{k-i},\qquad b_i^2-c_i^2=a^2 \quad(1\le i\le m).
\]
Choose three more positive integers \(e_1,e_2,e_3\) near \(a/4,a/2,3a/4\), respectively, each within \(a/32\) of its center. Write \(\mathcal B=\{b_1,\ldots,b_m,e_1,e_2,e_3\}\) and
\[
 f(Y)=\prod_{b\in\mathcal B}(Y-b^2)-1 .
\]
We give a choice of the three integers making \(f(a^2)\equiv Nf'(a^2)\pmod{N^2}\) with \(f'(a^2)\) invertible modulo \(N\), or yielding a proper factor of \(N\).

Use the reference integer \(B_0=2\), with corresponding values \(a_0=2^{k+1}\), \(c_{i,0}=2^{k+i}-2^{k-i}\), and set
\[
 x=(8a_0^3\prod_i c_{i,0})^{-1},\qquad
 z_1=x,\quad z_2=(3x-1)/(x+1),\quad z_3=(3x+1)/(1-x).
\]
For \(L(z)=1-z^2\), direct multiplication gives
\[
 \prod_{\nu=1}^3 L(z_\nu)=-64x^2,\qquad
 \sum_{\nu=1}^3 \frac1{L(z_\nu)}=\frac{7+x^2}{4(1-x^2)}.
\]
Impose \(e_\nu\equiv a z_\nu\bmod N\). Since \(B\equiv2\bmod N\), oddness of \(m\) and the product identity give \(\prod_{b\in\mathcal B}(a^2-b^2)\equiv1\bmod N\). Every factor is a unit there. At the reference values the rational number representing \(a^2 f'(a^2)\) modulo \(N\) is
\[
 S=\frac{7+x^2}{4(1-x^2)}-\sum_{i=1}^m\frac4{(2^i-2^{-i})^2}.
\]
It is strictly negative. The first summand is less than \(16/9\) for \(0<x\le1/16\), and the first subtracted term equals \(16/9\). All reference integers inverted here, including the numerator of \(S\), have \(O(hk+h^2)\) bits. This follows by multiplying the displayed denominators, using \(\log_2(1/x)=O(hk+h^2)\). An implementation computes these integers and checks their gcds with \(N\). We assume their nonzero absolute values are less than \(N\). This explicit size guard holds for all sufficiently large \(N\) at \(h\asymp(\log N/\log\log N)^{1/4}\). Any failed inversion under this guard gives a proper factor.

Start with any lifts of the prescribed residues. Changing \(e_1\) by \(Nt\) changes \(f(a^2)/N\bmod N\) by \(-2e_1t\prod_{b\ne e_1}(a^2-b^2)\). Its coefficient is a unit. Choose \(t\bmod N\) to obtain the claimed \(f(a^2)/N\equiv f'(a^2)\bmod N\). Now take representatives in the three real intervals, preserving the first residue modulo \(N^2\) and the others modulo \(N^2\) from this calculation. Their widths exceed \(N^2\). All steps use polynomial work in \(h\) and \(\log N\).

For \(p^v\parallel N\), Hensel lifting starts with the simple root \(a^2\bmod p\) and gives a root \(y_p\in\mathbb Z_p\) with \(y_p\equiv a^2-N\bmod p^{2v}\). Thus \((y_p-a^2)/(-N)\in1+p^v\mathbb Z_p\) is a square. The two roots of \(z^2=y_p\) reduce to \(\pm a\bmod p^v\). On this branch, adjoining \(\sqrt{y-a^2}\) gives \(\mathbb Q_p(\sqrt{-N})\), including the split quadratic algebra interpretation when \(-N\) is a local square. For odd \(v\) this branch ramifies. These statements describe individual completions. The global field and the entire set of primes over \(p\) have larger degree.

## Fields and signatures

Let \(y\) be a root of \(f\), \(F=\mathbb Q(y)\), \(z^2=y\), \(w^2=y-a^2\), and \(s=zw\). Set \(K_0=F(z)\), \(K_2=F(w)\), \(K_3=F(s)\), \(E=F(z,w)\). A product of distinct integral linear factors minus one is irreducible over \(\mathbb Q\). In a hypothetical nontrivial monic integral factorization \(g_1g_2\), their product at every site equals \(-1\), so \(g_1+g_2\) vanishes there. It is nonzero with degree less than the number of sites. This proves irreducibility both for \(f\) and for \(f(Z^2)\), whose sites are the distinct signed integers in \(\pm\mathcal B\).

There is a real root within one of each \(b^2\). On the appropriate side of each site, the product grows from zero to a value greater than one at distance one, since every gap exceeds four. The intervals are disjoint. All roots are positive, with three below \(a^2\) and \(m\) above. Thus \(K_0\) is totally real, \(K_2\) has nonreal places over the three interior sites, and \(K_0,K_2\) are distinct quadratic fields over \(F\). The full biquadratic field \(E\) has \(4m\) real embeddings and six complex pairs. The relative unit ranks of \(K_0,K_2,K_3\) over \(F\) are \(h,m,m\), respectively.

## Integral units

All \(y-b^2\) are units since they are integral and their product is one. Their subgroup has rank \(h-1\). In each row of real logarithms, the off-diagonal entries are strictly positive and the diagonal is their negative sum. Removing one corresponding row and column leaves a strictly diagonally dominant matrix.

In \(K_0\) take \((z-b)/(z+b)\) for all \(b\in\mathcal B\). In \(K_2\) take \((w-c_i)/(w+c_i)\) at the exterior sites. Each is a relative unit, since the two affine factors are integral with product \(y-b^2\) or \(y-b_i^2\), respectively. Use the positive square root at each matching real node. At an exterior node the adjacent exterior abscissas are separated by a fixed ratio greater than two, and the interior abscissas stay a fixed distance apart after division by \(a\). In particular, for distinct abscissas in either matrix, the ratio of the larger to the smaller exceeds \(6/5\), also after replacing the row abscissa by its matching square root. Hence every off-diagonal logarithm has absolute value less than \(\log 12\). At a matching site, \(|(z-b)/(z+b)|<1/(z+b)^2\) and likewise for \(w,c_i\). Since all abscissas exceed \(a/8\), the diagonal magnitude exceeds \(2\log(a/8)>h\log12\). These two matrices give the claimed relative ranks in the first two fields.

For the third field put
\[
 \eta=\frac{2y-a^2+2s}{a^2},\qquad t_i=B^{2i},\qquad
 V_i=\frac{\eta-t_i}{t_i\eta-1},\qquad W_i=\frac{V_i^k}{\eta^i}.
\]
Conjugation over \(F\) inverts each of \(\eta,V_i,W_i\), as \(\eta+\eta^{-1}=y/B^{2k}-2\) and \(\eta\bar\eta=1\). Also \(t_i+t_i^{-1}=b_i^2/B^{2k}-2\). Outside primes dividing \(B\), both \(\eta,t_i\) are units and
\[
 (t_i\eta-1)(t_i/\eta-1)=-t_i(y-b_i^2)/B^{2k}
\]
is a unit. The same expression is the norm of \(\eta-t_i\). This proves integrality of \(W_i\) and its inverse at all those primes, including 2 when \(B\) is odd.

At any finite place above \(B\), write \(e=v(B)>0\). The element \(y\) is a unit: it is integral, and if it vanished in the residue field then at least one exterior \(y-b_i^2\) would vanish too. Since \(v(\eta+\eta^{-1})=-2ke\), the two possible valuations of \(\eta\) are \(\pm2ke\). On the negative branch \(v(\eta-t_i)=-2ke\) and \(v(t_i\eta-1)=-2(k-i)e\), hence \(v(V_i)=-2ie\). On the other branch both signs reverse. It follows that every \(W_i\) is an integral unit at every place.

For each exterior real root \(y_j\), take the positive branch \(s=\sqrt{y_j(y_j-a^2)}\). On this branch \(\eta(b_j^2)=t_j\) and \(\eta'/\eta=1/s\). On the interval \(|y-b_j^2|\le1\), \(y>4a^2\) and \(|\eta'|<2/B^{2k}\). Consequently \(|\eta_j-t_j|<2/B^{2k}\), where \(\eta_j=\eta(y_j)\), and \(|V_j(\eta_j)|< B^{-2k}\). For \(i\ne j\), comparing \(t_i,t_j\) by their ratio of at least \(B^2\) gives
\[
 \tfrac12 B^{-2\min(i,j)}< |V_i(\eta_j)|<2 B^{-2\min(i,j)} .
\]
Thus the diagonal of the matrix \(\log_B|W_i(\eta_j)|\) has magnitude at least \(2k^2\), while every off-diagonal magnitude is at most \((k+m)(2m+1)\). This proves independence by strict diagonal dominance. The complex rows over the three interior sites contribute no relative rank.

The base units and the three relative frames together have rank \((h-1)+h+2m=4m+5\), the unit rank of \(E\). In the rational vector space of units modulo torsion the three norm-one groups lie in the three distinct nontrivial character spaces for \(\operatorname{Gal}(E/F)\); the base units lie in the trivial space. This gives independence across the four groups.

## Size and scope

Every displayed unit has polynomial bit height in \(h,\log N\). The input to the field arithmetic consists of \(f\), the two quadratic equations and rational expressions of polynomial degree and coefficient length. Their denominators are nonzero and their inverses have polynomial bit size by the multiplication determinant bound. For \(W_i\) the only final exponents are at most \(k=100h^2\). These facts also give polynomial upper bounds \(H_0\) for the absolute logarithms of all conjugates. The established variable-degree unit-saturation procedures can use this frame at a cost exponential in \(O(h\log(hH_0))\) for two-saturation. The construction of the frame itself is deterministic polynomial work in the written input and \(h\), under the stated size guard and factor exit.

The global field \(E\) has real places. It provides neither an extension containing the imaginary quadratic field \(\mathbb Q(\sqrt{-N})\) nor a global unramifiedness certificate over that field. The local prescription and the independent unit supply are compatible on this same polynomial. A factor-producing image of these units or an all-input factoring algorithm would require a further argument.

## A deterministic choice without a reference-size guard

One can charge polynomial work in \(m,\log N\) for every odd \(N\), even if \(m\) is prescribed outside its asymptotic range. This refinement uses the quadratic reviewer's suggestion to vary \(B\bmod N\). Write \(X\) for the reference indeterminate and form the integer polynomials
\[
 H=8(2X^k)^3\prod_i(X^{k+i}-X^{k-i}),\quad D_i=X^{2i}-1,\quad J=\prod_i D_i^2 ,
\]
\[
 P=(7H^2+1)J-16(H^2-1)\sum_i X^{2i}\prod_{j\ne i}D_j^2,\qquad
 G=XH(H^2-1)JP .
\]
Here \(P/[4(H^2-1)J]\) is the normalized derivative \(S\) with \(x=1/H\). The second term in \(P\) has lower degree than the first, so \(P\) has leading coefficient \(7\cdot64^2\). All leading coefficients in \(G\) have prime factors in \(\{2,7\}\). Its degree \(D\) is \(O(hk+h^2)\), and its coefficients have polynomial bit lengths.

Check for prime divisors of \(N\) up to \(D+7\) by trial division, recognizing \(N\) itself if prime. For the remaining input scan the \(D+1\) candidates \(v=0,\ldots,D\). For each, compute \(\gcd(G(v),N)\) by modular evaluation. A proper gcd is a factor and a unit gcd supplies all inverses in the previous construction, including the derivative. If every gcd were \(N\), then for any \(p\mid N\) the degree-\(D\) nonzero reduction of \(G\) would vanish on \(D+1\) distinct residues. Hence this scan always terminates. Choose an integer \(B\equiv v\bmod N\) with \(N+5\le B\le2N+5\), replace the reference \(x\) by \(H(v)^{-1}\bmod N\), and choose the sites exactly as before. The unit and archimedean proofs apply also to even \(B\).

## The two marked quotients and an explicit square root

Let \(O=\mathbb Z[z,w]\). On \(O\) the two maps given by \(y\mapsto a^2,\ w\mapsto0,\ z\mapsto\epsilon a\) for \(\epsilon=\pm1\) land in \(\mathbb Z/N\). Indeed \(O\) is presented by the monic equations \(f(z^2)=0,\ w^2=z^2-a^2\), by the degrees already established. For every integral overorder \(A\) written with its additive basis, the finite ring \(A/(N,w,z-\epsilon a)A\) has additive order exactly \(N\). Here is the verification prime by prime.

At \(p^v\parallel N\), the simple root of the base equation splits a \(\mathbb Z_p\) component off \(\mathbb Z_p[y]\) by Hensel lifting and the Chinese remainder theorem. On the complementary component \(y-a^2\) and hence \(w\) are units. On the selected component, \(z^2=y_p\) splits integrally into distinct roots \(z_\pm\equiv\pm a\bmod p^v\). These idempotents lie already in \(O\otimes\mathbb Z_p\) and also in \(A\otimes\mathbb Z_p\). The unwanted sign is killed by \(z-\epsilon a\). On the desired sign component \(w^2=y_p-a^2\) generates \(p^v\mathbb Z_p\), and \(z-\epsilon a=w^2/(z+\epsilon a)\). Thus the ideal in that component is generated by \(w\). On its rank-two lattice, multiplication by \(w\) has determinant \(-(y_p-a^2)\), also when the local quadratic algebra is split. Its cokernel has order \(p^v\) for every overorder. Multiplying these orders proves the claim. In particular on squarefree \(N\) the quotient is cyclic and its identity gives the unique unital identification with \(\mathbb Z/N\). For general \(N\) a noncyclic quotient gives a proper divisor by Smith normal form, and a cyclic quotient gives the same identification.

These marks give a way to inspect new units in \(E\). Set
\[
 u=(z+w)/a,\quad d_i=B^i,\quad
 L_i^+=(u-d_i)/(d_i u-1),\quad L_i^-=(u+d_i)/(d_i u+1),\quad
 R_i=(w-c_i)/(w+c_i).
\]
Then \(u^2=\eta\), \(u^{-1}=(z-w)/a\), \(L_i^+L_i^-=V_i\) and \(L_i^+/L_i^-=R_i\). The last identity follows by dividing numerator and denominator by \(d_i u\) and using \(u-u^{-1}=w/B^k\), \(d_i-d_i^{-1}=c_i/B^k\). Over \(K_0\) the involution sends \(u\) to \(u^{-1}\) and both \(L_i^\pm\) to their inverses.

The element \(X_i=(L_i^+)^k/u^i\) is an integral relative unit. Away from primes of \(B\), the integral unit \(u\) has trace \(z/B^k\) over \(K_0\), and the product of \(d_i u-1\) with its conjugate is \(-d_i(z-b_i)/B^k\), a unit there. The analogous identity holds for \(u-d_i\). At places over \(B\) where \(v(u)=-kv(B)\), the valuation of \(L_i^+\) is \(-i v(B)\). At the conjugate branch the valuations have opposite signs. Thus the powers defining \(X_i\) cancel the finite valuations everywhere. Since \(k\) is even,
\[
              \gamma_i=X_i R_i^{-k/2},\qquad \gamma_i^2=W_i .
\]
In the marked quotients these formulas use only invertible denominators: \(B\), \(a\), \(c_i\) and \(B^i\pm1\) are units modulo \(N\). At \(z=a,w=0\), the value is \((-1)^{k/2}\); at \(z=-a,w=0\) it is \((-1)^{i+k/2}\). In particular an odd-indexed \(i\) gives different signs at the two specified branches. The involution \((z,w)\mapsto(-z,-w)\) fixes \(K_3\), interchanges these marks and sends \(\gamma_i\) to \((-1)^i\gamma_i\). Thus for odd \(i\) this square root of a third-field unit genuinely lies outside that third field. Each displayed sign holds uniformly at all primes of \(N\). The two distinct branches are publicly labeled by \(\epsilon\).

For squarefree \(N\) the full image of relative units of the maximal order for \(E/K_0\) at both marks can also be acquired. Their rank is \(2m\), and the sets of \(m\) units from \(K_2/F\) and \(K_3/F\) give an independent frame. The full absolute frame bounds the absolute-unit index by its weighted logarithmic determinant divided by the regulator of \(E\). This is at most \(\exp(O(h\log(hH_0)))\) by the regulator floor. In the absolute subgroup generated by the displayed frame and torsion, the relative subgroup is precisely the two indicated norm-one frames with torsion: the remaining generators lie in \(K_0\), and their relative norm is their square. Consequently the same index bound holds for the relative frame. Torsion is just \(\{\pm1\}\) since \(E\) has real places. Two-saturate this frame by testing parity products with both torsion signs for field square roots whose relative norm is one. The terminal relative index is odd. The bounded original-coordinate basis refresh and root enumeration have the same \(\exp(O(h\log(hH_0)))\operatorname{poly}(\log N,h)\) bit cost as in the [unit-frame saturation proof](/tmp/rumor-growing-degree-capitulation-cuts-from-unit-frames-discussion.md). To evaluate the resulting dense integral units, adjoin them to \(O\) by exact additive lattice arithmetic and compute the two marked quotients. One may adjoin a single integral element by adjoining its powers up to degree \([E:\mathbb Q]-1\); all intermediate overorders lie in the trace dual of the original order, bounding basis denominators and HNF heights. Both marks are invariant under \(w\mapsto-w\) on the resulting stable order. Each relative image has exponent two, so odd relative index suffices. A mixed sign at different primes in either one marked quotient would give a proper gcd. The explicit \(\gamma_i\) distinguishes the two branches without establishing such a mixed sign.
