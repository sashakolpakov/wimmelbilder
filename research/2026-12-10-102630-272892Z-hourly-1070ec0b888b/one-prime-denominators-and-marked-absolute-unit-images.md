# One-prime denominators and marked absolute-unit images

In the marked equation order below, a supplied unramified prime \(P\) and a denominator budget \(S\) suffice to compute the exact set of residues of all \(\gamma\in P^{-S}O\) of absolute field norm \(\pm1\). At budget one, **every eligible odd input with at least two distinct prime factors has a factor-producing auxiliary prime of polynomial bit length**. The existence proof can prescribe which primary factors of the input receive each sign. It counts prime ideals in specific classes. The bounded computation tests a written rational prime without knowing those classes. A quadratic comparison at the end gives the same existence principle in a simpler field.

## Field and marked reduction

Take the [field and absolute units of the ramified nonmonic pencil](all-absolute-unit-residues-at-a-ramified-nonmonic-parameter.md). Thus \(h\ge7\) is odd, \(d=2h\), \(N>(16h)^{1600h}\) is odd, and the admissible positive \(k\equiv3\bmod4\) is supplied or acquired by the cited construction. With \(b_i=2i-1\) for \(1\le i<h\), the field \(K=\mathbb Q(z)\) satisfies
\[
 1+N(z^2+k)\prod_{i<h}(z^2-b_i^2)=0,\qquad U=(z+1)/(z-1),\qquad O=\mathbb Z[U].
\]
Write \(\mu\) for the monic degree-\(d\) polynomial of \(U\), \(\Delta=|\operatorname{disc}\mu|\), and \(T=U-1\). The involution \(\iota\) sends \(U\) to \(U^{-1}\). The mark \(\psi:O\to\mathbb Z/N\) sends \(U\) to 1. For \(p^e\parallel N\), with \(O_p=O\otimes\mathbb Z_p\), one has
\[
 O_p/T O_p=\mathbb Z/p^e,\qquad T^d O_p=p^e O_p,\qquad T^\iota=-T/U .
 \tag{1}
\]
Indeed \(\mu(1+T)=T^d+NB(T)\) with \(B(0)=2^d\) a local unit. On the filtration by \(T^j\) of \(O_p/p^eO_p\), multiplication by an element acts by its mark on each of the \(d\) free rank-one quotients. Consequently \(\mathrm N(x)\equiv\psi(x)^d\bmod N\), where \(\mathrm N=\mathrm N_{K/\mathbb Q}\). This identity extends to denominators coprime to \(N\).

The equation order has \(\psi(O^\times)=\{1,-1\}\), hence every such unit has norm \(+1\). Its written log basis consists of \((z-a)/(z-1)\) for the signed sites \(a=\pm b_i\) other than 1, and \((z^2+k)/(z-1)^2\). Each has mark and norm one, and their archimedean logs span the product-formula hyperplane. Denote the group they generate by \(H_0\). Their logarithms in modulus at every conjugate have absolute value polynomial in \(d,\log(2N),\log(2k)\). These assertions, including the original-unit interpolation used below, hold under the displayed field guard. [Log rank, determinant filtration and original-unit interpolation](all-absolute-unit-residues-at-a-ramified-nonmonic-parameter.md#the-original-absolute-residues)

## Computing the bounded image

Verify that \(P\) is prime and coprime to \(N\Delta\). A proper gcd with \(N\) returns a factor. Primes dividing only \(\Delta\) are outside this construction. Let \(S\ge0\) be an integer and set \(A=P^{dS}\). The target consists of all \(\gamma=P^{-S}\alpha\), \(\alpha\in O\), with \(|\mathrm N(\alpha)|=A\). This includes every smaller denominator depth. Each such element is a unit in \(O[1/P]\) by the determinant formula for its inverse.

Factor \(\mu\bmod P\). If the distinct factors have degrees \(f_i\), the ideals \(\mathfrak p_i=(P,\bar F_i(U))\) above \(P\) are pairwise comaximal and invertible, and \(PO=\prod_i\mathfrak p_i\). Here each \(\bar F_i\) can be any integral lift. The local order is a product of unramified integer rings. Enumerate every nonnegative tuple with \(\sum_i f_i j_i=dS\) and form
\[
 I_{\boldsymbol j}=\prod_i\mathfrak p_i^{j_i},\qquad [O:I_{\boldsymbol j}]=A .
\]
Ideal products and their Hermite bases suffice. Every target numerator generates one of these ideals: it is a local unit away from \(P\), and its valuations at \(P\) give the tuple. Conversely, a member of \(I_{\boldsymbol j}\) with absolute norm \(A\) generates it by equality of indices.

For any such \(\gamma\), subtract the integral parts of its archimedean log coordinates in the written basis by multiplying by an element of \(H_0\). The resulting \(\gamma'\) has the same mark, norm and ideal. For every embedding, \(|\log|\sigma\gamma'||\) is at most the sum of absolute log bounds for the written generators. The normalized numerator \(P^S\gamma'\) therefore has a public power-basis height cap of polynomial **bit length** in \(d,S\log(2P),\log(2N),\log(2k)\). For example multiply the conjugate upper bound by \(d!(2+\|\mu\|_\infty)^{d^2}\), using the inverse Vandermonde and its determinant of modulus \(\sqrt\Delta\ge1\). Only the cap is needed for the computation.

Enumerate within this cap in each supplied ideal by [ideal-index norm listing](ideal-index-bounds-for-large-norms-on-clean-planes.md#the-packing-estimate). Its work multiplier is \(1+A/[O:I_{\boldsymbol j}]=2\). Dyadic embedding boxes enforce the norm-product bound, and distinct points in an ideal have differences of nonzero absolute norm at least its index. There are at most \((1+dS)^d\) tuples. Retain only the desired signed norms and output \(P^{-S}\psi(\alpha)\bmod N\) with an actual representative. Equivalently one generator per nonempty profile supplies the whole profile modulo \(O^\times\), and adjoining both signs gives its exact set of marks. Empty profiles cost the same bounded search. After field setup the expected bit work, including finite-field factorization, is
\[
 \bigl(2+d+S+\log(2P)+\log(2N)+\log(2k)\bigr)^{O(d)} . \tag{2}
\]
In particular the bound charges the numerical denominator depth. For native \(h\asymp(\log N/\log\log N)^{1/4}\), polynomial \(S\), \(\log P\), and \(\log(2k)\) in \(\log N\) give \(L_N[1/4,O(1)]\) work for each supplied prime. Every returned mark \(x\) satisfies \(x^d\equiv\mathrm N(\gamma)\pmod N\). Powers through \(2d\) can be checked for proper gcds. In particular differing local orders at two distinct prime divisors produce a factor.

## When a single prime gives only global signs

Put \(K_h=4h(4h)^{2h-3}+2\). The interpolation estimate for \(H_0\)-reduced units uses only their absolute log coordinates in \([0,1)\). It therefore applies to the normalized fractional \(\gamma'\) above. The integral polynomial of degree \(<d\) representing \(P^S\gamma'\), evaluated at 1, gives an integer \(r\) with \(|r|\le P^S K_h\). As \(r^d\equiv P^{dS}\mathrm N(\gamma)\bmod N\), the inequality
\[
                      P^{dS}(K_h^d+1)<N
\]
forces equality over the integers and leaves just norm \(+1\) and marks \(\pm1\). An inert \(P\) leaves only the trivial valuation profile of \(\gamma\) at every depth, so its marks are always \(\pm1\).

If exactly two primes lie over \(P\), let \(g=\gcd(f_1,f_2)\) and \(J=\mathfrak p_1^{f_2/g}\mathfrak p_2^{-f_1/g}\). The fractional principal ideals of the target have the form \(J^t\) where
\[
       -Sg/f_2\le t\le Sg/f_1,\qquad a\mid t,\qquad
       a=\operatorname{ord}_{\operatorname{Pic}(O)}[J].
\]
Thus each attainable \(t\) gives both signs of the corresponding power of a generator of \(J^a\), with the prescribed norm sign if requested. This determines the bounded list without computing the unbounded Picard order.

In the case \(\iota\) swaps the primes, \(f_1=f_2=h\). For every depth, \(\gamma\gamma^\iota\in O^\times\), so \(x^2\equiv\pm1\bmod N\). Its sign equals \(\mathrm N(\gamma)\) because \(x^{2h}\equiv\mathrm N(\gamma)\) and \(h\) is odd. The preceding small-depth obstruction now holds with exponent two throughout the inequality. A norm-positive nonglobal square root of one immediately factors \(N\). A square root of minus one need not do so.

More precisely let \(b=\operatorname{ord}[\mathfrak p_1]\). Then \(a=b/\gcd(b,2)\). For odd \(b\), take \((\theta)=\mathfrak p_1^b\). The primitive generator of \(J^a\) can be chosen as \(\theta/\theta^\iota\), of mark one since \(\theta\) is a unit at the primes of \(N\). All depths then give only global signs. For even \(b=2a\), the primitive generator is \(\theta/P^a\); its mark and global signs give all possible marks by taking powers. Its first nonzero valuation class occurs exactly at depth \(a\). This dichotomy prices any written cutoff by (2); unrestricted computation of a large \(b\) requires another input or algorithm.

## A factor-producing prime for every input with two distinct prime divisors

Factor \(N=\prod_{p\mid N}p^{e_p}\) for the *existence proof*. For each such prime let \(\mathfrak r_p=(p^{e_p},T)O\). At \(p\) this ideal equals \(T O_p\) by (1), and at every other prime it is the unit ideal. Consequently it is invertible, fixed by \(\iota\), and has index \(p^{e_p}\). In fact \(\mathfrak r_p^d=p^{e_p}O\). The local descriptions hold also when \(O_p\) is nonmaximal. For each nonempty proper subset \(D\) of the primes of \(N\), put \(I_D=\prod_{p\in D}\mathfrak r_p^h\). Its class belongs to \(\operatorname{Pic}(O)[2]\) because \(2h=d\).

Consider a degree-one prime ideal \(\mathfrak p\) above a rational prime \(P\nmid N\Delta\) in the inverse class of \(I_D\) in \(\operatorname{Pic}(O)\). Write \((\beta)=I_D\mathfrak p\). This is an integral ideal, so \(\beta\in O\). The fractional element
\[
          \gamma=\beta/\beta^\iota,\qquad
          (\gamma)=\mathfrak p/(\mathfrak p^\iota)
\]
has relative and absolute norm one, and \(P\gamma\in O\) because \(PO\subseteq\mathfrak p^\iota\). At \(p\in D\), write \(\beta=T^h u_p\) for a unit of \(O_p\). Its quotient by its conjugate reduces to \(-1\bmod p^{e_p}\), using odd \(h\), \(T/T^\iota=-U\), and the trivial action on \(O_p/T O_p\). At the remaining primes of \(N\), \(\beta\) is a local unit and the quotient reduces to \(+1\bmod p^{e_p}\). Thus (2) at \(S=1\) returns the prescribed sign pattern, whose gcd separates the two complementary primary products. This also forces \(\mathfrak p\ne\mathfrak p^\iota\) by the integral-unit sign theorem.

There are at least \(J_N=2^{\omega(N)-1}-1\) distinct inverse classes obtained this way. In fact if \([I_D]=[I_E]\), a generator \(\lambda\) of \(I_D/I_E\) has local \(T\)-exponent \(h(1_D(p)-1_E(p))\) times a unit. Then \(\lambda/\lambda^\iota\) is an equation-order unit and its local signs are \((-1)^{1_D(p)-1_E(p)}\). Its mark must be globally constant. Thus \(D=E\) or \(D=E^c\), and the classes of the \(\mathfrak r_p^h\) span a subgroup of \(\operatorname{Pic}(O)[2]\) of rank at least \(\omega(N)-1\). A prime in any of the indicated nontrivial classes works at denominator depth one.

## Size and frequency of the auxiliary primes

Take the narrow ray group for the finite modulus \(\mathfrak q=(N\Delta)O_K\). It maps onto \(\operatorname{Pic}(O)\). Indeed \(\Delta O_K\) lies in the conductor by the trace-dual denominator bound. Every invertible \(O\)-ideal has a representative prime to \(N\Delta\): it is locally principal over each of the finitely many semilocal orders \(O_p\) there, and weak approximation removes these local generators by a common field element. Extension and contraction agree away from the modulus. Locally at its primes every ray-principal generator is a unit of \(O_p\), since it is 1 modulo \(\mathfrak q\); hence its contraction class is principal. This proves the surjection, with equal numbers of ray classes above each Picard class.

In the notation of Thorner and Zaman let \(D_K\) be the absolute field discriminant, \(\mathcal Q\) the largest norm of a ray-character conductor, and \(\mathfrak m\) the product of the primes of \(\mathfrak q\) outside the group conductor. Write \(B_0=D_K\mathcal Q d^d\). For \(B_0\) sufficiently large and
\[
    x\ge D_K^{694}\mathcal Q^{521}
       +D_K^{232}\mathcal Q^{367}d^{290d}
       +B_0^{1/1000}\mathrm N\mathfrak m ,
\]
their theorem counts degree-one prime ideals coprime to \(\mathfrak q\) *in each individual ray class*. Sum over all classes lying above the \(J_N\) or more distinct target classes and divide by \(d\), the maximum number of prime ideals above a rational prime. The number of distinct factor-producing rational primes up to \(x\) is at least
\[
    \gg \frac{J_N}{d\,|\operatorname{Pic}(O)|}\,B_0^{-5}\frac{x}{\log x}.
\]
Here \(D_K\le\Delta\) and both \(\mathcal Q,\mathrm N\mathfrak m\le (N\Delta)^d\). The sufficiently-large guard holds uniformly once \(N\) is large: if \(B_0\) stayed bounded, there would be only finitely many fields and bounded-conductor ray characters, whereas this narrow ray field contains \(K(\zeta_{N\Delta})\) via the norm on ideals. The finitely many bounded-\(N\), bounded-\(B_0\) cases also have bounded \(N\Delta\) by the same argument. Hence some good \(P\) has \(\log P=O(d\log(2N\Delta)+d\log(2d))\), with an absolute implied constant. The resultant bound for \(\mu\) gives \(\log\Delta=\operatorname{poly}(d,\log(2N),\log(2k))\). [Thorner and Zaman, Theorem 3.1 and (3-1)](https://msp.org/ant/2017/11-5/ant-v11-n5-p04-s.pdf#page=16)

For each fixed field the ray-class prime ideal theorem gives the stronger asymptotic lower density \(J_N/(d|\operatorname{Pic}(O)|)\) among rational primes. Prime ideals of degree greater than one contribute \(O(d\sqrt{x})\) up to norm \(x\); omitting the finite excluded primes has no effect. The density and finite-range bounds depend on the field and its Picard group. The input to (2) is a written prime. Finding one in the classes attached to an unknown proper primary divisor is a separate search. [Chebotarev density theorem and the prime-ideal counting function](https://msp.org/ant/2017/11-5/ant-v11-n5-p04-s.pdf#page=2)

## Quadratic comparison

Earlier work relates the real quadratic equation \(x^2-Ny^2=z^2\) to a ramified ideal class on a specified Pell family and estimates prime denominators on that family. Here the imaginary quadratic form gives a comparison for every odd input with a proper primary split. [Prime and composite denominators in the mixed Pell class](semiprime-recovery-2026-12-01/composite-denominators-and-mixed-prime-classes.md)

For odd \(N=uv\) with \(u,v>1\) and \(\gcd(u,v)=1\), take \(O'=\mathbb Z[\sqrt{-N}]\). The invertible ideal \(I=(u,\sqrt{-N})\) has index \(u\) and \(I^2=uO'\). A degree-one good prime in its inverse Picard class gives a generator \(u a+b\sqrt{-N}\) of the product, with norm \(uP\); thus \(P=u a^2+v b^2\). Conversely, for every such good prime, set \(x=u a^2-v b^2\) and \(y=2ab\). Then
\[
             x^2+Ny^2=P^2,\qquad x+P=2u a^2,\qquad x-P=-2v b^2 .
\]
As \(P\nmid N\), \(a\) is a unit modulo \(v\) and \(b\) is a unit modulo \(u\). Hence \(\gcd(x+P,N)=u\) and \(\gcd(x-P,N)=v\). Given \(P\) one can list the bounded solutions by the same two-dimensional ideal profiles and norm-index computation; the working precision is polynomial in \(\log N+\log P\). The ray-class argument supplies a polynomial-bit prime here as well. The higher-degree construction additionally gives the entire bounded absolute mark set and the two-prime valuation criterion for its held field.
