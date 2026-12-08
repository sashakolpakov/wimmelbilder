# Binary cyclotomic lifts of the square determinant

An unpaired lift has an exact binary norm recursion. At precision \(2^k\), primitive dyadic layers of conductor \(2^r\) with \(r\ge k\) disappear from the scalar determinant. The surviving layers retain cyclic degree \(N\) and may have exponentially many distinct pair weights in \(r\). The high-conductor norm has an explicit root-lift limit, still of degree \((N-1)^2\) in its direct representation. [Damped and finite lifts](cyclic-norms-of-damped-theta-products.md) · [Periodic cyclic sections](cheap-jets-and-parity-sections-of-cyclic-quotients.md)

## Scalar conductor truncation

Let \(N>1\) be odd, \(H=(N-1)/2\), and put
\[
F_N(Z)=\sum_{y=0}^{N-1}Z^{y^2},\qquad B_N(T)=\det M_{F_N(TX)}\in\mathbb Z[T],\qquad X^N=1.
\]
Thus \(B_N(1)=D_0(N)\). The terms with indices \(y\) and \(N-y\) have the same cyclic exponent and opposite signs in \(F_N(-X)\), so \(F_N(-X)=1\) in the cyclic ring and \(B_N(-1)=1\). This uses the unpaired polynomial representative. For \(r\ge2\) let
\[
V_r=\prod_{\omega:\,\operatorname{ord}(\omega)=2^r}B_N(\omega)
    =\operatorname{Res}_T(\Phi_{2^r},B_N),\qquad \Phi_{2^r}(T)=T^{2^{r-1}}+1.
\]
The roots at order dividing \(2^R N\) are the products of the \(2^R\)-th roots with the \(N\)-th roots, uniquely. Therefore
\[
\operatorname{Norm}_{2^R N}(F_N)=D_0(N)\prod_{r=2}^{R}V_r.\tag{1}
\]

In fact \(V_r\equiv1\pmod{2^r}\) for every \(r\ge2\). Reduction modulo two turns \(\Phi_{2^r}\) into \((T+1)^{2^{r-1}}\). The resultant reduces to \(B_N(1)^{2^{r-1}}\equiv1\pmod2\), using the paired cyclic square sum modulo two. In particular \(V_r\) is nonzero, and it is positive by complex conjugation of the factors. At any odd rational prime \(p\), the distinct roots of \(\Phi_{2^r}\bmod p\) have Frobenius orbits of length \(f=\operatorname{ord}_{2^r}(p)\). The simple factors therefore have degree \(f\) and lift by Hensel's lemma. In the resulting rank-\(f\) component algebras over \(\mathbb Z_p\), the reduction is a field. The image of \(B_N\) is \(p^a\) times a unit for some finite \(a\ge0\), by dividing out the minimum coefficient valuation in the monic polynomial basis. Its norm has valuation \(fa\). Thus \(v_p(V_r)\) is a multiple of \(f\), and \(p^{v_p(V_r)}\equiv1\pmod{2^r}\). All rational prime powers in the positive odd integer \(V_r\) have this property.

For \(R\ge k-1\), (1) consequently gives
\[
\operatorname{Norm}_{2^R N}(F_N)\equiv D_0(N)\prod_{2\le r<k}V_r\pmod{2^k}.\tag{2}
\]
The intermediate cyclic element need not satisfy the scalar congruence. For example, the primitive fourth-root norm before taking the \(N\)-th root product is \(1+2B+2B^2\), where \(B=(P_1-1)/2\). The two factors are \(1+(1+i)B\) and \(1+(1-i)B\) by the even and odd pairing. At \(N=3\), \(B=X\), so the intermediate element is \(1+2X+2X^2\). It differs from one modulo four, and its scalar determinant is five.

## Distinct pair weights and the binary transfer

At a primitive \(2^r\)-th root \(\omega\), pair the positive even index \(2z\) with the odd index \(N-2z\). In the cyclic ring this gives
\[
F_N(\omega X)=1+\sum_{z=1}^{H}w_r(z)X^{4z^2},\qquad
w_r(z)=\omega^{4z^2}+\omega^{(N-2z)^2}.\tag{3}
\]
For \(r\ge3\), the weights are periodic in \(z\) modulo \(2^{r-2}\). Different classes modulo \(2^{r-2}\) give different weights in \((\mathbb Z/2^k)[T]/(T^{2^{r-1}}+1)\) for \(k\ge2\). The even and odd exponent terms have different coordinate parities in the polynomial basis. Since the signs remain distinct modulo four, equality of weights forces equality of both exponents modulo \(2^r\). For odd \(u,v\), \(u^2\equiv v^2\pmod{2^r}\) implies \(u\equiv v\) or \(u\equiv-v\pmod{2^{r-1}}\): one of \(u-v,u+v\) has valuation one. Consequently the odd-square equality in (3) implies \(z'\equiv z\) or \(z'\equiv N-z\pmod{2^{r-2}}\). The second possibility has opposite parity and is excluded by equality of \(4z^2\) modulo eight.

Modulo two the signs coincide, so the two exponents must instead agree modulo \(2^{r-1}\). For \(r\ge4\), the same proof gives equality of weights exactly when \(z'\equiv z\pmod{2^{r-3}}\). The number of distinct weights on \(1\le z\le H\) is therefore \(\min(H,2^{r-2})\) at \(k\ge2,r\ge3\), and \(\min(H,2^{r-3})\) at \(k=1,r\ge4\). This counts exact labels for an implementation that stores those weights individually. It does not bound an aggregate representation.

For even \(m\), write the current state in the relative ring modulo \(T^m+1\) as \(E(T^2)+T O(T^2)\), with coefficients in the odd cyclic ring. The rank-two norm to the next state is
\[
E(Y)^2-YO(Y)^2\pmod{Y^{m/2}+1},\qquad Y=T^2.\tag{4}
\]
Multiplication by the two signs of \(T\), or the determinant on the basis \(1,T\), proves the formula. Starting at \(m=2^{r-1}\) yields the relative norm in the cyclic ring of degree \(N\). The initial dense table has \(N2^{r-1}\) coefficient positions and can be filled from the \(N\) indices of \(F_N(TX)\) by exponent reduction. At each level, pad the two arrays for ordinary bivariate multiplication, multiply by Kronecker packing, then fold the signs and cyclic exponents. The table sizes form a geometric series, giving \(\widetilde O(N2^r\operatorname{poly}(k+\log N+r))\) bit work in this implementation.

The terminal relative element is one modulo two. In characteristic two, the initial primitive extension has the basis of powers of the nilpotent \(T+1\). Multiplication has diagonal entries \(F_N(X)\equiv1\) in that basis, so its norm reduces to one. The [cyclic log and sign calculation](frobenius-digit-states-for-the-gauss-determinant.md#norm-recurrence-and-the-first-two-residues) therefore evaluates its scalar norm with a further \(O(k)\) cyclic products at polynomial dyadic precision. Over the surviving range \(2\le r<k\), the sum of the dense transfer sizes is \(O(N2^k)\) before those terminal cyclic operations.

## Digit sections of the square input

For direct low-digit branching, write \(J_L(A,B)=\sum_{0\le y<L}X^{Ay^2+By}\). The step is
\[
J_L(A,B)=J_{\lceil L/2\rceil}(4A,2B)+X^{A+B}J_{\lfloor L/2\rfloor}(4A,4A+2B).
\]
After \(r\) bits on \(J_L(1,0)\), prefix \(c<2^r\) fixes \(y=c+2^rz\). Its normalized state has \(A=4^r\), \(B=2^{r+1}c\), and length \(1+\lfloor(L-1-c)/2^r\rfloor\) for \(c<L\). For the paired complete input \(P_1=2J_{H+1}(1,0)-1\), take \(N=3\cdot 2^r-1\). Then \(2^{r-1}\) prefixes have length two. Their normalized polynomials \(1+X^{4^r+2^{r+1}c}\) are distinct modulo two in the cyclic ring, since multiplication by \(2^{r+1}\) is a unit modulo \(N\). These differences survive in the corresponding twice-weighted states modulo four. This witnesses a linear number of labels for direct memoization by normalized polynomial equality. It leaves open symbolic summation over prefixes.

## The high-conductor limit

For a monic polynomial \(F\in\mathbb Z_2[Z]\) of even degree and constant term one, define \(\mathcal C(F)(Z)=F(\sqrt Z)F(-\sqrt Z)\). This is a polynomial, given by the same even-odd formula as (4) without cyclic reduction. If \(F,G\in\mathbb Z_2[Z]\) and \(F\equiv G\pmod{2^j}\), \(j\ge1\), then \(\mathcal C(F)\equiv\mathcal C(G)\pmod{2^{j+1}}\). In the difference after writing \(F=G+2^j A\), the cross term divided by \(2^j\) is \(A(X)G(-X)+G(X)A(-X)\), which is zero modulo two. Also \(\mathcal C(F)\equiv F\pmod2\) after renaming the squared variable. Thus the iterates converge coefficientwise with one guaranteed bit per step, and each iterate has the same degree as \(F\).

Every 2-adic root \(\alpha\) of \(F_N\) is a unit, because \(F_N\) is monic with constant term one. Write \(\alpha=\widehat\beta u\), where \(\beta\) is its residue, \(\widehat\beta\) its Teichmüller root of unity, and \(u\) is one modulo the maximal ideal. Repeated squaring takes \(u\) to one: if \(a=v_2(u-1)>0\), then \(v_2(u^2-1)\ge\min(2a,1+a)\). Repetition of this bound tends to infinity, including in a ramified splitting field. The multiset of residues is the root multiset of \(F_N\bmod2\), including multiplicities, and is permuted by Frobenius. As the iterates have roots \(\alpha^{2^R}\), their limit is the monic polynomial with the lifted root multiset \(\widehat\beta\). In particular
\[
\lim_{R\to\infty}\operatorname{Norm}_{2^R N}(F_N)
    =\prod_{\beta:\,(F_N\bmod2)(\beta)=0}(\widehat\beta^N-1),
\tag{5}
\]
where the product uses multiplicities. The cyclic norm of the iterate is exactly the left sequence by the root power identity and the even degree.

For \(N=3\), the polynomial \(1+Z+Z^4\bmod2\) has no linear factor and has remainder one modulo \(Z^2+Z+1\), hence is irreducible. Its roots have order fifteen: degree four rules out orders one and three, and the degree-four cyclotomic polynomial for order five is different. Their lifted cubes give all four primitive fifth roots, so (5) is five. The original odd cyclic determinant is nine. Thus the limiting norm need not be one or equal to \(D_0\). The explicit polynomial iteration or the lifted-root list with multiplicities still represents degree \((N-1)^2\); a dense implementation at precision \(2^k\) uses \(O(k)\) polynomial products of that degree. Neither this limit nor the conductor truncation pays for the original determinant at quarter cost.
