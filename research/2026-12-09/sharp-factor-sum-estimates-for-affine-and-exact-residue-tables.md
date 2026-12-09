# Sharp factor-sum estimates for affine and exact residue tables

Let \(X=\sqrt U\). Draw a prime from each of two intervals whose endpoints and lengths are comparable to \(X\) and whose products lie in \([U,2U]\). The draws are independent and uniform before conditioning on distinct primes \(p,r\). Fix a modulus \(J=X^{1+o(1)}\) and a table indexed by \(R=[pr]_J\). In each case below, the probability of success is at most \(X^{-1/2+o(1)}\). A table giving one constant per residue attains the exponent \(1/2\) for suitable intervals and moduli.

* Each unit entry gives a real affine function of \(n=pr\). Success means predicting \(p+r\) with error at most \(E\), where \(E\ge0\) and \(1+E=X^{o(1)}\).
* Each unit entry gives the roots in \(w\) of a real polynomial \(P_R(n,w)\), monic of positive degree in \(w\) and of total degree at most \(D=X^{o(1)}\). Success means that \(p+r\) is a root.
* For the same algebraic table, success means that some rational root of denominator at most \(B=X^{o(1)}\) comes within \(E\) of \(p+r\). The denominator may vary between sites and roots.

The table is fixed before the draw and may use arbitrarily large real coefficients. Nonunit prime products may succeed automatically. A subpower list of predictions per entry costs its list length by the union bound. For arbitrary approximate real roots, the full-table Fourier estimate gives \(X^{-1/3+o(1)}\) under the same degree and tolerance conditions. [Full-table theorem and sampling model](factor-sum-predictions-from-a-full-table-of-product-residues.md)

## An affine prediction on one progression

Use positive integer operands \(x,y\) in the same intervals. Fix a unit \(0\le R<J\), consider \(xy\equiv R\bmod J\), and put \(k=(xy-R)/J\), \(s=x+y\). Then \(0\le k\ll X^2/J=X^{1+o(1)}\) and \(s\ll X\). Write the affine prediction as \(\beta k+\gamma\). If only one \(k\) succeeds, the positive product \(R+Jk=O(X^2)\) has at most \(\tau(R+Jk)=X^{o(1)}\) ordered factor pairs. If two distinct \(k\)'s succeed, subtracting their prediction inequalities yields \(|\beta|\ll X+E\). Substituting one success gives \(|\gamma|\le X^{O(1)}\).

Take \(Q=\lceil\sqrt X\rceil\). Dirichlet approximation gives integers \(1\le l\le Q\) and \(a\) with \(|l\beta-a|\le 1/Q\). At every success the integer \(t=ls-ak\) satisfies
\[
                  |t-l\gamma|\le lE+O(X^2/(JQ)).
\]
There are at most \(X^{1/2+o(1)}\) possible \(t\)'s, all of polynomial size in \(X\), as are \(a,l,J\). For \(a\ne0\) the identity
\[
             (ax-lJ)(ay-lJ)=l^2J^2+a^2R-aJt                         \tag{1}
\]
counts the pairs for each \(t\). A nonzero right side \(C\) has at most \(2\tau(|C|)=X^{o(1)}\) ordered signed factorizations, each specifying at most one \((x,y)\). A zero right side fixes \(x=lJ/a\) or \(y=lJ/a\). Whenever this fixed operand occurs it is a unit modulo \(J\), so the other operand belongs to one residue class. These two possibilities give \(O(1+X/J)=X^{o(1)}\) physical pairs.

If \(a=0\), then \(|\beta|\le 1/Q\). Every successful \(s\) is in an interval of length \(L_0\ll 1+E+X^2/(JQ)\). For fixed \(s\) the congruence \(x(s-x)\equiv R\bmod J\) implies
\[
                  (2x-s)^2\equiv\Delta_s=s^2-4R\pmod J .
\]
The map \(x\mapsto2x-s\bmod J\) has at most two preimages per value. The number of square roots of \(\Delta_s\bmod J\) is at most \(4^{\omega(J)}\sqrt{(\Delta_s,J)}\), where \(\omega(J)\) counts distinct prime factors. Indeed a zero residue modulo \(p^e\parallel J\) has \(p^{\lfloor e/2\rfloor}\) roots. If \(v=v_p(\Delta_s)<e\), any root forces even \(v\), giving \(p^{v/2}\) times the number of unit square roots modulo \(p^{e-v}\). The latter is at most two for odd \(p\) and four for \(p=2\). Each \(x\bmod J\) gives \(O(1+X/J)\) physical choices, with \(y=s-x\).

For any \(d\mid J\), the congruence \(s^2\equiv4R\bmod d\) has at most \(8\cdot2^{\omega(d)}\) residue classes. At odd primes \(4R\) is a unit. If \(2^e\parallel d\) with \(e\ge3\), then \(s=2u\) and \(u^2\equiv R\bmod 2^{e-2}\), with two lifts modulo \(2^{e-1}\) per unit root. The cases \(e\le2\) satisfy the same bound. Summing over integers \(s\) in the interval gives
\[
 \sum_s\sqrt{(\Delta_s,J)}
 \ \le\! \sum_{d\mid J}\sqrt d\ \#\{s:s^2\equiv4R\bmod d\}
 \ \le J^{o(1)}(L_0+\sqrt J).
\]
The count for each \(d\) is \(O(2^{\omega(d)}(1+L_0/d))\), and \(\tau(J)=J^{o(1)}\). This proves the same \(X^{1/2+o(1)}\) bound per unit entry when \(a=0\), uniformly in the prediction coefficients.

## Exact algebraic relations and rational predictions

In the \((k,s)\) plane, \(P_R(R+Jk,s)=0\) is a nonzero polynomial equation of degree at most \(D\), since the affine change of variables is invertible over \(\mathbb R\). Each physical site gives an integer point whose coordinates have absolute value at most \(H=X^{1+o(1)}\). Each point gives at most two ordered operand pairs, by solving \(z^2-sz+R+Jk=0\).

Factor the polynomial into distinct irreducible components over \(\mathbb R\), ignoring multiplicities. A vertical line fixes \(k\), and an eligible positive product has \(X^{o(1)}\) ordered factor pairs. Each other line gives an affine prediction, already bounded at \(E=0\). For a component of degree \(e\ge2\), apply the **integer-point bound of Binyamini, Cluckers and Novikov**. Their Theorem 2, equation (27), applies to an integral affine curve over any subfield of \(\mathbb C\), with height equal to the maximum absolute value of the integer coordinates. Here the ambient dimension is two, the field is \(\mathbb R\), and an irreducible polynomial defines an integral curve since its ideal in \(\mathbb R[k,s]\) is prime. Thus a component contributes at most \(C e^2 H^{1/e}(\log H)^\kappa\) points with absolute \(C,\kappa\). This formulation includes arbitrary real coefficients. If such a component splits over \(\mathbb C\), one can also bound its real points directly by the intersection of two distinct conjugate factors and Bézout's theorem. Since \(e\ge2\), \(e\le D=X^{o(1)}\), and there are at most \(D\) components, the full count per unit entry is \(X^{1/2+o(1)}\). [Binyamini, Cluckers and Novikov, *Bounds for rational points on algebraic curves, optimal in the degree, and dimension growth*, Theorem 2](https://arxiv.org/pdf/2302.04209#page=7)

For a successful rational root \(w\) of denominator \(b\le B\), put \(h=b(s-w)\). This integer satisfies \(|h|\le bE\) and \(P_R(R+Jk,s-h/b)=0\). Each translated polynomial is again nonzero and has the same degree bound. There are \(O(B+EB^2)=X^{o(1)}\) possible \((b,h)\), which proves the third case.

Summation over unit entries bounds the number of successful unit-product integer pairs by \(JX^{1/2+o(1)}=X^{3/2+o(1)}\). Only \(O(1)\) primes in the operand intervals can divide \(J=X^{1+o(1)}\), contributing \(O(X)\) ordered prime pairs. The prime number theorem gives \(\asymp X^2/(\log X)^2\) distinct ordered prime pairs in the sampling model. Division proves the stated probability bound.

## Sharpness with one constant per residue

Take both intervals equal to \(I=[X,5X/4]\). Put \(H_0=3^{\lceil\log_3\sqrt X\rceil}\) and \(J=H_0^2\), so \(X\le J<9X\). If \(p,r\in I\) agree modulo \(H_0\), then
\[
                   (p+r)^2-4pr=(p-r)^2\equiv0\pmod J .
\]
For each unit entry \(R\), the congruence \(w^2\equiv4R\bmod J\) gives at most two residue classes since \(J\) is an odd prime power. The sum interval \([2X,5X/2]\) has length less than \(J\), so these classes give at most two integer candidates.

Write \(n_j\) for the counts of primes in \(I\) in the \(H_0\) residue classes and \(P=\sum_j n_j\asymp X/\log X\). Cauchy–Schwarz gives at least \(\sum_j n_j(n_j-1)\ge P^2/H_0-P\) distinct ordered prime pairs agreeing modulo \(H_0\). All products are units modulo \(J\) for sufficiently large \(X\). In each \(R\), choose the candidate attained most often among these pairs, assigning an arbitrary constant to an unused entry. This fixes the table before the draw and retains at least half the counted pairs. The probability of an exact hit is \(\gg1/H_0\gg X^{-1/2}\). The lower bound uses the permitted arbitrary preparation of the table.
