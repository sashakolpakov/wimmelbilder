# Prescribing a norm-one unit in consecutive-evaluation fields

For every odd nonsquare composite \(n\) there is an exact polynomial-time sampler of monic irreducible integer polynomials \(F\) with both evaluations
\[
              F(-b)=n,\qquad 4^d F(-c/4)=1 .
\]
Write \(C=2s+1,\ b=s(s+1),\ c=C^2=4b+1,\ P(X)=X^2-CX\). For a root \(\alpha\) of \(F\), the algebraic integer \(u=c+4\alpha\) is a **totally positive unit of norm one**. If \(u\) is a square in \(\mathbb Q(\alpha)\), a rational factor of \(F(P)\) yields a proper factor of the original integer at \(X=s\). For each nontrivial split of \(n\), a field giving precisely that split occurs over almost every prime in the prescribed prime law.

The value 1 at the second site is fixed before any field or prime is drawn. This makes the square obstruction a question about the units of the held field. If the unit is a nonsquare it generates an explicit quadratic extension unramified at all finite and real places. The construction results from discussions with the quadratic, real-place, and divisor-coverage reviewers. [Unpadded factor readout](removing-trivial-factors-from-consecutive-evaluation-norms.md) · [Integer critical-square sampler](sampling-an-integral-square-at-the-critical-value-of-a-quadratic-norm.md) · [Real-place test by successive coefficient ranks](real-place-square-tests-on-consecutive-evaluation-fields.md)

## A local prime with one more prescribed value

Take \(L=\lceil\log_2(2n)\rceil,\ d=2k,\ k=3^j\ge9\). Choose an even \(s\ge2\) with \(b^k\ge n\), using either the least eligible \(s\) at \(k\asymp(L/\log(2L))^{1/4}\) or \(s=2\) and the least eligible \(k\). Set \(h=X^{2k}+X^k+1\) over \(\mathbb F_2\), and use its binary image \(f_h\) from the unpadded construction. Prescribe \(F\bmod2=f_h\). Every such monic \(F\) is irreducible. The two factors modulo two of \(F(P)\) are \(h(X)\) and \(h(X+1)\).

Choose \(q\) uniformly among the primes in \([Y,2Y]\) prime to \(2n\), where \(Y=\lceil C_0(L+1)^4\rceil\) for a sufficiently large absolute constant. At this prime use eligible ordered endpoint residues \(u_1,u_2\) with \(u_1u_2=n,\ u_1\ne u_2,\ u_1,u_2\notin\{\pm1\}\). At the three distinct sites \(s,s+1,C/2\) prescribe the values
\[
                 J(s)=u_1,\quad J(s+1)=u_2,\quad
                 J(C/2)=\varepsilon/2^d,\qquad \varepsilon\in\{1,-1\}.
\]
For every such triple the number of monic irreducibles \(J\) of degree \(d\) is
\[
       \frac{q^{d-3}}d\big(1+O(q^{-1}+d q^{3-d/2})\big).
       \tag{1}
\]
Indeed count elements in \(\mathbb F_{q^d}\) with the three translated norms equal to the given nonzero values. Lift the three multiplicative characters from the prime field by the norm and extend every character by zero at zero. The trivial triple contributes \((q^d-3)/(q-1)^3\). In a nontrivial triple write each character as a power of one lifted character of order \(q-1\). The resulting polynomial is a product of up to three distinct linear factors with exponents in \(\{1,\dots,q-2\}\). It is not a constant times a \((q-1)\)-st power. The multiplicative Weil bound is at most \(2q^{d/2}\) before division, with at most two unit-size corrections at omitted sites carrying trivial characters. Removing proper subfields costs at most \(d q^{d/2}\) elements. Each remaining orbit contributes exactly \(d\) elements for the irreducible interpolant. [Weil character bound, Theorem 3.7](https://people.cs.uchicago.edu/~laci/papers/span1.pdf#page=14)

To sample, choose a uniform eligible \(u_1\), compute \(u_2\), draw a fair \(\varepsilon\), then choose a uniform monic interpolant with the three prescribed values. Restart the whole local proposal on reducibility. By (1) this takes \(O(d)\) trials in expectation. Take \(F_q\) from \(F_q(P(X))=J(X)J(C-X)\). Every eligible \(F_q\) has exactly two possible monic local factors. The reflection preserves the value at \(C/2\), so both have the same \(\varepsilon\). Thus sampling both signs as specified gives a uniform eligible local field conditioned on its squared critical value being 1. This distinction matters because the integer polynomial alone prescribes the square of that value.

## Every split can occur at the same public integer square

Fix any \(U,V>1\) with \(UV=n\). A prime avoiding \((U-V)(U^2-1)(V^2-1)\) gives an eligible pair by reducing these endpoints. Such primes have proportion \(1-O(L/Y)\) in the prime law. Fix one of them. Select \(J\) in (1) with these endpoints and the positive sign at the center. The unpadded interpolation and two-coordinate residue repair give integral \(A,B\) with \(A\) monic of degree \(k\), \(\deg B\le k-1\), such that
\[
       G=A(P)+XB(P),\qquad G(s)=U,\quad G(s+1)=V,\quad
       G\bmod2=h,\quad G\bmod q=J .
\]
One may use \(\|A\|_\infty\le A_*=4(s+1)b+q(b+1)\) and \(\|B\|_\infty\le B_*=4b+q(b+1)\). The norm field is \(F=A^2+CAB-TB^2\), in the polynomial variable \(T\). Its critical value is controlled by the signed integer \(S_0=2^dG(C/2)\). Monicity and the two top coefficients give
\[
 S_0\equiv C^d+2C^{d-1}[X^{d-1}]h\equiv1\pmod4.
\]
Here \(d\) is even and the indicated binary coefficient is zero. Since \(S_0\equiv1\bmod q\) as well, \(w=(S_0-1)/(4q)\) is integral.

Let \(m=k-2\) and \(\mathcal L(D)=4^m D(-c/4)\) on polynomials of degree at most \(m\). Add \(2q(T+b)D_A\) to \(A\) and \(2q(T+b)D_B\) to \(B\). This leaves every previously prescribed endpoint and residue unchanged. The increment to \(2^dG(C/2)\) is
\[
                     -4q\,[2\mathcal L(D_A)+C\mathcal L(D_B)].
\]
Take \(e\in\{0,1\}\) with \(e\equiv w\bmod2\), and \(D_B=eT^m\). Solve the single integral equation
\[
                  \mathcal L(D_A)=(w-Ce(-c)^m)/2 .
\]
Its right side is integral. The two outer weights \(4^m,(-c)^m\) are coprime. An integral solution to \(\mathcal L(D)=v\) can be chosen of height at most \(c+|v|/c^m+2\). Start with any Bézout solution, subtract the rational monomial \(vT^m/(-c)^m\), divide the difference by \(c+4T\), and subtract from the original solution that linear factor times the rounded quotient coefficients. The remaining low coefficients are bounded by \((c+4)/2\), and the high coefficient differs from the rational one by at most two. These operations have polynomial bit complexity. The repaired \(G\) has \(2^dG(C/2)=1\) exactly, hence \(4^dF(-c/4)=1\).

For explicit public height bounds, \(x=c/4\ge6\) and the geometric series give
\[
 \frac{|S_0|}{c^m}\le c^2+
        \frac{4c(A_*+CB_*/2)}{1-4/c}.
\]
Consequently \(\|D_A\|_\infty\le K b^2(s+1)(1+q)/q\) for an absolute constant \(K\). The corrected trace heights are bounded by an absolute constant times \(q b^{7/2}\) for \(A\) and \(q b\) for \(B\). For instance a common public field height
\[
                   H=10^{12}(k+1)^3(2Y+1)^2 b^7
                   \tag{2}
\]
covers all the corrections and the sampling guards below. It is \(b^{7+o(1)}=n^{o(1)}\) at the native radix and polynomial in \(L\) at radix six. The hidden factors establish support. Choosing an integer field uses only the public data.

## Exact uniform sampling with its real signs

Hold the chosen prime fixed and sample the eligible \(F_q\) above. Let \(R=d-2\). Use the integer critical-square coordinates with the prescribed *positive integer root* \(t=1\). A public monic particular polynomial \(F_1\) of the required binary reduction and both exact evaluations is computed by the radix and Bézout procedure of the linked critical-square source. All integer solutions are uniquely
\[
                   F=F_1+2(T+b)(c+4T) Z,\qquad \deg Z<R .
\]
The reductions at the two sites differ by \(1/4\), and division modulo \(q\) gives one class for \(Z\bmod q\) for each eligible \(F_q\). Here \(F_1\) depends on \(t^2\). A negative sign at \(J(C/2)\) is compatible with the same \(F_1\).

Sample the \(R\) low integer coefficients \(f_i\) in ascending order by the common-cap method. Given previous choices the allowed \(f_i\in[-H,H]\) lie in one progression of step \(2bcq\) and determine \(Z_i\). Use one uniform rank in \(\{1,\ldots,\lceil(2H+1)/(2bcq)\rceil\}\) per step and reject absent ranks. Compute the last two free coefficients and test their heights. Use a Sturm count to reject a real root of \(F\) below \(-c/4\). Every rejection restarts from the local field draw. Unique integer coordinates and equal rank caps give the uniform law on the full specified box for this prime.

For completeness, the selected root lies below \(X_*=\sqrt{Hc^R/b}\). The two-coefficient identities in the real-place source bound both final heights for **all** such roots: their estimates use only the upper bound \(v=t^2/(16c^R)\le H/(16b)\) and \(a=n/b^R\le b^2\). To bound the real-place acceptance at this much smaller root, write \(S(x)=F(-x)/x^R\). The stated lower rank guards make the probability of surviving every row and having \(f_{R-1}\le-7H/8\) bounded below by an absolute constant, uniformly in the chosen class. On this set, the geometric-series derivative estimate gives \(S''(x)\ge2\) for every \(x\ge b\), since \((1-1/b)^{-3}-1<7/8\). With \(S(b)=a,\ S(b+1/4)=v>0\), integration yields
\[
             S'(b+1/4)\ge 4(v-a)+1/4>0.
\]
Indeed the unpadded choice gives \(a\le b^{2-k}<1/16\). Therefore \(S\) is positive on \([b+1/4,\infty)\) and every field in this subset passes Sturm. This proves constant expected outer trials. The sampler, including its local proposals and rational polynomial factor test, has expected polynomial bit cost.

## The unit and its factor readout

Monicity and even degree give
\[
 \operatorname{Norm}_{K/\mathbb Q}(c+4\alpha)=4^dF(-c/4)=1,
 \qquad K=\mathbb Q(\alpha).
\]
Thus \(c+4\alpha\) is an algebraic-integer unit, including in the order \(\mathbb Z[\alpha]\). The Sturm condition makes it positive under every real embedding. If it is a square in \(K\), the two degree-\(d\) factors of \(F(P)\) can be computed over \(\mathbb Q\). The reduction at \(q\) rules out integer values \(\pm1\) at both consecutive sites. Either factor yields two proper integer divisors with product \(n\), up to simultaneous sign.

If the unit is a nonsquare, \(Z^2-CZ-\alpha\) generates a quadratic extension of \(K\). Its monic quadratic order over the integers of \(K\) has discriminant \(c+4\alpha\), a unit. The field discriminant divides that order discriminant, so the extension is unramified at every finite prime, including primes above two. Positivity ensures every real place splits. By the Hilbert class field theorem, odd ordinary class number is sufficient for a split of \(F(P)\) here. Establishing how to select such fields, or obtain a global square by another criterion, is a separate acquisition problem. [Hilbert class field theorem](https://kskedlaya.org/cft/sec_hilbert.html)
