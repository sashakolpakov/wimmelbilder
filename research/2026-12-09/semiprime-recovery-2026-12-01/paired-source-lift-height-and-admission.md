# Admission under adaptive lifts in the paired norm-two source

Let \(N=pq\) have distinct odd prime factors at least 37 with \(p<q<2p\). Keep the accepted public label \(\beta\) and the field map \(\theta\mapsto1\) of the [paired norm-two source](paired-norm-forward-source-and-joint-admission-2026-12-06.md). Define \(n=\log N\) and \(Q_N=n^{1/4}(\log n)^{3/4}\). A selector can test arbitrary positive integer lifts up to
\[
 w\le N\exp(O(Q_N)),\qquad
 \log b=o\bigl(n\sqrt{n/Q_N}\bigr).
\]
Even existence of a useful lift in this entire range has probability \(\exp(-\omega(Q_N))\) under the accepted label law. The bounds may depend on \(N\). The conclusion also holds when the label law, conditional on the preceding history, is dominated pointwise by \(\exp(O(Q_N))\) times the accepted uniform law. The proof charges the full range once, so choices made after seeing \(\beta\) and reuse of that label across many lift attempts incur no further union factor.

## Count of admissible labels

Supply integer bounds \(B\ge1\), \(W\ge N\) for \(b,w\), respectively. Every compatible lift is subject to
\[
 b\equiv\beta\pmod N,\qquad
 (2w+1)(1-\beta^2)^2+2\equiv0\pmod N.
\]
Here \(1-\beta^2\) is a unit. Accordingly a compatible \(w\) has \(2w+1\) a unit, and its calibration polynomial in \(\beta\) has degree four over each of \(\mathbb F_p,\mathbb F_q\). The Chinese remainder theorem gives at most 16 compatible labels per integer \(w\), independently of how many lifts of \(b\) are allowed. After source acceptance the exact label count is \(N\mu_N/16\), where the source gives \(\mu_N\ge(4/37)^2\). These are the same calibration and counting facts used in the [canonical lift bound](canonical-paired-source-pell-matching-bound-2026-12-06.md).

A useful lift requires \(\sigma^2=1+wb^4\) for a positive integer \(\sigma\). If \(w\) were square, factoring the difference of squares would give two positive integer factors of 1 with one strictly greater than 1. Thus \(w\) is nonsquare, and the Pell equation for \(w\) has the positive solution \((\sigma,b^2)\). Its fundamental positive unit in \(\mathbb Z[\sqrt w]\) satisfies
\[
 \varepsilon_w<2\sqrt{1+WB^4}=:H.
\]
There are at most \(\lceil\sqrt N\rceil\) possible positive \(w<\sqrt N\). For \(w\ge\sqrt N\), put \(\theta=\max(3,2\log H/n)\), so that \(H\le w^\theta\). If \(\theta\le c\sqrt{\log(W+1)/\log\log(W+1)}\), Diao's Theorem 1.3 gives at most \(C(W+1)^{1-c/\theta^2}\) such \(w\), with absolute \(c,C>0\) and sufficiently large \(N\). The theorem counts nonsquare integers, so no squarefree restriction on \(w\) is needed. [Diao, Theorem 1.3](https://arxiv.org/html/2610.28001v1#S1.SS3)

Multiplying this count by 16 and dividing by the label count proves the finite estimate
\[
 \Pr(\text{a useful lift exists})\le
 \frac{256}{N\mu_N}\bigl(\lceil\sqrt N\rceil+C(W+1)^{1-c/\theta^2}\bigr).
\]
The square condition suffices for this upper bound. Further trace or field conditions can only reduce the set of qualifying labels.

## The bound at the target cost

In the stated range, \(\theta^2=o(n/Q_N)\) and \(\log(W+1)=n+O(Q_N)\). Since \(Q_N/\log n\to\infty\), the range condition on \(\theta\) holds for large \(N\). The larger term in the finite estimate is bounded by
\[
 \exp\bigl(O(Q_N)-c n/\theta^2\bigr)=\exp(-\omega(Q_N)).
\]
The smaller term is \(O(N^{-1/2})\). Pointwise domination at factor \(\exp(O(Q_N))\) leaves the resulting probability \(\exp(-\omega(Q_N))\). The fixed label set is defined by existence over the full lift range, so a selector's use of earlier records or its own random bits cannot enlarge the event. Summing conditional probabilities across at most \(\exp(O(Q_N))\) new labels gives the same asymptotic bound. The early factor exits in the original label sampler are separate and have total probability \(O(N^{-1/2})\) per raw proposal on balanced inputs, as shown in the canonical lift bound. Consequently, even allowing arbitrary work on lifts within the height limits, a worker whose only success paths are these gates or the declared useful-lift reader cannot reach constant success probability in \(\exp(O(Q_N))\) raw proposals. By Markov's inequality an expected \(\exp(O(Q_N))\) time bound for such a zero-error worker would imply constant success probability after a constant multiple of its expected budget.

For example, \(b\le\exp(n^{4/3})\) and \(w\le N\exp(O(Q_N))\) satisfy these bounds. A different field map or a source whose label law concentrates more strongly requires a different argument. This result is limited to the height and law described above. The all-input expected \(L_N[1/4,O(1)]\) target remains open.

## A menu of scaled evaluation points

The same count allows a restricted change of map. Before drawing a label, supply a set of at most \(\exp(O(Q_N))\) unit residues \(m\) modulo \(N\). The set may be chosen from the preceding history. Allow \(\theta\mapsto m\), \(b\equiv m\beta\pmod N\), and otherwise the same norm-two field and height bounds. If \(m\) is supplied with a square root modulo \(N\), this scaling also gives the two scaled saved roots. The count only requires that \(m\) be a unit. The calibration becomes
\[
 m^4(m^2+2w)(1-\beta^2)^2+2\equiv0\pmod N.
\]
For each pair \((m,w)\) with any compatible label, \(m^2+2w\) is a unit. This again gives a degree-four polynomial at each prime and at most 16 compatible labels. The norm-square gate \(\sigma^2=1+wb^4\) is independent of \(m\). Multiplying the previous upper bound by the menu size still gives \(\exp(-\omega(Q_N))\).

More generally, each entry can be a rational function \(m=A(\beta)/D(\beta)\), where \(A,D\) are integer polynomials of degree at most \(d\). Require both values to be units at a used label. For a fixed \(w\), clearing denominators gives the polynomial
\[
 A^4(A^2+2wD^2)(1-X^2)^2+2D^6
\]
of degree at most \(6d+4\). This polynomial is nonzero at the coefficient level modulo either prime whenever that prime allows a used label. In fact, over \(\mathbb F_\ell(X)\) with \(\ell\mid N\), suppose the rational function \(M=A/D\) satisfied the calibration identically. At \(X=1\), if \(M\) has no pole then \(M^4(M^2+2w)(1-X^2)^2\) has positive order of vanishing. If \(M\) has a pole of order \(k\ge1\), the same product has order \(2-6k\). Neither order is zero as required for the nonzero constant \(-2\). Therefore each pair of menu entry and \(w\) gives at most \((6d+4)^2\) labels modulo \(N\). Both the number of entries and \(d\) may be \(\exp(O(Q_N))\). This still gives \(\exp(-\omega(Q_N))\), with adaptive selection of an entry after seeing the label. It leaves evaluation rules that generate a larger family of maps or bypass low-degree rational dependence outside the count.

## Other constants and integer coefficients

The estimate also applies to irreducible fields defined by
\[
 f(X)=D_0+(X^2-b^2)^2(X^2+C_0),
\]
where \(D_0\) is a positive integer unit modulo \(N\), \(D_0\le\exp(O(Q_N))\), and \(1\le C_0\le N\exp(O(Q_N))\) is an integer. Require either that \(D_0\) be squarefree or that \(D_0/\gcd(D_0,C_0)\) divide \(b^2\). In particular \(D_0\) need not divide \(C_0\). In the cubic subfield generated by \(u=\theta^2-b^2\) the norm of \(u\) is \(-D_0\), so the pair is square in the sextic field only if \(u\theta^2\) is square in the cubic. Its norm there is \(D_0(D_0+C_0b^4)\). For the norm formula and the quadratic-extension test, see the [paired norm calculation](paired-norm-constant-32-positive-relation-and-calibration-2026-12-06.md#2-general-norm-calculation).

Put \(g=\gcd(D_0,C_0)\) and \(h=D_0/g\). If the norm is \(s^2\) and \(D_0\) is squarefree, then \(D_0\mid s\). Now \(D_0\mid C_0b^4\) gives \(h\mid b\), since \(h\) is squarefree and coprime to \(C_0/g\). Under the alternate hypothesis \(h\mid b^2\), we have \(D_0\mid C_0b^4\), so \(D_0^2\mid s^2\) and again \(D_0\mid s\). In both cases division by \(D_0^2\) yields
\[
 (s/D_0)^2=1+R(b^2/h)^2,\qquad R=(C_0/g)h .
\]
Here \(R\le C_0D_0\), the second Pell coordinate is a positive integer at most \(B^2\), and \(R\) is nonsquare by the same difference-of-squares argument. The preceding Pell estimate bounds the number of possible \(R\) with \(W\) replaced by the product of the bounds on \(C_0,D_0\). For each fixed \(D_0\) and \(R\), each divisor \(g\mid D_0\) determines at most one \(C_0\), since \(C_0=Rg^2/D_0\). The total number of choices of \(D_0,g\) is at most the square of the bound on \(D_0\).

For each \((D_0,C_0)\) the calibration is \(m^4(m^2+C_0)(1-\beta^2)^2=-D_0\) modulo \(N\). The same polynomial degree and valuation argument works because \(D_0\) is a unit. The additional factor for the choice of \(D_0,g\) is \(\exp(O(Q_N))\). Thus a selector may choose \(D_0\), \(C_0\), and the lift after seeing the current label while keeping the same negligible admission bound. For example, \(D_0=32\), \(4\mid b\), and even \(C_0\) meet the divisibility requirement. The coefficient bound on \(C_0\) is still needed.

## The explicit constant-32 section at arbitrary lift height

For the established positive section \(D_0=32\), \(C_0=2+b^4/32\), calibration can be counted directly without bounding either lifted integer. Substituting \(b\equiv m\beta\) gives
\[
 1024+(1-\beta^2)^2(\beta^4m^8+32m^6+64m^4)=0\pmod N.
\]
The same pre-label menu of rational evaluation maps applies. For a map of degree at most \(d\), the calibration polynomial after clearing denominators has degree at most \(8d+8\). Over either odd residue field, a regular map at \(X=1\) gives positive order for the nonconstant summand, and a pole of order \(k\ge1\) gives order \(2-8k\), since the \(X^4m^8\) term uniquely dominates. Neither can cancel the nonzero constant identically. Thus each map admits at most \((8d+8)^2\) labels modulo \(N\), before any further gates. The probability under the accepted law is at most \(\exp(O(Q_N))/N\) for a menu and degree bounded by \(\exp(O(Q_N))\), with the same allowance for pointwise domination. This last bound is specific to the explicit section and the stated evaluation maps.

### Powers of the two public coordinates

For this same section, a pre-label menu may also contain maps \(m=\lambda\beta^k\) and \(m=\lambda(1-\beta^2)^k\) with unit \(\lambda\) and arbitrary integer \(k\). There is no degree or exponent bound in this calculation. Each map admits \(O(\sqrt N)\) compatible labels, hence the probability of compatibility with one of \(\exp(O(Q_N))\) such menu entries is \(\exp(O(Q_N))/\sqrt N\).

To see this, work over a prime residue field \(\mathbb F_\ell\), with \(\ell\mid N\). In the first case choose \(X=\beta\), and in the second choose \(X=P=1-\beta^2\). With \(Y=m\), calibration becomes a curve of fixed degree, respectively
\[
 \begin{aligned}
 F_1(X,Y)&=1024+(1-X^2)^2(X^4Y^8+32Y^6+64Y^4),\\
 F_2(X,Y)&=1024+X^2((1-X)^2Y^8+32Y^6+64Y^4).
 \end{aligned}
\]
Both curves have no component that is a translate of a one-dimensional subtorus over the algebraic closure. For \(F_1\), any parametrization of such a translate has \(X=cT^u,Y=eT^v\), with \(c,e\ne0\) and integers \(u,v\) not both zero. If \(u\ne0\), some \(T\ne0\) has \(X=1\), where \(F_1=1024\). If \(u=0\), the constant coefficient in \(Y\) stays 1024, so \(F_1(c,Y)\) cannot vanish identically. For \(F_2\) the argument for \(u=0\) is the same. For \(u\ne0\), the six substituted terms have exponents
\[
 0,\quad 2u+4v,\quad 2u+6v,\quad 2u+8v,\quad 3u+8v,\quad 4u+8v.
\]
All six scalar coefficients are nonzero. The last three exponents are distinct and therefore must match the first three bijectively to permit cancellation. Summing a putative matching gives \(5u+14v=0\). Matching the middle of the last three to any of the first three gives one of \(3u+8v=0\), \(u+4v=0\), \(u+2v=0\). Each is rationally independent of \(5u+14v=0\), forcing \(u=v=0\). These are equalities of Laurent exponents, so their coefficients are regarded as integers regardless of the characteristic.

For either curve, only a bounded number of diagonal rescalings \((X,Y)\mapsto(gX,hY)\) can make it share a component with itself, with a bound depending just on the total degree. Indeed every irreducible factor over the algebraic closure has nonzero constant coefficient and can be normalized to make it 1. Its support contains two linearly independent nonzero exponent vectors, since a factor with all exponents on one line through the origin is a polynomial in a monomial and splits into binomials. An irreducible binomial with both variables allowed defines a subtorus translate in the torus. Hence any rescaling that fixes a factor satisfies two independent monomial equations of degree bounded by the curve degree. If the determinant of their exponent vectors is \(a\ne0\), both rescalings are \(|a|\)-th roots of unity, giving at most \(|a|^2\) possibilities. For any pair of irreducible factors the rescalings taking one to the other form an empty set or a coset of such a finite stabilizer. Summing over factor pairs proves the uniform bound.

Let \(S=\{x\in\mathbb F_\ell^*:F_i(x,\lambda x^k)=0\}\). Given \(x,gx\in S\), the point \((x,\lambda x^k)\) lies on \(F_i(X,Y)=0\) and \(F_i(gX,g^kY)=0\). The preceding bound leaves only \(O(1)\) exceptional \(g\), since the first coordinate of \((g,g^k)\) specifies \(g\) uniquely. For every other \(g\), Bézout's theorem bounds the number of intersection points by the square of the fixed total degree. Counting the \(|S|^2\) ordered pairs by their ratio \(g\) gives \(|S|^2\le O(|S|)+O(\ell)\). The first chart therefore has \(O(\sqrt\ell)\) compatible labels and the second at most twice that, since each \(P\) has at most two preimages \(\beta\). Multiplying the bounds over \(p,q\) and dividing by \(N\mu_N/16\) proves the claimed probability. This proof remains valid for negative \(k\), as all the coordinates being exponentiated lie in the multiplicative group.

The same pair count works for a pre-label menu of \(\exp(O(Q_N))\) triples \((D_0,C_0,m)\) with \(D_0,C_0\) units and \(m\) a power map of either above type. For the \(\beta\)-coordinate the calibration curve is \(D_0+(1-X^2)^2Y^4(Y^2+C_0)\), where the same evaluation at \(X=1\) excludes a subtorus component. For the \(P\)-coordinate it is \(D_0+X^2Y^4(Y^2+C_0)\). A monomial parametrization can vanish identically only if all three exponents agree, because every coefficient is nonzero and a partition of three terms into classes without singletons has only one class. The resulting equations \(2u+4v=2u+6v=0\) force \(u=v=0\). This variant gives the same probability bound. It does not bound a menu that includes arbitrary choices of \(C_0\) after observing the current label.
