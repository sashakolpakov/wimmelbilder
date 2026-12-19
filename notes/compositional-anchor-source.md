# Four original anchors in a composition of quadratics

Fix \(N=pq\) for distinct odd primes. Let \(h_i\) be four independent uniform units modulo \(N\), \(R_i=h_i^2\), and \(U_i=R_i^{-1}\). Thus the prescribed derivatives \(U_i\) are independent and uniform in \(H=((\mathbb Z/N)^\times)^2\), with \(|H|=(p-1)(q-1)/4\). Rational coordinates below have denominators coprime to \(N\). [Original anchors and rational-twist readout](simultaneous-original-anchors.md)

## Which relations does the quadratic subfield supply?

Let \(f(T)=N^2+c^2(T^2-u^2)(T^2-v^2)\), with \(c,u,v\in\mathbb Q\) and \(c\) a unit modulo \(N\). Suppose the four nodes \(\pm u,\pm v\) have pairwise unit differences. At a root \(\alpha\) set \(X=\alpha^2\), \(A=(u-\alpha)(-u-\alpha)=X-u^2\), and \(b=N/c\). Substitution gives \(A(A+u^2-v^2)=-b^2\), hence
\[
 (A\pm b)^2=(v^2-u^2\pm2b)A.
\]
When \(X\) has degree two, the trace and norm of \(A\) in \(\mathbb Q(X)\) are \(v^2-u^2\) and \(b^2\). The resulting identity supplies an explicit rational twist and its square root. It holds by substitution in either case. At least one choice of sign gives a nonzero twisting scalar.

What is its modular image? For \(j=u,-u\) put \(W_j(T)=(N^2-f(T))/(j-T)\), so \(W_j(j)=f'(j)\). At the node \(u\) the modified root has the polynomial representative
\[
 \frac{N(A\pm b)}{u-\alpha}
   =N(-u-\alpha)\ \pm\ W_u(\alpha)/c.
\]
The evaluation is \(\pm f'(u)/c\bmod N\). At \(-u\) it is \(\pm f'(-u)/c\) with the same sign. The polynomial representatives are regular at their evaluation nodes. These formulas account for the actual square roots supplied by this certificate.

## How often can four fresh derivatives fit a monic composition?

Suppose the monic quartic \(F=g\circ q\) over \(\mathbb Q\), with \(\deg q=\deg g=2\), has \(F(a_i)=N^2\) at four distinct rational nodes. The two roots of \(g(Y)-N^2\) must each have two distinct preimages among the nodes. Both preimage pairs have the same midpoint, the vertex of \(q\). After a translation the nodes are \(\pm u,\pm v\) and monicity gives \(F(T)=N^2+(T^2-u^2)(T^2-v^2)\) in the translated variable. Its four derivatives are
\[
 \pm2u(u^2-v^2),\qquad \pm2v(v^2-u^2).
\]
In particular the derivatives within each pair are opposite. For a given pairing the probability that four independent \(U_i\in H\) satisfy both required negations is \(1/|H|^2\) if \(-1\in H\) and zero otherwise. There are three pairings. Even choosing the nodes, the polynomial and the pairing after seeing all public tags leaves
\[
 \Pr[\text{a compatible monic quadratic composition exists}]
       \le \frac{3}{|H|^2}.
\]
This is a necessary-condition bound for exact values \(N^2\) at four nodes and four prescribed unit derivatives. It applies to this source even when the square-kernel calculation accepts arbitrary supplied rational twists.

## What survives a rational change of coordinate?

Let \(q=P/D\) be a rational map of degree two with \(q\circ\tau=q\) for the Möbius involution \(\tau(T)=(aT+b)/(cT+d)\), and let \(F=D^2 g(q)\) with \(g\) quadratic. Suppose \(x,y=\tau(x)\) are paired simple zeros of \(F\bmod N\). Assume all displayed denominators and the jet values are units there, and the involution has unit determinant. Since \(g(q(x))=g(q(y))=0\bmod N\), the chain rule gives
\[
 \frac{F'(x)}{F'(y)}
  =\left(\frac{D(x)}{D(y)}\right)^2
     \frac{ad-bc}{(cx+d)^2}\pmod N.
\]
For a second pair \(z,w=\tau(z)\), dividing the two jet ratios cancels the determinant. This gives the explicit square
\[
 \frac{F'(x)F'(w)}{F'(y)F'(z)}
  =\left(\frac{D(x)D(w)(cz+d)}
               {D(y)D(z)(cx+d)}\right)^2\pmod N.
\]
If \(F'(i)=h_i^{-2}\) at the four original tags, the private ratio \(h_yh_z/(h_xh_w)\) is another root of the left side. Conditional on a wholly public construction and independent original fibers, that ratio is uniform on its four roots. The displayed public root therefore gives a proper gcd with probability \(1/2\) before any number-field square test. This calculation requires that the four nodes actually form two fibers of the same involution modulo \(N\); four evaluations of a general cleared-denominator polynomial need not have this property. The density bound above concerns the polynomial composition with paired opposite jets. The general simultaneous-anchor construction uses a different polynomial family.
