# Three simultaneous square roots on a mixed-prime witness

Let \(n=p^\alpha q^\beta\), with \(p\equiv1\bmod4,\ q\equiv3\bmod4\) distinct sufficiently large primes and \(\alpha,\beta\ge1\). Given \(n\), one can sample a seed address \(x_0\) and repeatedly draw an address \(x\) together with three explicit units \(z_0,z_1,z_2\bmod n\) satisfying
\[
                 z_j^2=(x+j)/(x_0+j),\qquad 0\le j\le2.
\]
All six address entries \(x+j,x_0+j\) are units. With probability at least \(c/(1+\log n)\) over the seed, each draw is exactly uniform on the full set of these tuples for that seed. In particular every admissible address then has 64 equally likely root triples. Initialization and each draw take polynomial expected bit work in \(\log n\), for arbitrary exponents and unequal prime sizes.

## Retaining the half-point

Work over \(R=\mathbb Z/n\). Use the rational conic seed \(r^2+s^2=1,\ t=(2r^2-1)/3,\ d=t^3-t,\ x_0=t-1\) and the three written points \(P=P_0,P_1,P_2\) on \(E_d:Y^2=X^3-d^2X\) from the mixed-prime construction. In particular \(P=(dt,d^2)\) is good, meaning affine with unit ordinate. Set \(G=E_d(R)\) and \(T_e=(e,0)\) for \(e=0,d,-d\). Enlarge the subgroup of the three sections to
\[
                  H=\langle P_0,P_1,P_2,T_0,T_d\rangle .
\]
Draw \(T\) uniformly in \(H\) by adding three independent scalar multiples of the sections and two independent fair multiples of \(T_0,T_d\). The scalar sampler supplies uniform additive indices modulo the hidden group order. The sum is uniform since every fiber of this homomorphism has the same size. Set \(Q=P+2T\), retain \(T\), and retry the draw until \(Q\) is good. Doubling kills the added torsion, so the point law and the lower bound \(1/4\) for the goodness probability at every eligible seed are those of the mixed-prime sampler. Report \(x=X(Q)/d-1\). [Conic seed, point law, and bit costs](three-integer-sections-for-mixed-prime-witness-addresses.md#the-three-sections)

Write \(U=P+T,\ V=T\), so that \(U-V=P,\ U+V=Q\). Translate both \(U,V\) by the same \(S\in\{O,T_0,T_d,T_{-d}\}\) until both are affine, and call their abscissas \(x_1,x_2\) in that order. At a residue prime a forbidden \(S\) requires \(U\) or \(V\) to reduce to \(S\). They cannot both reduce into two-torsion, since then \(P\) would as well. Thus at most one choice is forbidden at each of the two bases and a common chart always exists. Test the four choices by projective arithmetic and unit tests. In any successful chart \(x_1-x_2\) is a unit because equality at a base would make the translated points equal or opposite there, sending \(P\) or \(Q\) to infinity. This costs polynomial bit work. [Composite-ring point arithmetic](gaussian-elliptic-orbits-of-a-three-square-class-witness.md)

For the three roots \(e\) of the cubic let \(\kappa_e=\prod_{f\ne e}(e-f)\), the product over the other two roots. In the chosen chart compute
\[
       w_e^S=\frac{(x_1-e)(x_2-e)-\kappa_e}{x_1-x_2}.
\]
Multiplying the two chord abscissa formulas gives \((w_e^S)^2=(X(Q)-e)(X(P)-e)\). Adding \(S\) at both arguments preserves their sum and difference. The product of these three differential expressions is \(-Y(Q)Y(P)\). Its square is the square of the latter product, and letting \(V\) tend to the origin in the generic unshifted formula determines the negative sign. The cleared identities specialize on each unit chart. [Differential formula and product sign](quadratic-algebra-addresses-of-a-three-square-class-witness.md)

Define \(\epsilon_e(S)=+1\) for \(S=O,T_e\) and \(-1\) for the two other choices. Put \(w_e=\epsilon_e(S)w_e^S\). This makes the result independent of the chosen chart. Indeed simultaneous translation by \(T_f\) replaces both abscissas by \(\mu_f(X)=f+\kappa_f/(X-f)\). The resulting expression has the same square. The ratio is therefore a constant sign in the generic function field. Let \(x_1\) tend to infinity with \(x_2\) fixed. The original expression tends to \(x_2-e\). The translated expression tends to \(x_2-e\) for \(e=f\) and to \(-(x_2-e)\) for \(e\ne f\), by substitution of \(\mu_f(x_2)\). Clearing denominators gives the comparison on any two valid charts, since their change is itself a simultaneous two-torsion translation. For each \(e\), \(\epsilon_e\) is a character of the four-element torsion group, so these chart changes compose. Their product over \(e\) is always \(+1\).

For \(j=0,1,2\) take \(e=(1-j)d\) and return \(z_j=w_e/(X(P)-e)\). Both factors in the square identity are units. Since \(X(P)-e=d(x_0+j)\) and \(X(Q)-e=d(x+j)\), these are the claimed square roots. Their product is
\[
                          z_0z_1z_2=-Y(Q)/Y(P).
\]

## The eight local choices

Given a reachable point \(Q\), the retained \(T\) is uniform on a translate of \(H[2]\). Suppose \(H=G\) and fix one admissible address. At each prime power there are two good ordinates above it. Both points belong to the local coset \(P+2G_{\rm loc}\) by the square-class correspondence, and each has four choices of \(T\). The four local two-torsion points are exactly the reductions of the four written sections, since the base is odd and has good reduction. [Address correspondence over a prime power](exact-elliptic-orbits-of-a-three-square-class-witness.md)

For either ordinate, changing \(T\) to \(T+T_f\) changes the three root signs by \(\epsilon_e(T_f)\), as the chart calculation shows. These translations give all four even sign changes. Replacing \(T\) by \(-P-T\) exchanges the ordinates and takes \((U,V)\) to \((-V,-U)\). The same chart is valid for the reversed pair, and swapping the abscissas negates all three roots. Goodness makes the two ordinates distinct. Thus the eight local choices of \(T\) give eight different root triples, exhausting all possibilities for three unit square roots over an odd prime power. CRT gives the bijection at the two sites. Uniform \(T\) conditional on goodness therefore gives the stated uniform tuple law whenever \(H=G\). On such seeds the local signs are independent and fair conditional on the sampled address. A second draw from this algorithm samples a new address. A draw conditioned on a specified previous address is a separate operation.

## Full generation at the prime two

We verify \(H=G\) on the stated proportion of seeds. Following the mixed-prime proof for the odd-order parts, at \(p\), choose the sign of the twist for which the product of its odd rank-two primes is at most \((4p)^{1/4}\). Either sign can be handled below. Conditional on any compatible prescribed triple of signs at each site, the odd-quotient estimates and formal digit tests of that proof give simultaneous generation of the odd part with probability \(\gg(1+\log n)^{-1}\). Doubling is an automorphism there. We only need the images of the five written generators to span \(G/2G\), a four-dimensional binary space. Each odd formal kernel disappears in this quotient. [Odd rank estimates and formal lifting](three-integer-sections-for-mixed-prime-witness-addresses.md#odd-ranks-at-two-primes)

At each site use the two descent rows \(X,Y'\) given by the signs of \(X,X-d\), extended at their roots. Encode a negative sign as one. Write \(a,b,c\) for the bits of \(t-1,t,t+1\), \(D=a+b+c,\ k\) for the bit of \(2\), and \(h\) for the bit of \(-1\). All row arithmetic is in \(\mathbb F_2\). In column order \(P_0,P_1,P_2\mid T_0,T_d\) the rows are
\[
\begin{aligned}
 X  &=(D+b,\ D+h+k+a,\ D+h+k+c\mid h,D),\\
 Y' &=(D+a,\ D+h+k+b,\ D+a\mid h+D,k).
\end{aligned}
\]
These are the descent coordinates on the full curve before quotienting by the torsion image. Here \(h_p=0,\ h_q=1\). [Descent signs of the three sections and both torsion points](three-integer-sections-for-mixed-prime-witness-addresses.md#the-binary-rank)

* If \(D_p=0\), choose the split triple \((-,+,-)\) when \(k_p=0\) and \((+,+,+)\) when \(k_p=1\). Choose \((+,+,+)\) at \(q\). On the first three columns \(X_p=011\), while \(Y'_p=101\) if \(k_p=0\) and \(010\) if \(k_p=1\). Their torsion suffixes are \((0,0),(0,k_p)\). The row \(X_q\) has suffix \((1,0)\). The row \(X_q+Y'_q\) has section entries \((0,0,1+k_q)\) and suffix \((0,k_q)\). If \(k_q=1\), these last two rows give the torsion pivots, and clearing the \(T_d\) column leaves the independent split section rows. If \(k_q=0\), the \(q\) difference gives \(001\). For \(k_p=1\), the split \(Y'_p\) gives the second torsion pivot, with \(011,001\) independent. For \(k_p=0\), the three rows \(011,101,001\) are independent in the section columns alongside the \(T_0\) pivot.
* If \(D_p=1\), choose \((-,-,-)\) at \(p\). Choose \((+,+,+)\) at \(q\) for \(k_q=0\), and \((-,+,-)\) there for \(k_q=1\). The split section rows are \((0,k_p,k_p),(0,k_p,0)\). Their suffixes \((0,1),(1,k_p)\) span the two torsion columns. After clearing these columns the rows \(X_q,\ X_q+Y'_q\) have section parts \((0,1,1+k_p)\) and, respectively, \(001\) for \(k_q=0\) or \((1,1+k_p,k_p)\) for \(k_q=1\). They are independent for every choice of \(k_p,k_q\).

Thus the binary rank is four on both possible split twists with the indicated triples. Each triple has probability \(1/8+O(v^{-1/2})\) at its base \(v\), and CRT makes the choices independent. Combining this constant cost with the conditional odd-part probability proves the seed bound. The algorithm uses the written torsion points and the retained half-point on every draw. The prime bases, the favorable twist choice, and the descent rows are needed only to count the successful seeds.
