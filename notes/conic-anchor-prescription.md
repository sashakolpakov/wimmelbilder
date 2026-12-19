# Prescribing the value of the anchor on a conic

The rational parametrization and the residue-field derivative equivalence
are checked in Lean. The resultant and irreducibility arguments below are
ordinary proofs. [Finite identities](../formalization/Wimmelbilder/ConicAnchorPrescription.lean)

The further question below allows the helper geometry to depend on two
public squares. The proposed construction must retain the conditional
private-root law for those squares.

**What does a single helper contribute?** Let \(N=pq\) for distinct odd primes and write \(\mathcal O_N=\{a/b\in\mathbb Q:\gcd(b,N)=1\}\). In the [original anchor](original-seed-square-anchor-source.md), fix one helper \(a-bT\) and put
\[
 g=r/Q_0,\qquad u=a-bg,\qquad v=b/Q_0,\qquad x=r-Q_0T.
\]
The gates give \(Q_0,u,v,z\in\mathcal O_N^\times\). The public unit \(R\bmod N\) is the square of a retained root. The curve for this helper is
\[
 Y^2=(r-Q_0T)(a-bT)=x(u+vx).
\]
Writing \(S=x/Y\) gives
\[
 x=\frac{uS^2}{1-vS^2},\qquad Y=\frac{uS}{1-vS^2},\qquad
 T=g-\frac{uS^2}{Q_0(1-vS^2)}.
\]
These are rational functions on the conic and the affine formulas hold whenever \(1-vS^2\ne0\).

**Which coefficient determines the anchor value?** Take a monic \(h(S)=\sum_{j=0}^d c_j S^j\in\mathcal O_N[S]\) of even degree \(d\ge4\), with \(c_0\ne0\). Write \(s_1,\ldots,s_d\) for its roots with multiplicities and \(E=\prod_j(1-vs_j^2)\). For \(E\ne0\), define the monic polynomial
\[
 f(T)=\prod_{j=1}^d\left(T-g+\frac{us_j^2}{Q_0(1-vs_j^2)}\right)
 =\frac{\operatorname{Res}_S\!\left(h,(T-g)(1-vS^2)+uS^2/Q_0\right)}{E}.
\]
Its degree is \(d\), including multiplicities. If \(E\) is an \(N\)-unit, the resultant gives \(f\in\mathcal O_N[T]\). Direct evaluation and logarithmic differentiation at \(g\) give
\[
 Q_0^d f(g)=\frac{u^d c_0^2}{E},\qquad
 Q_0^{d-1}f'(g)=\frac{u^{d-1}}{E}
 \left(c_1^2-2c_0c_2-dv c_0^2\right).
\]
Indeed \(f'(g)/f(g)=(Q_0/u)\sum_j(s_j^{-2}-v)\). The first two coefficients of \(h(S)/c_0=\prod_j(1-S/s_j)\) give \(\sum_j s_j^{-2}=(c_1^2-2c_0c_2)/c_0^2\).

**Can \(E\) and \(f(g)\) both be prescribed rationally?** Choose
\[
 h(S)=1+(1-vS^2)k(S),\qquad
 \deg k=d-2,\quad [S^{d-2}]k=-1/v,\quad
 k(0)=Nz(v/u)^{d/2}-1.
\]
The last equation sets \(c_0=Nz(v/u)^{d/2}\). Because \(d-2\ge2\), the coefficient \(c_1=[S]k\) is free in \(\mathcal O_N\). For \(\eta^2=1/v\) one has \(h(\eta)=h(-\eta)=1\), whence
\[
 E=(-v)^d h(\eta)h(-\eta)=v^d,\qquad Q_0^d f(g)=(Nz)^2.
\]
For example take \(N=15,\ Q_0=g=u=z=1,\ v=2,\ d=4\) and \(k(S)=59+4S-S^2/2\). The resultant gives \(E=16,\ f(1)=225,\ f'(1)=-3641/4\equiv1\bmod15\). This example checks the two evaluations over \(\mathbb Q\).

**When does \(f\) give one closed point of degree \(d\)?** Suppose that \(h\) is irreducible over \(\mathbb Q\) and has a nonzero odd coefficient. For a root \(s\), put \(t=g-us^2/[Q_0(1-vs^2)]\). The inverse fractional linear map in \(s^2\) gives \(\mathbb Q(t)=\mathbb Q(s^2)\). If \([\mathbb Q(s):\mathbb Q(s^2)]=2\), its nontrivial automorphism sends \(s\) to \(-s\). Irreducibility and even degree then give \(h(S)=h(-S)\), contrary to the coefficient hypothesis. Hence \(\mathbb Q(t)=\mathbb Q(s)\) has degree \(d\), and \(f\) is its minimal polynomial. The element \(Y=us/(1-vs^2)\) belongs to that field and squares to \((r-Q_0t)(a-bt)\). Representing \(Y=B(t)/M\) with \(B\in\mathbb Z[T]\) and \(0\ne M\in\mathbb Z\) gives
\[
 B(T)^2-M^2(r-Q_0T)(a-bT)=f(T)H(T),\qquad H\in\mathbb Q[T].
\]

**What remains in the original derivative condition?** Since \(c_0\equiv0\bmod N\), the required congruence \(Q_0^{d-1}f'(g)\equiv R^{-1}\bmod N\) is equivalent to
\[
 \left(\frac{u^{(d-2)/2}}{v^{d/2}}c_1\right)^2\equiv (Ru)^{-1}\pmod N .
\]
Thus the free linear coefficient can realize any supplied root of \((Ru)^{-1}\), and any successful coefficient gives such a root. The value prescription costs rational arithmetic. For a fixed set of original helper nodes, what is the probability that a public computation obtains one of these twisted roots from a fresh \(R\), with the cost of failed attempts included? A complete original-anchor construction also requires the irreducible field, integral model, prescribed values and jets at the helper nodes, and the retained root law. The conic calculation gives the exact value and derivative conditions for this family. The simultaneous source rate remains open. [Fixed-input admission estimate](retaining-an-original-anchor.md)


**Can the helper product use a second independent square?** Draw independent
uniform units \(h,c\bmod N\), publish only \(R=h^2\) and \(S=c^2\), and seek
public geometry with \(P_I(g)=S/R\bmod N\). If the field supplies a public
certificate \(y^2=W_0\prod_{i\in I}\xi_i\), its legal evaluation obeys
\[
 (R y(g))^2=S\pmod N.
\]
The comparison with \(c\) therefore splits with probability \(1/2\) when
all construction and admission decisions use only \(R,S\) and independent
public coins. This assertion follows by conditioning on the complete
public transcript, leaving all four roots of \(S\) equiprobable. The
ring identity is `two_square_readout` in the Lean companion.

Prescribing a helper residue by \(P_I(g)=S/R\) is an explicit modular
operation. A source must additionally construct the admissible integral
geometry and the global square certificate at the required rate. The
existing fixed-geometry theorem supplies no rate for this changed law.
In the displayed one-helper conic family its derivative condition becomes
\(z_1^2=S^{-1}\bmod N\). Choosing \(z_1\) from the private root \(c\)
therefore requires proof that the published integer data preserve its
entire conditional root fiber. For example, publishing the exact integer
square of a chosen lift makes its integer square root public. Can an
additional factor \(H\) in \(B^2-M^2(r-Q_0T)P_I=fH\) satisfy the prescribed
value and derivative while all its coefficients depend only on the two
public squares and fresh public randomness?


**Can a quadratic cofactor be acquired explicitly?** Put \(x=r-Q_0T\),
\(P=u+vx\), and choose nonzero rational \(t\) with \(t^2\ne v\). Set
\[
 b_0=(t+v/t)/2,\qquad c=(t-v/t)/2,\qquad
 L=a_0+b_0x,\qquad
 H=\frac{L^2-xP}{c^2Q_0^2}.
\]
Since \(b_0^2-v=c^2\), the polynomial \(H\) is monic quadratic and
\(H(g)=(a_0/(Q_0c))^2\). At its two roots the conic has the supplied
coordinate \(Y=L\). Choose a nonzero rational scalar \(M\) and a monic
polynomial \(D\) of degree \((d-2)/2\), where \(d\ge4\) is even. Define
\[
 B=ML+DH,\qquad f=M^2Q_0^2c^2+2MLD+HD^2.
\]
Then \(f\) is monic of degree \(d\), and exactly
\[
 B^2-M^2xP=fH,\qquad
 f(g)=\left(MQ_0c+\frac{a_0}{Q_0c}D(g)\right)^2.
\]
The equality is checked by `quadratic_cofactor_completion`. Choose
\(a_0\ne0\) and prescribe
\[
 D(g)=\frac{Q_0c}{a_0}
       \left(\frac{Nz}{Q_0^{d/2}}-MQ_0c\right).
\]
A monic polynomial of the stated positive degree with this rational
value is immediate. Thus \(Q_0^d f(g)=(Nz)^2\) is attained, together
with the exact conic square identity.

Suppose all the displayed denominators and \(a_0,M,c\) are units at
primes of \(N\). The same derivative calculation gives
\[
 \frac{B(g)}{NzM}=\frac{a_0}{McQ_0^{d/2+1}},\qquad
 Q_0^{d-1}f'(g)=R^{-1}\pmod N
 \quad\Longleftrightarrow\quad
 \left(\frac{a_0}{McQ_0^{d/2+1}}\right)^2=Ru\pmod N.
\]
In the two-square variant \(u=S/R\), this is a public square root of
\(S\). The quadratic cofactor and the prescribed value are acquired
by rational arithmetic. A source for the derivative condition, with
irreducibility and the required private-root law, remains to be constructed.

**Can a nonunit denominator remove the twisted-root condition?** Take \(N=pq\) for distinct primes, \(d\ge1\), \(g=r/Q_0\in\mathcal O_N\), and a monic \(f\in\mathcal O_N[T]\) of degree \(d\). Suppose \(Q_0,z,R\) are \(N\)-units and
\[
 f(g)=N^2z^2/Q_0^d,\qquad Q_0^{d-1}f'(g)\equiv R^{-1}\pmod N.
\]
Let \(B,P,H\in\mathcal O_N[T]\) satisfy \(B^2-M^2(r-Q_0T)P=fH\). First take a nonzero scalar \(M=N^a m\) with \(a\ge0\) and \(m\in\mathcal O_N^\times\). Start at \(g\bmod N^2\). Since \(f(g)\equiv0\bmod N^2\) and \(f'(g)\) is a unit modulo \(N\), Newton lifting using modular inverses gives \(x\equiv g\bmod N^2\) with \(f(x)\equiv0\bmod N^{2a+3}\). Reduction of Taylor's formula modulo \(N^3\) gives
\[
 \frac{x-g}{N^2}\equiv-\frac{z^2}{Q_0^d f'(g)}
 \equiv-\frac{z^2R}{Q_0}\pmod N,\qquad
 \frac{(r-Q_0x)P(x)}{N^2}\equiv z^2 RP(g)\pmod N.
\]
Evaluating the certificate at \(x\) now yields
\[
 B(x)^2\equiv N^{2a+2}m^2z^2 R P(g)\pmod{N^{2a+3}}.
\]
At both \(p\) and \(q\) this forces \(v_p(B(x)),v_q(B(x))\ge a+1\). Thus \(c=B(x)/(N^{a+1}mz)\) belongs to \(\mathcal O_N\) and \(c^2\equiv R P(g)\bmod N\). Computing \(B(x)\) modulo the displayed precision suffices to obtain \(c\bmod N\) by exact division of a representative and inversion of \(mz\). For arbitrary nonzero \(M\in\mathcal O_N\), remove the largest power of \(N\) dividing its numerator in lowest terms. The remaining numerator either gives a proper gcd with \(N\) or yields the unit \(m\). The modulus uses \(O(\log N+\log(1+|\operatorname{num}M|))\) bits.

**What if \(M\) is a polynomial vanishing at \(g\)?** Assume \(M\in\mathcal O_N[T]\) is nonzero and coprime to \(f\) over \(\mathbb Q\). Clear coefficient denominators with positive integers \(s,t\) coprime to \(N\). For \(F=sf,\ G=tM\), an integral Bézout identity gives \(UF+VG=D\) with \(U,V\in\mathbb Z[T]\) and \(D=\operatorname{Res}(F,G)\ne0\). Set \(L=\lfloor\log_N|D|\rfloor\) and lift the same branch to precision \(N^{2L+3}\). If \(N^{L+1}\) divided \(M(x)\) in \(\mathcal O_N\), evaluating the identity would give \(N^{L+1}\mid D\), contradicting the choice of \(L\). Hence \(M(x)=N^a m\) with \(a\le L\) and \(N\nmid m\) in \(\mathcal O_N\). A gcd on the numerator of \(m\) gives a proper factor or proves that \(m\) is an \(N\)-unit. In the latter case the scalar proof applies to the **evaluated** identity with this \(m\). All coefficient denominators used in modular evaluations are prime to \(N\). For rational \(B,M\) one can first multiply both by a common integer denominator \(b_0\) and replace \(H\) by \(b_0^2H\). Monicity of \(f\) ensures that the resulting exact quotient belongs to \(\mathcal O_N[T]\).

The required modulus has \(O(\log |D|+\log N)\) bits. If \(S\) counts the written bits of the numerators and denominators of \(f,M\), the cleared coefficients have \(O(S)\) bits. For \(j=d+\deg M\), the Sylvester determinant gives \(\log(1+|D|)=O(j(S+\log(2+j)))\) by Hadamard's inequality. The resultant, simple-root lift and evaluations therefore have polynomial bit cost in the dense input lengths, including \(B,P\), the written lengths of the anchor scalars, and \(\log N\). A nondegeneracy hypothesis is essential for a finite denominator bound. Taking \(M=f\), \(B=0\), \(H=-f(r-Q_0T)P\) satisfies the polynomial identity on every input and yields no denominator on the lifted branch.
