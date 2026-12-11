# Short representations of a signed input from marked prime ratios

11 December 2026. An acquired marked prime ratio supplies a short representation of a computable signed copy of the input by an indefinite binary form. The construction works at full native prime powers and preserves its supplied root. An independent constructor of any rational point from the public equation alone would instead give a factoring receiver. These are different interfaces.

Let \(N>1\) be odd and nonsquare. Let \(r,t\) be distinct primes, both \(3\bmod8\), coprime to \(N\), with \(2\max(r,t)<N\). A supplied unit \(X\) satisfies
\[
                               X^2=r/t\pmod N.               \tag{1}
\]
For the probabilistic receiver, \(X\) is uniform on its full root fiber conditional on all public data. The exact prime-neighbor source supplies such data with \(r,t\in[T,2T]\), \(T=\lfloor\sqrt N/16\rfloor\), at all native prime powers. Its public record excludes private half-classes, multipliers and internal traces.

## 1. A uniquely determined public sign

The promise (1) gives \((r/N)=(t/N)\). Quadratic reciprocity, with \(r,t=3\bmod4\), implies
\[
                 \chi:=(N/r)=(N/t),\qquad
                 \delta:=(t/r)=-(r/t).
\]
These signs are computed at known primes. Put
\[
                                e=\chi\delta\in\{1,-1\}.      \tag{2}
\]
Then \(eN/t\) is a square modulo \(r\), and \(-eN/r\) is a square modulo \(t\). Compute
\[
                    v^2=eN/t\pmod r,\qquad
                    w^2=-eN/r\pmod t.                       \tag{3}
\]
Because both auxiliary primes are \(3\bmod4\), exponentiation computes these roots deterministically in polynomial bit work. The choices use no private information in \(X\).

The equation to be solved is
\[
                          t a^2-r b^2=eN c^2.                \tag{4}
\]
The sign \(e\) is the unique choice permitted locally at \(r\), since \((-1/r)=-1\). For a primitive nonzero point, \(r\nmid c\): otherwise (4) forces \(r\mid a,b,c\). Similarly \(t\nmid c\). Thus zero denominators do not evade this necessity. At 2 there is no extra obstruction: with \(c\) odd, the four parity-square choices for \(a,b\) give every odd value modulo 8. At infinity the equation is indefinite. The following construction proves global existence without factoring \(N\).

## 2. A short point preserving the supplied mark

Construct the integer lattice
\[
 \Lambda=\{(a,b,c):a=Xb\pmod N,\quad
                   a=vc\pmod r,\quad b=wc\pmod t\}.           \tag{5}
\]
Its index is \(Nrt\). Each modulus imposes one surjective linear congruence, and the moduli are pairwise coprime. Define
\[
 Q=ta^2-rb^2-eNc^2,\qquad G=ta^2+rb^2+Nc^2.
\]
On \(\Lambda\), both \(Q\) and its associated bilinear form are divisible by \(Nrt\). Add the parity condition \(a+b+c=0\bmod2\); since all coefficients and \(Nrt\) are odd, this is exactly that \(Q/(Nrt)\) is even. The new lattice \(\Lambda_2\) has index \(2Nrt\).

In the Euclidean metric associated with \(G\), its covolume is \(2(Nrt)^{3/2}\). The dimension-three Hermite constant \(\gamma_3=2^{1/3}\) gives a nonzero shortest vector with
\[
                                  G\le2Nrt.                 \tag{6}
\]
Every such shortest vector is isotropic. Otherwise \(Q\in2Nrt\mathbb Z\) and \(|Q|\le G\) force \(G=|Q|=2Nrt\). For \(e=1\), \(Q=G\) forces \(b=c=0\), hence \(Nr\mid a\), violating (6). The case \(Q=-G\) forces \(a=0\), hence \(N\mid b\). If \(b\ne0\), then \(G\ge rN^2>2Nrt\); if \(b=0\), the certificates force \(rt\mid c\), also impossible. For \(e=-1\), the negative axis has \(a=c=0\), hence \(Nt\mid b\); the other case has \(b=0\), hence \(N\mid a\), and \(N>2r\) gives the same contradiction.

Thus \(Q=0\). Now \(G\) is twice its single-sign side: \(G=2ta^2\) for \(e=1\), and \(G=2rb^2\) for \(e=-1\). The sharper coordinate bounds are
\[
                       |a|\le\sqrt{Nr},\qquad
                       |b|\le\sqrt{Nt},\qquad
                       |c|\le\sqrt{rt}.                     \tag{7}
\]
All three coordinates are nonzero. For \(c=0\), distinct prime valuations exclude \(ta^2=rb^2\); a zero \(a\) or \(b\) is excluded either by signs or by the valuation at \(r\) or \(t\).

HNF constructs (5), and exact shortest-vector enumeration in fixed dimension after LLL uses polynomial bit work on the integer weighted Gram matrix; compare Cremona–Rusin, Section 2.6. Compute \((b,N)\). Since \(0<|b|<N\), a nonunit gives a proper factor. Otherwise divide all coordinates by their integer content, which is a native unit. The resulting primitive point still satisfies \(a/b=X\pmod N\). This proves a factor-or-preserved-point operation at every native prime power.

In the prime-pool range, \(a,b=O(N^{3/4})\) and \(c=O(N^{1/2})\). Factoring these coefficients, if desired, uses genuinely shrinking inputs below \(N^\alpha\) for any fixed \(\alpha>3/4\) beyond a base cutoff; it is not needed to construct the point. For squarefree inputs satisfying \(p_{\min}>\sqrt{rt}\), in particular the usual balanced prime-pool case, a native prime dividing \(a,b\) would divide \(c\), contradicting \(0<|c|\le\sqrt{rt}<p_{\min}\). Thus there is no gcd exit there: the constructed point retains the supplied orientation.

## 3. Any independent rational point is a root reader

Withhold \(X\), and disclose only \(N,r,t,e\), the prime certificates (3), and other data independent of \(X\) conditional on those labels. Suppose a separate procedure returns any nonzero rational point of (4). Clear denominators and divide the integer coordinates by their common content; charge the actual output length and this arithmetic. No height promise is needed for this receiver.

Check the gcd of each coordinate with \(N\). A proper gcd already factors the input. If none is proper, \(b\) must be a unit. Indeed, otherwise \(N\mid b\); (4) implies every prime dividing \(N\) divides \(a\), and the absence of a proper gcd forces \(N\mid a\). Then \(N\mid c^2\), so the same reasoning forces \(N\mid c\), contradicting primitivity. Consequently
\[
                             Y=a/b\pmod N,\qquad Y^2=r/t.
                                                               \tag{8}
\]
Conditional on all public data and this independently constructed point, the withheld \(X\) remains uniform on the \(2^{\omega(N)}\) roots. Unless \(X=Y\) or \(X=-Y\), at least one of \((X-Y,N)\) and \((X+Y,N)\) is a proper factor. Thus, after prime-power preprocessing and conditional on no earlier direct proper-gcd exit, the exact comparison success probability is
\[
                              1-2^{1-\omega(N)}\ge\tfrac12.     \tag{9}
\]
Direct proper-gcd exits can only increase the overall success probability. If the independent reader succeeds with probability \(\eta\) on the supplied public-data law, it yields factoring probability at least \(\eta/2\), with its runtime, failed attempts, written output and source initialization all charged. Section 2 does not instantiate this reader: its lattice explicitly uses \(X\).

## 4. Two field transfers and their exact norms

In the varying real field \(F=\mathbb Q(\sqrt{rt})\), a point gives
\[
 \alpha=\frac{ta+b\sqrt{rt}}c,\qquad
                         \operatorname{Nm}_{F/\mathbb Q}\alpha=eNt. \tag{10}
\]
The factor \(t\) must not be suppressed. It can be removed by a separate known-prime conic. With \(\delta=(t/r)\), the equation
\[
                         tA^2-rB^2=\delta C^2
\]
has computable local certificates at \(r,t\), and a coefficient equal to \(1\) or \(-1\). The elementary certificate algorithm of Cremona–Rusin, Lemma 2.3, constructs a nonzero solution in polynomial bit work; \(C\ne0\). Set
\[
 \gamma=(tA+B\sqrt{rt})/C,\qquad
 \operatorname{Nm}\gamma=\delta t,\qquad
                         \operatorname{Nm}(\alpha/\gamma)=\chi N. \tag{11}
\]
This is a rational norm identity using only known-prime auxiliary work. It does not authorize modular division by an auxiliary denominator that is a nonunit modulo \(N\), and creates no independent native orientation.

A second transfer holds the ramified field fixed. For a held prime \(t\), restrict the source to one value of \(e\), and put
\[
 K_{e,t}=\mathbb Q(\sqrt{eNt}),\qquad
 \beta=\frac{ta+c\sqrt{eNt}}b,\qquad
 \operatorname{Nm}\beta=tr,\quad
                         \operatorname{Nm}(\beta/t)=r/t.       \tag{12}
\]
The native scalar of \(\beta/t\) is exactly \(a/b=X\), since \(bt\) is a unit after the gcd guard. All varying primes \(r\) in this subbank use the same field. This is an identity for fractional elements; denominators away from \(N\) are retained. Neither fixing the field nor composing these elements removes their inherited marks.

## 5. An unmarked determinant-\(eN\) chart

Keep only the two known-prime certificates and write
\[
 a=vc+rx,\qquad b=wc+ty,\qquad
                  d=\frac{tv^2-rw^2-eN}{rt}\in\mathbb Z.
\]
Equation (4), divided by \(rt\), becomes
\[
                  r x^2-t y^2+2vxc-2wyc+d c^2=0.              \tag{13}
\]
The symmetric matrix
\[
 \begin{pmatrix}r&0&v\\0&-t&-w\\v&-w&d\end{pmatrix}
\]
has determinant \(eN\). With bounded representatives for \(v,w\), its entries are \(O(\sqrt N)\) in the prime-pool range. The displayed change of variables is invertible over \(\mathbb Q\). Hence any independent nonzero rational point on this public ternary chart is also the reader of Section 3. The determinant and solvability do not acquire that reader: the paid construction used the additional native certificate in (5).

## 6. A finite example

Take
\[
 N=4\,028\,033=2003\cdot2011,\quad T=125,\quad
 r=131,\quad t=139,\quad e=-1.
\]
The known-prime certificates may be chosen \(v=41\), \(w=80\); the coefficient \(d\) in (13) is \(188\). Two positive primitive points are
\[
 (a,b,c)=(303,358,1),\qquad (843,1234,5).
\]
Both satisfy \(139a^2-131b^2=-4\,028\,033c^2\). Their native ratios are \(348797\) and \(2810484\), and the gcds of their difference and sum with \(N\) are respectively \(2003\) and \(2011\).

The first point is \((x,y,c)=(2,2,1)\) in chart (13). The second positive-\(a\) point uses the opposite certificate at \(r\); replacing \(a\) by \(-843\) puts it in the same chart, at \((-8,6,5)\), with native ratio \(1217549=-2810484\bmod N\). This changes only the global sign for the comparison. These identities were selected by a finite search and checked exactly; they give no asymptotic sampling rate.

## 7. Provenance and the remaining operation

The input contract comes from the separately developed *Marked prime neighbors and exactly conditioned prime tuples at all native supports*: its private half-class and full-power analysis supplies the protected prime-ratio fiber, rather than a uniformity inference from a public square. The certificate lattice, parity and Hermite method adapt *Short conic certificates and preserved CRT orientations*. General certificate-based conic solving, including the elementary coefficient-\(\pm1\) case used in (11), is classical; see [Cremona–Rusin, “Efficient solution of rational conics”](https://johncremona.github.io/papers/conics.pdf), Lemma 2.3 and Sections 2.2 and 2.5.

The present combination supplies a uniform public sign from the actual prime-ratio source, an explicit short terminal valid at all native powers, the fixed ramified-field transfer (12), and a precise independent-point receiver. Its constructed point preserves the supplied root. Acquiring an independent point or an equivalent orientation-changing operation at total \(L_N[1/4,O(1)]\) cost remains unresolved; no all-input factoring algorithm at that cost is asserted.
