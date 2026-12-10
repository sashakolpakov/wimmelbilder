# Paired quartic points with a new rational half

After fixed small-prime gcd checks, a deterministic construction acquires two independent rational points on one negative quartic and a rational half of their elliptic sum outside the subgroup they generate. Its coordinates have O(log N) bits. After including rational two-torsion, the CRT certificate in Section 6 proves that adding the half enlarges the subgroup by index two and completes its dyadic saturation. The three constructed quartic points have global positive marks modulo the original odd input. The result supplies points and a new division step; it supplies no useful mixed-sign incidence or ideal-class conclusion.

The paired-point proposal and the rationalization of the varying ratio arose in the paired discussion. This note records the exact maps, their reduction guards and their costs. The already-reviewed [quartic group-operation note](quartic-group-operations-and-marked-principal-powers.md) supplies background; the identities needed here are proved below.

## 1. Two points on the same quartic

Let \(a,c\) be distinct positive rational numbers, and put
\[
 S=a^2+c^2,\qquad R=a^2-c^2,\qquad \Delta=RS.
\]
For a nonzero rational \(u\), define
\[
 b_1=u+\Delta/u,\quad b_2=\Delta/u-u,\quad
 D=\frac{(u^2-R^2)(u^2-S^2)}{u^2}.                    \tag{1}
\]
Then \(b_1^2-4a^4=b_2^2-4c^4=D\). Require \(D\ne0\). When an imaginary quadratic interpretation is wanted, additionally require \(D<0\).

On \(E_D:Y^2=X^3-DX\), write
\[
 \Phi(A,B)=(B+2A^2,\ 2A(B+2A^2)),\qquad B^2=4A^4+D.
                                                               \tag{2}
\]
The two acquired points \(P_1=\Phi(a,b_1)\), \(P_2=\Phi(c,b_2)\) have
\[
 X_1=\frac{(u+R)(u+S)}u,\qquad
 X_2=\frac{(u+R)(S-u)}u,\qquad
 \frac{X_1}{X_2}=\frac{u+S}{S-u}.                     \tag{3}
\]
All expressions in (3) are defined on this nondegenerate chart. For example, \(X_i=0\) would force \(D=0\).

Let \(N>1\) be odd. For any rational expression reduced modulo \(N\), require its denominator to be coprime to \(N\); require \(a,c,u\) to be units as well. If \(N\mid D\), the normalized marks of these two quartic points are
\[
 r_1=\frac{b_1}{2a^2},\qquad r_2=\frac{b_2}{2c^2},
 \qquad r_i^2=1\pmod N.                              \tag{4}
\]
Here and below, divisibility of a rational number with denominator prime to \(N\) means vanishing of its reduction. In particular, \(u=R\bmod N\) gives \((r_1,r_2)=(1,1)\), while \(u=S\bmod N\) gives \((1,-1)\). The other two global branches give the corresponding global sign reversals. Any mixed root in (4) is checked by a gcd before further operations.

This pairing alone does not assert independence. Generic squareclasses can certify independence in the one-parameter family, and a separate CRT specialization can retain that certificate; that is distinct from the half-surface below.

## 2. The exact two-square test for a half of the sum

Put \(r=a-c\), \(s=a+c\), and \(W=S^2-u^2\). The chord formula gives
\[
 \begin{aligned}
 X(P_1+P_2)&=\frac{r^2W}{u^2},&
 Y(P_1+P_2)&=\frac{rW(u^2-r^2S)}{u^3}.                \tag{5}
 \end{aligned}
\]
For \(P_1-P_2\), replace \(r\) by \(s\) in (5). To verify (5), the addition slope is \(s+rS/u\); its square minus \(X_1+X_2\) is \(r^2W/u^2\), and substitution into the ordinate formula gives the displayed \(Y\).

The elementary half identity is
\[
 [2]\Phi(V,2UV)=\bigl(U^2,\ U(2V^2-U^2)\bigr),
 \qquad D=4V^2(U^2-V^2),                              \tag{6}
\]
when the denominators and nonzero coordinates in this chart are valid. Indeed, the doubling tangent at \(\Phi(V,2UV)\) has slope \(U+2V\); direct substitution gives (6).

Consequently, a rational half of a good nonzero point \((X,Y)\) is tested by taking both signed rational roots \(U^2=X\), then testing
\[
                         V^2=(U^2+Y/U)/2.             \tag{7}
\]
Every half in this chart is obtained this way; conversely, each result is verified by (6). The tests are exact rational square tests with polynomial bit cost in the written point. There is no numerical search over elliptic points in this statement.

For (5), the first condition is \(W=w^2\). For \(U=rw/u\), the second condition becomes
\[
 V^2=\frac{w(w+2ac)}{2(S+w)}.                         \tag{8}
\]
The other sign of \(U\) gives \(w(w-2ac)/(2(S-w))\). Their product is \(D/4\); in the imaginary case they cannot both be positive.

Parametrize the first square by
\[
 u=S\frac{v^2-1}{v^2+1},\qquad
 w=\frac{2Sv}{v^2+1}.                                \tag{9}
\]
Then (8) is equivalent to
\[
                   y^2=2v(v^2+1)(av+c)(cv+a).        \tag{10}
\]
More precisely, \(V=y/((v^2+1)(v+1))\). For fixed distinct positive \(a,c\), the polynomial on the right of (10) has five distinct roots over the algebraic closure; its smooth projective double cover has genus two. This is only the fixed-\(a,c\) fiber. It is not an obstruction when \(a/c\) is allowed to vary.

## 3. Rationalizing the ratio acquires a written half

Set \(z=a/c\), \(F=v^2+1\), and replace \(y\) in (10) by \(c y_0\). The remaining equation is the conic
\[
                  y_0^2=2vF(vz+1)(z+v).             \tag{11}
\]
It has the rational point \(z=-v,y_0=0\). Intersecting with \(y_0=Ft(z+v)\) gives
\[
 H=Ft^2-2v^2,\qquad
 z=\frac{v(2-Ft^2)}H,\qquad
 y_0=Ft(z+v).                                       \tag{12}
\]
Thus rational \(c,v,t\) give rational \(a=cz\), then the two points of (1), and a written half
\[
 V=\frac{2cvt(1-v)}H,\quad
 U=\frac{2cv(2v-Ft^2)}{H(v-1)},\quad
 B_*=2UV,\quad Q=\Phi(V,B_*).                         \tag{13}
\]
Equations (5)--(12) prove \([2]Q=P_1+P_2\). They also give
\[
 D=\frac{64c^4v^4t^2(1-t^2)(4v^2-F^2t^2)}{H^4}
   =4V^2(U^2-V^2).                                  \tag{14}
\]

A convenient open chart requires \(c,v,t,H,v^2-1\) nonzero, \(a\ne0\), \(a\ne c\), and \(D\ne0\). For positive \(a,c\) and \(D<0\), impose those real inequalities explicitly. All these are exact rational tests. This chart is sufficient, not a claim to parametrize every degenerate or alternative half.

The construction uses a fixed number of rational operations of fixed degree. If the input parameters have total binary length \(B\), every displayed coordinate has \(O(B)\) binary length, with absolute constants. If integral quartic data are desired, a common positive integer \(L\) divisible by the finitely many coordinate denominators makes
\[
 (a,c,U,V)\mapsto L(a,c,U,V),\quad
 (b_1,b_2,B_*,u)\mapsto L^2(b_1,b_2,B_*,u),\quad D\mapsto L^4D
\]
integral after including the denominator of \(D\) as well. This still has polynomial written height. For reduction modulo \(N\), choose such denominators only when they are units modulo \(N\); a proper gcd is already a factor, and a denominator divisible by all of \(N\) is not inverted.

This scaling does not prove that the resulting quartic coefficients define invertible ideals with the displayed exact orders in one fixed equation order. That requires separate primitivity, coprimality and order checks. The contractor here supplies rational or integral points and their verified half.

## 4. Marks and the public branch calculation

On a reduction chart where \(c,v,t,H,F,v^2-1,z\) and all written denominators are units modulo odd \(N\), suppose \(N\mid D\). The half in (13) is eligible and its normalized mark is
\[
 \rho=\frac{B_*}{2V^2}=\frac UV
      =\frac{Ft^2-2v}{t(v-1)^2}.                    \tag{15}
\]
In particular,
\[
 \rho-1=\frac{(t-1)(Ft+2v)}{t(v-1)^2},\qquad
 \rho+1=\frac{(t+1)(Ft-2v)}{t(v-1)^2}.               \tag{16}
\]
No field root or large elliptic coordinate is needed to compute these residues.

The four factors \(t-1,t+1,Ft-2v,Ft+2v\) cannot vanish in pairs modulo a prime of \(N\) on this chart. For the cross pairs, simultaneous vanishing would force \(v-1\) or \(v+1\) to vanish modulo that prime; the remaining pairs differ by a unit. It follows from (14) that each full prime-power divisor \(p^e\Vert N\) divides exactly one of those four factors. This retains the squareful modulus, not just its radical.

A proper gcd of any of the four written factors with \(N\) already gives a factor. If none is proper, one branch holds on all of \(N\), and (16) gives a global sign. Specifically, \(t=1\) and \(Ft=-2v\) give \(\rho=1\); \(t=-1\) and \(Ft=2v\) give \(\rho=-1\). A mixed half-mark therefore has an immediate written-parameter gcd readout. There is no estimate here for how often a parameter sampler reaches such a branch assignment.

The original plus-plus branch \(u=R\) in (9) forces \(v^2=a^2/c^2\). A mixed value of \(cv/a\) is likewise already checked by a gcd. Choosing this first root globally still does not by itself make the second radicand (8) a rational square; (12) is an actual extra construction that supplies it.

## 5. An integral, small-height specialization for every eligible input

Here is a concrete positive source, not merely a rationality assertion. Assume \(N>1\) is odd and \(\gcd(N,15)=1\). The excluded small primes are checked directly. Put
\[
 B=16N+1,\qquad q=B-N,\qquad v=2,\qquad t=q/B,
\]
and define
\[
 \begin{aligned}
 a&=10q^2-4B^2,& c&=8B^2-5q^2,\\
 b_1&=8(25q^4-12q^2B^2-4B^4),&
 b_2&=2(25q^4+48q^2B^2-64B^4),\\
 V&=4Bq,& U&=4(5q^2-4B^2),&
 B_*&=32Bq(5q^2-4B^2).
 \end{aligned}                                                  \tag{17}
\]
These are precisely (12)--(13), with the paired value
\[
                         u=3(25q^4-32q^2B^2+16B^4).
\]
In particular, all three quartic points are integral and
\[
 b_1^2-4a^4=b_2^2-4c^4=B_*^2-4V^4=D,\qquad
 [2]\Phi(V,B_*)=\Phi(a,b_1)+\Phi(c,b_2).                \tag{18}
\]
Since \(15/16<t<1\), one has \(a>c>0\), \(0<U/V<1\), and \(D<0\). The discriminant is nonzero, and \(D\) is not a rational square. The coordinates \(a,c,U,V\) are \(O(N^2)\), the \(b\)-coordinates are \(O(N^4)\), and \(D=O(N^8)\). Their construction and all fixed-degree verification have polynomial bit cost in \(\log N\).

Modulo \(N\), the coordinates in (17) are
\[
 (a,c,b_1,b_2,V,U,B_*)=(6,3,72,18,4,4,32).
\]
Thus \(N\mid D\), all required quartic coordinates are units, and all three marks are \(+1\). The chart guards also hold: \(F=5\), \(H=-3\bmod N\), \(v^2-1=3\), and \(z=2\bmod N\).

This is a paid same-curve paired-point and half supplier. It does not assert independence of these particular points or useful mixed marks. The fixed-\(a,c\) genus-two condition, the rational varying-ratio surface, and the marked branch calculation are separate statements. Their combination identifies exactly what this construction acquires and what useful-incidence input remains unproved.
## 6. A certified independent pair and its genuine index-two enlargement

A small CRT modification of Section 5 certifies more: the two original points are independent, and their written half is outside the subgroup they generate. This is distinct from merely displaying a half of an already even multiple.

First test the individual primes \(3,5,7,11,13\) against the odd input \(N\). A proper gcd gives a factor; the finitely many cases in which the whole input is one of these primes are recognized. Work on the remaining inputs, where all five primes are units. Put
\[
 Q_0=(7\cdot11\cdot13)^2,\qquad B=16NQ_0+1.
\]
Use CRT to obtain the unique \(k\in[0,Q_0)\) satisfying
\[
 Nk=-6\pmod{49},\qquad Nk=-11\pmod{121},\qquad
 5Nk=-4\pmod{169}.                                    \tag{19}
\]
The inverted coefficients are units, and the first condition excludes \(k=0\). Now use all the formulas in (17), but with
\[
                         q=B-Nk,\qquad t=q/B.
\]
Again \(15/16<t<1\), \(B=q=1\bmod N\), and every height, negativity, unit and global-positive-mark conclusion of Section 5 holds. Since \(Q_0\) is fixed, the full construction still costs polynomially in \(\log N\). It does not enumerate an interval of length \(N\).

Let \(T_0=(0,0)\in E_D(\mathbb Q)\), and retain \(Q=\Phi(V,B_*)\) for the written half. For the elementary squareclass homomorphism
\[
 \delta:E_D(\mathbb Q)\longrightarrow\mathbb Q^\times/
                  \mathbb Q^{\times2},\quad
 \delta(P)=X(P),\quad \delta(T_0)=-D,\quad\delta(O)=1,
\]
the three squareclasses here have the following representatives:
\[
 \begin{aligned}
 \delta(P_1)&=(5q-4B)(5q+4B),\\
 \delta(Q)&=2Bq(q+B)(5q-4B),\\
 \delta(T_0)&=-(q-B)(q+B)(5q-4B)(5q+4B).              \tag{20}
 \end{aligned}
\]
Indeed,
\[
 \begin{aligned}
 X(P_1)&=16q^2(5q-4B)(5q+4B),\\
 X(Q)&=32Bq(q+B)(5q-4B),\\
 D&=(32Bq)^2(q-B)(q+B)(5q-4B)(5q+4B).
 \end{aligned}
\]
The homomorphism assertion follows directly from the chord equation: the product of the three nonzero intersection \(X\)-coordinates is a rational square, and a line through \(T_0\) gives the value \(-D\). Tangency, reflection and inverse pairs give the same identity. In particular, \(\delta(2P)=1\).

Because \(B=1\) modulo each auxiliary prime square, (19) gives
\[
 q=7\pmod{49},\qquad q-B=11\pmod{121},\qquad
 5q+4B=13\pmod{169}.
\]
All other relevant factors in (20) are units at the indicated prime. Thus the exact valuation-parity rows are
\[
 \begin{array}{c|ccc}
        &P_1&Q&T_0\\ \hline
 7      &0&1&0\\
 11     &0&0&1\\
 13     &1&0&1
 \end{array}.                                                   \tag{21}
\]
This invertible matrix is an explicit certificate; no other factorization is used.

Since \(D<0\) is nonsquare, \(E_D(\mathbb Q)[2]=\{O,T_0\}\). If
\(nP_1+mQ+eT_0=O\), where \(e\in\{0,1\}\), (21) forces \(n,m\) even and \(e=0\). Dividing the relation by two gives a rational two-torsion point; applying (21) again and iterating forces \(n=m=0\). Hence
\[
 H'=\langle P_1,Q,T_0\rangle
                   \simeq\mathbb Z^2\oplus\mathbb Z/2\mathbb Z.
\]
The same parity argument proves that \(H'\) is 2-saturated in the whole rational point group: if \(2R\in H'\), its two free coefficients are even and its \(T_0\)-coefficient is zero, so \(R\) differs from the corresponding known element by \(O\) or \(T_0\).

Finally, (18) says \(P_2=2Q-P_1\). Therefore \(P_1,P_2\) are independent, and
\[
 H=\langle P_1,P_2,T_0\rangle\subset H',
 \qquad [H':H]=2,\qquad Q\notin H.
\]
The actual dyadic saturation of this acquired \(H\) in \(E_D(\mathbb Q)\) is exactly the supplied \(H'\). This is a paid, nontrivial rational division step of an independent pair. All its displayed generators still have global positive original-modulus marks; \(T_0\) supplies only the global sign change. No useful-sign incidence or Picard-group interpretation follows from the rank or the index-two enlargement.
