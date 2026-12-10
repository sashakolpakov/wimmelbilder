# Conductor exponents and square-zero order repairs

Two explicit inputs suffice to lift a class-group annihilator through an order inclusion: a factored integer supported on all relevant conductor primes, or a supplied square-zero description of the finite quotient. The second case occurs in the native equation order after a supplied cube divisor of one polynomial value is used to construct an overorder. Its kernel is killed by the cube divisor's base \(C\), without factoring \(C\). These are conversions from stated inputs; they do not acquire a maximal order, a conductor factorization, or a class-number scalar.

The native repair and its sharpened exponent arose in paired discussion with the companion conductor audit. The argument below is self-contained and concerns ordinary Picard groups of invertible ideals, without positivity or involution conditions.

## 1. The finite quotient controls the kernel

Let \(O\subseteq A\) be orders in the same degree-\(d\) number field, and let \(\mathfrak f\ne0\) be an ideal of \(A\) contained in \(O\). Put
\[
 R=A/\mathfrak f,\qquad S=O/\mathfrak f\subseteq R.
\]
If an integer \(E\ge1\) annihilates \(R^\times/S^\times\), then
\[
 E\,\ker\bigl(\operatorname{Pic}(O)\longrightarrow
                         \operatorname{Pic}(A)\bigr)=0.           \tag{1}
\]
Consequently any supplied annihilator \(M\) of \(\operatorname{Pic}(A)\) gives the annihilator \(ME\) of \(\operatorname{Pic}(O)\). This is the ordinary-ideal specialization of the change-of-order sequence in [Kopp–Lagarias, Theorem 6.5 and §6.4](https://gskopp.com/wp-content/uploads/2024/12/rayclassgroupsrayclassfields_kopplagarias.pdf#page=33); the needed implication has the following direct proof.

Take an invertible fractional \(O\)-ideal \(J\) with \(JA=\alpha A\), and replace it temporarily by \(\alpha^{-1}J\). Thus \(JA=A\), so \(J\subseteq A\). Moreover
\[
                         \mathfrak fJ=\mathfrak f.              \tag{2}
\]
Indeed the left side is an \(A\)-module because \(\mathfrak f\) is an \(A\)-ideal, and multiplying \(JA=A\) by \(\mathfrak f\) proves equality. In particular \(\mathfrak f\subseteq J\).

The module \(J/\mathfrak f=J/\mathfrak fJ\) is invertible over the finite ring \(S\). Every invertible module over a finite commutative ring is free of rank one: decompose the ring into its finitely many local factors and choose a generator in each. Write its image in \(R\) as \(uS\). Since \(JA=A\), this image generates \(R\) as an \(R\)-ideal, so \(u\in R^\times\). The same argument applies to every power \(J^n\); reduction of products gives
\[
                         J^n/\mathfrak f=u^nS.
\]
Thus \(u^E\in S^\times\) implies \(J^E/\mathfrak f=S\), and hence \(J^E=O\). Restoring the original normalization proves the stronger identity
\[
             JA=\alpha A\quad\Longrightarrow\quad
                         J^E=\alpha^E O.                       \tag{3}
\]
In (3), the \(A\)-principalizer \(\alpha\) is supplied. The proof does not find a principalizer merely from the knowledge that a class is killed by \(M\).

## 2. A multiplier from supplied prime support

Suppose a positive integer \(c\) with
\[
                              cA\subseteq O                    \tag{4}
\]
and its complete prime factorization are supplied. Define
\[
 E(c,d)=\prod_{p^a\parallel c}
          \left(p^{ad}\prod_{j=1}^{d}(p^j-1)\right),\qquad
 E(1,d)=1.                                                       \tag{5}
\]
Then \(E(c,d)\) annihilates \((A/cA)^\times\), so (1) applies with \(\mathfrak f=cA\).

For the proof, \(A/p^aA\) has \(p^{ad}\) elements. Its quotient by the Jacobson radical is a product of finite fields \(\mathbb F_{p^f}\) with \(f\le d\). The unit group of that quotient is killed by \(\prod_{j\le d}(p^j-1)\). The kernel of the unit reduction is \(1+\operatorname{Jac}(A/p^aA)\), a \(p\)-group of order at most \(p^{ad}\), so the additional factor \(p^{ad}\) kills it. Chinese remaindering over the supplied primes proves (5). This proof works for any order \(A\); it does not require its local residue fields to be computed.

The output has
\[
                         \log E(c,d)=O(d^2\log(2c)).             \tag{6}
\]
It is therefore constructed in polynomial time in the written input, including \(d\), \(\log c\), and the supplied factorization. No factorization of \(p^j-1\) or finite-field discrete logarithm is needed.

In particular, let \(A=O_K\). The integer
\[
                             c=|\operatorname{disc}(O)|         \tag{7}
\]
always satisfies (4). To see this without a maximal-order basis, use an integral basis of the additive lattice \(O\) and its trace Gram matrix. For every \(\beta\in O_K\), all pairings \(\operatorname{Tr}(\beta b_i)\) are integers. The adjugate matrix then shows \(c\beta\in O\). Thus a supplied factorization of (7), together with a maximal-class-group annihilator \(M\), gives the original-order annihilator \(M E(c,d)\). Merely knowing the integer (7) does not supply its factorization. A certified prime-support list is also enough: division of \(c\) by those listed primes recovers all the required exponents.

## 3. A factorization-free nilpotent quotient

There is a different positive input. Suppose a supplied ideal \(I\subseteq R\) is nilpotent and satisfies
\[
                              R=S+I.                            \tag{8}
\]
Then
\[
                         R^\times=S^\times(1+I).               \tag{9}
\]
Indeed if \(r=s+i\) is a unit, then \(s=r-i\) is a unit in \(R\), because \(r^{-1}i\) is nilpotent. Multiplication by \(s\) on the finite subring \(S\) is injective, hence surjective, so \(s\in S^\times\). This proves (9).

The bijection \(i\mapsto1+i\) shows that \(|I|\) kills \(1+I\), by Lagrange's theorem. Its order is obtained from the additive Smith normal form, without factoring the characteristic. More sharply, if
\[
                              I^2=0,\qquad CR=0,                \tag{10}
\]
then
\[
                         (1+i)^C=1+Ci=1
\]
for every \(i\in I\). Equations (1) and (9) therefore permit the multiplier \(E=C\).

For explicit finite additive presentations and multiplication tables, the identities (8) and (10) are checked by integer linear algebra and multiplication on generators. This is a supplied nilpotent structure, not a general algorithm for computing an exponent of an arbitrary finite ring's entire unit group. The distinction also appears in [Lenstra–Silverberg, Theorem 1.4 and Theorem 11.6](https://arxiv.org/pdf/1509.02612v4#page=2): their finite-ring result takes a nilpotent ideal as input and computes the group \(1+I\). Their algorithm for roots of unity in an order concerns characteristic-zero orders; it is not by itself an all-unit exponent algorithm for every finite quotient.

## 4. A native cube divisor gives the exponent \(C\)

Use the native field polynomial from the [absolute-unit source](all-absolute-unit-residues-at-a-ramified-nonmonic-parameter.md):
\[
 \Phi(y)=1+N(y+k)\prod_{i=1}^{h-1}(y-b_i^2),\qquad
 b_i=2i-1,\quad B=\prod_i b_i,\quad d=2h,
\]
where \(h\) is odd. Assume its acquired field and parameter guards, in particular that
\[
 \mu(T)=(T-1)^d\Phi\!\left(\frac{(T+1)^2}{(T-1)^2}\right)
\]
is monic and irreducible. Put \(O=\mathbb Z[U]\), where \(\mu(U)=0\), and \(A_0=1+NkB^2\). Direct evaluation gives
\[
                    \mu(-1)=2^d A_0,\qquad
                    \mu'(-1)=-h\,2^d A_0.                     \tag{11}
\]

The supplied-square construction in the [scalar-annihilator note, §6](regulator-bounds-and-class-number-annihilators-from-scalar-intervals.md) constructs a strict overorder from \(C^2\mid A_0\). Strengthen its input to a supplied integer
\[
                             C>1,\qquad C^3\mid A_0.             \tag{12}
\]
Polynomial division at \(-1\) gives
\[
 \mu(T)=(T+1)^2G(T)+C^2H(T),\qquad
 H(T)=\frac{2^d A_0}{C^2}\bigl(1-h(T+1)\bigr),                  \tag{13}
\]
where \(G\in\mathbb Z[T]\) is monic of degree \(d-2\), and now \(H\in C\mathbb Z[T]\). Set
\[
 \gamma=\frac{(U+1)G(U)}{C},\qquad
                 \gamma^2=-G(U)H(U)\in CO.                     \tag{14}
\]
It follows that
\[
                              O'=O+O\gamma                      \tag{15}
\]
is an integral order, closed under multiplication, with \(CO'\subseteq O\). In the rational power basis the leading coefficient of \(\gamma\), of degree \(d-1\), is \(1/C\). Thus \(\gamma+O\) has exact additive order \(C\), and \(O'\ne O\).

Take \(\mathfrak f=CO'\), \(R=O'/CO'\), \(S=O/CO'\), and \(I=R\bar\gamma\). Equations (14)–(15) give
\[
                           R=S+I,\qquad I^2=0,\qquad CR=0.
\]
The square-zero result proves
\[
 C\,\ker\bigl(\operatorname{Pic}(O)\to\operatorname{Pic}(O')\bigr)=0.
                                                                    \tag{16}
\]
In particular, a supplied annihilator \(M\) of \(\operatorname{Pic}(O')\) gives \(MC\) for \(\operatorname{Pic}(O)\). For an invertible \(O\)-ideal \(J\) with supplied equality \(JO'=\alpha O'\), the exact output certificate is
\[
                                J^C=\alpha^C O.                 \tag{17}
\]
A binary power expression for \(\alpha^C\) has polynomial written length; no polynomial bound is asserted for fully expanded coordinates of that power.

All acquisition in (13)–(16) is polynomial in the written field data and \(\log C\). Compute \(O'\) by HNF from
\[
             1,U,\ldots,U^{d-1},\ \gamma,U\gamma,\ldots,U^{d-1}\gamma.
\]
Their coordinates, the order index, and the finite quotient presentations have polynomial bit length. Checking (12) requires integer division, not a factorization of \(C\).

The input (12) can also be deliberately retained in the native parameter register. Given an odd prime \(\ell\nmid NBq\), impose \(k\equiv-(NB^2)^{-1}\pmod{\ell^3}\), the already acquired irreducibility register modulo \(q\), and \(k\equiv3\pmod4\). CRT gives a positive \(k\le4q\ell^3\), within the original source's permitted positive lifts, and \(C=\ell\) satisfies (12). This preserves the acquired field register and has polynomial written height. It does not locate an unknown cube divisor of a previously held parameter.

Neither (15) nor (16) declares \(O'\) maximal. An arbitrary maximal-class-number multiple cannot be substituted for the required annihilator of \(\operatorname{Pic}(O')\) without accounting for the remaining order change. The two paid conversions here are precisely (5), from supplied complete prime support, and (16), from the supplied native cube divisor. They do not infer a full conductor exponent from a test of only its 2-primary part.
