# Numerical images and Jacobi signs of a shared idempotent shell

Alexander Kolpakov — Thanksgiving 2026

Let an odd integer \(n>1\) be given without its prime factorization. The squared amplitudes of \(x\mapsto\gcd(x,n)\) and its shift by one induce on their shared physical label the law
\[
 P_k(x)=Z_k^{-1}\gcd(x(x-1),n)^{2k},\qquad x\in\mathbb Z/n,\quad k\ge1.
\]
The case \(k=1\) already favors labels that give proper divisors. Nevertheless, every prime-power component where the sampled label differs from both 0 and 1 can be drawn, together with its actual residue and factorization, in expected polynomial time. This gives entire numerical images such as \(x(x-1)\bmod n\). A reciprocal involution supplies an additional unmasked Jacobi orientation bit jointly with a full invariant numerical residue. For two distinct primes the same conclusions hold for the squared product of two translated Ramanujan columns. In that law, general shifted Jacobi tests lead to the classical quadratic-residuosity decision problem. All bit costs below are polynomial in \(\log n\), the numerical power \(k\), and the written observable data unless another cost is stated.

## The complete local defect record

Write \(d=r^e\parallel n\) for a full prime-power component and \(v=\min(e,v_r(x(x-1)))\). The joint law factors in CRT coordinates. The total unnormalized masses in one component are
\[
 w_0=(r-2)r^{e-1},\quad
 w_v=2(r-1)r^{e-v-1}r^{2kv}\quad(1\le v<e),\quad
 w_e=2d^{2k}.
\]
The top level consists of precisely the two equally weighted residues 0 and 1. Call the component defective if \(v<e\). Its probability \(\delta_r=1-w_e/\sum_v w_v\) is strictly less than \(1/r\). Indeed, at \(k=1\) the sum is \(d[1+2(r+1)(d-1)/r]\), and hence the ratio of lower to top mass is \(1/r-(1+2/r)/(2d)<1/r\). Every lower-to-top term decreases as \(k\) increases.

Draw a uniform \(U\bmod n\) and trial-divide \(\gcd(U,n)\) completely. Its distinct prime indicators are independent with probabilities \(1/r\). The largest candidate that trial division needs is no greater than the sum of the primes dividing this gcd; including unit overhead, its expectation is at most \(1+\omega(n)\). Strip the full power of each discovered prime from a copy of \(n\) to find \(e\). Keep the component with rational probability \(r\delta_r\). These independent choices produce exactly the true set of defects.

For a kept component choose its lower level in proportion to \(w_v\). At level zero take a uniform residue different from 0 and 1 modulo \(r\), and a uniform higher lift. For \(1\le v<e\) choose a fair endpoint \(a\in\{0,1\}\) and a uniform unit \(u\bmod r^{e-v}\), then return \(a+r^v u\bmod d\). This is the true conditional local value. All these steps, including drawing a uniform local unit, cost polynomial bit work apart from the explicitly charged trial divisions. The rational weights have \(O(k\log n)\) bits. The remaining full components are conditionally independent fair endpoints. Their prime bases and their separate choices need not be found.

On a squarefree modulus there is a second product law with local weights \((r-1)^2\) at the two endpoints and one elsewhere. For \(n=pq\) this is precisely the squared product of \(C_0,C_1\), where
\[
 C_a(x)=\prod_{r=p,q}(r{\bf1}_{x=a\bmod r}-1).
\]
The defect probability is \((r-2)/[r(2r-3)]<1/r\). The same gate and a uniform defective residue in \(\{2,\ldots,r-1\}\) sample its complete defect record. For two prime factors any defect reveals the full factorization. In higher squarefree dimension this Ramanujan product represents the full interaction of the local centered columns.

## Numerical residues under the original law

Let a written modular arithmetic circuit compute \(f\) using integer constants, addition, subtraction and multiplication, with \(f(0)=f(1)\bmod n\). On the unfactored product of the remaining components, \(f(x)\) is the given common endpoint value. On each sampled defective component compute \(f(x_d)\bmod d\) from its physical residue. Combining the two parts by CRT gives the full numerical value \(f(x)\bmod n\), and the same record works simultaneously for any written list of circuits. In particular this samples \(x(x-1)\bmod n\) and all its canonical bits, without factoring the unobserved cofactor. The integer \(D=n/\gcd(x(x-1),n)\), including its complete prime factorization, is also determined by the defect record.

One can obtain an orientation jointly with a different numerical image. Choose \(a\) such that \(c=a(a-1)\) is a unit and its Jacobi symbol \((c/n)=-1\). Let \(y=x-a\). On each full component set
\[
 I_a(x)=
 \begin{cases}y+c/y & r\nmid y,\\0&r\mid y,\end{cases}
 \quad\pmod{r^e}.
\]
This convention is publicly evaluable from \(x,n\): start with \(g=\gcd(y,n)\), repeatedly replace it by \(\gcd(g^2,n)\) until stable, and apply CRT to zero modulo \(g\) and the displayed unit formula modulo \(n/g\). At either endpoint the residue of \(I_a\) is \(1-2a\). Its full numerical value is therefore known from the defect record. The same holds for Jacobi marks of the cubics \(F_b(x)=y(y^2+by+c)\) when \(1-2a+b\) is a unit. At a unit \(y\), the cubic has Jacobi sign equal to that of \(I_a+b\); at a nonunit native \(y\) its local sign is zero. Any zero global sign is replaced by a fresh independent fair sign for that occurrence whenever binary output is requested.

Under either product law, the filled Jacobi sign \(J_a=(y/n)\) is a fair sign independent of the entire tuple of \(I_a,D\), zero flags of the cubics, and any number of these filled cubic marks. To prove this, on a full component with unit \(y\) replace \(y\) by \(c/y\), and on the other local sites leave it fixed. This is an involution. On the unit branch its corresponding label \(x'\) satisfies
\[
 x'(x'-1)=c\,x(x-1)/y^2.
\]
Consequently the valuation, the probability weight and \(D\) are unchanged, and the map exchanges the two endpoints. The invariant \(I_a\) is unchanged locally, and the new cubic is \(c^2/y^4\) times the old one. If \(y\) is a unit modulo \(n\), its global sign flips under the involution because \((c/n)=-1\). Otherwise \(J_a\) is independently filled. Thus the desired joint record is obtained by computing the invariant fields from the sampled defects and adjoining a fair sign. At the two endpoints this sign has opposite values. The theorem does not assert independence from *arbitrary* additional functions of the defect coordinates. For \(n\equiv3\bmod4\), the simple involution \(x\mapsto1-x\) instead shows directly that the filled \(((2x-1)/n)\) is independent of the actual numerical \(x(x-1)\bmod n\).

## Banks of unmasked shifted signs

Let \(g\) be a unit with \((g/n)=-1\), and let
\[
 t_i=g^{e_i}s_i^2\bmod n,\qquad a_i=(1-t_i)^{-1}\bmod n,
\]
with supplied exponents, unit witnesses and invertible denominators. A nontrivial gcd in these input checks itself gives a divisor. For a uniform idempotent \(x\), the *whole* word of unmasked signs \(((x-a_i)/n)\) has the public distribution
\[
                 \left(\left(\frac{-a_i}{n}\right)Z^{e_i}\right)_i ,
\]
where the notation \((-a_i/n)\) here denotes the Jacobi symbol, and \(Z\) is one common fair sign. Indeed, switching a local endpoint from 0 to 1 multiplies the local symbol by \((t_i/r)^e\) at \(r^e\parallel n\). These contributions are powers of the ones for \(g\); at least one odd-exponent component contributes a negative sign for \(g\). Independent fair endpoint choices therefore give a fair product. At 0 and 1 the two values of \(Z\) are opposite. On moduli with at least two prime bases, removing those two anchors from the corner set preserves its word law.

On a distinct odd semiprime the unpowered squared Ramanujan product admits this entire word exactly: sample the defect record, use the common-sign formula if there are no defects, and otherwise use the resulting factors to fill both coordinates exactly. This argument also works for \(P_k\) on semiprimes. On arbitrary odd \(n\) a single shifted sign with \((t_i/n)=-1\) is exactly fair under \(P_k\), for every \(k\). At an odd-exponent component with negative local ratio, the total weight enhancement above one on each of the residue classes 0 and 1 modulo \(r\) is equal by reflection. The local signs on these two classes are opposite and the complete linear-character sum at \(r\) vanishes. Independence across components and fair filling prove the claim.

For arbitrary odd \(n\), the whole word, also with both anchors deleted when there are at least two prime bases, admits a simple exact sampler at \(k=\lceil3\log_4 n\rceil\). Divide every weight by \(n^{2k}\). Each noncorner then weighs at most \(4^{-k}\) and there are fewer than \(n\) such sites. The noncorner probability \(\delta\) is at most \(n^{-2}\) since the allowed corners have total normalized weight at least one. With probability \(1-\gamma\), \(\gamma=n^{-2}\), give the public corner word. On the remaining branch enumerate the \(n\) numerical sites, compute the exact total and the noncorner subtotal, and use the noncorner law with probability \(\delta/\gamma\), otherwise using the corner word. Conditional noncorner sampling uses exact prefix weights in that same enumeration. The \(O(n)\) fallback is paid by \(\gamma\), and all integers have polynomial binary length. This draws the true powered word even on the off-corner sites.

## Unrestricted shifted signs and quadratic residuosity

For the unpowered Ramanujan product on a distinct odd semiprime, suppose only that \(a(a-1)\) is a unit. Use fair filling at the zeros of the linear Jacobi mark. In one native field the sum of \(\chi_r(x-a)\) is zero, and the two endpoints have equal excess weight. Multiplying the two local answers gives
\[
 \mathbb E J_a=\prod_{r=p,q}
 \left[\frac{r-2}{2r-3}\bigl(\chi_r(-a)+\chi_r(1-a)\bigr)\right].
\]
Its absolute value is zero unless \(t=(a-1)/a\) is a square modulo \(n\). In the square case its absolute value is at least \((2/3)^2\). A reading to absolute error \(1/8\) distinguishes the two possibilities. Conversely, any unit quadratic-residuosity instance \(t\) with positive Jacobi symbol can be submitted through \(a=(1-t)^{-1}\); \(t=1\) is public and a proper gcd at the inverse gives the two prime factors. This identifies a decision problem behind the observation, without assuming it equivalent to factoring. See Goldwasser and Micali, [*Probabilistic encryption*, JCSS 28 (1984), 270–299](https://doi.org/10.1016/0022-0000(84)90070-9).

An oracle deciding quadratic residuosity of units suffices in turn for exact joint sampling of arbitrary many such shifted signs on this same semiprime. Use the complete defect sampler first. After a defect both factors are known. With no defects the law is uniform on the four roots. For a positive-Jacobi \(t_i\), the two local signs are both positive or both negative according to a single residuosity decision. If there are negative-Jacobi tags, choose one as reference and assign its two signs as the two component coordinates, in either order. For each other negative tag test its ratio to the reference by the oracle. A square ratio gives the same sign vector; a nonsquare ratio gives the exchanged one. Two independent fair endpoint bits now generate all marks, since the two component coordinates may be exchanged together. For the witness-class bank above no such oracle is required.

## Finite checks

The first exact suite checked 21 powered-word laws, 258 supported output patterns and 420 production draws, with deliberately forced rare correction paths reported separately. On distinct odd semiprimes through 160 it compared 1,109 linear means and 18,454 paired means against direct enumeration, including 568 positive-Jacobi residuosity classifications. The complete-defect suite checked 1,983 physical sites and 432 invariant strata, validating the local thinning and the reciprocal pairing on 33 admitted fixtures. At a 92-bit modulus all 64 production draws had an empty defect record in the registered stream. The numerical-output regression checked 3,336 full circuit values, 1,062 reciprocal CRT values and 566 reflection values; ten semiprime-power settings also checked both Ramanujan gate parameters. Known prime bases were used for the direct forward checks. The samplers receive public inputs and random bits. No finite test provides a generic canonical idempotent address.
