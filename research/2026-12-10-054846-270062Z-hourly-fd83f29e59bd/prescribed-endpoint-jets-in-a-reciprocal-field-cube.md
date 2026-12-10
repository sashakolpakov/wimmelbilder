# Prescribed endpoint jets in a reciprocal field family

At the native square radix \(m=s^2\), one can draw a public multiplier and an affine cube of monic reciprocal fields with specified Taylor coefficients at \(-1\) and \(+1\). Every draw from the cube satisfies the endpoint conditions. With probability at least \(0.99\) over the multiplier, the cube contains a field whose distinguished unit is a global square giving a proper factor of the original input. The witness and its frequency within the cube are separate from the exact field sampler.

The construction was developed with ROOT and the independent reciprocal-field team. It uses the [single-multiplier divisor cover](multiscale-divisor-coverage-for-a-single-reciprocal-multiplier.md) and the [reciprocal radix field and factor readout](reciprocal-radix-fields-and-global-square-factor-tests.md).

## Endpoint values that permit every binary target

Fix a monic reciprocal irreducible \(h\) of degree \(2k\) over \(\mathbb F_2\), \(k\ge2\). Write \(h(Z)=Z^k\bar R(Z+Z^{-1})\). The constant and linear coefficients of \(\bar R\) both equal 1. Indeed \(\bar R\) is irreducible of degree \(k\), and for a root \(\theta\), the quadratic \(Z^2+\theta Z+1\) is irreducible over \(\mathbb F_{2^k}\). The characteristic-two quadratic criterion gives \(\operatorname{Tr}(1/\theta^2)=\operatorname{Tr}(1/\theta)=1\), which is the linear coefficient divided by the constant coefficient.

Choose a monic integral lift \(R(T)=\sum a_iT^i\) with \(a_0=1\). Set \(G_*(Z)=Z^k R(Z+Z^{-1})\) and define \(F_*(Z^2)=G_*(Z)G_*(-Z)\). Already \(G_*(i)=i^k\) and \(F_*(-1)=1\). For a prescribed jet at \(-1\) alone the zero-one lift of \(\bar R\) suffices. For simultaneous jets take
\[
 R(2)=-1,\qquad R(-2)=\begin{cases}-13,&[T^2]\bar R=0,\\11,&[T^2]\bar R=1.\end{cases}
\]
Keep coefficients from degree 3 upwards at their binary values, and solve
\[
 a_1+4a_3+\cdots=(R(2)-R(-2))/4,\qquad
 a_2+4a_4+\cdots=((R(2)+R(-2))/2-1)/4.
\]
The respective right sides are \((3,-2)\) or \((-3,1)\), with the required parities. If \(k=2\), the latter case keeps \(a_2=1\) monic. In all cases \(H_*:=\|G_*\|_\infty=2^{O(k)}\). Here \((-1)^kF_*(1)\) is 13 or \(-11\). These residue classes are forced modulo 16. When \(a_0=\pm1\), oddness of \(a_1\) gives \(R(2)R(-2)\equiv13+8[T^2]\bar R\pmod{16}\).

## One multiplier and an integral square witness

Let \(d\ge1\) and let \(b\ge0\) be even. We prescribe the Taylor coefficients of \(F_*\) through order \(d-1\) at \(-1\) and, if \(b>0\), through order \(b-1\) at \(+1\). An odd requested multiplicity at \(+1\) can be rounded up to the next even one. Put \(t=d+b\) and assume \(t\le k-2\). For the asymptotic bit bounds take \(L=\log N\), \(k\asymp(L/\log L)^{1/4}\), and \(t\le k/(\log L)^3\). Use these eventual parameter bounds for sufficiently large inputs.

For an odd composite original \(n\) use the fixed padding prime \(v=7\) in the two-endpoint construction, and \(v=3\) for the single endpoint. Handle divisibility by \(v\) directly. Set \(a=\lceil\log_v n\rceil\) and \(N=v^a n\). Round \(s=2^j\) upward so \(s^{2k}\ge\sqrt N\), requiring \(j\equiv1\pmod{30}\) for two endpoints. Then \(s^{2k}=\sqrt N\exp(O(k))\). Write
\[
 P(X)=(X+1)^d(X-1)^b,\quad M=m+1,\quad
 W(Z)=P(Z^2),\quad \mathcal D=4m P(m)M .
\]
For two endpoints, \(m=4^j\equiv4\pmod{7\cdot11\cdot13}\). Thus \(v\nmid\mathcal D\) and \(11,13\nmid m-1\). For the single endpoint, \(3\nmid m(m+1)\). Compute \(\gcd(n,m^2-1)\) for two endpoints, or \(\gcd(n,M)\) for the single endpoint. Any value greater than 1 is proper since \(m^2-1<n\) for sufficiently large \(n\). Afterwards \(N\) is coprime to \(\mathcal D\).

Both \(G_*(s)\) and \(G_*(-s)\) are units modulo \(\mathcal D\). They are odd, and \(G_*(Z)\equiv Z^k\pmod{Z^2+1}\) because \(R(0)=1\). For primes dividing \(m-1\) in the two-endpoint case, \(s\) reduces to \(1\) or \(-1\), and the only possible odd prime divisors of \(G_*(1)G_*(-1)\) are 11 or 13. Sample the divisor cover \(K\) for modulus \(v\mathcal D\) and put \(\kappa=Kz\), with \(1\le z\le v\mathcal D\) specified by
\[
 z\equiv1\pmod v,\qquad \kappa N\equiv F_*(m)\pmod{\mathcal D}.
\]
This is a public CRT calculation. It also gives the required binary radix class modulo \(2m\), because \(F_*\bmod2=h\) and \(F_*(0)=1\). The modulus has \(O((t+1)\log m)=O(L/(\log L)^3)\) bits, so \(\log\kappa=O(L/\log L)\). The divisor-cover sampler uses expected polynomial bit work without factoring \(\mathcal D\).

For the support proof, take any split \(n=pq\), \(1<p\le q\), and write \(N=A B\) with \(A=v^u p\), \(B=v^{a-u}q\). Some \(u\) gives \(1/v\le A/B\le v\) by choosing the nearest logarithmic balance, since successive ratios differ by \(v^2\). On the cover event there exists \(D\mid K\) with \(U:=DA\equiv G_*(s)\pmod{\mathcal D}\), since the units modulo \(v\mathcal D\) project onto all units modulo \(\mathcal D\). The complementary \(V:=(\kappa/D)B\) satisfies \(V\equiv G_*(-s)\pmod{\mathcal D}\).

Seek \(G=G_*+2ZW H\) with \(H\) reciprocal of formal degree \(2\ell\), where \(\ell=k-t-1\ge1\). Formal reciprocity permits zero outer coefficients. To achieve \(G(s)=U,G(-s)=V\), the two targets for \(H(\pm s)\) are
\[
 y_+=(U-G_*(s))/(2sP(m)),\qquad
 y_-=-(V-G_*(-s))/(2sP(m)).
\]
Both are multiples of \(2sM\). For an unrestricted reciprocal array of formal degree \(e\), its evaluation at \(m\) spans the integer multiples of \(M\) if \(e\) is odd and every integer otherwise. The evaluation weights are \(m^i+m^{e-i}\), with a single central term for even \(e\). After removing the common \(M\) in odd degree, the innermost term is a pure power of \(m\) and the outermost term is coprime to \(m\). Apply this to the even and odd parts of \(H\), of formal degrees \(\ell,\ell-1\) in \(Z^2\). Their respective targets \((y_++y_-)/2\) and \((y_+-y_-)/(2s)\) are multiples of \(M\). Thus an integral solution exists. At \(\ell=0\) the odd array disappears and equality of the two targets would be necessary.

Here are explicit height bounds used below. Since \(P(m)\ge2^{-t}s^{2t}\), \(\max(|y_+|,|y_-|)\le2^t(3\kappa+2H_*)s^{2\ell+1}\). A real solution supported on the first free even and odd coefficient pairs has height at most \(2^t(3\kappa+2H_*)m\), since both corresponding weights are at least \(s^{2\ell-1}\). The local kernel relations for these parity weights have coefficients at most \(2(s^4+1)\), one per index after the first in each parity. Their distinct first nonzero columns give a real basis. Subtract a rounded combination of the rows from an integral solution to approach the real one within \(2(k+1)(s^4+1)\) in each coordinate. This is the [short reciprocal interpolation argument](multiscale-divisor-coverage-for-a-single-reciprocal-multiplier.md), also valid with the outermost pair free. Since \(\|W\|_1\le2^t\), a convenient explicit bound for the resulting \(\|G\|_\infty\) is
\[
 C_G=2^{4k+10}(k+1)(1+\kappa+H_*)(m+1)^2.
\]
Then \(F(Z^2)=G(Z)G(-Z)\) has \(\|F\|_\infty\le C_F=(2k+1)C_G^2\), and \(F(m)=\kappa N\). Both \(G\) and \(F\) are monic reciprocal of degree \(2k\), reducing to \(h\), hence irreducible. A root of \(G\) squares to the distinguished unit in the field of a root of \(F\). As \(W\) divides the even polynomial \(F(Z^2)-F_*(Z^2)\), \(P\) divides \(F-F_*\) over \(\mathbb Z[X]\). At this witness \(\gcd(G(s),n)=p\gcd(D,q)\) is proper, since \(v\nmid n\) and \(D\le\kappa=n^{o(1)}<q\). The hidden split and divisor enter only the support proof.

## A public field sampler preserving the jets

Compute the integer \(C=(\kappa N-F_*(m))/(2mP(m))\), a multiple of \(2M\). Solve \(J(m)=C\) in integral reciprocal arrays of formal degree \(e=2k-2-t\) and set
\[
 F_{\rm base}=F_*+2X P J.
\]
The evaluation gcd above proves compatibility. Extended gcd of the displayed weights first gives any integral solution. For a short solution start with the real solution supported on the outside pair, of height at most \(|C|/m^e\). For \(V_i=m^i+m^{e-i}\), with a single middle term in even degree, the interior relations are \((m^2+1)V_i=m(V_{i-1}+V_{i+1})\), counting the final middle term twice where applicable. The last relation has the form \(mV_{i-1}=(m^2+1)V_i\) in even degree and \(mV_{i-1}=(m^2-m+1)V_i\) in odd degree. Again there is one independent row per index after the first. Rational linear solving and rounding give an integral \(J\) of height at most \(|C|/m^e+2(k+1)(m^2+1)\). All operations have polynomial written cost. Since \(N\le m^{2k}\), \(|F_*(m)|\le2\|F_*\|_\infty m^{2k}\) and \(P(m)\ge 2^{-t}m^t\), this bound is \(N^{o(1)}\), as is \(\|F_{\rm base}\|_\infty\).

Put \(Q_m(X)=(X-m)(mX-1)\). The full integer evaluation kernel subject to the prescribed jets, monicity, reciprocity and reduction is
\[
 F=F_{\rm base}+2X P Q_m E,
 \qquad X^{e-2}E(1/X)=E(X),\qquad E\in\mathbb Z[X].
\]
Indeed the difference has zero outer coefficients, is even coefficientwise, and is divisible by the monic \(P\) with constant 1. Dividing by \(2XP\) gives an integral reciprocal array of formal degree \(e\) vanishing at \(m\) and \(1/m\). The primitive \(Q_m\) divides it integrally by Gauss's lemma. Division is reversible and preserves the stated reciprocal shape.

For the short hidden witness one can bound its unique parameter without evaluating it. Dividing \((F-F_{\rm base})/(2X)\) by \(P\) costs at most \((3k+1)^t\) in coefficient height. Through degree \(2k\), the absolute coefficient sum of the inverse formal series is bounded by \(\binom{2k+t}{t}\), using the expansion of \((1-X)^{-t}\). For any finite \(E\) extended by zeros, examining the middle coefficient of \(Q_m E\) at an index of maximal \(|E_i|\) gives \(\|Q_m E\|_\infty\ge(m-1)^2\|E\|_\infty\). Use the public integer radius
\[
 T=(3k+1)^t(C_F+\|F_{\rm base}\|_\infty).
\]
Draw each independent reciprocal coefficient of \(E\) uniformly from the integers in \([-T,T]\) using binary randomness. The parameterization is injective, so this samples exactly its displayed affine cube. Its radius has \(o(L)\) bits, and its entire image has height at most \(\|F_{\rm base}\|_\infty+2^{t+1}(m+1)^2T=N^{o(1)}\). Thus every field in the cube satisfies the original guard \(\sqrt{\|F\|_2}(s+1)^{2k}<N\) for sufficiently large inputs. Conditional on the cover event, at least one cube parameter gives the proper original-factor witness above. The probability of drawing a useful parameter has not been estimated beyond the mass of a single occupied site. The distribution is uniform on the written parameter cube. Imposing a separate field-coefficient box would require another conditioning operation.
