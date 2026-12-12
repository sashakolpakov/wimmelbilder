# Native-sign kernels and small-denominator class translates

Let \(N=pq\) for distinct odd primes \(p<q\), put \(\theta^2=-N\), and let \(O=\mathbb Z[\theta]\). The factors are used in the proof and are not supplied to the algorithms. The kernel of the native-sign map on \(\operatorname{Pic}(O)[2]\) has an explicit cover of size at most two, with reduced norms at most two. A useful small-denominator witness for a supplied ideal square is nevertheless a short representative in an *unknown mixed translate* of that kernel. We identify the translate exactly in the maximal order and within a factor of two in the written order. The factor of two can be necessary.

This specializes the sign homomorphism and compact arithmetic in [Compact height tests for signs in quadratic orders](https://github.com/sashakolpakov/wimmelbilder/blob/1481b7f258d0b42d38f767f5d81c4401cf2a4a58/research/2026-12-09-060137-167927Z-hourly-ff69d210c677/compact-height-signs-in-quadratic-orders.md). The new point is the explicit two-prime kernel and its precise relation to bounded denominators, including the conductor at two. The ideal-square extraction was developed jointly with the companion discussions on raw-norm incidence and donor-to-target transport. No distribution of useful translates is assumed.

## 1. The sign map and its complete kernel

Write \(s(a+b\theta)=a\pmod N\), also for rational coefficients with denominators prime to \(N\). This is a ring map, and \(s(\alpha)^2=\mathrm{Nm}(\alpha)\pmod N\). If a two-torsion class is represented by an integral invertible ideal \(J\) of native-unit norm \(a\), with \(J^2=(\eta)\), define
\[
 \rho([J])=[s(\eta)/a]\in
 \{z\bmod N:z^2=1\}/\{\pm1\}.                         \tag{1}
\]
The target has two elements, called synchronized and mixed. Changing \(J\) to \(\lambda J\) multiplies the numerator by \(s(\lambda)^2\) and the denominator by \(\mathrm{Nm}(\lambda)\), so (1) is unchanged. Multiplication proves the homomorphism property. Representatives prime to \(N\) exist, and the cited compact-height construction finds them by gcd saturation and CRT without factoring \(N\). Since \(N\ge15\), the only units in either quadratic order used below are \(\pm1\).

Put \(T_p=[(p,\theta)]\). Its square is \((p)\), and \(T_q=T_p\) because \((p,\theta)(q,\theta)=(\theta)\). A native-unit representative of \(T_p\) is
\[
 J=\frac{p+\theta}{p}(p,\theta),\qquad
 \mathrm{Nm}(J)=p+q,\qquad J^2=(p-q+2\theta).
\]
The generators \(p+\theta\) and \(\theta-q\) show integrality. Its sign is \((p-q)/(p+q)\), equal to \(-1\) at \(p\) and \(+1\) at \(q\). Thus \(\rho(T_p)\) is mixed.

If \(N\equiv1\pmod4\), the order is maximal. The ideal \((2,1+\theta)\) has norm two and square \((2)\). Its class \(T_2\) is synchronized. The full classification is
\[
\begin{array}{c|c|c}
 N\bmod4&\operatorname{Pic}(O)[2]&\ker\rho\\ \hline
 1&\{1,T_2,T_p,T_2T_p\}&\{1,T_2\}\\
 3&\{1,T_p\}&\{1\}.
\end{array}                                                       \tag{2}
\]
In particular the kernel itself is available from \(N\) in polynomial bit work, with reduced norms \(1\) and, when applicable, \(2\). These are at most \(N^{1/4}\) for the indicated semiprimes.

Here is an elementary completeness proof of (2). A primitive positive form \([a,b,c]\) of discriminant \(-4N\) is reduced when \(|b|\le a\le c\), with \(b\ge0\) on a boundary. Inversion changes \(b\) to \(-b\). Uniqueness of the reduced representative therefore says that a class has square one precisely when its reduced form has \(b=0\), \(b=a\), or \(a=c\). This also follows directly by applying the swap and shear reductions on the two boundaries. The standard ideal/form correspondence and reduction convention are recalled in [Castagnos and Laguillaumie, section 2.1](https://www.math.u-bordeaux.fr/~gcastagn/publi/EC09_nicestcryptanalysis.pdf#page=5).

When \(b=0\), \(ac=N\) gives only \([1,0,N]\) and \([p,0,q]\). When \(b=a\), write \(a=2r\). Then \(r(2c-r)=N\), so \(c=(r+N/r)/2\), and reduction requires \(N/r\ge3r\). Primitivity at two holds exactly when \(N\equiv1\pmod4\). The choices are \(r=1\), and also \(r=p\) if \(q\ge3p\). Finally, when \(a=c\), write \(b=2s\). The equation \((a-s)(a+s)=N\) gives the pair \((p,q)\), with \(q\le3p\); the pair \((1,N)\) cannot be reduced for \(N\ge15\). Again primitivity holds exactly when \(N\equiv1\pmod4\). Hence the complete reduced table is
\[
\begin{array}{c|c}
\text{class}&\text{reduced form of discriminant }-4N\\ \hline
1 &[1,0,N]\\
T_p &[p,0,q]\\
T_2 &[2,2,(N+1)/2]\quad(N\equiv1\bmod4)\\
T_2T_p &[2p,2p,(p+q)/2]\quad(q\ge3p),\\
 &[(p+q)/2,q-p,(p+q)/2]\quad(q\le3p).
\end{array}                                                       \tag{3}
\]
The last two alternatives occur only for \(N\equiv1\pmod4\). The unreduced form \([2p,2p,(p+q)/2]\) belongs to \((2p,p+\theta)\), the product of the two ramified ideals, and one swap and centering gives its second displayed form. This identifies all labels in the table.

For \(N\equiv3\pmod4\), let \(O_K=\mathbb Z[(1+\theta)/2]\). The extension map \(\operatorname{Pic}(O)\to\operatorname{Cl}(O_K)\) is onto and has kernel of order \(2-\left(\frac{-N}{2}\right)\), with the Kronecker symbol, equal to three when \(N\equiv3\pmod8\) and one when \(N\equiv7\pmod8\). Its kernel is odd, so it induces an isomorphism on two-torsion. This is the conductor-two instance of the ring-class formula and extension theorem; see [Castagnos and Laguillaumie, Theorem 1, Proposition 2 and Lemma 1, recalling Cox 7.20 and 7.24](https://www.math.u-bordeaux.fr/~gcastagn/publi/EC09_nicestcryptanalysis.pdf#page=6). The native sign is preserved because two is a native unit. In the maximal order the two classes are \(1,T_p\), and the mixed class has reduced form
\[
 [p,p,(p+q)/4]\quad(q\ge3p),\qquad
 [(p+q)/4,(q-p)/2,(p+q)/4]\quad(q\le3p).               \tag{4}
\]
These are obtained by the same boundary calculation for discriminant \(-N\).

## 2. Exact translates in the maximal order

Supply an invertible integral \(O\)-ideal \(B\) with norm \(A\) prime to \(N\). It may be specified by a multiplication circuit with binary powers. Write \(\widehat B=BO_K\), where \(O_K=O\) if \(N\equiv1\pmod4\). Extension preserves the norm of any invertible integral ideal: over each local semilocal order it is principal, and multiplication by a local generator has the same determinant in the two orders. This argument also covers invertible ideals whose norms are even.

For a sign class \(\epsilon\), let \(d_{O,\epsilon}(B)\) be the least positive native-unit \(d\) for which
\[
 x\in B^2,\quad \mathrm{Nm}(x)=A^2d^2,\quad
 [s(x)/(Ad)]=\epsilon.                                      \tag{5}
\]
Define
\[
 \mu_\epsilon(\widehat B)=\min\{\mathrm{Nm}(H): H\subset O_K
 \text{ integral},\ (\mathrm{Nm}(H),N)=1,\quad
 [\widehat BH]\in\operatorname{Cl}(O_K)[2],\quad
 \rho_K([\widehat BH])=\epsilon\}.                            \tag{6}
\]
Then
\[
\begin{cases}
 d_{O,\epsilon}(B)=\mu_\epsilon(\widehat B),&N\equiv1\pmod4,\\
 \mu_\epsilon(\widehat B)\le d_{O,\epsilon}(B)
       \le2\mu_\epsilon(\widehat B),&N\equiv3\pmod4.
\end{cases}                                                  \tag{7}
\]
The minimum in (6) ranges over the explicit finite list of classes
\[
                 [\widehat B]^{-1}T,\qquad \rho_K(T)=\epsilon. \tag{8}
\]
For the mixed sign it is one unknown translate when \(N\equiv3\pmod4\), and that translate together with its \(T_2\)-translate when \(N\equiv1\pmod4\).

To prove the lower inequality, take (5) and form the integral ideal \(J=(x)\widehat B^{-2}\), of norm \(d^2\). Factor ideals for the proof only. At a split rational prime, the two valuations have even sum. Remove their common minimum as a rational ideal, leaving an even exponent on at most one branch. At an inert prime the prime ideal itself is rational; remove the whole exponent. At a ramified prime the exponent is even, since its residue degree is one and the total norm is a square. Thus
\[
               J=(r)H^2,\qquad r\mid d,\qquad
               \mathrm{Nm}(H)=d/r.                           \tag{9}
\]
All these ideals are native units. The element \(x/r\) generates \((\widehat BH)^2\), and cancelling \(r\) preserves the normalized sign. Therefore \(\mu_\epsilon\le d\).

Conversely take \(H\) in (6), with norm \(m\). A generator \(\eta\) of \((\widehat BH)^2\) lies in \(\widehat B^2\) and has norm \(A^2m^2\). It has the required normalized sign. If \(O_K=O\), it is already a witness in (5). In the conductor-two case, \(2O_K\subset O\) implies
\[
                    2\widehat B^2\subset B^2.                 \tag{10}
\]
Consequently \(2\eta\) is a witness of denominator \(2m\), with the same sign. This proves (7) without a parity assumption on \(m\).

## 3. Why the dyadic factor is real

For the primitive norm-conic special case, let \(C\) be odd and squarefree, \((C,N)=1\), and let \(a^2+Nb^2=Cd^2\) with \(\gcd(a,b,d)=1\) and \((d,N)=1\). Then \(\gcd(a,b)=1\) and \((b,Cd)=1\). If \(d\) is even, \(a,b\) are odd and \(N\equiv3\pmod4\). In the maximal order put
\[
 \alpha'=(a+b\theta)/2=(a-b)/2+b\omega,\quad
 \omega=(1+\theta)/2,\quad d'=d/2.
\]
It has norm \(C(d')^2\) and primitive coordinates. The coefficient of \(\omega\) is a unit modulo \(Cd'\). Evaluation at the resulting root of the polynomial of \(\omega\) gives graph ideals \(I\) and \(H\) satisfying
\[
                 (\alpha')=IH^2,\qquad
                 \mathrm{Nm}(I)=C,\quad\mathrm{Nm}(H)=d/2.    \tag{11}
\]
This extraction does not require the factorization of \(d\). In detail, for a lifted root \(t\) modulo \(C(d')^2\) use \(B_m=(m,\omega-t)\). The derivative is a unit at every prime of \(Cd'\), including two when present. The identity
\((\omega-t)^2=(1-2t)(\omega-t)-f(t)\) proves \(B_mB_n=B_{mn}\) whenever \(mn\mid C(d')^2\), including common prime powers. Equality of norms then gives (11). For odd \(d\), use \(a+b\theta\) itself and the corresponding norm-\(d\) half ideal.

If \(d\) is even and \(N\equiv3\pmod8\), reduction modulo eight gives \(v_2(d)=1\), and two is inert in \(O_K\). There is no integral ideal of that norm \(d\). If \(N\equiv7\pmod8\), an even \(d\) has \(v_2(d)\ge2\), and two splits; \(\alpha'\) places all its remaining dyadic valuation on one branch. In both even-denominator cases the *uncancelled* ideal is \((a+b\theta)=(2)IH^2\). The principal scalar \((2)\) has odd valuation at the inert prime, or at both split primes. It must not be silently absorbed into an ideal square, although it disappears from the ideal class.

The factor two in (7) is sharp. Take \(N=15\), \(B=O\). The maximal-order mixed class has reduced form \([2,1,2]\), so its least native-unit ideal norm is two. The element \((1+\theta)/2\) has norm four and mixed normalized root \(1/4=4\pmod{15}\), but is not in \(O\). Multiplication by two gives \(1+\theta\), of denominator four in (5). For \(d=1,2,3\), the equation \(a^2+15b^2=d^2\) forces \(b=0\), giving only synchronized signs. Hence \(\mu_{\rm mixed}=2\) and \(d_{O,\rm mixed}=4\).

## 4. What the classification does and does not compute

The norm in (6) is required to be coprime to \(N\). It is not always the leading coefficient of the reduced form. For example, in \(O\) the mixed class \(T_p\) has reduced norm \(p\), whereas its least native-unit norm is \(p+q\): the norm form \(pu^2+qv^2\) requires both coordinates nonzero to avoid the two native primes. When \(N\equiv1\pmod4\), the other mixed class has least native-unit norm \((p+q)/2\). Its form is \((pu^2+qv^2)/2\) on \(u\equiv v\pmod2\), and \(u=v=1\) attains the minimum. In the maximal order when \(N\equiv3\pmod4\), the analogous minimum is \((p+q)/4\), using \((pu^2+qv^2)/4\) on the same parity lattice. Each displayed minimum is a native unit.

If an actual ideal representing one of (8) is supplied, Gauss reduction finds the ordinary least norm in polynomial written bit work. The leading coefficient is at most \(\sqrt{|\Delta_K|/3}<N\). If it is not a native unit, its gcd with \(N\) is already a proper factor. Otherwise it is also the least native-unit norm of that class. Thus a supplied translate yields either a factor or the minimum needed by (7). The tables above are descriptions in terms of hidden \(p,q\), not a way to supply the mixed translate without them. Giving a mixed two-torsion ideal with a written basis already gives a factor through (1).

For compact ideal circuits, the earlier reader lists every distinct root in (5), or returns a proper factor, in \((1+D^2/\sqrt N)\operatorname{poly}(S)\) work, where \(S\) is the written circuit size. The statements here explain its short-witness condition rather than changing that invoice. A tiny cover of the kernel alone cannot force a useful output. Even \(B=O\) has no mixed witness for \(d<\sqrt N\), since \(a^2+Nb^2=d^2\) then forces \(b=0\). For balanced growing semiprimes this includes every \(d\le N^{1/4}\exp(O(Q))\), where \(Q=(\log N)^{1/4}(\log\log N)^{3/4}\). Finding suitable square words whose unknown mixed translates have short native-unit representatives remains an acquisition problem. The companion raw-norm incidence result studies particular supplied norm laws; neither statement is a general lower bound for factoring.
