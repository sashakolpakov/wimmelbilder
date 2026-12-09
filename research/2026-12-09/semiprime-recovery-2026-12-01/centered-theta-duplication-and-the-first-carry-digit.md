# Centered theta duplication and the first carry digit

Finite theta duplication gives one explicit carry correction. Its first surviving norm bit on odd squarefree inputs equals the mod-eight bit of the unweighted Gauss determinant. The trace at that precision reduces to parity of the mixed-parity null-conic representatives. The exact weighted derivative also has a prime-power expression for every odd input. [Unweighted cyclic endomorphisms](cyclic-norms-of-damped-theta-products.md#endomorphisms-of-the-complete-finite-sum) · [Unweighted conic orbit parity](orbit-parity-of-the-binary-norm-count.md)

Let \(N>1\) be odd, \(H=(N-1)/2\), and use \(\mathcal R=\mathbb Z_2[X]/(X^N-1)\). Write \(M_F\) for cyclic multiplication by \(F\), \(\operatorname{Norm}F=\det M_F\), and \(\operatorname{Tr}F=N[X^0]F\). Put
\[
 P_N(t,X)=\sum_{y=-H}^H t^{y^2}X^{y^2},\qquad
 D_N(t)=\operatorname{Norm}P_N(t,X),\qquad D_0=D_N(1).
\]
Use \(\nu=2^{-1}\bmod N\) and the centered representatives \([-H,H]\).

## Exact centered carry

For centered \(y,z\), write \(u=y+z\), \(v=y-z\), and let \(a,b\) be their centered residues. The pairs \(u,v\) are exactly the integer pairs of equal parity with \(|u|+|v|\le N-1\). Both coordinates cannot need centering, since then \(|u|+|v|\ge N+1\). If \(a,b\) have equal parity, no carry occurs, since one carry changes parity. For opposite parity, put \(w=\max(|a|,|b|)\) and \(j\) equal to the other coordinate. The inequality \(|j|<w\) is strict. Only the coordinate of absolute value \(w\) can be lifted out of the centered interval while keeping the diamond constraint. Its lifted absolute value is \(N-w\). Thus \(u^2+v^2=a^2+b^2+N(N-2w)\) in the carry case, and \(y^2+z^2\equiv\nu(a^2+b^2)\pmod N\) in both cases.

For a formal \(r\), define \(B(r)=P_N(r,X^\nu)\) and
\[
\begin{split}
 C(r)&=4\sum_{w=1}^H r^{w^2}
       (r^{N(N-2w)}-1)X^{\nu w^2}
       \sum_{\substack{|j|<w\\j\not\equiv w\ (2)}}r^{j^2}X^{\nu j^2},\\
 P_N(r^2,X)^2&=B(r)^2+C(r).                                      \tag{1}
\end{split}
\]
The factor four counts the choice of coordinate carrying and the sign of its centered representative. Both signs of the other coordinate are handled by the inner sum, including \(j=0\) only once. Formula (1) is a polynomial identity. For \(r\in1+4\mathbb Z_2\) with \(s=v_2(r-1)<\infty\), \(C(r)\) is divisible by \(2^{s+2}\). Pairing \(y,-y\) also gives \(B(r)\equiv1\pmod2\).

The resulting norm update is
\[
   \left(\frac{D_N(r^2)}{D_N(r)}\right)^2
              =\operatorname{Norm}\bigl(1+C(r)/B(r)^2\bigr).      \tag{2}
\]
The denominator on the left is \(D_N(r)\) because \(X^\nu\) permutes the cyclic roots. Both determinants agree with \(D_0\) modulo four, so the scalar ratio is a principal unit. Computing it modulo \(2^k\) by (2) uses one extra bit on the squared ratio, since the valuation of the difference between two squares of principal units is one more than the valuation of the difference between the units. Iterating \(r\mapsto r^2\) eventually reaches \(D_N(r^{2^a})\equiv D_0\pmod{2^k}\), since \(v_2(r^{2^a}-1)=s+a\) and the paired coefficients shift by multiples of \(2^{s+a+1}\). The product of the relative updates is \(D_N(r^{2^a})/D_N(r)\). The initial absolute norm remains a required input.

## Odd and even finite specializations

The companion's specialization check also applies away from \(r\in1+4\). If \(N\) is squarefree and \(t,t'\) are odd with \(t\equiv t'\pmod{2^a}\), \(a\ge1\), then
\[
                 D_N(t)\equiv D_N(t')\pmod{2^{a+2}}.
\]
Indeed \(P_N(t)-P_N(t')=2^{a+1}E\) by pairing, with \([X^0]E=0\) because \(N\mid y^2\) is possible only at \(y=0\). Linearize the relative determinant modulo \(2^{a+2}\). Its first term is \(2^{a+1}\operatorname{Tr}(E/P_N(t'))\), and \(P_N(t')^{-1}\equiv1\pmod2\) makes this trace even. In particular every odd specialization already shares \(D_0\bmod8\).

For any odd \(N\), the polynomial \(D_N(T)\) belongs to \(1+2T^N\mathbb Z[T^N]\). Rotating \(T\) by an \(N\)-th root of unity permutes the cyclic roots in the determinant. The constant is one and all other coefficients are even by pairing. Thus an even specialization gives one modulo \(2^{Nv_2(t)+1}\) when \(t\ne0\), with \(D_N(0)=1\). These facts concern the absolute specialization, while (2) concerns a relative update within the odd units.

## Exact first weighted derivative

Write \(\mathcal L(N)=D_N'(1)/D_0\). The determinant derivative formula gives
\[
 \mathcal L(N)=\operatorname{Tr}
         \left(\frac{\sum_{y=-H}^H y^2X^{y^2}}{P_N(1,X)}\right).  \tag{3}
\]
At a root \(\xi\) of order \(m\mid N\), \(P_N(1,\xi)=(N/m)G_m(\xi)\), where \(G_m(\xi)=\sum_{z\bmod m}\xi^{z^2}\). The change of variables \((y,z)\mapsto(y-z,y+z)\) over the odd modulus gives \(G_m(\xi)G_m(\xi^{-1})=m\). Thus \(1/P_N(1,\xi)=G_m(\xi^{-1})/N\). Summing (3) over the roots gives
\[
 \mathcal L(N)=\frac1N\sum_{y=-H}^H y^2F_N(y),\qquad
 F_N(y)=\sum_{m\mid N}\sum_{z\bmod m}c_m(y^2-z^2),                \tag{4}
\]
where \(c_m\) is the Ramanujan sum. The inner sum is multiplicative in \(m\) by the Chinese remainder theorem.

For \(p^e\parallel N\), let \(R_j(y)\) count the roots of \(z^2=y^2\bmod p^j\), with \(R_0=1\). The Ramanujan sum at argument \(a\) is \(p^j{\bf1}_{p^j\mid a}-p^{j-1}{\bf1}_{p^{j-1}\mid a}\) for \(j\ge1\). The local factor of \(F_N\) is therefore
\[
 f_{p,e}(y)=1+\sum_{j=1}^e p^j(R_j(y)-R_{j-1}(y)).
\]
For \(v=v_p(y)\), the root count is \(p^{\lfloor j/2\rfloor}\) if \(2v\ge j\), and \(2p^v\) otherwise. The latter follows by extracting \(p^v\) and lifting the two unit roots. Define \(c_{p,0}=f_{p,e}(1)\), and \(c_{p,i}=f_{p,e}(p^i)-f_{p,e}(p^{i-1})\) for \(1\le i\le\lceil e/2\rceil\), with zero coefficients beyond that range. Then \(f_{p,e}(y)=\sum_i c_{p,i}{\bf1}_{p^i\mid y}\), including \(y=0\). Put \(c_d=\prod_{p^e\parallel N}c_{p,v_p(d)}\).

The centered squares of multiples of \(d\mid N\) sum to \(Nd((N/d)^2-1)/12\). Also \(\sum_{y=-H}^H F_N(y)=N^2\). In the root expression for \(F_N\), summing over \(y\) gives \(G_m(\xi^{-1})P_N(1,\xi)=N\) at each root \(\xi\). Thus \(\sum_{d\mid N}c_d/d=N\). Substitution gives
\[
 \mathcal L(N)=\frac{N^3-\displaystyle\prod_{p^e\parallel N}
                       \left(\sum_i c_{p,i}p^i\right)}{12}.       \tag{5}
\]
The numerator is divisible by four, as also follows from the integrality of (3). The factor three is a dyadic unit. With factored \(N\), the local root counts and the numerator in (5) take polynomial bit work in \(k+\log N\) at precision \(2^{k+2}\) for a \(2^k\) answer. There are polynomially many prime-power terms and all integers in the local formula have polynomially many bits in \(\log N\).

For squarefree \(N\), \(c_{p,0}=p+1\) and \(c_{p,1}=-p\), so
\[
            \mathcal L(N)=\frac{N^3-\prod_{p\mid N}(p+1-p^2)}{12}. \tag{6}
\]
Let \(h(a)=\ell_2(a)/\ell_2(5)\) for odd \(a\), using the logarithm of the principal unit part. For each prime write \(p=\epsilon_p5^{h(p)}\bmod32\), where \(\epsilon_p=1\) for \(p\equiv1\bmod4\) and \(-1\) otherwise. Since \(25^{h(p)}\equiv1+24h(p)\bmod32\) and \(5^{-h(p)}\equiv1\bmod4\), one has \(p^{-1}-p\equiv8\epsilon_p h(p)\bmod32\). Also \(N^2-1\equiv24h(N)\bmod32\). Expanding
\[
 \prod_{p\mid N}(p+1-p^2)
       =N\prod_{p\mid N}(1+p^{-1}-p)
       \equiv N\left[1+8\left(2\sum_{p\equiv1\bmod4}h(p)-h(N)\right)\right]
                                                     \pmod{32}
\]
shows that the numerator of (6) is congruent to \(16\sum_{p\equiv1\bmod4}h(p)\bmod32\). The squarefree determinant formula then gives
\[
          \mathcal L(N)\equiv4h(D_0)\pmod8
                  \qquad(N\text{ odd and squarefree}).           \tag{7}
\]
The mod-eight determinant formula identifies \(h(D_0)\bmod2\). [Squarefree mod-eight determinant](frobenius-digit-states-for-the-gauss-determinant.md#norm-recurrence-and-the-first-two-residues)

## The first finite norm correction

All nonconstant coefficients in \(D_N(1+u)/D_0\) are even, because every nonconstant coefficient of \(P_N(1+u,X)\) is paired. Thus the scalar polynomial has the form \(1+\mathcal L(N)u+2u^2A(u)\) with \(2\)-adically integral \(A\in\mathbb Z_2[u]\). With \(\delta=r-1\) and \(s=v_2(\delta)\ge2\), comparing \(u=\delta\) to \(u=2\delta+\delta^2\) gives
\[
 \frac{D_N(r^2)}{D_N(r)}
            \equiv1+\delta\mathcal L(N)\pmod{2^{s+3}}.
\]
The quadratic remainder has valuation at least \(2s+1\ge s+3\), and \(\mathcal L(N)\) is even. On squarefree \(N\), squaring and applying (7) gives
\[
 \operatorname{Norm}(1+C(r)/B(r)^2)
            \equiv1+8\delta h(D_0)\pmod{2^{s+4}}.                 \tag{8}
\]
At this precision \(C/B^2\equiv C\), since \(B^2\equiv1\pmod4\). Terms of determinant degree at least two in \(C/B^2\) vanish. Thus the left side of (8) is \(1+\operatorname{Tr}C\) at this precision. Formula (1) evaluates the trace by retaining \(N\mid w^2+j^2\). Dividing by \(4\delta\) and reducing modulo four, the weight becomes \(N-2w\) since \(N^2\equiv1\pmod4\) and \(r\equiv1\pmod4\). On squarefree inputs \(j=0\) is absent since \(N\mid w^2\) would force \(N\mid w\). The terms at \(j,-j\) have equal odd weight. Consequently (8) gives
\[
 \#\{(w,j):0<j<w\le H,\ j\not\equiv w\ (2),\ N\mid w^2+j^2\}
                     \equiv h(D_0)\pmod2.                        \tag{9}
\]
For \(r=5\), the correction can therefore carry the determinant bit at precision \(64\). Equation (9) identifies the required aggregate as the parity of canonical null-conic representatives of mixed parity.

Directly expanding the double carry sum in (1) visits \(O(N^2)\) pairs. A dense alternative constructs each paired input in \(O(N\operatorname{poly}(k+\log N))\) bit work and uses two cyclic products to obtain \(C\). At precision \(k+1\), inverse and trace-log arithmetic for (2) uses \(O(k)\) further cyclic products with \(N\) coefficient positions, followed by scalar exponentiation. In the trace log, extract \(2^{s+2}\) from \(C/B^2\) before forming the powers and absorb the dyadic part of each denominator into the corresponding power of two. Each cyclic product costs \(\widetilde O(N(k+\log N))\) bit work by packed convolution. This charges at most \(O(k)\) such stages, hence \(O(k^2)\) cyclic products in total, to approach the unweighted norm. Formula (3) uses one dense cyclic inverse and a cyclic product. These are concrete bit costs for those implementations and leave the target-cost parity acquisition and initial norm open.

A fixed check compared (5) with ten cyclic determinants evaluated to first order in a square-zero variable modulo \(4096\), including repeated prime powers. At \(r=5,9,13\) it checked thirty carry identities and relative norms, and checked (7) and (9) on the squarefree fixtures.
