# Paired Fourier signs at a prescribed displacement on a public elliptic orbit

Let \(N=pq\) be a product of distinct odd primes, \(S=\mathbb Z/N\), \(J\) its Jacobi character extended by zero, and \(e_N(x)=\exp(2\pi i x/N)\). Write \(\chi_v\) for the quadratic character at \(v\). The public signal parameter \(h\) and prescribed numerical bin displacement \(\ell\) satisfy

\[
 h,\quad \ell,\quad h+\ell,\quad h-\ell\ \in S^\times.
 \tag{1}
\]

A proper gcd in checking (1) gives a verified factor. An equality modulo the whole modulus falls outside (1). Trial division through 127 handles small prime factors in the stated probability estimates.

## Signal and outcome

Given a naming of \(p\), define \(a\) by \(a=h\bmod p,\ a=0\bmod q\), and fix the single signal \(f(x)=J(x)e_N(-a x)\). Use the unitary transform with negative exponent. The prime quadratic Gauss sums and CRT give

\[
 \widehat f(k)=N^{-1/2}\sum_{x\bmod N} f(x)e_N(-kx)
             =c_N G(k),\qquad
 G(k)=J(k+a)=\chi_p(k+h)\chi_q(k).
 \tag{2}
\]

Here \(c_N=1\) for \(N=1\bmod4\) and \(c_N=-i\) for \(N=3\bmod4\). Indeed the normalized negative-exponent Gauss sum at the unit frequency 1 is \(c_N\). Scaling the frequency by a unit multiplies it by its Jacobi character. When \(k+a\) is a nonunit a prime component sums its character with no additive twist and vanishes. The reported sign is \(G(k)\), with this public phase removed. Defining (2) does not supply a pointwise evaluation of the unknown modulation \(e_N(-a x)\).

The construction admits either of two choices before the initial draw.

* With \(A=1\), let the initial draw below name the prime \(p\). The resulting one signal has exact signs \(G(k)=J(k)\), \(G(k+\ell)=J(k+\ell)\) throughout the admitted orbit. Exchanging the primes reverses the second equality's sign on every orbit bin.
* With a previously fixed \(A\) of Jacobi symbol \(-1\), keep the existing name \(\chi_p(A)=+1\). On every admitted bin the exact signs are \(J(k)\) and \(\varepsilon J(k+\ell)\) for **one packet-wide bit** \(\varepsilon\). Reporting \(\varepsilon=+1\) is correct throughout with initial probability \(1/2+O(p^{-1/2}+q^{-1/2})\). Keeping both candidates requires two sign sequences irrespective of the number of readings. In this case exchanging the prime names reverses both individual signs.

One accepted seed fixes \(A,d,h,\ell\) and the signal throughout all subsequent group operations. Subsequent draws are from a cyclic coset determined by this seed.

## Initial public draw

Draw \(u_0\) uniformly modulo \(N\). Define

\[
 C(u)=(h+\ell)A u^2-\ell,\qquad D(u)=\ell A u^2+h-\ell,\qquad
 F(u)=C(u)D(u)=L u^4+M u^2+K,
\]
\[
 L=\ell(h+\ell)A^2,\qquad M=A(h^2-2\ell^2),\qquad K=-\ell(h-\ell).
\]

Require \(u_0,\ Au_0^2-1,\ C(u_0),D(u_0)\) to be units. Set \(d=C(u_0)/D(u_0)\), require \(J(d)=-1\), and set \(W_0=dD(u_0)\). Then \(W_0^2=dF(u_0)\). In the first case name \(p\) by \(\chi_p(d)=+1\). In the second case put \(\varepsilon=\chi_p(d)\) in the probability analysis. The algorithm does not test it.

At either prime \(v\), \(C,D\) have nonzero leading and constant coefficients, and their resultant as two linear polynomials in \(u^2\) is \(Ah^2\) up to sign. Thus \(F\) is squarefree of degree four. At its nonzeros \(\chi_v(d)=\chi_v(F(u_0))\). The squarefree-polynomial Weil bound gives \(\left|\sum_u\chi_v(F(u))\right|\le3\sqrt v\). Each specified sign admits \(v/2+O(\sqrt v)\) values after deletions. Explicitly the count is at least \((v-4-3\sqrt v)/2-3\), hence at least \(v/4\) for \(v>127\). The local choices are independent. The initial acceptance is \(1/2+O(p^{-1/2}+q^{-1/2})\) and is at least \(1/8\). The two ways to have \(J(d)=-1\) give the claimed conditional probability for \(\varepsilon\).

The first bin is \(k_0=h/(A u_0^2-1)\). The four seeds of each admissible \(k_0\) are precisely the four roots of \(u_0^2=(k_0+h)/(A k_0)\). Consequently \(k_0\) is exactly uniform on the slice where \(k_0,k_0+h,k_0+\ell,k_0+\ell+h\) are units, \((k_0+h)/(A k_0)\) is a square, and \(J((k_0+\ell+h)/(k_0+\ell))=-1\). Specifying either orientation of the last two local signs just restricts this slice.

## Paid odd multiples and their signs

Use the elliptic curve and public seed

\[
 E_d:\ y^2=x(x^2+dMx+d^2LK),\qquad C_*=dL,\qquad
 Q_0=(C_*u_0^2,\ C_*u_0W_0).
 \tag{3}
\]

The identity \(M^2-4LK=A^2h^4\), together with (1), gives good reduction at both primes. Substituting \(W_0^2=dF(u_0)\) verifies (3).

Draw \(j\) uniformly from \(0,\ldots,N^2-1\) and form \(Q=[2j+1]Q_0\) by binary elliptic addition. Discard infinity and nonunits in the following expressions. From the affine \(x\)-coordinate compute

\[
 t=x/C_*,\qquad k=h/(At-1).
 \tag{4}
\]

Require \(t,At-1,(h+\ell)At-\ell,\ell At+h-\ell\) to be units. These tests ensure all four sites appearing in the sign identity are units.

For clarity, over a prime field the map on \(y^2=x(x^2+B_1x+B_2)\) that assigns the squareclass of \(x\) at regular points, \(1\) at infinity, and \(B_2\) at \((0,0)\), is a group homomorphism. For an affine chord or tangent \(y=mx+b\) the three abscissas have product \(b^2\). A line through \((0,0)\) gives product \(B_2\) for its two other abscissas, also with tangent multiplicity. Inversion preserves \(x\), and the vertical line and infinity cases follow. Therefore at each allowable odd multiple in (4), \(t\) is a nonzero square locally at both primes. Choose \(u^2=t\) for the proof and write \(W=y/(C_*u)\). Then (3) gives \(W^2=dF(u)\). In particular

\[
 \frac{k+h}{k}=A u^2,\qquad
 \frac{k+\ell+h}{k+\ell}=\frac{C(u)}{D(u)}
      =d\left(\frac{W}{dD(u)}\right)^2 .
 \tag{5}
\]

Equation (4) computes \(k\) directly and requires no extraction of \(u\). From (2), \(G(z)=J(z)\chi_p((z+h)/z)\) on the unit sites. Thus the two multipliers are \(\chi_p(A)\) and \(\chi_p(d)\), proving both versions of the sign claim.

Group operations take polynomial bit work in \(\log N\). With affine coordinates, test the secant or tangent denominators by gcd. A denominator zero at just one prime exposes a proper factor. At globally equal abscissas, equality, inversion and a tangent with zero ordinate are decided by the corresponding ordinate gcds, or give a proper factor. Global infinity is handled as the group identity. Thus the actual worker can return a verified factor whenever the two local addition branches separate. The distributional claims here use the reference process continued through such opportunities (it could use the resulting factors and CRT). They give a factor-or-reading implementation without conditioning the reference law on the absence of factor exits.

## Order and coverage

Let \(o_v\) be the order of \(Q_0\) at \(v=p,q\). Each seed can have a different twist, but over \(\overline{\mathbb F}_v\) the map \((x,y)\mapsto(x/d,y/(d\sqrt d))\) carries \(E_d\) to the **fixed** \(E_1\) for this \(h,\ell,A\). Its seed abscissa is \(L u_0^2\). For each \(m\), \(E_1[m]\) has at most \(m^2\) geometric points. Every abscissa has at most two seed preimages under \(u_0\mapsto L u_0^2\). On either local sign slice the order tail therefore satisfies

\[
 \Pr(o_v\le T)\ \le\ \frac{8}{v}\sum_{m=1}^{\lfloor T\rfloor}m^2 .
 \tag{6}
\]

The same bound holds when conditioning on the global Jacobi gate, a mixture of the two orientations. It applies over the initial seed draw. The local orders of a retained seed are fixed.

For a given seed the reference Haar law is uniform on the single global coset \(Q_0+\langle 2Q_0\rangle\). The period of \(j\) divides \(\operatorname{lcm}(o_p,o_q)\), bounded by \((\sqrt p+1)^2(\sqrt q+1)^2=O(N)\) by Hasse. Reducing \(N^2\) consecutive integers modulo this period gives total variation \(O(1/N)\) from that law. Each local projection of the coset is uniform on \(o_v/\gcd(2,o_v)\) points. The local exclusions comprise infinity and at most two points over each of four disallowed abscissas, for at most nine points in total. If both orders exceed \(T\), the Haar admission is at least \(1-36/T\). For large \(T\) conditioning on admission preserves an \(O(1/N)\) total-variation error. Each admissible \(k\) has at most two local point preimages, because (4) recovers \(x\) from \(k\). The projected support modulo either prime has size at least \(T/4-O(1)\), even after the opposite prime's deletions. Indeed globally retained mass is at least \(1-36/T\) and each individual local point had mass at most \(2/o_v\).

For example, \(T=\lfloor \min(p,q)^{1/3}/\log N\rfloor\) gives failure probability \(O((\log N)^{-3})\) from (6) in the growing-\(T\) regime. The worker takes a draw without knowing the factors or \(T\). Local orders may be correlated. The resulting readings are comparisons of the same signal at a fixed numerical displacement on the orbit's bins. Uniform coverage of prescribed absolute bins, physical access to \(f\), and a quarter-exponent factoring decoder remain separate requirements.
