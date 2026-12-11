# Unramified quartics with different Frobenius elements at the input primes

Local discussion, 10 December 2026. For an odd squarefree semiprime \(N=pq\), one can construct two everywhere-unramified cyclic quartic extensions of the same number field \(K\), together with an explicit ideal of norm \(N\). In one extension both marked primes split completely. In the other exactly one splits completely and the remaining one has Frobenius of order two. A Jacobi symbol certifies the distinction using \(N\) alone. The construction uses expected polynomial bit work or returns a proper divisor during setup. The fields can have constant degree. Additional twists over the same \(K\) distinguish all marked primes of a general odd squarefree input with high probability. We give the construction, the probability bound and what is detected by the available ideal operations.

## A simultaneous choice of interior sites

Use the [three quadratic unit frames](/tmp/three-quadratic-unit-frames-and-a-prescribed-local-branch-discussion.md). Fix an odd \(m\ge1\) and \(r\ge1\), put \(s=4+8r\), \(h=m+s\), \(k=100h^2\), \(a=2B^k\). Write \(C=\prod_{i=1}^m c_i\) for the product of the positive differences \(c_i=B^{k+i}-B^{k-i}\). Retain the \(m\) exterior sites \(b_i=B^{k+i}+B^{k-i}\) and take \(s\) distinct interior sites \(e_\nu\) in increasing order in \((a/8,7a/8)\), with gaps at least \(a/(8s)\). Write \(f(Y)=\prod_b(Y-b^2)-1\) with all \(h\) sites. We require \(16\mid B,e_\nu\) and prescribe \(e_\nu/a\bmod N\). The residues are computed before taking real-separated integer lifts.

Write \(\ell(z)=1-z^2\) and \(T(t)=(t,(3t-1)/(t+1),(3t+1)/(1-t))\). The product of the three \(\ell\)-values is \(-64t^2\), and the sum of their reciprocals is \((7+t^2)/(4(1-t^2))\). For each of \(r\) independent parameters \(t_j\) supply a block of eight residues, consisting of \(T(t_j),T(1/t_j),0,0\). Reorder within that block to put \(0,t_j\) in its second and third positions. Each block has product of \(\ell\)-values \(2^{12}\) and sum of reciprocal \(\ell\)-values \(7/2\), independent of the parameter. Require \(t_j,t_j-1,t_j+1\) to be units modulo \(N\).

The first four residues consist of \(0,T(x)\), with
\[
 H=2^{3+6r}a^s C,\qquad x=1/H\bmod N.
\]
The site product at \(Y=a^2\) is 1 modulo \(N\), by the \(r\) block products and \((-1)^m=-1\) from the exterior factors. The normalized derivative \(a^2 f'(a^2)\) is
\[
 S=1+\frac{7+x^2}{4(1-x^2)}+\frac{7r}{2}
       -\sum_{i=1}^m\frac{4B^{2i}}{(B^{2i}-1)^2}\pmod N .
\]
Choose \(B\) by the polynomial scan in the unit-frame discussion. Explicitly invert \(B H(H^2-1)\prod_i(B^{2i}-1)\) and the numerator obtained after multiplying \(S\) by \(4(H^2-1)\prod_i(B^{2i}-1)^2\). This numerator is nonzero with leading coefficient \((11+14r)\operatorname{lc}(H)^2\). The guard product has degree \(O(hk+h^2)\), and the prime divisors of its leading coefficient are at most \(11+14r\). After trial division through the degree plus \(32+14r\), some one of the first degree-plus-one residues works or gives a proper gcd. Use CRT to lift \(B\) into \([N+16,17N+32]\) with \(16\mid B\).

Use the \(x\)-site in the first four positions to prescribe \(f(a^2)/N\equiv f'(a^2)\bmod N\) by a linear correction modulo \(N^2\). Then lift every interior site to the desired interval modulo \(16N^2\). The intervals have enough room since \(a=2B^{100h^2}\). These choices guarantee a base completion \(\mathbb Q_p\) at a specified prime over each \(p\mid N\) with
\[
             y_p\equiv a^2-N\bmod p^{2v_p(N)} .
\]
As in the unit-frame construction, \(f\) and \(f(Z^2)\) are irreducible by evaluation of their monic factors at the distinct integer sites. The field \(F=\mathbb Q(y)\) is totally real and each real root lies within one of its site. The earlier three unit frames remain full on \(F(\sqrt y,\sqrt{y-a^2})\): there are now \(s\) interior abscissas, so the off-diagonal logarithm bound for their affine ratios is \(O(\log(2s))\) using the prescribed spacing. The diagonal lower bound \(2\log(a/16)\) still gives strict dominance. All field and unit data written here have polynomial bit size in \(h,\log N\).

## The cyclic quartics

In this section take \(z^2=y,\ v^2=a^2-y\). Put \(K=F(zv)\), \(J=F(z,v)\). The fields \(F(z)\), \(F(v)\) are distinct quadratic extensions of \(F\), since \(F(z)\) is totally real and \(F(v)\) has nonreal embeddings at exterior sites. The field \(K\) has real places over the interior sites and nonreal places over the exterior sites.

If \(j\) indexes one of the eight-site blocks, let \(i\) be the position of its second site in the entire increasing list of sites, so \(i\) is even. The element
\[
       D_j=(y-e_i^2)(y-e_{i+1}^2)
\]
is a totally positive integral unit. Indeed the nearby \(i\)-th real root is below \(e_i^2\) and the next is above \(e_{i+1}^2\), since \(h\) is odd, \(i\) is even, and the product of differences equals \(+1\) at every root. All real roots lie outside the open interval between those two adjacent sites. Also \(D_j\equiv y^2\bmod 256\). The selected two residues give \(D_j(a^2)\equiv a^4(1-t_j^2)\bmod N\).

For any \(D\in\{1,D_1,\ldots,D_r\}\) set
\[
             L_D=J(\sqrt{D(a+z)}).
\]
This has degree two over \(J\). Indeed over \(F(z)\) the norm of \(D(a+z)\) to \(F\) equals \(D^2(a^2-y)\), a nonsquare in \(F\) by its negative real embeddings. Neither a square nor \(v^2\) times a square in \(F(z)\) has nonsquare norm. On \(U=\sqrt{D(a+z)}\), \(V=Dv/U\), the transformation \(U\mapsto V,\ V\mapsto-U\) interchanges \(z,-z\), negates \(v\) and fixes \(zv\). It defines an automorphism since \(V^2=D(a-z)\) and recovers \(z,v\) from \(U,V\). It has order four, proving \(L_D/K\) cyclic quartic.

These extensions are unramified at every finite and infinite place. At an odd prime of \(F\), at least one of \(y,a^2-y\) is a unit: simultaneous vanishing would be over \(B\), where \(y\) is a unit. Over \(K\) their product is a square, so \(J/K\) is obtained locally by taking a square root of a unit. Similarly, over \(F(z)\) the pair \(a+z,a-z\) is relatively prime away from 2: a common prime would divide \(B,z\), which is impossible. Over \(J\) their product is \(v^2\), so the local quadratic step uses a unit radicand, including its twist by \(D\).

At 2 all sites are multiples of 16. Thus \(y^h\equiv1\bmod256\); \(h\) is odd, so \(y\) is a local square. This splits \(J/K\) at 2. Also \(z^{2h}\equiv1\bmod256\), and one of \(z^h-1,z^h+1\) has valuation at most \(v(2)\) by their difference. The other has valuation at least \(7v(2)\). Hence one of \(z,-z\) is a local square, by Hensel lifting and oddness of \(h\). The unit \(1-a^2/z^2\) is a local square, so adjoining \(v\) makes \(-1\) square wherever needed. The element \(a+z=z(1+a/z)\) is therefore square in the dyadic completions of \(J\), and \(D/y^2\equiv1\bmod256\) in the case \(D=D_j\). Thus the quadratic step over \(J\) splits there. At every real place of \(K\), \(0<y<a^2\); both signs of \(z\) have \(a+z>0\), and \(D>0\).

## What the Frobenius elements distinguish

For squarefree \(N\), let \(\mathfrak P_p\) be the prime of \(K\) above the marked \(F\)-prime for \(p\mid N\). Its residue field is \(\mathbb F_p\) because the local quadratic step \(K/F\) ramifies there; the local squareclass of \(y_p(a^2-y_p)\) is \(N\). The extension \(J/K\) splits there since \(y_p\) is a square. In the branch \(z\equiv+a\bmod p\), \(a+z\) is a unit with square residue \(2a=4B^k\). The branch with \(z\equiv-a\bmod p\) yields the same extension over \(J\) by the complementary radicand \(a-z\). Thus the Frobenius element of \(\mathfrak P_p\) in \(L_1/K\) is the identity; in \(L_{D_j}/K\) it is the identity or the square of the exhibited order-four automorphism according as
\[
                          \left(\frac{1-t_j^2}{p}\right)=+1\quad\hbox{or}\quad-1 .
\]
Equivalently these primes split completely or have residue degree two. Distinct behavior at a marked prime proves the corresponding fields distinct.

For \(N=pq\) take \(r=1\). Draw \(t\) uniformly modulo \(N\), check the unit conditions by gcd, and keep a draw with Jacobi symbol \((\frac{1-t^2}{N})=-1\). The local signs then differ. The exact local average of \((\frac{1-t^2}{p})\) over \(t\notin\{0,1,-1\}\) is \((-1-(\frac{-1}{p}))/(p-3)\). To see this, count \(p-1\) solutions of \(u^2=t^2-1\) by \((t-u)(t+u)=1\), and remove the term at \(t=0\) from the resulting character sum. The CRT therefore gives a constant probability for the desired sign and unit conditions at both primes after the trial division above. Sampling and Jacobi tests have expected polynomial bit cost. This part uses the elementary conic count.

For arbitrary odd squarefree \(N\), take independent \(t_j\), repeating a nonunit draw with gcd \(N\) and returning any proper gcd. The law of each retained \(t_j\), conditional on retention, is the product of the local uniform laws away from \(0,\pm1\). The probability in one raw draw of either retention or a proper factor is bounded below by an absolute constant. For any two different input primes the probability of equal signs in a retained coordinate is at most \(0.51\) after the stated trial cutoff, using the displayed local means. Thus, conditional on returning the bank, the probability of any coinciding pair of sign vectors is at most \(\binom{\omega(N)}2(0.51)^r\). Choosing \(r=O(\log\log(3N)+\log(1/\epsilon))\) with a sufficiently large constant makes this at most \(\epsilon\). All extensions use the same chosen base. The output consists of \(r+1\) separate quartic presentations, and the cost does not charge a dense representation of their compositum.

The ideal \((N,y-a^2,zv)\) in the written order \(\mathbb Z[y,zv]\) has quotient \(\mathbb Z/N\). It extends to \(\prod_{p\mid N}\mathfrak P_p\) in the maximal order: at the selected prime the quadratic local order is Eisenstein since \(v_p(N)=1\), and at all other components the displayed ideal is the unit ideal. Its Artin element is known in every displayed field by multiplying the local signs, hence by a Jacobi symbol. The procedure does not give the individual hidden primes. In particular, both fields principalize the same ideal \((a+z,v)\) after extending it from \(J\): its square is \((a+z)\) because \(a+z,a-z\) are coprime also at 2 in this construction. The two generators in the compositum differ only by the unit \(\sqrt{D_j}\). A computation that recovers the two distinct Frobenius components of the marked finite algebra, or supplies a separate ideal selecting one sign, would give a divisor. Producing that computation remains open.
