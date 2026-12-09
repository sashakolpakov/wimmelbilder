# Factored coordinate-plane updates on scaled shells

This note acquires an exact finite coordinate-plane conditional from a **supplied complete factorization of its residual integer**. Its numerical divisor inventory is charged. It also records the discriminant of a general written plane and an exact example where every coordinate block of size at most three preserves the trivial component. These statements do not acquire a uniform full-shell sampler or an all-input useful-component probability.

## 1. A factored conic terminal

Let \(n>1\) and \(C>0\) be integers with \(\gcd(C,n)=1\), and supply the complete prime-power factorization of \(C\). There is an exact algorithm listing
\[
 \mathcal C_{n,C}=\{(z,t)\in\mathbb Z^2:z^2+nt^2=C\}                 \tag{1}
\]
and sampling uniformly from this finite set if it is nonempty, in expected bit work
\[
 \tau(C)\operatorname{poly}(\log(n+1),\log(C+1),
                     \text{written factorization length}).       \tag{2}
\]
The algorithm verifies the supplied factorization; the cost of discovering it is not included. All output coordinates have \(O(\log(C+1))\) bits. Empty sets are reported exactly.

For every \(g>0\) with \(g^2\mid C\), put \(m=C/g^2\). We seek primitive solutions \(X^2+nY^2=m\), restoring \((z,t)=g(X,Y)\). If \(m=1\), the solutions are exactly \((\pm1,0)\). For \(m>1\), enumerate all
\[
                     \rho^2\equiv-n\pmod m.                       \tag{3}
\]
The supplied factorization prices these roots: at an odd prime use an exact randomized modular-square-root algorithm with expected polynomial bit work (a random quadratic nonresidue is found with constant acceptance), then ordinary unit-root Hensel lifting. At \(2^\nu\), lift the at most four surviving roots one binary digit at a time. Combine local roots by CRT. These procedures test nonexistence exactly; no factoring of \(n\) is needed.

For each root use the lattice
\[
 L_\rho=\{(X,Y):X\equiv\rho Y\pmod m\},\qquad
 G_\rho=\begin{pmatrix}m^2&m\rho\\m\rho&\rho^2+n\end{pmatrix},        \tag{4}
\]
where the displayed Gram matrix belongs to the basis \((m,0),(\rho,1)\) in the norm \(X^2+nY^2\). Exact rank-two shortest-vector computation has polynomial bit cost; this is also a fixed-rank instance of the exact rational-Gram lattice operations used in the [four-free-square source](flatness-and-uniform-shells-with-four-free-squares.md). Retain a shortest vector precisely when its norm is \(m\) and its two ambient coordinates are coprime, and output both signs after multiplication by \(g\).

Here is why this single shortest-vector test recovers every solution. A primitive solution has \(\gcd(Y,m)=1\), since a prime dividing both \(Y\) and \(m\) would divide \(X\). Thus it defines the unique root \(\rho=XY^{-1}\pmod m\). Under the real scaling \((X,Y)\mapsto(X,\sqrt n\,Y)\), the lattice in (4) has covolume \(m\sqrt n>m\). A primitive norm-\(m\) solution and an independent vector of norm at most \(m\) would span a parallelogram of area at most \(m\), impossible. Every shortest vector is consequently collinear with the solution. Ambient primitivity forces every integral vector on that line to be an integer multiple, so the shortest vectors are exactly its two signs. Conversely every retained vector is checked directly. The original solution has the unique content \(g=\gcd(z,t)\), so all points in (1) are obtained. Deduplication, if used, preserves exact finite uniform selection.

The complete inventory includes contents, the prime 2, and \(m=1\). For \(p^e\parallel C\) with \(p\) odd, the root-count upper bounds at residual exponents \(e,e-2,\ldots\) are 2 at positive exponents and 1 at exponent zero; their sum is \(e+1\). For \(2^e\parallel C\), use bounds 1, 1, 2, 4 at residual exponents \(0,1,2,\ge3\), respectively. Their sum over \(e,e-2,\ldots\) is at most \(2(e+1)\). Multiplication over primes gives
\[
 \#\{(g,\rho)\text{ entries, including }m=1\}\le2\tau(C),\qquad
 |\mathcal C_{n,C}|\le4\tau(C).                                   \tag{5}
\]
For odd \(C\), the first bound improves to \(\tau(C)\). Content enumeration itself has at most \(\tau(C)\) entries. All lattice, root-lifting, and CRT data have polynomial bit height. Uniform selection from the explicitly acquired list uses fair bits and integer rejection, proving (2). The numerical quantity \(\tau(C)\) has not been replaced by its logarithm.

## 2. The native coordinate conditional

For odd \(n\ge3\), set \(c=(n+1)/2\) and \(H=c^2+n\). The [quaternary-shell receiver](../one-quaternary-shell-with-thirty-six-trivial-points.md) concerns
\[
                z^2+n(x_1^2+x_2^2+x_3^2)=H.                     \tag{6}
\]
Fix two completing coordinates \(a,b\). The remaining pair obeys (1) with
\[
 C=H-n(a^2+b^2),\qquad C\equiv c^2\pmod n,\qquad \gcd(C,n)=1.      \tag{7}
\]
For a block through an existing point, \(C>0\): it is nonnegative by (6), and (7) excludes zero. Thus a supplied complete factorization of \(C\) gives the exact uniform conditional on this coordinate plane, with all signs and ordered coordinates retained.

At the 36 trivial points, \(z=\pm c\) has completing norm 1 and \(z=\pm(c-1)\) has completing norm 2. Every such coordinate block therefore has
\[
                         C\in\{H,c^2,(c-1)^2\}.                  \tag{8}
\]
This identifies the residual operands; it does not supply their factorizations or bound their divisor counts by a quarter-exponential budget. If an acquired block contains a mixed root, its complete list finds one and \(\gcd(2z-1,n)\) verifies a proper factor. No assertion here guarantees such a point in a given block.

## 3. General written planes and directions

Let \(Q=\operatorname{diag}(1,n,n,n)\), and let an integral rank-two matrix \(U\) specify the update lattice \(v+U\mathbb Z^2\). For all ambient integer points in a rational plane, use a saturated basis of its direction lattice. Write the rows of \(U\) as \(u_0,u_1,u_2,u_3\). Cauchy--Binet gives the exact determinant ledger
\[
 \det(U^TQU)=n\left(\sum_{j=1}^3\det(u_0,u_j)^2+
                    n\sum_{1\le i<j\le3}\det(u_i,u_j)^2\right).   \tag{9}
\]
Let \(d\) be the gcd of the three entries of the symmetric Gram matrix \(U^TQU\). If \(1<\gcd(d,n)<n\), the supplied plane metadata already gives a proper factor. If \(n\mid d\), then at every odd \(p\mid n\) its diagonal entries force both entries of \(u_0\) to vanish modulo \(p\). Every permitted move in this affine lattice fixes \(z\bmod p\); on (6), this fixes the local root sign, also for repeated prime powers. In the remaining case \(\gcd(d,n)=1\), the primitive binary determinant \(\det(U^TQU)/d^2\) is still divisible by \(n\). Thus arbitrary plane writing does not automatically produce a binary norm problem of known small discriminant. This ledger does not exclude a different joint conic algorithm.

For comparison, a supplied primitive integer direction \(w\) through a known shell point \(v\) has at most one other intersection,
\[
           v+t w,\qquad t=-2\langle v,w\rangle_Q/Q(w).             \tag{10}
\]
It is integral precisely when \(t\) is an integer. This gives an exact polynomial-bit line conditional. At \(p\mid n\), \(z(v)\) is a unit. If \(p\mid w_z\), the local sign stays fixed; otherwise reducing (10) modulo \(p\) gives \(z(v+tw)=-z(v)\). A change flipping signs at a nonempty proper set of prime divisors therefore exposes the proper gcd \(\gcd(w_z,n)\) already in the written direction. This statement concerns supplied directions; the conic terminal above acquires its entire finite block jointly.

## 4. An exact closed set for coordinate blocks of size at most three

Take the symbolic instance \(n=85=5\cdot17\). Then \(c=43\), \(H=1934\), and \(|z|\le43\). The four roots of \(z^2\equiv64\pmod{85}\) are \(8,42,43,77\). Their physical lifts are
\[
                 z=\pm43,\ \pm42,\ \pm8.
\]
The first two pairs give the 36 trivial points, whose completing coordinates all have absolute value at most 1. The mixed pair \(z=\pm8\) has completing norm
\[
                        (1934-64)/85=22.
\]
Every representation of 22 by three squares is a signed permutation of \((3,3,2)\): a coordinate of absolute value 4 leaves 6, which is not two squares; a maximum at most 2 cannot reach 22; with maximum 3 the remaining sum 13 forces \(9+4\). Hence every mixed point has all three completing coordinates of absolute value at least 2.

A coordinate update of at most three variables either fixes \(z\), preserving its local signs, or fixes at least one completing coordinate. Starting at a trivial point that fixed coordinate is \(0\) or \(\pm1\), excluding every mixed point. Consequently the 36-point trivial set is closed under any sequence of such updates, including adaptive choices and exact normalized conditionals. This is a statement about these coordinate blocks on this input. It gives no obstruction for a changed integral basis, a noncoordinate plane, or a full four-variable update.

The beta support reviewer derived the factored conic terminal and plane ledger; the convex-integer reviewer independently checked its root/content inventory and rank-two shortest-vector argument. ROOT supplied the exact \(n=85\) coordinate-block example, independently checked symbolically by the reviewers. No arithmetic experiment, target run, or simulation was used. The all-input quarter-exponential factoring goal remains open.
