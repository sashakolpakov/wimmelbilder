# The frequency of global splits after a critical square and local norm tests

Let \(n\) be an odd nonsquare composite, \(L=\lceil\log_2(2n)\rceil\), \(d=2k\), and \(k\asymp(L/\log(2L))^{1/4}\). In the unpadded consecutive-evaluation construction choose the least even \(s\ge2\) with \(b^k\ge n\), where \(b=s(s+1)\). Put \(C=2s+1,\ c=C^2=4b+1,\ P(X)=X^2-CX,\ R=d-2\). Then \(\log b=(\log n)/k+O(1)\), \(k\log(2k)=o(\log b)\), and \(k\log L=o(\log n)\). Fix an admissible binary target \(f_h\) of that construction. All fields counted below are monic integer polynomials \(F\) of degree \(d\) with this reduction and \(F(-b)=n\). In particular \(F\) is irreducible. [Consecutive evaluations](consecutive-evaluations-in-an-exact-quadratic-norm-field.md) · [Unpadded construction and clean prime](removing-trivial-factors-from-consecutive-evaluation-norms.md)

At coefficient height \(H=b^{3+o(1)}\), at most \(n^{1/2+o(1)}\) of these fields give a global split of \(F(P(X))\). Under the uniform law with an integral square at the critical value, the split probability is at most \(n^{-5/2+o(1)}\). This bound persists after imposing the square test at every real place, the clean prime and one pack of complete local norm tests within the size guards below. With the specified height slack and the clean prime drawn as prescribed, the probability is **\(n^{-5/2+o(1)}\)**, including the matching lower bound. The counting argument arose in discussion with ROOT and the authors of the real-place and finite-prime samplers. It concerns these uniform laws.

## Counting possible global norm factors

A split gives a monic integer factor \(G(X)=A(P(X))+XB(P(X))\), where \(A\) is monic of degree \(k\) and \(\deg B\le k-1\). It satisfies \(F(T)=A(T)^2+CA(T)B(T)-TB(T)^2\). The signed values \(G(s)=U,\ G(s+1)=V\) have product \(n\). There are at most \(2\tau(n)=n^{o(1)}\) ordered choices. Indeed, for any fixed \(\epsilon>0\), primes above \(2^{1/\epsilon}\) contribute at most \(n^\epsilon\) to \(\tau(n)\), using \(1+e\le2^e\) at exponent \(e\). The finitely many smaller primes contribute at most a fixed power of \(1+L\). Each choice fixes \(A(-b)=(s+1)U-sV\) and \(B(-b)=V-U\).

For \(j=1,\ldots,k-1\) let \(\beta,\beta'\) be the roots of \(Z^2-CZ-j\), and \(m_j=b+j\). Eventually \(C^2<C^2+4j<(C+1)^2\), so the roots are real quadratic conjugates. The integers \(A(j),B(j)\) are in fixed residue classes modulo \(m_j\). Their images \(x=A(j)+\beta B(j),\ y=A(j)+\beta'B(j)\) lie in a translate of the lattice
\[
 \Lambda_j=m_j\{(a+\beta e,a+\beta'e):a,e\in\mathbb Z\}.
\]
This map of integer pairs is injective. The determinant of the lattice is \(m_j^2\sqrt{C^2+4j}\). Every nonzero difference has \(|\Delta x\,\Delta y|\ge m_j^2\), since the norm of a nonzero quadratic algebraic integer is a nonzero integer.

Here \(xy=F(j)\ne0\), and \(|xy|\le T_*=(d+1)H k^d\). Both embeddings are bounded by some \(V_*\) with \(\log V_*=O(d\log(C+H+d+3))\). Every root of \(F\) has modulus at most \(1+H\), so every root of \(G\) has modulus at most \(C+\sqrt{1+H}\) by the quadratic formula. Evaluate the monic product \(G\) at \(\beta,\beta'\), both of modulus at most \(C+\sqrt{k}\). Since \(|xy|\ge1\), the range of \(|x|\) is covered by \(O(1+\log V_*)\) signed dyadic bins \(\xi\le|x|\le2\xi\).

In each bin rescale \(x\) by \(\sqrt{T_*}/\xi\) and \(y\) by its reciprocal. The points now lie in a square of side \(S=4\sqrt{T_*}\). The determinant \(\Delta=m_j^2\sqrt{C^2+4j}\) and the lower bound on difference products are unchanged. The shortest nonzero lattice vector has Euclidean length \(\lambda\ge m_j\). If the square contains two points of the coset, \(\lambda\le\sqrt2 S\). Parallel lines through the points of the coset in the direction of a shortest vector have spacing \(\Delta/\lambda\), because that vector extends to a lattice basis. At most \(1+\sqrt2S\lambda/\Delta\) lines meet the square, with at most \(1+\sqrt2 S/\lambda\) points per line. Multiplication, using both bounds on \(\lambda\), gives
\[
 O\!\left(1+\frac{\sqrt{T_*}}{m_j}+\frac{T_*}{m_j^2\sqrt{C^2+4j}}\right)
\]
points, also valid for a singleton or an empty bin. Since \(T_*=b^{3+o(1)},\ m_j\asymp b\) and \(\sqrt{C^2+4j}\asymp\sqrt b\), this is \(b^{1/2+o(1)}\) uniformly in the site. The bin count is \(b^{o(1)}\). The \(k-1\) sites and \(-b\) determine \(A,B\) by interpolation using monicity of \(A\). Multiplying these bounds and summing over signed divisor pairs proves the numerator bound.

## Counting the fields retained by the local conditions

Take \(q=1\) or one eligible clean prime \(q\asymp L^4\). Prescribe distinct odd auxiliary primes of product \(D\), coprime to \(qn\), allowing \(D=1\). At each \(p\mid D\) require a monic local factor \(J\) with \(F(P)=J(X)J(C-X)\). Write \(Q=qD\). Assume
\[
 H\ge100b^3,\qquad H\ge1000d b c Q,\qquad X_*=\sqrt{H c^R/b}\ge100Q .
\]
These conditions allow \(H=b^{3+o(1)}\), for example for \(Q\le b^{1-\epsilon}\) with fixed \(\epsilon>0\). Increase \(H\) to meet the height guards of the chosen sampler as well. [Critical-square law](sampling-an-integral-square-at-the-critical-value-of-a-quadratic-norm.md) · [Sequential coefficient ranks and real-place acceptance](real-place-square-tests-on-consecutive-evaluation-fields.md) · [Complete local norms](complete-local-norms-on-a-critical-square-integer-field.md)

Fix one eligible clean field class when \(q>1\) and one of its nonzero square-root residues. When \(q=1\) use odd parity alone. There are \(\gg X_*/q\) positive odd choices of \(t\) in \([X_*/\sqrt2,X_*]\) in the prescribed class. The fields will have \(4^dF(-c/4)=t^2\). At each auxiliary \(p\), for each such \(t\), prescribe
\[
 J(s)=u,\qquad J(s+1)=n/u,\qquad J(C/2)=t/2^d\pmod p .
\]
The sites are distinct in every odd characteristic. Each nonzero \(u\) gives \(p^{d-3}\) monic degree-\(d\) interpolants. Each produces a local polynomial \(F_p\) by the norm identity, with both imposed evaluations. For a single \(F_p\), at most \(2^{2d}\) monic divisors of \(F_p(P)\) could be \(J\), by unique factorization and total degree, including multiplicities. Thus at least \(p^R(1-1/p)2^{-2d}\) distinct choices of \(F_p\) exist for every \(t\).

For fixed \(t\) and one tuple of these choices the integer field has unique coordinates \(F=F_t+2(Y+b)(c+4Y)Z,\ \deg Z<R\), as in the sequential sampler. Here \(F_t\) is a particular solution for the binary reduction and two exact evaluations. The tuple fixes \(Z\bmod Q\) by polynomial division and CRT, since the two linear factors have distinct roots and unit leading coefficients at the odd primes. In ascending order each \(f_i=[Y^i]F,\ 0\le i<R\), can be chosen in a progression of step \(2bcQ\) in \([-H,H]\), determining \(Z_i\). The per-row count is \((H/(bcQ))(1+O(1/d))\), with the floor loss controlled by the displayed guards. Restrict the last of these rows to \(f_{R-1}\le-7H/8\), retaining an absolute fraction. Both final coefficients obey the height bound throughout this set, and the derivative estimate for \(F(-x)/x^R\) gives positivity for \(x\ge b+1/4\). Thus all these fields pass the real-place test. The resulting count is \(\gg(H/(bcQ))^R\) with an absolute leading constant. The same common caps on ranks implement the joint uniform law by sampling local pairs of field and root, then rejecting on the height and real-place tests as in the linked constructions.

Distinct roots, field tuples and rank sequences give distinct integer polynomials. Summing gives at least a constant times
\[
 \frac{X_*}{q}\left(\frac{H}{bcq}\right)^R
                 \prod_{p\mid D}\big[(1-1/p)2^{-2d}\big].
\]
The guards imply \(\log D=O(\log b)\). The number \(\omega(D)\) of distinct primes is \(O(1+\log(2D)/\log\log(3D))\), since their product is at least \(\omega(D)!\). Hence \(d\omega(D)=o(\log n)\), and \((R+1)\log q=o(\log n)\). The displayed count is at least \(n^{3-o(1)}\), since \(X_*=n^{1+o(1)}\) and \((H/(bc))^R=n^{2+o(1)}\). Conversely the unconstrained critical-square field count is \(O(X_*\lceil(2H+1)/(2bc)\rceil^R)=n^{3+o(1)}\), using all \(t\le4X_*\) and all lower row slots. These two estimates also enclose the count for any intermediate collection of the stated tests, including a pack that only excludes simple roots with nonsquare \(C^2+4Y\): every complete norm passes that necessary test. Dividing the global numerator by the lower count gives the probability upper bound for every eligible \(q\).

## Matching lower bound from a fixed original split

Fix any positive nontrivial factorization \(UV=n\). For \(q=1\), or for a clean prime good for this split, take the planted \(A,B\) from the unpadded construction, including its patch to an eligible irreducible local witness when \(q>1\). Good clean primes have proportion \(1-O(L/Y_0)\) among the eligible primes of its interval \([Y_0,2Y_0]\), \(Y_0\asymp L^4\). Take \(H\ge4H_{\rm plant}\) for the public planting height in that construction. This is compatible with \(H=b^{3+o(1)}\). Hold the norm coordinate \(B\) fixed and replace \(A\) by
\[
         A+2q(T+b)D_0(T),\qquad \deg D_0\le k-2,\qquad
         \|D_0\|_\infty\le\lfloor s/(8q)\rfloor .
\]
These choices keep the binary data, both integer endpoints, monicity, and the chosen clean reduction. The coefficient increment is at most \((b+1)s/4\), smaller than the public bound on \(A\) used in \(H_{\rm plant}\). Doubling that bound at most quadruples the planting height. All resulting fields therefore fit. Distinct choices give distinct fields: equality with \(A'\) in place of \(A\) requires \((A-A')(A+A'+CB)=0\), and the second factor has degree \(k\) with leading coefficient two. Every one is an actual global norm and passes all auxiliary and real-place tests. There are \((2\lfloor s/(8q)\rfloor+1)^{k-1}=n^{1/2-o(1)}\) or more such fields, since \(q\le O(L^4)\) and \(s^2\asymp b\).

Dividing this count by the upper critical-square field count gives the matching probability lower bound for each clean prime good for the fixed split, and for \(q=1\). Averaging over the prescribed random clean prime retains the same exponent. This establishes the stated rate for the conditioned laws without assuming that every individual clean prime preserves the planted split.
