# Prime contacts in a square using three quadratic norms

Let \(n=pq\) be supplied without its distinct odd prime factors, with \(p<q\le Rp\) for fixed rational \(R>1\). Test \(2,3\) by gcd at the start. For \(D\in\{2,3,6\}\) use the integer address
\[
                 f_D(A,i,j)=(A+i)^2-Dj^2 .
\]
A random translate of a square of side \(c_R n^{1/4}\) gives a proper gcd with probability bounded below in terms of \(R\) alone. A deterministic square of side \(O_R(n^{1/4})\) also contains a contact, even with odd first coordinate and even second coordinate. The product and an individual witness can be found in \(n^{1/4}\operatorname{poly}_R(\log n)\) bit operations. Here the square roots used to prove contact are local to the prime factors. The algorithm evaluates an integer norm throughout.

## A small square at a random translate

Choose \(D\) uniformly from the three choices and \(A\) uniformly modulo \(n\), independently. Use \(0\le i<T,\ 1\le j\le T\), with \(T=\lfloor n^{1/4}/(16R)\rfloor\). In all estimates below take \(n\) sufficiently large for fixed \(R\), using trial division for the bounded exceptions. In particular \(T\ge n^{1/4}/(32R)\).

For each \(r\in\{p,q\}\), at least one of \(2,3,6\) is a square modulo \(r\), since \((6/r)=(2/r)(3/r)\). If \(D\) is a nonsquare there, no site is a contact at \(r\), because \(0<j<r\). If \(s^2=D\bmod r\), then \(r\mid f_D(A,i,j)\) exactly when \(A\equiv-i\pm sj\bmod r\). Each one of these two maps separately has \(T^2\) distinct residues. In fact, a collision with differences \(a,b\) implies \(r\mid a^2-Db^2\). The integer is nonzero unless both differences are zero, since \(D\) is nonsquare over the rationals. Also \(|a^2-Db^2|\le6T^2<r\), since \(r\ge\sqrt{n/R}\).

For a fixed \(D\) split at \(r\), the probability that at least one site is a contact at \(r\) is therefore between \(T^2/r\) and \(2T^2/r\). For fixed \(D\) the events at the two primes are independent by the Chinese remainder theorem. With probability at least \(1/3\) the chosen \(D\) splits at \(p\). In this case \(T^2/p\ge1/(1024R^{5/2})\), while the contact probability at \(q\) is at most \(2T^2/q\le1/128\). Hence the product over the square has proper gcd with \(n\) with probability at least \(1/(6144R^{5/2})\). This charges both contact at \(p\) and absence at \(q\). Trying every \(D\) costs only three products.

If splitting at both primes is wanted, strip \(5\) as well and use the seven nonempty products of \(2,3,5\). The two rows of Legendre signs give two homogeneous binary linear conditions on the three exponent bits. A nonzero common solution exists. The three-element construction suffices for the mixed gcd above.

## Computing the product and finding a witness

Work in the free rank-two algebra \(\mathcal A=(\mathbb Z/n)[w]/(w^2-D)\). For finite coordinate lists \(I,J\), form the monic polynomial \(P(X)=\prod_{i\in I}(X+A+i)\) and evaluate it at every \(jw,\ j\in J\). Conjugation sends \(w\) to \(-w\), so the norm of \(\prod_{j\in J}P(jw)\) is exactly \(\prod_{i,j}f_D(A,i,j)\bmod n\). Equivalently the inner product is a resultant with the monic polynomial \(\prod_{j\in J}(X-jw)\), taken as its first argument. A subproduct tree builds \(P\), and a monic remainder tree evaluates it without inverting any point differences. A degree-\(m\) polynomial multiplication here reduces to a fixed number of residue-polynomial multiplications. Packing their coefficients in blocks of \(O(\log n+\log(2+m))\) bits and using fast integer multiplication gives quasi-linear bit cost in \(m(\log n+\log(2+m))\). Thus, for \(|I|,|J|\le T\), the whole calculation costs \(T\operatorname{poly}(\log n+\log(2+T))\) bit operations, including reductions. [Multipoint evaluation over commutative rings](https://flintlib.org/doc/algorithms/polynomials/subproduct-tree.html)

If the whole product has proper gcd \(g\), split one coordinate list in half and retain a subrectangle whose product has nontrivial gcd with \(g\). Repeat down to an individual site. This takes \(O(\log(2+T))\) product evaluations and finds a proper-gcd site because the other prime missed the whole rectangle. In the random procedure one can restart upon a gcd of one or \(n\). A different descent for the deterministic construction below handles a product divisible by \(n\).

## A deterministic parity class

Fix either \(r\mid n\) for the proof, choose a menu entry \(D\) split at \(r\), and choose a root \(s\bmod r\). The lattice
\[
          \Lambda=\{(x,y)\in\mathbb Z^2:x+s y=0\bmod r\}
\]
has determinant \(r\). Every nonzero member has nonzero norm \(x^2-Dy^2\) divisible by \(r\). Its Euclidean length is therefore at least \(\sqrt{r/D}\). Take a shortest vector \(b_1\) of length \(\lambda\). It is primitive in \(\Lambda\), so extend it to a basis and subtract a multiple of \(b_1\) to obtain \(b_2\) with parallel component of magnitude at most \(\lambda/2\). Its perpendicular component has magnitude \(r/\lambda\). Since \(\|b_2\|\ge\lambda\), this gives \(\lambda^2\le2r/\sqrt3\) and \(\|b_2\|\le r/\lambda+\lambda/2<(\sqrt D+1)\sqrt r\).

The basis matrix has odd determinant, so one of \(0,b_1,b_2,b_1+b_2\) has first coordinate odd and second coordinate even. For that vector,
\[
       \|(x,y)\|<(\sqrt D+3)\sqrt r<6\sqrt r,\qquad
       0<|x^2-Dy^2|<D(\sqrt D+3)^2r<180r .
\]
Its norm is odd. Replacing both coordinates by their absolute values preserves the norm and the parity conditions. The basis and its root are used only for this existence proof, an observation contributed in the research discussion.

Run the three products on positive odd \(x\le T_0\) and nonnegative even \(y\le T_0\), where \(T_0=\lceil6(Rn)^{1/4}\rceil\), now with \(A=0\). These lists cover the witness for each \(r\), since \(r\le\sqrt{Rn}\). Every individual norm is nonzero and has absolute value at most \(6T_0^2<n\) for sufficiently large \(n\). At least one product has nontrivial gcd. Whenever a product is divisible by \(n\), bisect a coordinate list, compute both child gcds and retain a child with nontrivial gcd. Any proper gcd splits \(n\), and a leaf cannot have gcd \(n\). If a coordinate witness is wanted on the proper-gcd branch, finish descending with that prime. The same monic product calculation works for these parity-restricted coordinate lists. Total deterministic bit cost is \(n^{1/4}\operatorname{poly}_R(\log n)\).

The same argument handles a translated square. The odd-even points of \(\Lambda\) form a coset of \(2\Lambda\). Relative to any prescribed center, rounding in this coset's basis \(2b_1,2b_2\) gives a point at distance at most \(\|b_1\|+\|b_2\|<6\sqrt r\). Thus a square of radius \(T_0\) about any integer center \((a,b)\), with odd first and even second physical coordinates, still guarantees a contact at each prime across the three products. If both real embeddings of \(a+b\sqrt D\) have magnitude at most \(C(Rn)^{1/4}\) for fixed \(C\), each physical coordinate in that square has magnitude at most \((C+7)(Rn)^{1/4}\). All point norms are then nonzero and smaller than \(n\) in absolute value for sufficiently large \(n\), so descent still gives a proper gcd. When the public Jacobi symbol \((D/n)=-1\), exactly one prime splits. At the inert prime a zero norm would require both coordinates to vanish modulo that prime, impossible for an odd first coordinate of absolute value smaller than \(p\). Under these height bounds the whole product for this \(D\) gives a proper gcd immediately.

There is also a central binomial consequence for the witness at \(q\). Test \(t=\lceil\sqrt n\rceil\) for \(t^2-n\) square. After a miss, \((p+q)/2\ge\sqrt n+1\), hence \((q-p)^2\ge8\sqrt n\). For sufficiently large \(n\), both \(q-p\) and \(p\) exceed \(180\). Write this witness's absolute norm as \(qk\) with \(k\) odd, \(1\le k<180\). At the interior index \(u=(n-qk)/2\), both \(u=q(p-k)/2\) and \(n-u=q(p+k)/2\) are \(q\) times a positive digit at most \((q-1)/2\). Doubling either index has no base-\(q\) carry. Consequently \(n\nmid\binom{2u}{u}\binom{2(n-u)}{n-u}\). This guarantees such a labeled address in the deterministic box. Locating a contact by the rectangle product has the numerical cost above. [Support of reflected binomial product failures](factoring-from-failures-of-a-reflected-binomial-product.md)

## What grouping the integer norms saves

In the random square use the ordinary representative \(0\le A<n\). For fixed \(D\) there are at least \(T^2/n^{o(1)}\) distinct absolute integer norms. Indeed the \(T^2\) distinct integers \(\alpha=A+i+j\sqrt D\) of the quadratic field are nonzero, with both real embeddings of magnitude at most \(X=O_D(n+T)\). For a fixed absolute norm \(m\le X^2\), the principal ideal of \(\alpha\) in the maximal order has at most \(\tau(m)\) possibilities. By unique ideal factorization, at a rational prime power \(l^e\parallel m\) there are at most \(e+1\) ways to distribute the valuation when \(l\) splits, and at most one in the ramified or inert cases. [Quadratic field splitting types](https://wstein.org/books/ant/ant/Ch9.html)

Generators of the same ideal differ by units. The magnitude of the first embedding lies between \(m/X\) and \(X\). Distinct such magnitudes are separated by a factor of at least \((1+\sqrt5)/2\), since a real quadratic unit of magnitude \(v>1\) has integral trace of absolute value \(v+1/v\) or \(v-1/v\), which implies this gap. At any one magnitude there are at most two signed values. Thus there are \(O(\log(2X))\) possible generators per ideal in this box. The elementary divisor bound \(\tau(m)=m^{o(1)}\) proves the asserted count. This limits compression by explicitly listing distinct norms. The product tree avoids that enumeration but still has a coordinate list of numerical length \(T\).

The Gaussian single-tile theorem gives a different local operation. With a supplied root of \(-1\bmod n\) it lists contacts in a disk of radius \(n^{1/8}/O_R(1)\) in polynomial bit work. Its Gaussian norm version has radius \(n^{1/16}/O_R(1)\) and requires no root. Here the three real quadratic norms ensure contact for every balanced input on a box with side proportional to \(n^{1/4}\). [Gaussian tiles for semiprime contacts in two coordinates](gaussian-tiles-for-semiprime-contacts-in-two-coordinates.md)
