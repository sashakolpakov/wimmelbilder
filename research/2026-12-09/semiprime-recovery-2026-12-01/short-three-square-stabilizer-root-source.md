# A calibrated three-square vector from a quaternion stabilizer

Let \(N=pq\) for distinct odd primes, \(n=\lceil\log_2(2N)\rceil\) and \(B=3\lceil N^{1/3}\rceil\). Take as an input the [expected polynomial bit-time uniform norm-\(N\) four-square sampler](uniform-four-square-and-orthogonal-twins.md). The [earlier scalar sampler](../wimmelbilder/notes/batched-square-relation-acquisition.md) already gives full square-root fibers for signed short labels of size \(O(N^{2/3})\). The objective here is to sample the representing *primitive three-vector* as part of the same law.

Define the finite reference set
\[
 \mathcal T=\{(t,r):t\in\mathbb Z^3\ {\rm primitive},\ 0<\|t\|\le B,\
 \gcd(\|t\|^2,N)=1,\quad r\bmod N,\quad r^2\equiv-\|t\|^2\bmod N\}.
\]
For each \(t\) occurring in this set there are exactly four values of \(r\). There is a factor-or-sample procedure which, after trial division through a fixed polynomial in \(n\), samples within \(O(n^2/K^2)\) total variation of the uniform law on \(\mathcal T\) in expected \(K\,\mathrm{poly}(n+\log K)\) bit time, for any sufficiently large integer \(K\gg n\). All constants below are absolute for the displayed radius. Fixed small values of \(N\) may be resolved by trial division. The algorithm can suppress early gcd outputs in the sampling phase. This convention gives the stated sampling law on the remaining inputs.

## The lattice and its four local choices

Draw \(\alpha\) uniformly on its signed and ordered norm-\(N\) shell. Write \(t\) as a pure integral quaternion. Compute the rank-three integral lattice
\[
 E_\alpha=\{t:\bar\alpha t\alpha\equiv0\bmod N\}.
\]
Smith or Hermite normal form on the displayed integer congruences suffices. At each \(\ell\mid N\) the quaternion algebra is a split matrix algebra and the reduction of \(\alpha\) has rank one. The congruence asks that \(t\) preserve its image line. Pure quaternions are the trace-zero matrices, and the line stabilizer among them is a two-dimensional vector space. Hence \([\mathbb Z^3:E_\alpha]=N\). The image lines at \(p,q\) are independent and each is uniform on its local projective line under the cited shell law. For a fixed \(t\) in the lattice, its scalar action on the line gives
\[
 t\alpha\equiv r\alpha\bmod N,\qquad r^2\equiv-\|t\|^2\bmod N .
\]
The joint \(r\) is obtained without splitting any local algebra. The coordinates of the primitive \(\alpha\) have an integral Bézout combination equal to one. Apply the same combination to the four coordinates of \(t\alpha\).

For primitive \(t\) with unit squared norm and \(-\|t\|^2\) square at both primes, the two distinct local eigenvalues give one eigenline apiece. Thus each specified \((t,r)\in\mathcal T\) occurs with weight \(1/[(p+1)(q+1)]\) in the full incidence list of a random \(\alpha\). In the basis where the image line is the first coordinate line, its trace-zero stabilizer consists of upper triangular trace-zero matrices. Its normal under the trace pairing is the one-dimensional space spanned by the matrix unit \(e_{12}\). In pure coordinates that pairing is a nonzero multiple of the ordinary dot product, and \(e_{12}\) has norm zero. The normal line uniquely determines the original image line because it is the image of any of its nonzero nilpotent matrices.

One can also recognize the lattice using [the preceding adaptive pure products](adaptive-three-square-multipliers-and-binary-isometries.md):
\[
 N E_\alpha^*=\{\beta\bar\alpha:\beta\in\alpha^\perp\cap\mathbb Z^4\}.
\]
The products on the right are pure. Their dot products with \(t\in E_\alpha\) equal \(\langle\beta,t\alpha\rangle\equiv r\langle\beta,\alpha\rangle=0\bmod N\). Both sides have covolume \(N^2\). On the right, multiplication by \(\bar\alpha\) scales each of three lengths by \(\sqrt N\), and the covolume before multiplication is \(\sqrt N\).

## Number of points in the ball and enumeration cost

Write \(W\) for the count of all nonzero lattice vectors with length at most \(B\). For a vector nonzero modulo both primes, the local trace-zero matrix is nonscalar and preserves at most two lines at each prime. There are \(O(B^3)\) such integer vectors, so their mean count is \(O(B^3/N)=O(1)\). A vector divisible by \(p\) in all its coordinates has the form \(pv\ne0\), with \(\|v\|\le B/p<q\) for all sufficiently large inputs. Its expected contribution, summed over \(v\), is \(O((B/p)^3/q)=O(1/p^2)\). If \(B<p\) the contribution is zero. Interchanging the primes covers the other possibility. No nonzero vector in this ball is divisible by \(N\) in all coordinates. Consequently \(\mathbb EW=O(1)\).

An LLL basis in rank three permits exact enumeration in \((1+W)\mathrm{poly}(n)\) bit operations. For detail, write \(r_i\) for the lengths of its Gram–Schmidt vectors. Size reduction and the LLL inequalities give \(r_j\ge 2^{-(j-i)/2}r_i\) for \(j>i\), and \(\|b_i\|\le C r_i\) with an absolute \(C\). Back substitution bounds the \(i\)-th integral coefficient of any vector in the ball by \(C'B/r_i\). Conversely all coefficient tuples with \(|k_i|\le B/(3Cr_i)\) belong to the ball. Thus even the expanded rectangular enumeration has at most a constant times \(1+W\) nodes. Rational squared tests handle all endpoints exactly.

We use \(r_3(m)\ll \sqrt m\log^2(2m)\) for the number of signed and ordered integral three-square representations. Gauss bounds the primitive count by an absolute constant times the class number of the order of discriminant \(-4m\) or \(-m\). The imaginary quadratic class number formula for primitive forms of discriminant \(\Delta\) gives \(h(\Delta)\ll\sqrt{|\Delta|}\log(2|\Delta|)\), including nonfundamental discriminants, using the imprimitive Kronecker character. Its sums over a complete period vanish, so truncating \(L(1,\chi_\Delta)\) at the modulus leaves \(O(1)\) by partial summation. Summing the primitive bound over \(a^2\mid m\) costs at most \(\sum_{a\le\sqrt m}1/a\ll\log(2m)\). [Gauss count in Voight, §30](https://jvoight.github.io/quat-book.pdf#page=550) · [Dirichlet formula](https://math.mit.edu/~drew/sutherland-phd.pdf#page=155).

Let \(X\) count the \(\mathcal T\)-eligible vectors in the current lattice. The first successive minimum is at most \(B\) by Minkowski. If the ball has no vector with all coordinates divisible by \(p\) or by \(q\), division by the coordinate gcd of any short vector preserves lattice membership and makes it primitive. The excluded probability is \(O(1/p^2+1/q^2)\) by the preceding first moment. The probability of a primitive but nonunit-norm short vector is at most \(O(n^2(1/p+1/q))\). Indeed, for \(p\mid\|t\|^2\), the number of integer candidates is bounded by
\[
 \sum_{1\le j\le B^2/p}r_3(pj)\ll n^2 B^3/p .
\]
For each primitive candidate, the two local stabilizer probabilities together are at most \(4/[(p+1)(q+1)]\). The same argument applies to \(q\). Trial division through \(n^4\), allowing an absolute finite cutoff, therefore gives \(\mathbb EX\ge\Pr(X\ge1)\ge1/2\) on unresolved inputs.

## Controlling lattices with many short vectors

For \(k\) above an absolute constant,
\[
                  \Pr(X>k)\ll n^2/k^3 .                         \tag{1}
\]
If all primitive points in the ball lie on a line, there are at most two. If they span rank three, then \(E_\alpha\) contains three independent vectors of length at most \(B\). The largest successive minimum is at most \(B\), and the number of lattice points in the ball is \(O(B^3/N)=O(1)\). One elementary proof uses the sublattice of these vectors. Its fundamental parallelepiped has diameter at most \(3B\), so all its cosets together have at most the volume of a radius-\(4B\) ball divided by \(\det E_\alpha\) points in the radius-\(B\) ball.

The remaining case is a plane with primitive integer normal \(a\). Put \(i=[a^\perp\cap\mathbb Z^3:a^\perp\cap E_\alpha]\). The covolume of the plane lattice is \(i\|a\|\). Two independent vectors of length at most \(B\) give the same parallelogram volume bound in dimension two, implying \(i\|a\|\le Y=C B^2/k\). At an input prime \(\ell\), the lattice \(a^\perp\cap\mathbb Z^3\) surjects onto \(a^\perp\bmod\ell\), since \(a\) is primitive. Its intersection with the trace-zero stabilizer either imposes one constraint or none. There is no constraint precisely when the stabilizer normal equals the line through \(a\bmod\ell\). This requires \(\ell\mid\|a\|^2\) and then specifies the unique image line at \(\ell\). The two local constraints are independent for this index calculation by CRT on the plane lattice, so \(i\mid N\).

For fixed \(i\in\{1,p,q,N\}\), set \(s=N/i\). The primes dividing \(s\) require \(s\mid\|a\|^2\) and specify all their image lines. The probability for each such candidate \(a\) is at most \(1/s\). The count for \(\|a\|\le Y/i\) is bounded by
\[
   \sum_{1\le j\le (Y/i)^2/s}r_3(sj)\ll n^2\, (Y/i)^3/s.
\]
The sum is zero when its upper limit is less than one. Hence the probability contributed for this \(i\) is \(O(n^2Y^3/(N^2i))\). Summation over the four possible indices gives (1), since \(B^6=O(N^2)\). This argument also applies when the hidden prime factors have different sizes.

## Clipping and the actual joint law

Independently sample a fresh \(\alpha\) each trial, enumerate its entire list, compute \(X\), and ignore ineligible vectors. If \(X>K\), restart. Otherwise accept with exact probability \(X/K\), and on acceptance choose one of the \(X\) entries uniformly. When \(X=0\) restart. Conditional on acceptance, each of the retained incidences has equal mass, since each pair of local image lines has the same probability and each retained entry receives the same per-trial weight. In the full incidence set each \((t,r)\) occurs exactly once, at its prescribed pair of eigenlines. The removed proportion is
\[
 \frac{\mathbb E[X\,{\bf1}_{X>K}]}{\mathbb EX}\ll n^2/K^2
\]
by (1) and summation of the tail. The same expression is the total variation distance from uniform on \(\mathcal T\). The acceptance probability is \(\mathbb E[X{\bf1}_{X\le K}]/K\gg1/K\) for \(K\gg n\) with a sufficiently large constant. The iid renewal cost is the unconditional mean cost of one trial divided by this probability. This proves the stated bit bound. Publishing only \(t\) keeps the four roots exactly equiprobable in the reference law. The actual clipped law carries the displayed joint approximation, which need not survive conditioning on an arbitrary individual \(t\).

For comparison the reference probability that the positive squarefree part of \(d=\|t\|^2\) is at most \(Z\) is \(O(n^2 N^{-1/3}\sqrt Z)\). The total \(\mathcal T\) size is \((p+1)(q+1)\mathbb EX\gg N\). With \(D=B^2\), the event numerator is at most four times
\[
 \sum_{k\le Z}\sum_{j\le\sqrt{D/k}}r_3(kj^2)
 \ll n^2 D\sum_{k\le Z}k^{-1/2}\ll n^2 D\sqrt Z.
\]
Clipping can increase this upper bound by at most a constant factor, since it retains a constant proportion of incidences and is uniform on those retained. A quarter-budget choice of \(K\) achieves quarter-scale inverse accuracy. The three-square representation and its protected root are acquired together. A useful second root, an alternative useful relation, and a quarter-cost factorization bound remain open.
