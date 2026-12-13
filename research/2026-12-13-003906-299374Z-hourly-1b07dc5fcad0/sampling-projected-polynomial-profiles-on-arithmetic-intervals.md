# Sampling projected polynomial profiles on arithmetic intervals

Alexander Kolpakov — Thanksgiving 2026

For a distinct odd semiprime \(n=pq\), the integer relations among translates of \(X(X-1)\) on its two field fibers form the tables with zero row and column sums in Chinese remainder coordinates. We give an exact classical sampler for the squared entries of the orthogonal projection onto this space, starting with a complex polynomial on each of \(K\) disjoint arithmetic intervals. The algorithm receives the modulus, strides, intervals and coefficients. Its expected bit cost is polynomial in their written lengths and the numerical maximum degree \(d\). The cost includes the occasional discovery of both prime factors. An interval can be as short as one site, and the different polynomials can have arbitrarily different scales.

## The projection and its size

A piece has the ordered sites \(a_i+v_i j\bmod n\), \(0\le j<H_i\), with \(\gcd(v_i,n)=1\), \(1\le H_i\le n\). The supplied disjoint pieces cover the circle. Their polynomial coefficients have rational real and imaginary parts. Put \(S=f-\mathbb E f\), \(V=\mathbb E|S|^2\) with uniform mean, and write \(S_i\) for its restriction extended by zero. If \(V=0\), return the zero-law flag. Write \(A_r\) for conditional averaging at a fixed residue modulo \(r\), and \(J\) for the uniform mean. The projection and target law are
\[
 F=S-(A_p-J)S-(A_q-J)S,\qquad E=\mathbb E|F|^2,\qquad
 P(x)=|F(x)|^2/(nE).
\]
The two subtracted operators have orthogonal images. In fact, for integer exponents the order of the product of the translates at a finite point \(j\) of the \(r\)-fiber is the sum of adjacent residue margins \(R_j+R_{j-1}\). Vanishing around the odd cycle forces each margin to be zero. This identifies the projection with the divisor relation space.

Here are two bounds used by the sampler. Let \(M=K\max(1,2d+2)\) and \(A=1024(d+1)^2\). First,
\[
          V-E\le M(1/p+1/q)V .
\]
Indeed a real polynomial has at most \(2d+2\) consecutive pieces of constant sign and monotonicity. A positive monotone piece is a nonnegative sum of nested prefixes after choosing its direction. For prefix lengths \(h,h'\) starting at the same end in the same stride, let \(u=h\bmod r,\ u'=h'\bmod r\). The inner product of their centered row-count vectors is \(\min(u,u')-uu'/r\le\min(h,h')\), since the first \(u,u'\) residue classes are nested. Nonnegative coefficients bound the squared centered row-count norm by the physical squared norm. Summing the pieces costs a factor at most \(M\) by Cauchy–Schwarz. Scaling the count vectors to conditional means supplies a factor \(r/n\). Apply this separately to the real and imaginary parts. In particular, if the smaller prime exceeds \(4M\), then \(E\ge V/2\).

Second, with \(\alpha_i=H_i/n\), every \(x\) satisfies
\[
 |(A_r-J)S_i(x)|\le {A\sqrt{V}\over (n/r)\sqrt{\alpha_i}} .
\]
For a prefix the discrepancy of its count in a given row from its length divided by \(r\) is at most one. Summation by parts costs at most the final absolute value plus the sum of absolute increments of the sequence on the piece. This is bounded by \(A\sqrt{V/\alpha_i}\). To see the latter, use the real Markov inequality on \([0,H_i-1]\). When \(H_i\ge 32(d+1)^2\), a one-sided segment of length at least \((H_i-1)/(4(d+1)^2)\) next to a continuous maximum has absolute value at least half the maximum. For a complex polynomial take its real part after rotation at that maximum; its derivative is bounded by the same Markov estimate. Thus the sampled supremum is at most \(8(d+1)\) times the sampled root mean square. For shorter pieces use the elementary \(\sqrt{H_i}\) bound. Each real and imaginary part has at most \(d+1\) monotonicity intervals with total variation at most \(2(d+1)\) times the supremum, also bounding discrete variation. The sampled root mean square is at most \(\sqrt{V/\alpha_i}\).

## Clearing possible coincidences in a short interval

Given \(0\le z<n\), \(1\le H\le n\), and \(1\le D<n\), there is a factor-or-certificate algorithm costing
\[
             (1+D\sqrt{H/n})\operatorname{poly}(\log n)
\]
bit operations. Its certificate excludes every \(0\le j<H,\ j\ne z\) for which \((z-j)/n\) in lowest terms has denominator a proper divisor of \(n\) of size at most \(D\). A returned factor can be checked by division.

Write \(c=(2z-H+1)/(2n)\) and \(\alpha=H/n\). Map the lattice of denominator–numerator pairs \((b,k)\in\mathbb Z^2\) to \((b/D,(k-cb)/(D\alpha))\). A reduced fraction in the indicated interval has norm at most \(\sqrt2\) there. Gauss reduction after clearing rational denominators gives an integral unimodular change of basis. Write \(\ell\) for the length of the first reduced vector, \(h\) for the perpendicular height of the second, and \(|\mu|\le1/2\) for its shear. Then \(h\ge\sqrt3\,\ell/2\) and \(\ell h=1/(D^2\alpha)\). For \(h>\sqrt2\) every candidate lies on the first basis line. Only the two primitive generators need a gcd with \(n\). Otherwise all candidates occur among integer coefficients \((s,t)\) with
\[
 |t|\le\sqrt2/h,\qquad |s|\le\sqrt2/\ell+|t|/2 .
\]
The enclosing rectangle has \(O(1+D^2\alpha)\) sites, since \(h\le\sqrt2\) and \(\ell\le2h/\sqrt3\). Integer bounding ranges can be obtained by rational square comparisons. A proper gcd at any extra site is equally usable.

The first coordinate in the original integer lattice is a linear form in \(s,t\). Let the rectangle have side counts \(U\ge W\) and take blocks of length \(Z=\min(n-1,\lceil\sqrt{UW}\rceil)\) along its long side. Both \(Z\) and the number of blocks, including their final fragments, are \(O(1+D\sqrt\alpha)\): here \(UW=O(n^2)\). Let \(v\) be the increment. A proper \(\gcd(v,n)\) finishes the search. If \(n\mid v\), inspect the constant of each block. Otherwise \(v\) is a unit. Over \(\mathbb Z/n\mathbb Z\) form \(\prod_{j<B}(X+jv)\) for each of the at most two block lengths \(B\); evaluate it and its derivative at all the block starts by monic product and remainder trees. There is at most one multiple of \(n\) per block; its index is decided by the inverse of \(v\). In that block the derivative is exactly the product with the zero term omitted. A gcd equal to \(n\) for the resulting product entails a proper divisor at some nonzero term; scan that one block. Fast polynomial multiplication and monic remainder trees have quasi-linear arithmetic cost up to logarithmic factors over this residue ring. For a bit model, convolution is available by coefficient packing into integers, and monic division uses inversion of a series with constant term one. Gauss reduction uses polynomially many bit operations in the binary input. These facts give the claimed bound, including globally zero denominators.

The ordinary deterministic search for a prime divisor at most \(B_0\) costs \((1+\sqrt{B_0})\operatorname{poly}(\log n)\) when \(B_0\le\lfloor\sqrt n\rfloor\). Apply the same block products with step one to the interval of integers from \(2\) to \(B_0\). This is the classical factorial method of Pollard and Strassen. [E. Costa and D. Harvey, Faster deterministic integer factorization](https://arxiv.org/abs/1201.2116).

## A lower bound on the target mass at a proposed site

First search through \(\min(4M,\lfloor\sqrt n\rfloor)\). If a factor appears, use the known-factor procedure below, testing \(E=0\) first. Otherwise \(E>0\). Independently draw a site with rational probability \(Q(x)=|S(x)|^2/(nV)\) and a uniform binary ticket \(U\in[0,1)\). Exact polynomial prefix sums on the pieces give \(Q\) by integer unranking. At stages \(R=2,4,8,\ldots\) search globally through \(\min(AR^2,\lfloor\sqrt n\rfloor)\). Stop the stages on the first such global discovery. The stopping radius is a deterministic function of the modulus, also when a local test has already found its factors.

At a cleared stage consider the proposed site \(x\). For each piece take \(z=[(x-a_i)v_i^{-1}]_n\) and use the preceding terminal with \(D_i=\min(n-1,\lfloor RA/\sqrt{\alpha_i}\rfloor)\). The floors use rational squared comparisons. If no proper divisor is found, for \(r=p,q\) put \(t=n/r\). When \(t>RA/\sqrt{\alpha_i}\) the discrepancy bound is at most \(\sqrt V/R\). In the other case \(t\le D_i\): any off-diagonal \(j\) in the same row would have reduced denominator \(t\), contradicting clearance. Thus \(A_r S_i(x)={\bf1}_{x\in I_i}S(x)/t\). Global clearance gives \(t>AR^2\), so \(\sqrt{\alpha_i}<1/R\); Cauchy–Schwarz gives \(|JS_i|\le\sqrt{\alpha_i V}\). Summing both row operators, using disjointness for the possible self terms, gives
\[
                   |F(x)-S(x)|\le 2K\sqrt V/R+2|S(x)|/R^2 .
\]
Define globally, including at sites that would trigger a local discovery,
\[
 G_R(x)={\big[(1-2/R^2)|S(x)|-2K\sqrt V/R\big]_+^2\over nV},
 \qquad L_R(x)=\min(P(x),G_R(x)).
\]
Here \([b]_+=\max(b,0)\). On a local clearance \(L_R=G_R\), by the preceding pointwise inequality and \(E\le V\). On local discovery the factors permit exact computation of \(L_R\). Thus this site-specific procedure evaluates the same mathematical lower mass everywhere. It is increasing with \(R\) and is bounded by \(Q\) and \(P\). Emit \(x\) when \(UQ(x)<L_R(x)\). For a real profile one can also return the sign of \(F(x)\): on a positive public clearance the strict discrepancy bound gives the sign of \(S(x)\); on a local factor branch evaluate \(F\) directly.

## Residual correction and expected work

Let \(\rho_R=1-\sum_xL_R(x)\). The total variation between the squared-amplitude laws of \(S\) and \(F\) is at most \(\sqrt{1-E/V}\). Indeed their unit vector inner product is \(\sqrt{E/V}\); use Cauchy–Schwarz on the difference of absolute squares, or the rank-two trace distance of the unit projectors. At a cleared stage it is at most \(\sqrt{2M/A}/R\). Also \(\sum_x(Q-G_R)\le 4/R^2+4K/R\), using \(\mathbb E|S|\le\sqrt V\) and \(a^2-(a-b)_+^2\le 2ab\) for nonnegative \(a,b\). Therefore
\[
            \rho_R\le\mathrm{TV}(P,Q)+4/R^2+4K/R .
\]
The single retained ticket makes \(\rho_R\) precisely the unconditional probability of still running after that cleared stage. The cost of the following stage is \(O(KAR)\) times a polynomial in the input size, degree and \(\log n\), including all its small-denominator searches. Only \(O(\log n)\) stages exist. Testing a ticket against an algebraic threshold uses a fixed number of square roots of rationals with polynomial binary size; exact comparisons with its dyadic prefixes use fixed-degree arithmetic. For a fixed stage and site, needing more than \(b\) ticket bits has unconditional probability at most \(2^{1-b}\). This also bounds the contribution of long comparisons with a reused ticket.

At the first global discovery let \(L\) be the last cleared lower mass, or zero. Discard the original proposal and ticket. Repeatedly draw from \(P\) and accept a site \(y\) with probability \(1-L(y)/P(y)\). This emits the residual \(P-L\) across the whole experiment. Its conditional mean number of trials is \(1/(1-\sum L)\), paid by the probability of reaching this deterministic global stage. A zero residual is never reached. This correction applies even if a local factor has been cached. The output is exactly the squared projected law with the stated expected bit cost.

For completeness the known-factor routine computes the energy and every canonical prefix exactly. In \(A_r S_i\) the allowed parameter indices are \(j=j_0+rt\), with \(j_0=[(x-a_i)v_i^{-1}]_r\). Summing the polynomial over that progression gives a polynomial in \(j_0\) on each of the two ranges divided by \(H_i\bmod r\). This includes empty ranges and zero counts. Each original piece \(S_i\) is likewise one polynomial with an interval restriction on the affine residue modulo \(n\). In \(|F|^2\) each pair of terms involves at most two such residues. Including an arbitrary prefix on \(x\), introduce two integer quotient variables to express the residues as affine forms with interval inequalities. The resulting bounded rational polytope has dimension at most three; its polynomial weight has degree at most \(2(d+1)\). Compute the exact weighted sum with the fixed-dimensional short rational generating function and its polynomial differential operator. All data have polynomial bit size after rational coefficients are cleared. The finitely many products, \(O(K^2)\), supply the norm and prefixes; binary search with exact integer masses gives a sample. [J. A. De Loera, R. Hemmecke, M. Köppe and R. Weismantel, Integer polynomial optimization in fixed dimension](https://arxiv.org/abs/math/0410111).

The output law describes physical labels. For the point mass at zero, the factor-bearing negative entries of its projection lie on the nonzero multiples of \(p\) and \(q\); their combined probability under the squared law is \((p+q-2)/n\). Restricting to these entries and renormalizing would give a factor immediately. The complexity proof above charges the probability of reaching each correction branch and gives no such conditional sampler.

## Finite checks

The small-denominator terminal was checked against explicit interval enumeration on 149,520 inputs. It returned a verified factor on all 83,266 inputs with a true collision, returned a factor from its enlarged search set on 15,223 further inputs and certified the remaining 51,031. The tests include repeated prime powers, inspection of a block with a globally zero term, and recovery after a corrected product shares the full modulus. A 150-bit planted instance returned a verified factor, and twelve additional 150-bit tests exercised the two-dimensional branch.

For the marked projection a separate exact-integer check compared all 928 native sites on six semiprimes, with one large complex singleton and linear profiles on overlapping residue systems restricted to disjoint pieces. Two zero projections were checked separately. On the modulus 65,537 times 65,539, eight full native rows verified the compressed residue sums. Across 82 site-stage tests there were four literal local-collision cases and 78 clearances, including two strictly positive public lower bounds. The exact state and energy in this last experiment used known factors for grading. These controls test the projection identities and lower masses. They do not execute the full general weighted-polytope procedure.
