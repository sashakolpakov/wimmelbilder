# Sampling projected polynomial profiles on arithmetic intervals

Alexander Kolpakov — Thanksgiving 2026

We give an exact classical sampler for the squared entries of the orthogonal projection of a piecewise polynomial onto the simultaneous divisor relations of the translates of \(X(X-1)\) modulo a distinct odd semiprime. Its expected bit cost is polynomial in the written data and the maximum degree, including occasional factor discovery. A norm estimate used in the sampler holds for every odd composite and every coefficient vector on the given partition. It gives a product lower bound on retained norm for arbitrary coefficient tensors.

## Residue margins and retained norm

Use normalized counting measure on \(\mathbb Z/n\mathbb Z\), with \(n\) odd and composite. Write \(Jf=\mathbb E f\). For each distinct prime divisor \(r\), let \(A_rf(x)=(r/n)\sum_{y\equiv x\bmod r}f(y)\) and \(B_r=A_r-J\). The finite divisor of \((X-a)(X-a-1)\) on the residue field has simple zeros at \(a,a+1\). Thus a relation among translates with integer exponents has coefficients \(R_j+R_{j-1}\) at the finite points, where \(R_j\) are its exponent margins modulo \(r\). Vanishing around the odd cycle forces every \(R_j=0\), which also clears the pole at infinity. These integer margin equations identify the complex span of the relation lattice with their simultaneous kernel, including at repeated prime powers when the fibers are taken over the residue fields. By CRT, \(A_rA_s=J\) for distinct prime bases, so the \(B_r\) are mutually orthogonal projections. The projector and its exact loss on centered \(S\) are
\[
 \Pi=I-J-\sum_{r\mid n,\ r\ \mathrm{prime}} B_r,\qquad
 \|S\|_2^2-\|\Pi S\|_2^2=\sum_r\|B_r S\|_2^2 .
\]

An arithmetic interval has ordered sites \(a+vj\bmod n\), \(0\le j<H\le n\), with unit stride \(v\). For a function \(g\) let \(C_rg(j)=\sum_{x\equiv j\bmod r}g(x)-r^{-1}\sum_x g(x)\). For two prefixes of lengths \(h,h'\) in the same ordered interval, their complete periods contribute zero. The remaining arcs, of lengths \(u=h\bmod r\) and \(u'=h'\bmod r\), are nested. Their centered count vectors have ordinary inner product
\[
 \langle C_r1_{I_h},C_r1_{I_{h'}}\rangle
       =\min(u,u')-uu'/r\le\min(h,h').
\]
The right side is the physical prefix inner product in unnormalized counting measure. A one-sign monotone piece is, up to sign and reversal of order, a nonnegative combination of prefixes. Expanding its squared norm using the displayed inequality gives \(\sum_j|C_rg(j)|^2\le\sum_x|g(x)|^2\). This is the finite layer-cake argument. [E. H. Lieb and M. Loss, *Analysis*, 2nd ed., Theorem 1.13](https://loss.math.gatech.edu/Analysis.html).

Suppose each of the real and imaginary parts of \(S\) is a sum of at most \(M\) disjoint one-sign monotone pieces, possibly with different strides. Cauchy–Schwarz across pieces and \(\|B_r S\|_2^2=(r/n^2)\sum_j|C_r S(j)|^2\) give
\[
 \|\Pi S\|_2^2\ge\lambda\|S\|_2^2,\qquad
 \lambda=\max\left(0,1-M\sum_r r/n\right).
\]
If every prime base exceeds \(P_0\ge2\), the sum is at most \(2/P_0\). This holds for a prime power and for two distinct primes directly. Adding a new prime \(t\) to a squarefree product \(N\) changes the previous sum \(s\) to \((s+1/N)/t\), and higher exponents only enlarge the denominator.

Now partition the whole circle into \(K\) disjoint arithmetic intervals and on each take a complex polynomial of degree at most \(d\) in its interval index. Subtracting the global mean preserves this description. A support-only description must include the complement if centering introduces a nonzero value there. The real roots of a nonzero degree-\(d\) polynomial and its derivative cut the line into at most \(2d\) one-sign monotone pieces for \(d\ge1\). Thus \(M=K\max(1,2d)\) works simultaneously for the whole centered space. The dependence on pieces is necessary. At \(n=pq\), \(g=1_{p\mid x}\) is a sum of \(q\) singleton pieces with \(\sum_j|C_p g(j)|^2/\sum_x|g(x)|^2=q(1-1/p)\). Its centered version has \(2q\) constant pieces in canonical order and zero projection.

For any spanning list of the centered space, the physical and projected Gram matrices satisfy \(\lambda G\preceq G_\Pi\preceq G\), even for a redundant list. For spaces with different moduli, degrees and partitions, writing each \(G_{\Pi,j}=\lambda_jG_j+H_j\) with \(H_j\succeq0\) gives
\[
 \bigotimes_j G_{\Pi,j}\succeq
       \left(\prod_j\lambda_j\right)\bigotimes_j G_j .
\]
Every term in the expansion is positive semidefinite. The inequality applies to arbitrary entangled coefficient tensors and their mixtures. On a common modulus, the projection onto zero margins at each full residue vector retains at least this much norm, since the range of \(\Pi^{\otimes t}\) lies in every kernel of \(A_r^{\otimes t}\). [R. Bhatia, *Positive Definite Matrices*](https://doi.org/10.1515/9781400827787).

## The semiprime sampling law

For the rest of the article let \(n=pq\) with distinct odd primes. The input consists of the modulus and the partition above, with rational real and imaginary polynomial coefficients. Write \(S=f-Jf\), \(V=\|S\|_2^2\), \(F=\Pi S\), \(E=\|F\|_2^2\), and \(S_i\) for the restriction of \(S\) to piece \(i\), extended by zero. Return a zero-law flag if \(E=0\), in particular if \(V=0\). Otherwise the target is \(P(x)=|F(x)|^2/(nE)\). The norm estimate gives \(V-E\le M(1/p+1/q)V\), so \(E\ge V/2\) once the smaller prime exceeds \(4M\).

Put \(A=1024(d+1)^2\). With \(\alpha_i=H_i/n\), every \(x\) satisfies
\[
 |(A_r-J)S_i(x)|\le \frac{A\sqrt{V}}{(n/r)\sqrt{\alpha_i}} .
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
 G_R(x)=\frac{\big[(1-2/R^2)|S(x)|-2K\sqrt V/R\big]_+^2}{nV},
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

The norm calculation was checked in exact arithmetic on 49,920 prefix pairs at the primes from 3 through 17, using lengths from zero through \(4r+3\), starts 0 and 1, and strides 1 and 2. On the moduli \(35,45,75,105,143,225,385,1573\), 16 monotone profiles per modulus (seed 20261213031) gave 288 prime-margin count tests. Projectors were checked for idempotence and cross-orthogonality. Rational elimination checked 96 whole-space Gram inequalities for partitions with one to three pieces and degrees zero to three. Of these, 67 had a positive retention guarantee. A further 96 complex profiles used large integer coefficients. For centered degree-two spaces at \(143,1573\) and the coefficient matrix \(\bigl(\begin{smallmatrix}1&2\\3&-1\end{smallmatrix}\bigr)\), the guaranteed retention was \(69419/224939\) and the exact measured retention was \(16803597297786110/17029801330697247\). Three singleton-union fixtures checked complete loss after centering.

The small-denominator terminal was checked against explicit interval enumeration on 149,520 inputs. It returned a verified factor on all 83,266 inputs with a true collision, returned a factor from its enlarged search set on 15,223 further inputs and certified the remaining 51,031. The tests include repeated prime powers, inspection of a block with a globally zero term, and recovery after a corrected product shares the full modulus. A 150-bit planted instance returned a verified factor, and twelve additional 150-bit tests exercised the two-dimensional branch.

For the marked projection a separate exact-integer check compared all 928 native sites on six semiprimes, with one large complex singleton and linear profiles on overlapping residue systems restricted to disjoint pieces. Two zero projections were checked separately. On the modulus 65,537 times 65,539, eight full native rows verified the compressed residue sums. Across 82 site-stage tests there were four literal local-collision cases and 78 clearances, including two strictly positive public lower bounds. The exact state and energy in this last experiment used known factors for grading. These controls test the projection identities and lower masses. They do not execute the full general weighted-polytope procedure.
