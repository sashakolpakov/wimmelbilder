# Finding a factor in a joint frequency distribution

Let \(N=pq\) be a product of distinct odd primes, let \(n=\lceil\log_2N\rceil\), and take \(r\ge1\) public units \(a_1,\ldots,a_r\bmod N\). For \(s=p,q,N\) define
\[
 w_s(j)=\prod_{i=1}^r\csc^2(\pi a_i j/s),\quad
 W_s=\sum_{j=1}^{s-1}w_s(j),\quad
 M_s=\min_{0<j<s}\prod_i |a_i j|_s ,
\]
where \(|x|_s\) is least absolute residue magnitude. In the public law proportional to \(w_N\), the probability that a frequency has proper gcd with \(N\) is exactly \(\delta=(W_p+W_q)/W_N\). Frequencies divisible by \(q\) give \(W_p\) and those divisible by \(p\) give \(W_q\). The [single-slope calculation](public-inversion-counts-and-short-local-relations.md) uses \(r=2\). Each additional slope here uses the same frequency.

Two operations can be paid without the factors:

* An exact public frequency draw costs \((2rn)^{O(r)}\mathrm{poly}(n)\) expected bit operations with the dual basis algorithm below.
* If \(\delta\ge1/T\), deterministic factoring from these slopes costs \((2rn)^{O(r)}T^{1/4}\mathrm{poly}(n,\log(2T))\). The procedure does not need the value of \(\delta\) or \(T\). This holds at unequal prime sizes as well.

These bounds accommodate \(r=O((\log N/\log\log N)^{1/4})\) and \(T=\exp(O(Q_N))\) at quarter cost, where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). A separate high-multiplicity test below handles arbitrarily many repetitions of the same slopes. The [implementation](joint-inversion-frequency-sampler.py) uses an exact LLL-based coefficient envelope with \(\exp(O(r^2+r\log(2n)))\) overhead. The larger dimension range in the displayed bounds uses dual HKZ reduction.

## Integer coordinates in a centered box

The public lattice consists of the integer vectors congruent to \(k(a_1,\ldots,a_r)\bmod N\) for some \(k\). One basis has first row \((1,[a_2/a_1]_N,\ldots,[a_r/a_1]_N)\) and remaining rows \(Ne_i,\ 2\le i\le r\). In a box \(B\) with half-widths \(1\le L_i\le(N-1)/2\), distinct points correspond to distinct frequencies and the only point for \(k=0\) is the origin. Membership and \(k=a_1^{-1}x_1\bmod N\) are public.

Scale each coordinate by \(1/L_i\), so the box is the unit cube about zero. Write \(\Lambda\) for the scaled lattice and let \(d_i\) be an HKZ-reduced row basis of its dual. The coordinates \(z_i=\langle x,d_i\rangle\) of a lattice point are integers and specify it uniquely. Every cube point satisfies \(|z_i|\le\sqrt r\|d_i\|_2\). One may instead use the exact, tighter bound \(\lfloor\|d_i\|_1\rfloor\). Let \(D_B\) count the digit tuples in this enclosing integer box, including zero. There is a uniform estimate
\[
 D_B\le F_r\,|\Lambda\cap[-1,1]^r|,\qquad F_r=(1+2r^3)^r .
\]
To see it, write \(\lambda_i\) for the primal Euclidean successive minima. The norm of the \(i\)-th dual HKZ vector is at most \(\sqrt r\,\lambda_i(\Lambda^*)\): its projected shortest vector is no longer than the \(i\)-th dual minimum, and size reduction adds squared components bounded by one quarter of each preceding squared projected length. Transference gives \(\lambda_i(\Lambda^*)\lambda_{r+1-i}\le r\). Hence \(|z_i|\le r^2/\lambda_{r+1-i}\). On the other hand independent primal vectors of lengths \(\lambda_i\), combined with integer coefficients of magnitude at most \(1/(r\lambda_i)\), give distinct points in the cube. Comparing the two products of digit counts proves the estimate. Rational scaling, dualization, and the HKZ basis use \(r^{O(r)}\mathrm{poly}(r,n)\) bit operations per box. The basis reciprocal to \(d_i\) gives actual primal generators for the digits. [HKZ algorithm and complexity](https://perso.ens-lyon.fr/damien.stehle/downloads/KANNAN_EXTENDED.pdf) · [Euclidean transference, Theorem 2.3](https://home.cs.colorado.edu/~hbennett/publications/bases.pdf#page=10)

If \(D_B>F_r\), the box contains a nonzero point. Otherwise direct enumeration of all digits decides nonemptiness within the same dimension cost. In the implementation the primal basis is LLL-reduced and its inverse gives the integer digit bounds. For completeness, its Gram–Schmidt lengths \(s_i\) satisfy \(s_i\le2^{(j-i)/2}s_j\) for \(i<j\), and its vectors have length \(\le2^{O(r)}s_i\). Back substitution with size-reduced coefficients gives \(|z_i|\le2^{O(r)}\sqrt r/s_i\) for a cube point, and likewise for the coefficient envelope obtained from the columns of the inverse basis. Independent coefficients bounded by the reciprocals of \(r\) times the basis-vector lengths give points in the cube. Thus this envelope overhead is \(2^{O(r^2+r\log(2r))}\). If none of the basis vectors fits, its first vector has length greater than one and back substitution bounds the entire digit count by this same order. This justifies the implementation's early row check before enumeration.

## The exact positive law

Use levels \(L_e=\min(2^{e+1}-1,\lfloor N/2\rfloor)\) for \(0\le e\le b=\lfloor\log_2\lfloor N/2\rfloor\rfloor\). In one coordinate assign the nested boxes positive integer differences of successive heights \(h_e=4^{b-e}\), setting \(h_{b+1}=0\). For each Cartesian box \(B\) use the product \(c_B\) of the differences. Drop boxes containing only the origin. Choose a remaining box proportional to \(c_B(D_B-1)\), draw a uniform nonzero digit tuple, and restart the entire proposal if the point lies outside the box. Each nonzero point reached in this way gets weight proportional to
\(\sum_{B\ni x}c_B=\prod_i h_{\lfloor\log_2|x_i|\rfloor}\).
For each coordinate put \(J_i=2^{\lfloor\log_2|x_i|\rfloor}\). Accept the point when all independent coins of biases \(4J_i^2/[N\sin(\pi |x_i|/N)]^2\) succeed. Every bias lies between \(1/\pi^2\) and one. The dyadic heights telescope and cancel the \(J_i^2\), leaving precisely \(w_N(k)\). Certified sine intervals against random binary digits give exact coins in expected polynomial bit work. Since \(D_B-1\le2F_r(|B\cap\Lambda_{\rm unscaled}|-1)\) in a retained box (counting in original coordinates), expected attempts are at most \(2F_r\pi^{2r}\). There are at most \(n^r\) boxes, and all integer proposal weights have polynomial bit length in \(r,n\).

## A deterministic search from weak mass

Slice centered coordinates modulo \(s\) by their signs and dyadic magnitude ranges \([J_i,2J_i)\), \(P=\prod_i J_i\). Any populated cell has \(P\ge M_s/2^r\). Two different residues in one cell have first coordinates separated by at least \(M_s/\prod_{i>1}J_i\), by applying the definition of \(M_s\) to their difference. Thus the count is at most \(1+P/M_s\). Sine bounds on each point and the one minimizing term give
\[
 \frac{s^{2r}}{\pi^{2r}M_s^2}\le W_s\le (C n)^{O(r)}\frac{s^{2r}}{M_s^2}
\]
with absolute constants. If \(W_\ell\ge W_N/(2T)\) for \(\ell=p\) or \(q\), choose a minimizing nonzero \(j\bmod\ell\). Its lift \(k=(N/\ell)j\) has proper gcd, and its **public** product of centered magnitudes is exactly
\[
      (N/\ell)^r M_\ell \le (C n)^{O(r)}\sqrt T\, M_N.
\]
Take the smallest public dyadic box containing the lifted point. Its volume in half-width units \(V=\prod_iL_i\) is at most \(2^r\) times that product. Spacing of first coordinates, now with differences of size at most \(2L_i\), gives \(\#B\le1+2^r V/M_N\). Consequently its digit count \(D_B\) is \((2rn)^{O(r)}\sqrt T\) or smaller. The unknown prime and lift are needed only to prove the existence of this box.

Visit retained boxes by increasing digit count. For each, split its digit sums into two explicit lists of length \(O(\sqrt{D_B})\), keeping just the public scalar residue supplied by each primal basis component. One digit can be split into high and low parts across the lists: use a low radix that brings the preceding product just up to \(\sqrt{D_B}\), and round the number of high digits up. The rectangular cover grows by at most a factor two. Negate the right list and form the union of *distinct* residues from the two lists. A proper target sum gives two unequal residues in this union which agree modulo exactly one prime. Conversely any such pair gives a verified factor, including pairs introduced by the cover.

For distinct residues \(z\) form the monic product \(P(X)=\prod_z(X-z)\) modulo \(N\) by a balanced tree. Evaluate \(P'\) at all the \(z\) by monic remainder trees. The operations take quasi-linear time in the list length, times polynomial bit factors in the input length and log list length. If any \(\gcd(P'(z),N)>1\), scan the other distinct residues against this one \(z\) until a proper gcd is found. Even when both primes divide \(P'(z)\), every individual difference is nonzero modulo \(N\). This handles a full-modulus gcd without a failed retry. Reaching the guaranteed box costs no more than \(n^r\) times the cost at that box. This proves the \(T^{1/4}\) invoice, with no balanced-prime assumption. At \(r=1\) the bounded-list collision operation specializes to the familiar baby-step/giant-step least-factor search.

## Screening repeated readings without expanding them

Suppose distinct slopes are given positive integer multiplicities \(h_i\), so each sine factor occurs \(h_i\) times. Put \(H=\sum_i h_i\). If \(H>\log_2(NT)\) and proper frequencies carry mass at least \(1/T\), one of them has no nonzero frequency whose coordinate magnitudes are simultaneously at most half as large. Otherwise for every proper \(k\) a dominating point has weight at least \(2^H w(k)\), since \(\sin(\pi u/(2N))/\sin(\pi u/N)\le1/\sqrt2\) for \(0<u\le N/2\). Each such \(k\) has mass at most \(2^{-H}\), even without assigning distinct dominators.

Search all dyadic boxes whose concentric quarter-size box contains only zero. The box of the promised point survives, since \(L_i<2|a_i k|_N\) on its first enclosing levels. A surviving outer box contains at most \(9^r\) lattice points: partition each coordinate into nine pieces of diameter at most \(L_i/4\) and take differences within each product cell. The digit-envelope estimates therefore pay for full enumeration of each surviving box. An inner width below one immediately excludes all nonzero frequencies because all slopes are units. The resulting search costs \((2rn)^{O(r)}\mathrm{poly}(n)\) independently of the numerical multiplicities, apart from reading their binary descriptions. This conclusion concerns the deterministic search at high total multiplicity. The sine-coin rejection cost for an exact weighted draw can depend on \(H\).

## Actual slope acquisition

For independent fresh unit slopes, including the sampler uniform on squares at \(p\) and units at \(q\), one always has \(W_N\gg N^2\), by taking \(k=a_1^{-1}\bmod N\). Also \(\sqrt{W_\ell}\le\sum_{0<j<\ell}\prod_i|\csc(\pi a_i j/\ell)|\). A local unit law of density at most \(b_i\) relative to uniform gives expectation at most \(C b_i\log(2\ell)\) for each absolute cosecant. The tower property gives the product of those bounds provided the density condition holds given the preceding slopes. Thus
\[
 \mathbb E\delta\le\frac{p+q}{N}\big(C\log(2N)\big)^r\prod_i b_i.
\]
The proof uses \(\delta\le\sqrt\delta\); it allows one fixed first slope by summing its cosecant over \(j\). Selecting among at most \(K\) independent fresh subgroup candidates per step gives \(b_i\le2K\), even when scoring uses earlier readings, provided the new candidates have the declared conditional law. On balanced inputs, \(K=\exp(O(Q_N))\) and \(r=O(Q_N/\log(2n))\) still give mean at most \(N^{-1/2+o(1)}\). Markov's inequality therefore also controls the incidence of inverse-quarter mass. This calculation excludes these fresh or bounded-density policies as a positive mass source. Deterministic correlations between slopes can escape the hypothesis.

There is an actual correlated [bank of consecutive slopes](translate-bank-incidence-and-search.md) with a constant chance that **one** translated slope admits a distinguishing short relation on balanced inputs when its length and the allowed coordinate product are both of order \(N^{1/4}\). That statement is about a union of separate tests. It does not supply comparable mass for the product spectrum of a short list on the same frequency. Locating a winning translate or generating a sufficiently concentrated joint spectrum at quarter cost on every input remains open.

## Verification

The sampler file implements the deterministic two-list search with the `--find-factor` option and an LLL basis. Direct checks covered 4,753 coefficient tuples in 291 boxes and 240 collision sets. An independent run checked the verified divisor or prime-control output on 60 rank-two and rank-three tuples. Enumeration of 128 additional rank-two tuples checked the inner-box and packing claims at all 236 proper undominated frequencies they produced. The HKZ variant and the high-multiplicity screening rule are mathematical bounds.
