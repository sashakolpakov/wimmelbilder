# Quadratic unit counts from batched character prefixes

An exact summatory recurrence computes the principal quadratic unit count through an odd Dirichlet convolution. Its squarefull correction has a sparse enumeration. For a large character period, a batch of the required character prefixes is still evaluable at the cost of the recurrence, using exact boundary corrections to a smoothed Fourier calculation. The resulting deterministic bit bound is \(\widetilde O(N^{2/3})\) for an arbitrary written unit parameter \(1\le a<N\). This is slower than trial division of \(N\) and leaves the quarter-exponential target open. [Unit-count receiver](variable-quadratic-unit-counts-factor-every-input.md) · [Earlier summatory trace method](reciprocity-and-dirichlet-quotients-for-the-gauss-trace.md#a-paid-summatory-recurrence)

## Local polynomial and Hasse data

Let \(F_N(Z)=\prod_{x=0}^{N-1}(Z-x^2)\), and fix \(p^e\Vert N\), \(M=N/p^e\), \(h=(p-1)/2\), and \(P=p^{e-1}\). Reduction into characteristic \(p\) gives
\[
 F_N(Z)=f_p(Z)^P,\qquad f_p(Z)=[Z(Z^h-1)^2]^M,
\tag{1}
\]
since each residue modulo \(p\) occurs \(N/p=MP\) times and every nonzero square occurs twice among the squares of one complete prime block. At a unit \(a\), the local multiplicity at \(Z=a\) is \(2N/p\) when \((a/p)=1\) and zero otherwise. The ordinary derivative vanishes identically when \(e>1\). For the Hasse derivative \(D^{[P]}\) of order \(P\), Frobenius and \(1+2h=p\) give
\[
 \frac{D^{[P]}F_N(Z)}{F_N(Z)}
  =\left(\frac{f_p'(Z)}{f_p(Z)}\right)^P
  =\left(\frac{-M}{Z(Z^h-1)}\right)^P \quad\text{in }\mathbb F_p(Z).
\tag{2}
\]
For instance, this has a pole of order \(P\) at each selected unit address \(Z=a\), with leading coefficient \(2M\) in \(\mathbb F_p\), and is regular otherwise. A direct Taylor expansion of (1) at \(a\) through degree less than \(2N/p\) has all entries zero in the selected component. In the squarefree case, the ordinary logarithmic derivative also has the infinity expansion \(\sum_{j\ge0}(\sum_{x<N}x^{2j})Z^{-j-1}\). The constant power sum is zero modulo \(p\); for \(j>0\) the power sum is \(-N/p\bmod p\) when \(p-1\mid2j\), and zero otherwise. These are exact local product and rational-function formulas. They do not provide an evaluator for the unknown component data, even when the order of a Hasse derivative is written in binary.

## Summatory recurrence with a sparse correction

Work on the odd positive integers. Let \(\chi(d)=(a/d)\) there, the Jacobi symbol, and extend it by zero on even integers. For the fixed parameter \(a\), define \(K_a(n)\) also when \((a,n)>1\). The number of roots of \(x^2=a\) modulo any odd prime is \(1+\chi(p)\), including the single zero root when \(p\mid a\). The local unit counts and CRT show
\[
K_a=\operatorname{id}*\lambda,\qquad
\lambda(p)=-(1+\chi(p)),\qquad \lambda(p^j)=0\ (j\ge2).
\tag{3}
\]
Here \(*\) is odd Dirichlet convolution and \(\lambda\) is multiplicative. Put \(\eta=\mathbf1*\chi\) and \(\delta=\lambda*\eta\). At a prime, their formal local factors give
\[
\sum_{j\ge0}\delta(p^j)u^j
 =\frac{1-(1+\chi(p))u}{(1-u)(1-\chi(p)u)}
 =1-\frac{\chi(p)u^2}{(1-u)(1-\chi(p)u)}.
\tag{4}
\]
Thus \(\delta\) is supported on squarefull integers, including one. For \(j\ge2\) its value at \(p^j\) is \(-\chi(p)\sum_{i=0}^{j-2}\chi(p)^i\). The squarefull indices through \(N\) have the unique form \(u^2v^3\), with \(v\) squarefree, and their number is \(O(\sqrt N)\) by summing \(\sqrt N/v^{3/2}\). Sieve prime divisors through \(\sqrt N\) to factor \(u,v\) during this enumeration, compute each \(\delta\) value, sort the list and store its prefix sums \(D(x)=\sum_{n\le x,\,n\ {\rm odd}}\delta(n)\). This costs \(\widetilde O(\sqrt N)\) bit work and does not use the factors of \(N\).

Write \(L(x)=\sum_{d\le x,\,d\ {\rm odd}}\lambda(d)\), \(E(x)=\sum_{m\le x,\,m\ {\rm odd}}\eta(m)\), and \(Q(t)=\sum_{d\le t}\chi(d)\). Summing (4) as a convolution and isolating \(\eta(1)=1\) gives the first recurrence below. Summing \(\eta=\mathbf1*\chi\) and (3) gives the other formulas:
\[
\begin{split}
 L(x)&=D(x)-\sum_{3\le m\le x,\,m\ {\rm odd}}\eta(m)L(\lfloor x/m\rfloor),\\
 E(x)&=\sum_{d\le x}\chi(d)\left\lceil \frac{\lfloor x/d\rfloor}{2}\right\rceil,\\
 C(X):=\sum_{n\le X,\,n\ {\rm odd}}K_a(n)
      &=\sum_{d\le X,\,d\ {\rm odd}}\lambda(d)
                       \left\lceil \frac{\lfloor X/d\rfloor}{2}\right\rceil^2.
\end{split}                                                     \tag{5}
\]
In the last line the weight is the sum of the odd positive integers through \(\lfloor X/d\rfloor\). The answer is \(C(N)-C(N-1)\).

For \(X=N,N-1\), use the cutoff \(Y=\lceil N^{2/3}\rceil\). Small prefixes \(L,E,Q\) through \(Y\) are obtained by elementary sieve and Jacobi evaluations. For the larger arguments, the necessary states in (5) lie in \(\{\lfloor X/i\rfloor:\lfloor X/i\rfloor>Y\}\). The set is closed under further floor quotients above \(Y\), and each endpoint of the constant-quotient intervals is zero or a floor quotient. After obtaining \(Q\) for those endpoints, compute \(E\) at the large states first and then \(L\) in increasing order, grouping every displayed sum into quotient intervals. The sum of their counts is \(O(\sum_{i\le X/Y}\sqrt{X/i})=O(N/\sqrt Y)\), and the two final sums take \(O(\sqrt N)\) intervals. The weights and intermediate integer accumulators have polynomial bit lengths in \(\log N\). For example, \(|\delta(n)|,|\lambda(n)|,|\eta(n)|\le n\), so the prefix and grouped products are polynomially bounded in \(N\). What remains is to price the \(O(N/Y)\) large inputs to \(Q\) even when the period is large.

## Exact batching of character prefixes

A public period is \(f=4a\). If \(f\le Y\), enumerate one period and answer every prefix by division. Otherwise factor the **parameter** \(a<N\) by trial division through \(\sqrt a\), which costs at most \(\widetilde O(\sqrt N)\) bits of work. The full Fourier coefficients \(\widehat\chi(m)=\sum_{x\bmod f}\chi(x)e(mx/f)\), where \(e(t)=\exp(2\pi i t)\), are then individually evaluable at polynomial bit cost at polynomial written precision. Indeed, for \(a=2^\alpha v\) with \(v\) odd, reciprocity writes the odd-unit value as \((2/x)^\alpha(-1)^{((v-1)/2)((x-1)/2)}(x/v)\). The two-part character has period at most eight. At an odd prime power \(p^b\Vert f\), the local character is principal on the units for even \(b\), or the Legendre character induced from modulus \(p\) for odd \(b\). CRT factors the complete coefficient with known local additive multipliers. The principal factors are Ramanujan sums. The Legendre factor vanishes unless its local frequency is divisible by \(p^{b-1}\), and otherwise is \(p^{b-1}\) times a classical quadratic Gauss sum at the divided frequency, including zero when that frequency is zero modulo \(p\). At two the same lift uses the explicitly evaluated base period of length at most eight. The classical Gauss phase and magnitude are the [same complete-sum formula used here](dyadic-group-ring-involutions-and-coefficient-cost.md#the-signed-half-interval-fourier-expansion). The coefficient at zero is an exactly known integer. It pays for complete periods in a prefix, so it remains to answer the batch of partial-period endpoints \(r\) with \(0\le r<f\).

Put \(w=\lceil N^{1/3}\rceil\). Let \(\kappa\) be the uniform probability kernel on \([-w,w]\) in the cyclic group modulo \(f\), and let \(\kappa_L=\kappa^{*L}\) for \(L=4\lceil\log_2(f+2)\rceil\). Set \(W=Lw\) and \(J=\lceil f/w\rceil\). If \(4W\ge f\) or \(J\ge f/2\), use a complete period table instead; this exceptional branch costs \(\widetilde O(Y)\). Otherwise form the exact kernel on \([-W,W]\) by an ordinary integer polynomial exponentiation with denominator \((2w+1)^L\), keeping its numerator prefix sums. This costs \(\widetilde O(W)\) bit work, since its coefficients have \(O(L\log(w+1))\) bits.

Let \(I_r\) indicate the interval \(1,\ldots,r\) in a standard period, and consider the smoothed sum \(S(r)=\sum_x\chi(x)(I_r*\kappa_L)(x)\). Away from the distance-\(W+1\) neighborhoods of the two interval edges, convolution agrees with the indicator exactly. For each of the \(O(W)\) exceptional positions, the difference is known exactly by clipping the kernel support against the translated cyclic interval, using at most two intervals of kernel indices. Hence \(Q(r)-S(r)\) is an exact rational boundary correction computable in \(\widetilde O(W)\) work per query. Evaluate \(\chi\) only at those visited addresses.

For \(0<|m|\le f/2\) the normalized kernel coefficient has
\[
 |\widehat\kappa(m)|\le\frac{f}{2(2w+1)|m|}.
\]
This follows from the finite geometric series and \(\sin(\pi |m|/f)\ge2|m|/f\). In particular every frequency with \(|m|>J\) has magnitude less than \(1/4\). Both unnormalized transforms of \(\chi\) and \(I_r\) have magnitude at most \(f\), so omitting those terms in the cyclic inner product incurs absolute error at most \(f^2 4^{-L}<1/8\). The retained sum has the form
\[
 \frac{r}{f}\widehat\chi(0)+2\operatorname{Re}\bigl(\mathcal P(1)-\mathcal P(e(-r/f))\bigr),
\quad
 \mathcal P(Z)=\sum_{m=1}^J
   \frac{\widehat\chi(m)\widehat\kappa(m)^L e(-m/f)}{f(1-e(-m/f))} Z^m.
\tag{6}
\]
Symmetry of the kernel gives the same normalized coefficient at \(m,-m\). Each coefficient in (6) has magnitude \(O(f)\), and can be computed with polynomially many guard bits in \(\log N\), since the denominator before multiplication by \(f\) is bounded below in magnitude by \(4m/f\). The omitted band excludes the zero frequency.

Use a power-of-two FFT grid of length \(G\) with \(2J\le G<4J+2\). At each requested point, choose its nearest grid position by binary integer arithmetic and let \(\Delta\) be the angular offset. Then \(|m\Delta|\le\pi J/G\) for \(m\le J\). If the coefficients in (6) are \(c_m\), compute the grid values for the polynomials with coefficients \(c_m(m/G)^h\), for \(0\le h<T\), by ordinary FFTs. At a requested point use the local expansion with weights \((iG\Delta)^h/h!\). The argument \(G\Delta\) is bounded, and the uniform Taylor tail after \(T=O(\log(f+2))\) terms, with a sufficiently large absolute constant, is at most \(f^{-4}\) for each mode. Thus the discarded Taylor remainder contributes less than \(1/8\) in the answer. The argument shifts, coefficients and FFT twiddles can all be evaluated with polynomial bit precision in \(\log N\). Each normalized derivative coefficient is bounded by \(|c_m|\). A unit-twiddle butterfly multiplies the maximum absolute error by at most a constant and adds its local rounding error; there are \(O(\log G)\) stages and a polynomial-in-\(f\) bound on all intermediate amplitudes. Guard precision of a sufficiently large polynomial in \(\log N\), also accounting for the \(O(\log f)\) Taylor sums, therefore makes the total numerical error less than \(1/8\). This gives \(\widetilde O(J+R)\) bit work for the low-band contribution at \(R\) query points, including all those FFTs and per-query interpolation. The exact boundary correction plus the truncated approximation differs from the integer prefix by less than one half, so ordinary integer rounding recovers it.

For (5), one has \(R=O(N/Y)\), \(J=O(N^{2/3})\), and \(W=O(N^{1/3}\log N)\). Thus the exact prefix batch, including all \(O(RW)\) boundary work, costs \(\widetilde O(N^{2/3})\). Combined with the sieve, squarefull list, and quotient argument count, this gives the stated exact evaluation for arbitrary unit \(a\). None of these steps uses a factorization of \(N\). The numerical state range and the boundary visits have still been paid in this computation, and the result supplies no all-input quarter-exponential bound.

Fixed checks compared 60 exact recurrence outputs with direct gcd counts, 18 CRT Fourier values with complete character sums, and 27 FFT-plus-boundary prefixes with direct integer prefixes. The latter two checks used numerical arithmetic on small inputs; the error estimates above supply the certification argument. Separate polynomial checks matched 11 local product and Hasse identities and 36 unit root valuations. An initial polynomial check compared lists with different numbers of terminal zeros; trimming the zero padding gave the stated exact comparisons.
