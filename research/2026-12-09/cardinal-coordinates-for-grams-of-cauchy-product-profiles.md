# Cardinal coordinates for Grams of Cauchy product profiles

Let \(N\ge4\), \(L=\operatorname{bitlen}(N)\), and let \(P\ge E\ge N\) be integers written in binary. On
\[
 \Omega=\{(x,y)\in\mathbb Z^2:2\le x<y<N,\ xy\ge N\}
\]
put \(d=y-x,\ s=x+y,\ r=(s/d)^2\). The input gives a list of rational poles \(t_i<((N+1)/(N-3))^2\). Write the feature row as
\[
 F(w)=(f_i(w))_i,\qquad f_i(w)=d^{-E}(r-t_i)^{-P}.
\]
For \(S\subseteq\Omega\) put \(G(S)=\sum_{w\in S}F(w)^*F(w)\). Given \(b\ge1\), one can construct a matrix \(B\) of actual feature rows in exact binary-power form and an ordinary dyadic symmetric matrix \(\widehat A\) satisfying
\[
 (1-2^{-b})G(\Omega)\ \preceq\ B^*\widehat A B\
                   \preceq\ (1+2^{-b})G(\Omega).
\]
The deterministic bit cost is polynomial in \(b,k,L,\log(P+1),\log(E+1)\) and the written pole heights, where \(k\) counts distinct poles. Reading and reinstating duplicate columns also costs their written length. The same \(B\) gives a dyadic \(\widehat A_S\) with error between \(-2^{-b}G(\Omega)\) and \(2^{-b}G(\Omega)\) after congruence by \(B\), for a supplied polygonal clip or the factored congruence filters described below. This latter precision is measured in the full Gram. The exact factored \(B\) is part of the output. Evaluating a subsequently supplied vector of coefficients against that expression requires its own precision analysis.

The two-profile construction gives another choice of coordinates at \(P=2E\). The distinct-rate determinant and angular search already give a visibility-to-candidates theorem there. Here the output approximates all quadratic measurements simultaneously, for any finite list with a common \(P\). [Two-profile coordinates](stable-two-profile-cauchy-power-grams.md) · [Distinct-rate candidate search](factor-candidates-from-coherent-cauchy-powers-on-the-product-cap.md) · [Relative determinant lemma](a-quantitative-bound-for-cauchy-power-determinants.md)

## Choosing actual rows

Work first with distinct poles in decreasing order. Rates order rays by the positive ratio \(s/d\). On a ray with primitive positive word \((a,c)\), the legal multiples form a consecutive interval of integers. Compute its least multiple by division and an integer square-root test for the product bound. Its representative \(w_R\) simultaneously maximizes every column on that ray, due to the factor \(d^{-E}\).

For each column select \(k\) different rays in succession. At each step acquire a remaining representative of value at least half the maximum on the remaining words. A removed ray has a rational linear boundary in the physical coordinates. The remaining sectors are a union of at most \(k\) open angular wedges. Write \(q_i=s^2-t_i d^2\). The squared weight \(f_i^2=d^{4P-2E}q_i^{-2P}\) is the high jet with \(j=2P-E\ge E\). Binary search for the largest occupied proxy index \(a\) across the wedges. The proxy contains all sites of weight \(\ge2^a\) and has weight \(\ge2^{a-1/2}\) at each of its sites. The maximum squared weight is \(<2^{a+1}\), so an actual returned word attains the half-maximum requirement for \(f_i\). Replace it by its ray representative. Empty sectors and unsuccessful tests are charged. Heights of the rational readings bound the bit length of the integer search indices polynomially. [High-jet proxy and line enumeration](fine-relative-high-symmetric-jets-on-the-full-product-cap.md) · [Convex-level proxy](convex-levels-of-products-with-binary-powers.md)

For clarity, clear strict angular inequalities to \(J>0\) for primitive integer linear forms \(J\); integer feasibility uses \(J\ge1\). The line enumeration in a sector can retain each section \(J=1\) separately, together with the source's row \(x=2\), making these pieces disjoint by endpoint clipping. On the remaining bulk \(J\ge2\), the source's rescaling by \(e^{-5v}\), \(0<v\le1/16\), stays above \(J=1\). Its large-gap contraction preserves the closed inequalities \(J\ge1\) when the real optimum is taken with them imposed. Take the real optimization domain \(x<y\) as in the source, so positive rescaling preserves this inequality. The same proof therefore gives the stated line counts on each wedge. [Paid angular exclusions](stable-two-profile-cauchy-power-grams.md)

If there are only \(p<k\) rates, the first exhausted search has listed them all. Return their \(p\) representatives as a rectangular \(B\). Every word on ray \(R\) has \(F(w)=\gamma(w)F(w_R)\) with \(\gamma(w)=(d(w_R)/d(w))^E\). The Gram in these coordinates is diagonal with entries \(\sum_{w\in R}\gamma(w)^2\ge1\), each a positive one-dimensional power sum. This also handles masks by intersecting each ray with the guard. Empty support or an empty bank gives the zero Gram. In what follows each column completes its \(k\) choices.

Let \(\mu_i\) be the \(k\)-th largest representative value for column \(i\), with tied values counted on distinct rays. Just before choice \(k\) its remaining maximum \(U_i\) satisfies \(\mu_i\le U_i\le2\mu_i\). Indeed, the earlier \(k-1\) representatives and a remaining maximizer each have value at least \(U_i/2\). Choose a dyadic power \(\sigma_i\) within a factor two of the \(k\)-th selected value by rounding its approximate logarithm. Thus
\[
       \mu_i/4\le\sigma_i\le4\mu_i,\qquad
       f_i(w)\le4\sigma_i\quad\text{outside the pooled rays}.
\]
Only the binary encoding of the exponent of \(\sigma_i\) is needed.

Pool the selected rays from all columns. Let \(V\) be the greatest product in an assignment of distinct rays to all columns, using their representative values. In a maximizing assignment replace each unpooled ray for column \(i\) by an unused member of its \(k\) choices. Each of these choices was worth at least half the replaced value, since the unpooled ray remained available at every selection. Hence the pool of size at most \(k^2\) permits product at least \(2^{-k}V\). Order pool rows by increasing rate. For two rows and columns, exchanging an inversion increases the paired product, by cross multiplication of the positive \(r-t_i\). Consequently the best assignment on the pool is an ordered subsequence of \(k\) rows. Maximize the log product by dynamic programming over row prefixes and numbers of columns assigned, either skipping a row or assigning it to the next column. This takes \(O(k\,|\mathrm{pool}|)\) arithmetic updates. With each base-two log rounded to absolute error at most \(1/(8k)\), the selected diagonal product is at least \(2^{-k-1}V\).

Use these \(k\) actual representatives for \(B\). Take \(H\ge1\) so all absolute numerators and positive denominators of the rates and poles are at most \(2^H\); for the rates \(2L+3\) suffices. Set
\[
 \delta=2^{-(6H+2)\binom{k}{2}}/k!,\qquad C=k!2^{k+1}/\delta.
\]
The determinant lemma, including the positive row multipliers, gives \(\det B\ge\delta\,2^{-k-1}V\). It also bounds each smaller distinct-row, distinct-column sorted minor below by \(\delta\) times its own diagonal product. Define the cardinal row \(\psi(w)=F(w)B^{-1}\). Replacing row \(j\) of \(B\) by \(F(w)\) gives an absolute determinant at most \(k!V\) for distinct rates and zero if two rates coincide. Thus \(|\psi_j(w)|\le C\). If \(V_{-i}\) is the maximum assignment with column \(i\) omitted, then \(V\ge\mu_i V_{-i}\), since at least one of column \(i\)'s highest \(k\) rays remains available. The cofactor bound \((k-1)!V_{-i}\) gives \(\mu_i|(B^{-1})_{ij}|\le C\). Finally the chosen words have cardinal rows equal to the unit rows, so
\[
 A=\sum_{\Omega}\psi(w)^*\psi(w)\succeq I,\qquad G(\Omega)=B^*AB .
\]

## Determinants at finite precision

For any square subproblem with distinct rates and poles, sort both lists as above and record the permutation signs. Write \(g_{ij}\) for the base-two logs of its entries. Set \(v_1=0,\ v_{j+1}-v_j=g_{j,j+1}-g_{jj}\) and \(u_i=g_{ii}-v_i\). The adjacent column increment \(g_{i,j+1}-g_{ij}\) is increasing in row index \(i\), by the same two-by-two inequality. Summing increments forwards or backwards from column \(i\) gives
\[
                    g_{ij}-u_i-v_j\le0,\qquad g_{ii}-u_i-v_i=0 .
\]
Compute integer approximations \(u'_i,v'_j\) within one of these potentials. Logs of the positive rational readings use guard bits for multiplication by \(E,P\), and \(O(\log(k+1))\) additional bits for these prefix sums. The scaled entries \(2^{g_{ij}-u'_i-v'_j}\) are at most four and diagonal entries at least \(1/4\). For size \(a\) the scaled determinant is at least \(\delta\,4^{-a}\). Approximate entries to absolute error \(2^{-p}\), truncating tiny entries and using enough log precision to certify that tolerance. The permutation formula bounds the determinant error by \(a!a5^{a-1}2^{-p}\). Choosing \(p=b'+\lceil\log_2(1/\delta)\rceil+O(k\log(k+1))\) gives \(b'\) relative bits. Compute the rounded dyadic determinant by exact elimination and restore its scale as a signed binary exponent. All intermediate dyadic numerators in elimination have polynomial bit height by minor bounds after clearing the common dyadic denominator. The empty determinant equals one.

In particular one can evaluate any nonzero ratio of the required determinants with polynomially many precision bits even when their scales differ greatly. Apply the construction separately to numerator and denominator. A repeated-rate numerator in the replacement formula is exactly zero by proportionality. This gives both the inverse entries and the cardinal coordinates of every pooled representative with certified signs. Exponents are stored in binary throughout. The bit lengths of the logarithms' integer parts are bounded by the written heights and the bit lengths of \(P,E\).

## Summing in the chosen coordinates

First sum on each distinct pooled ray. Its contribution is the outer product of \(\psi(w_R)\) with itself times \(\sum_{w\in R}\gamma(w)^2\). The latter is at most \(N^2\) and has the one-dimensional fine relative evaluator. Cramer's rule as evaluated above gives the vector at its one representative. Thus these contributions can be rounded in absolute precision using \(|\psi_j|\le C\), including for representatives outside the chosen basis. [Fine sums on an integer interval](fine-relative-sums-of-signed-binary-powers-on-an-integer-interval.md)

On the complement of the pooled rays let \(D_\sigma=\operatorname{diag}(\sigma_i)\). Compute entries of the positive cross-sum matrix \(J=\sum (F D_\sigma^{-1})^*(F D_\sigma^{-1})\); its entries are at most \(16N^2\). For an absolute entry tolerance \(2^{-p_0}\), in each open wedge use the squared-profile line enumeration for column \(i\), with an outside pointwise threshold \(2^{-Q}\) times its local squared maximum, \(Q=2(p_0+2L+12)\). The cited proxy gives this threshold by lowering the highest occupied index by \(Q+2\). Each omitted word has \(f_i/\sigma_i\le4\cdot2^{-Q/2}\) and \(f_j/\sigma_j\le4\). There are at most \(N^2\) omitted words across all wedges. The paid sections are disjoint within this computation. Sum on them the weight
\[
             f_i f_j=d^{4P-2E}q_i^{-P}q_j^{-P},
\]
a product of positive signed binary powers of univariate polynomials in the line parameter. Divide by \(\sigma_i\sigma_j\) in compact scale. Relative accuracy \(2^{-(p_0+2L+10)}\) for the positive section sums suffices, with accumulation guard bits for the section count. A direct enumeration mandated by the line theorem when \(Q/E\) is large costs polynomial work since then \(N=O(Q+1)\). Compute one triangle of entries and reflect it. The line inventory and cutoff may depend on \(i\).

Put \(T=D_\sigma B^{-1}\), with entries at most \(4C\) in absolute value. The complement contributes \(T^*JT\). The determinant evaluator gives any prescribed absolute error for these bounded entries with a further \(O(1+\log C)\) relative bits. Ordinary fixed-point arithmetic now suffices. For instance, max-entry perturbations of at most \(\zeta\le1\) in both \(J\) and \(T\) perturb a product entry by at most \(3k^2(4C+1)^2(16N^2+1)\zeta\), by changing one factor at a time. For the exceptional rays there are at most \(k^2\) outer products, and each scalar and vector component is bounded by \(N^2\) and \(C\), respectively. The same guard order suffices there. Choose all absolute-error and accumulation budgets with \(b+2\lceil\log_2(C+1)\rceil+O(L+\log(k+1)+1)\) bits, making each final entry error at most \(2^{-b}/k\). The operator norm error is then at most \(2^{-b}\). Congruence by \(B\) and \(A\succeq I\) prove the two-sided relative bound, also for complex coefficients. The cost depends on \(\log C=O(k^2H+k\log(k+1))\). The cardinal Gram has entries bounded by \(N^2 C^2\), which prices its ordinary dyadic output.

For a masked sum retain this same frame, line inventory and tail bounds from the unmasked domain. Intersect each retained section, including the exceptional rays, with the supplied guard before summing. A written convex polygon gives an interval of line parameters. For written same-word quadratic congruences with supplied prime-power factorizations, the line evaluator costs \(O(2^{s'/2}\operatorname{poly}(\text{input},b,\log C))\) per section, with \(s'\) the number of branching primes on that section and Las Vegas expected polynomial initialization for odd primes. Direct enumeration in the small-\(N\) branch can check these guards itself. Subsetting only decreases the omitted positive cross mass. The resulting cardinal error still has operator norm at most \(2^{-b}\), giving the promised full-Gram error scale on each requested mask. Charge every mask, its guard data and its sections. [Fine sums with factored quadratic congruences](fine-line-sums-with-factored-quadratic-congruences.md)
