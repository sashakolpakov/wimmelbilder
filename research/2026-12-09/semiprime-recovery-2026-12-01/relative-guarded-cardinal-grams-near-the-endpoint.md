# Relative guarded cardinal Grams near the endpoint

Let \(N\ge5\) be odd, \(L=\operatorname{bitlen}N\), and \(M=2^m<N\), \(m\ge1\). Let \(P\ge E\ge N\) be positive integers written in binary. On the entire jointly guarded domain
\[
 \Omega_M=\{(x,y)\in\mathbb Z^2:2\le x<y<N,\ xy\ge N,\ xy\equiv N\pmod M\}
\]
put \(d=y-x,\ s=x+y,\ r=(s/d)^2\). The given rational poles satisfy
\[
                  1-1/N\le t_i<((N+1)/(N-3))^2.                 \tag{1}
\]
Write \(F(w)=(f_i(w))_i\), where
\[
 f_i=d^{-E}(r-t_i)^{-P}=d^{2P-E}(s^2-t_i d^2)^{-P},
 \qquad G_M(S)=\sum_{w\in S}F(w)^*F(w),\quad G_M=G_M(\Omega_M).
\]
All denominators are strictly positive on the proper domain. Let \(k\) count distinct poles; duplicate columns can be reinstated.

For every integer \(b\ge1\), there is a deterministic algorithm with bit cost polynomial in
\[
 k,L,m,b,\log(P+1),\log(E+1),\text{ and the written pole heights}
\]
which returns a matrix \(B\) of actual admitted feature rows in exact compact rational-base/binary-power form and an ordinary dyadic symmetric matrix \(\widehat A\) with
\[
 (1-2^{-b})G_M\preceq B^*\widehat A B\preceq(1+2^{-b})G_M.       \tag{2}
\]
The same \(B\) supplies additive approximations for the clips and extra congruence masks specified below, with error between \(-2^{-b}G_M\) and \(2^{-b}G_M\). The mask accuracy is not asserted relative to a much smaller masked Gram.

This is an acquired reference and relative calibration for all residue classes of the single product guard together. No factor of \(N\), supplied good ray, or bound on the guarded/unmasked maximum ratio is required. The conditions \(M<N\) and (1) are essential to the operation proved here. There is no claim of a general interior-pole source or all-input factor visibility.

## Public guarded rays and a uniform outside bound

An empty bank returns zero. If \(N\le72k^3\), enumerate the proper box; this is polynomial in the displayed input parameters. For now assume \(N>72k^3\). Construct \(k\) admitted words on distinct rays satisfying
\[
             3\le x_j\le3k,\qquad N/(3k)\le y_j<N.              \tag{3}
\]
If \(M\le N/(8k)\), the progression \(y\equiv N3^{-1}\pmod M\) contains at least \(N/(2M)-1\ge4k-1\) sites in \([N/2,N)\). Take any \(k\) of them on row \(x=3\). They are odd, proper, product-admissible and on distinct rays.

If \(M>N/(8k)\), use the \(k\) odd rows \(x=3,5,\ldots,2k+1\). Since \(M\) is a power of two, compute
\[
 c_x=[-N M^{-1}]_x\in[0,x-1],\qquad y_x=(N+c_xM)/x.
\]
These are odd integers, \(N/x\le y_x<N\), with \(x<y_x\) and \(xy_x\equiv N\pmod M\). Distinct rows give distinct rays: if two slopes \(y/x\) agree, their common residue modulo \(M\) is a unit, and the two product congruences imply \(M\mid x_1^2-x_2^2\). This is impossible for distinct \(x_i\le3k\), because \(M>N/(8k)>9k^2\). All construction steps use polynomial bit work.

Put
\[
             a_0=1-9k^2/N\ge7/8,\qquad X_0=32k^2.
\]
Every public word has \(1-x_j/y_j\ge a_0\). At \(t=1\),
\[
 f_1(x,y)=(4x)^{-P}y^{P-E}(1-x/y)^{2P-E}.
\]
Using \(P\ge E\), every public word and every outside word \(x\ge X_0\) satisfy
\[
 \frac{f_1(x,y)}{f_1(x_j,y_j)}
 \le\left(\frac{9k^2}{x a_0^2}\right)^P
       \left(\frac{a_0}{3k}\right)^E.                           \tag{4}
\]
For \(1-1/N\le t\le1\), the outside value can only decrease. A public value loses at most a factor \((13/12)^P\), because
\[
 (1-t)\frac{d_j^2}{4x_jy_j}<\frac{y_j}{4Nx_j}\le\frac1{12}.
\]
At \(x\ge X_0\), the first bracket in (4), including this loss, is at most
\((18/49)(13/12)=39/98<1/2\).

For \(t>1\), let \(\theta=t-1\). The upper bound in (1) gives
\(\theta N<8N(N-1)/(N-3)^2<10\). Public values increase, whereas
\[
 s^2-t d^2=4xy-\theta d^2\ge y(4x-\theta N).
\]
The first bracket in the resulting version of (4) is at most
\[
 \frac{9k^2}{(x-5/2)a_0^2}
 \le\frac{1152}{2891}<\frac12\qquad(x\ge32k^2).
\]
Thus, for every column, every public reference, and every outside word,
\[
                  f_i(w)\le 2^{-P}f_i(w_j).                    \tag{5}
\]
This comparison charges neither a numerical power nor an enumeration of residue classes.

## Coherent tail, before choosing computational coordinates

Take \(H\ge1\) bounding the absolute numerators and positive denominators of all rates and poles by \(2^H\); \(2L+3\) suffices for the rates. Set
\[
 \epsilon=2^{-(6H+2)\binom{k}{2}}/k!,\qquad Q=k!/\epsilon.
\]
Let \(R\) be the matrix of the \(k\) public rows. After sorting rates and poles, the quantitative Cauchy-power determinant lemma gives \(|\det R|\ge\epsilon V_R\), where \(V_R\) is the maximum assignment product on those rows. Positive row multipliers do not change this ratio. [Relative determinant lemma](../a-quantitative-bound-for-cauchy-power-determinants.md)

Replace row \(j\) of \(R\) by an outside row. In each of the at most \(k!\) permutation products, (5) bounds its new entry by \(2^{-P}\) times the corresponding entry of the missing public row. Therefore the replacement determinant has magnitude at most \(k!2^{-P}V_R\). Cramer's rule, followed by Cauchy–Schwarz, proves for every complex combination \(g=\sum_i c_i f_i\)
\[
 |g(w)|^2\le kQ^2\,2^{-2P}\sum_{j=1}^k|g(w_j)|^2.
\]
Let \(S=\Omega_M\cap\{x<X_0\}\). It contains the public words. Summing over fewer than \(N^2\) outside words gives the simultaneous matrix inequality
\[
 0\preceq G_M-G_M(S)\preceq
 \alpha G_{\rm public}\preceq\alpha G_M(S),
 \qquad \alpha=N^2kQ^2\,2^{-2P}.                                \tag{6}
\]
This is a coherent PSD estimate, not only a bound on the individual column masses.

Define the integer
\[
 T=b+2L+\lceil\log_2 k\rceil+2\lceil\log_2 Q\rceil+8.
\]
If \(2P\ge T\), then \(\alpha\le2^{-b-8}\). Otherwise \(N\le E\le P<T/2\); the entire proper box has polynomial numerical size in the charged input and precision parameters, so enumerate it. The following finite cardinal procedure still conditions the enumerated data before rounding. In particular, direct raw entrywise precision is not being substituted for relative PSD precision.

The public rows prove (6), but need not be well conditioned for summation inside \(S\). We now acquire different rows there. This prevents a large interior cardinal scale from reintroducing numerical-\(P\) precision.

## Acquiring the guarded near-max-product frame

There are \(O(k^2)\) physical rows \(3\le x<X_0\). The dyadic product guard forces \(x,y\) odd. For each such odd \(x\), its entire legal cofactor set is the one progression
\[
 y\equiv Nx^{-1}\pmod M,\qquad
 \max\{x+1,\lceil N/x\rceil\}\le y\le N-1.                       \tag{7}
\]
For each column choose \(k\) distinct rays successively, each at least half the remaining maximum on \(S\). Deleting fewer than \(k\) rays removes at most that many sites from each physical row, hence splits its progression into at most \(k\) intervals.

The choice is paid by the one-dimensional signed-power source, including its admitted-site maximum construction. On a row,
\[
 f_i(y)=(y-x)^{2P-E}q_i(y)^{-P},\qquad
 q_i(y)=(x+y)^2-t_i(y-x)^2.
\]
These are two rational polynomials of degrees one and two with binary exponents and no admitted zeros or poles. Approximate their logarithmic maximum to a fixed additive tolerance and compare the polynomially many attained candidate values with further fixed guard bits to obtain an actual half-maximum word. Equivalently, the sign of the log derivative is the sign of
\[
 -E(1-t_i)y^2+2x[\,2P-E(1+t_i)\,]y+x^2[\,4P-E+Et_i\,].
\]
Its at most two real roots partition a row into monotone intervals; at most two progression neighbors per root and interval endpoints suffice. Comparing logs needs precision polynomial in the bit lengths of \(P,E\), not their numerical values. [Fine line sums and admitted maxima](../fine-line-sums-with-factored-quadratic-congruences.md)

A selected word is replaced by the least **admitted** point on its primitive ray \((u,v)\), \(u<v\). The multiplier \(n\) must obey the product, properness and \(x<X_0\) interval bounds and
\[
                         uv\,n^2\equiv N\pmod M.                \tag{8}
\]
Because the original word was admitted, the interval and roots are nonempty. The dyadic quadratic routine represents all solutions by at most two arithmetic progressions, so the least allowed multiplier is found by division. Using only the unguarded least product-legal multiplier would be incorrect. Along the admitted ray all columns scale by \((n_{\rm rep}/n)^E\). Fewer than \(k\) deletions always leave a public ray, so all selections finish.

The remainder is the finite-set algebra of the existing cardinal construction; it does not require the set \(S\) itself to be convex. Let \(\mu_i\) be the \(k\)-th highest admitted-ray representative value in column \(i\). Dyadic scales \(\sigma_i\), stored by binary exponents, can be selected so
\[
 \mu_i/4\le\sigma_i\le4\mu_i,\qquad
 f_i(w)/\sigma_i\le4\quad\text{off all pooled rays}.
\]
Pool the at most \(k^2\) chosen rays. Replacing each unpooled assignment row by an unused selected row loses at most \(2^k\) in product. Rates increasing and poles decreasing give the Monge ordering, so dynamic programming over ordered pool subsequences finds an assignment within a further factor two, using logs of absolute accuracy \(1/(8k)\).

Let \(B\) be its \(k\) actual rows and put
\[
 C=k!\,2^{k+1}/\epsilon,\qquad
 \psi(w)=F(w)B^{-1},\qquad
 A_S=\sum_{w\in S}\psi(w)^*\psi(w).
\]
The determinant and cofactor bounds give
\[
 |\psi_j(w)|\le C,\quad
 |\sigma_i(B^{-1})_{ij}|\le4C,\quad
 A_S\succeq I,\qquad G_M(S)=B^*A_SB.                             \tag{9}
\]
All these estimates refer to the actual guarded set. No unmasked peak is used to normalize a guarded reading. [Cardinal algebra, matching and scales](../cardinal-coordinates-for-grams-of-cauchy-product-profiles.md)

## Fine summation in the acquired frame

Inverse entries and pooled representative coordinates are evaluated through separately normalized determinants. Sorted-Monge log potentials make each square minor's scaled entries at most four and its matched diagonal entries at least \(1/4\). Its determinant is at least \(\epsilon4^{-a}\) at size \(a\). Thus a mantissa budget
\(b'+\log_2(1/\epsilon)+O(k\log(k+1))\) suffices for relative determinant accuracy \(2^{-b'}\). Exact elimination on the rounded dyadic matrix is polynomial bit work. Restore only the signed binary scale. Normalize each numerator minor independently; do not expand \(k!\) terms or invert an unscaled ill-conditioned matrix. Repeated-rate replacement determinants are exactly zero. The cited cardinal source gives these constructions and the polynomial bit bounds for the log potentials.

On the complement of the pooled rays compute the positive cross matrix
\[
 J=\sum_{w\in S\setminus{\rm pool}}
       (F(w)D_\sigma^{-1})^*(F(w)D_\sigma^{-1}),
       \qquad D_\sigma=\operatorname{diag}(\sigma_i).
\]
Every entry is at most \(16N^2\). On every remaining row interval the cross weight is
\[
          f_i f_j=d^{4P-2E}q_i^{-P}q_j^{-P}.                    \tag{10}
\]
The admitted set (7) and its deleted points are explicit. The one-dimensional fine source sums (10) in polynomial bit work, divided afterward by its compact scale \(\sigma_i\sigma_j\). Its relative precision is chosen to give a specified absolute error for the bounded normalized entry. This prices every retained row, interval and pair of columns. No general-\(P/E\) mixed-gauge convexity is assumed.

For each distinct pooled ray, compute its admitted multiplier interval and the quadratic condition (8). Its contribution is
\[
 \psi(w_R)^*\psi(w_R)
       \sum_{\substack{n\ {\rm admitted}\\w=n(u,v)\in S}}
                    (n_R/n)^{2E}.                             \tag{11}
\]
The scalar is at most \(N^2\), and the same dyadic line terminal acquires it finely. The vector at its representative has components at most \(C\), evaluated with the determinant procedure.

Finally put \(T_B=D_\sigma B^{-1}\); the complementary contribution is \(T_B^*JT_B\). Its factors have entries bounded by \(4C,16N^2,4C\). Ordinary fixed-point arithmetic with
\[
 b+O(\log(C+1)+L+\log(k+1))
\]
absolute precision bits, including the polynomial number of accumulation guards, gives operator-norm error at most \(2^{-b-4}\) in \(A_S\). The ray terms (11) use the same order of precision. Since \(A_S\succeq I\), this is relative precision on \(G_M(S)\). Combining it with (6), at the displayed slack, proves (2).

In either small-\(N\) enumeration branch, set \(S=\Omega_M\) and use this same finite-set frame construction on all listed admitted words. If there are only \(p<k\) distinct rays, return their \(p\) representatives as rectangular \(B\). Every feature row is its representative times \((n_R/n)^E\), so the coordinate Gram is diagonal with entries at least one and at most \(N^2\). This includes the one-ray case; empty support returns zero. The number of enumerated words is polynomial in the charged parameters. Reading and reinstating duplicate columns has the cost of their written length.

## Clips, additional filters, and the precise output scale

Retain the same \(S\), \(B\), scales and tail guarantee for a requested mask. A written convex polygon, including an MSB-prefix rectangle, cuts each physical row or exceptional ray into an interval of parameters. Extra same-word dyadic congruences remain a system of quadratic congruences on a ray, with at most two compressed classes after intersection at the sole prime. Their cost is polynomial in the written moduli. A general list of quadratic congruences with supplied prime-power factorizations costs \(2^{s'/2}\operatorname{poly}(\text{input},b,\log C)\) per section, where \(s'\) counts branching primes there; odd-prime initialization is Las Vegas expected polynomial. Charge every requested mask, its factorization data, all row/ray pieces and all failed tests. [Factored quadratic-congruence terminal](../fine-line-sums-with-factored-quadratic-congruences.md)

On the retained set, subsetting can only decrease each normalized positive cross-sum entry. The same fixed-point budgets therefore give cardinal operator error at most \(2^{-b-4}\). On the discarded set the masked PSD contribution is bounded by the entire tail in (6). Consequently the masked output has error between \(-2^{-b}G_M\) and \(2^{-b}G_M\), as claimed. Relative accuracy with respect to a tiny or singular masked Gram does not follow.

In particular, one can apply a stronger dyadic guard as an additive query in this acquired frame, but that does not establish relative calibration for arbitrary \(2^{m'}\), or for poles outside (1). The theorem neither enumerates \(2^{m/2}\) coarse residue classes nor presumes a favorable factor-containing reference: the \(k\) references are constructed directly, and their only role before reconditioning is the coherent outside-tail estimate. Which parameters give useful all-input factor visibility remains separate.

## Visibility after a short trial division

Trial-divide through \(X_0=32k^2\), stopping if a proper divisor is found; this costs polynomial work in \(k,L\). If it fails, every true proper word in \(\Omega_M\) has smaller operand \(x\ge X_0\). For \(N>72k^3\), (6), independently of the precision branch used by the algorithm, gives
\[
 G_M(\{xy=N\})\preceq\alpha G_{\rm public}\preceq\alpha G_M,
 \qquad \alpha=N^2kQ^2\,2^{-2P}.                              \tag{12}
\]
For every nonzero coherent reading in the bank its true squared-energy fraction is at most \(\alpha\). A zero reading contributes no energy. The small-\(N\) case \(N\le72k^3\) has \(\sqrt N\le32k^2\), so unsuccessful trial division there leaves no composite input.

Explicitly,
\[
 \log_2\alpha=-2P+O(L+k^2H+k\log(k+1)).
\]
If the bank size and written heights have total cost \(\exp(O(Q_L))\), where \(Q_L=L^{1/4}(\log(L+2))^{3/4}\), the positive error term is \(\exp(O(Q_L))=o(N)\). Since \(P\ge N\), the fraction is then \(2^{-\Omega(P)}\), even when \(M\) is the largest power of two below \(N\). It is smaller than any requested visibility with \(\log(1/\eta)=\exp(O(Q_L))\). This concerns the entire near-endpoint profile bank in (1), after the paid trial division. It does not apply to farther-left poles or to other feature families.

