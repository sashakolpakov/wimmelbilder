# A unitary divisor from Fourier bands of centered quadratic readings

Alexander Kolpakov — Thanksgiving 2026

A fixed unit target can select opposite behaviors at different prime powers of an unfactored integer. For one common hidden parent, products of centered quadratic evaluations vanish to full prime-power depth at one set of primes. Sums of independent blocks suppress every nontrivial additive character at the other set. The resulting unnormalized Fourier prefix is within \(1/16\) of the number of multiples of a unitary divisor in that prefix. A single full-period value to constant absolute error recovers its cofactor. Individual frequencies have a polynomial-time factor-or-evaluation algorithm. On balanced semiprimes this algorithm extends to arbitrary intervals of \(O(n^{1/4})\) consecutive frequencies.

## The observable

Let \(L=\lceil\log_2(2n)\rceil\). Remove powers of two and trial-divide through \(8L\), recording all factors removed. Test primality and exact integer powers on each remaining cofactor in the usual recursive manner. We now write \(n\) for an odd composite to be split, with every prime divisor \(p>8L\). Draw a uniform unit \(g\) conditioned on \((g/n)=-1\), using the ordinary Jacobi algorithm. This conditioning is available on every nonsquare: the sign is balanced on the units, and at least \(1-\sum_{p\mid n}1/p\ge7/8\) of residues are units. Nontrivial gcds from the proposal may also be used.

Fix \(g\) for the whole experiment. Put \(b=L\), \(m=8L\), \(h=bm\). Let \(U\) be one uniform unit and \(f_i(T)=T^2+A_iT+B_i\), \(1\le i\le h\), independent uniform monic quadratics modulo \(n\). Each evaluation at \(U,U^2\) receives a separate unit observation. At each \(p^a\parallel n\), a unit evaluation is multiplied by the square of a fresh uniform unit, and a nonunit evaluation is replaced by a fresh uniform unit. Condition each row on the observed pair \((1,g)\). Auxiliary randomness is independent across sites, rows and native prime powers before conditioning. This specifies a mathematical posterior. Every aggregate below averages over this posterior at the *fixed* public \(g\).

For \(e_n(x)=\exp(2\pi i x/n)\), form
\[
 D_i=f_i(U)-f_i(1),\qquad
 X=\sum_{j=0}^{m-1}\prod_{i=1}^{b}D_{jb+i}\pmod n,\qquad
 \Phi_g(k)=\mathbb E[e_n(kX)].
\]
The reference term \(f_i(1)\) is the unmasked polynomial evaluation. Define
\[
 M=\prod_{\substack{p^a\parallel n\\ (g/p)=-1}}p^a,\qquad
 F_g(K)=\sum_{k=1}^K\Re\Phi_g(k),\quad 0\le K\le n.
\]
Then
\[
 \max_k\left|\Phi_g(k)-{\bf1}_{M\mid k}\right|\le2^{-5L},
 \qquad
 \left|F_g(K)-\lfloor K/M\rfloor\right|<1/16.                         \tag{1}
\]
The divisibility indicator includes the frequency zero. Both bounds hold for arbitrary native exponents.

## The prime-power calculation

Fix \(p^a\parallel n\) and let \(\chi\) be the quadratic character modulo \(p\), with \(\chi(0)=0\). Relative to a uniform unit reading, the likelihood for a target \(t\) at a field value \(z\) is \(1+\chi(t)\chi(z)\). Squaring permutes the principal units modulo an odd prime power, so the likelihood depends only on the field reductions. When \(u=U\bmod p=1\), the row's two field sites coincide and their averaged likelihood is \(w_p=1+\chi(g)(1-1/p)\). For \(u\ne1\) the two field sites \(u,u^2\) are distinct, and the two free coefficients give independent uniform field values before observation. The averaged row likelihood is then one. Thus the posterior probability of \(u=1\) is \(w_p^h/(w_p^h+p-2)\). Good parents have \(u=1\) at plus primes and \(u\ne1\) at minus primes. The probability of an exception at any prime is at most
\[
 \rho \le \sum_{\chi(g)=1}p(2-1/p)^{-h}
             +\sum_{\chi(g)=-1}p^{-h}/(p-2)
       \le 2Ln(5/3)^{-h}.
\]
Given the full parent, all rows remain independent. The conditional native components also separate. At a plus prime of a good parent, \(D_i=(U-1)(U+1+A_i)\) is divisible by \(p\). Since \(a\le L=b\), the block product is zero modulo \(p^a\).

At a generic field parent, the posterior evaluations at \(u,u^2\) are respectively \(x^2,gy^2\) for independent uniform field elements \(x,y\). The mass at a zero field value is \(1/p\) in both cases. Interpolating the monic quadratic yields
\[
 D_i=(gy^2-x^2)/u+d(u)\pmod p,\qquad d(u)=(u-1)(1-u^2).
\]
For every nonzero \(t\bmod p\),
\[
 \mathbb E[e_p(tD_i)\mid U]=\chi(g)e_p(td(u))/p.                     \tag{2}
\]
Indeed \(\sum_xe_p(tx^2)=\chi(t)\sum_xe_p(x^2)\) and the squared Gauss sum is \(\chi(-1)p\). Equivalently this last product follows from conjugation and the invertible change from \((x,y)\) to \((x-y,x+y)\) in the squared absolute value. Fourier inversion gives the field mass at \(z\) as
\[
  p^{-1}+\chi(g)p^{-1}({\bf1}_{z=d(u)}-p^{-1}).
\]
At a minus prime every point consequently has mass at most \((p+1)/p^2<2/p\). Given \(U\) and the two field evaluations, higher digits of the linear coefficient \(A_i\) are uniform. The factor \(U-1\) is a unit in \(D_i=(U-1)(U+1+A_i)\). A character of conductor \(p^j\) with \(j\ge2\) therefore has conditional mean zero for one row.

For any nontrivial character modulo \(p^a\), expose the first \(b-1\) differences in a block at a good minus prime. Their product is a unit with probability at least \(1-2(b-1)/p\ge3/4\). On this event the last row is tested at a character of the original conductor, so its conditional mean has magnitude at most \(1/p\). On the remaining event use magnitude one. The block mean has magnitude at most \(1/4+1/p<1/2\). The \(m\) blocks are independent conditional on the full parent, giving a bound \(2^{-m}\) at such a character. Under CRT the character \(e_n(k\,\cdot)\) is trivial at \(p^a\) exactly when \(p^a\mid k\). On a good parent all plus factors equal one. If \(M\mid k\) all minus factors also equal one, and otherwise at least one minus factor is bounded by \(2^{-m}\). Averaging the parent only now gives error at most \(2\rho+2^{-m}\le2^{-5L}\), proving (1). If a valid bound \(a\le b_0\le L\) on all native exponents is supplied, blocks of length \(b_0\) suffice with the same \(m\): the exception bound with \(h=8Lb_0\) is then \(O(Ln(2-1/(8L))^{-8L})\), still smaller than \(2^{-5L}\) with the stated roughness (or increase \(m\) by a fixed factor).

## One full-period measurement and the shorter bands

Character orthogonality gives \(F_g(n)=n\Pr(X=0)\) exactly, since \(1,\ldots,n\) run through a complete period. An estimate within \(1/4\) of this *unnormalized* real quantity rounds to \(n/M\). In probability units the required error is \(1/(4n)\). A uniform unit has independent fair quadratic signs at the distinct primes of \(n\). Conditioning its Jacobi sign to minus leaves \(2^{\omega(n)-1}\) equiprobable sign vectors. The all-plus vector is excluded and at most one vector is all minus. Thus \(1<M<n\) with conditional probability at least \(1/2\) whenever \(n\) has at least two distinct primes. The returned divisor is checked by division. Factoring the two smaller cofactors recursively, with integer-power and primality checks, gives an all-input reduction. Equally, a sequence of constant-absolute-accuracy prefix estimates finds the first jump at \(K=M\) by bisection. The reduction charges each aggregate call; the individual values in its definition number up to \(n\).

One frequency has a direct algorithm on every reduced input. Compute \(\gcd(k,n)\). A proper gcd splits \(n\). If \(n\mid k\), return one exactly. If \(k\) is a unit, return zero with the certified error in (1), since \(M>1\). A proper factor counts as a completed factoring step in this algorithm. Enumerating a short interval of \(H\le n\) such calls computes its real sum to error \(H2^{-5L}\) or produces a factor.

There is a larger interval that can be processed at once on a balanced semiprime. Suppose \(p,q\ge c\sqrt n\) for a fixed known \(c>0\). The Jacobi condition gives exactly one minus prime. Let a band be \(A,\ldots,A+H-1\), with arbitrary binary center and \(H\le C n^{1/4}\) for fixed \(C\). Apply the univariate unknown-divisor small-root theorem to the monic linear \(x+A\bmod n\). For fixed \(\beta\) bounded away from zero it finds all integer roots up to a fixed constant times \(n^{\beta^2}\) modulo any divisor at least \(n^\beta\), in polynomial bit time. Uniform parameters here can be chosen by taking \(j\) with \(2^j\le c\sqrt n<2^{j+1}\), \(l=\lceil\log_2 n\rceil\), and \(\beta=j/l\); then \(n^{\beta^2}\gg_c n^{1/4}\). A fixed number of subintervals would also absorb the width constant. Every band entry divisible by \(M\) gives a root in this list. Test each returned integer by gcd. A proper gcd splits \(n\). In the other case the desired integer count is exactly the number of multiples of \(n\) in the band, which two floor divisions give. Returning it approximates the true real sum to \(H2^{-5L}\) for \(H\le n\). Reducing the starting point modulo \(n\) handles negative centers and wrap. The computation uses no prediction of which native prime has the minus sign. [Alexander May, *New RSA Vulnerabilities Using Lattice Reduction Methods*, Theorem 7 and Corollary 8](https://digital.ub.uni-paderborn.de/hsmig/download/pdf/3235#page=38)

A band of width comparable with \(\sqrt n\) can contain the first unknown multiple of \(M\). The short-window construction would use order \(n^{1/4}\) separate intervals to cover that scale at its maximum width. Neither the reduction nor the local characteristic computation supplies a constant-error full trace in subexponential quarter-scale time. Exact samplers for equal-target coefficient banks charge a different target law, and a sampler that posts hidden evaluations together with transverse linear marks does not post these aligned differences. [Equal-target coefficient sampling](https://github.com/sashakolpakov/wimmelbilder/blob/dc8177ce314c7547819df1d8819daf3f07d9cf20/research/2026-12-12-095938-389871Z-hourly-845733da6aca/sampling-equal-target-quadratics-by-the-complementary-divisors.md) [Hidden values with transverse marks](https://github.com/sashakolpakov/wimmelbilder/blob/c8e546ad06d993ea8f5c0ed617040a39a12296b7/research/2026-12-12-103136-007038Z-hourly-dcc5fd619fc1/hidden-quadratic-evaluations-with-transverse-coefficient-marks.md)
