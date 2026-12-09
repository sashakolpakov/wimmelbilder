# Fine relative sums for low derivatives of the symmetric product generating function

Let \(\Omega=\{2\le x,y<N,\ xy\ge N\}\cap\mathbb Z^2\), counting both orientations, \(N\ge4\). Write \(s=x+y,\ d=x-y,\ q_t=s^2-td^2\). For binary integer \(E\ge1\), the generating function of the symmetric grades and its derivatives are

\[
 G(t)=(4N)^E\sum_\Omega q_t^{-E},\qquad
 G^{(j)}(t)=(4N)^E(E)_j\sum_\Omega d^{2j}q_t^{-(E+j)} .           \tag{1}
\]

The binomial series at zero gives the grades, and direct differentiation gives (1) wherever the denominators are positive. Here \((E)_j\) is the rising factorial and \(d^0=1\). For \(E\ge\sqrt N\), rational \(0\le t<1\), and integer \(b\ge1\), we can evaluate (1) to relative error \(2^{-b}\) in deterministic bit work polynomial in \(b,\operatorname{bitlen}(N),\log(E+1)\), the encoding of \(t\), \(1/(1-t)\), and the **numerical degree \(j\)**. In particular this gives fine relative precision on the full cap for \(G,G'\) at \(E=100N\operatorname{bitlen}(N)\). [Original symmetric grades and their moment](semiprime-recovery-2026-12-01/one-linear-moment-of-symmetric-grades-and-factorization.md)

## A reference site bounds the number of operand sums

Enumerate directly for \(N<64\). Otherwise choose \(s_*=\lceil2\sqrt N\rceil+2\), put \(D=s_*^2-4N\), and take the largest integer \(d_*\le\sqrt D\) of the same parity as \(s_*\). All choices use integer square-root comparisons. Since \(2\le s_*-2\sqrt N<3\), \(8\sqrt N\le D<12\sqrt N+9\). In particular \(d_*\ge1,\ d_*=O(N^{1/4})\), and \(0\le D-d_*^2<4d_*+4\). The coordinates \((s_*\pm d_*)/2\) are positive integers smaller than \(s_*<N\); their product \(n_*=(s_*^2-d_*^2)/4\ge N\) forces both coordinates to be at least two. Thus \(0\le n_*-N<d_*+1\). The reference denominator \(q_*=s_*^2-td_*^2\) satisfies

\[
       q_*-4N=(1-t)D+4t(n_*-N)
              =O((1-t)\sqrt N+N^{1/4}),\qquad q_*\ge4N .
\]

Thus the unscaled sum in (1) is at least \(q_*^{-(E+j)}\), also for \(j>0\) when the diagonal vanishes. Set \(L=\operatorname{bitlen}(N)\), \(\Lambda=(2j+2)L+b+5\), and \(\lambda=\Lambda/(E+j)\). If \(\lambda>1/2\), enumerate all sites. Since \(\sqrt N\le E\le E+j<2\Lambda\), this costs fewer than \((2\Lambda)^4\) site tests. Each positive term can be evaluated with relative error \(2^{-b-5}\) by logarithms with guard bits for the binary powers. Zeros are exact, and summing positive values needs only logarithmically many additional guard bits in the number of terms.

Otherwise put \(Q=q_*(1+2\lambda)\). Since \(\log(1+2\lambda)\ge\lambda\), any site with \(q_t>Q\) contributes at most \(N^{2j}e^{-\Lambda}\) times the reference term. Fewer than \(N^2\) such sites together contribute less than \(2^{-b-5}\) times that term. Using

\[
 q_t=(1-t)s^2+4txy\ge(1-t)s^2+4tN,
\]

keep the entire legal part of each positive integer line \(x+y=s\) satisfying

\[
                4N\le s^2\le4N+(Q-4N)/(1-t),\qquad s\le2(N-1).
\]

Every omitted site passes the tail test \(q_t>Q\). The endpoints follow by integer square-root comparisons after clearing rational denominators. The number of lines is at most

\[
 1+\frac{q_*-4N+2q_*\Lambda/(E+j)}{4\sqrt N(1-t)}
 = O\!\left(1+\frac{N^{-1/4}+\sqrt N\,\Lambda/(E+j)}{1-t}\right).
\]

The first expression uses the actual reference difference and may be smaller than the uniform estimate. The number of lines is the only cost here depending numerically on \(1/(1-t)\); each line costs polynomial bit work in \(L,b,j,\log(E+1)\) and the encoding of \(t\). At \(E=100NL,\ j=0,1,\ b=\operatorname{poly}(L)\), the term \(\sqrt N\,\Lambda/(E+j)\) is \(o(N^{-1/4})\). Hence the work fits \(\exp(O(Q_N))\) throughout \(1-t\ge N^{-1/4}\exp(-O(Q_N))\), with \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), provided the written parameter fits that budget. The reference bound uses the full domain or a further restriction known to retain the reference.

## Fine relative precision on a line

At fixed \(s\) restrict the integer \(x\) to \([\max(2,s-(N-1)),\min(N-1,s-2)]\) and impose \(|2x-s|\le\lfloor\sqrt{s^2-4N}\rfloor\). The resulting integer interval enforces \(xy\ge N\) exactly, including a possible singleton. Here \(d=2x-s\). Factor \(q_t=(s-\sqrt t\,d)(s+\sqrt t\,d)\). Both factors are at least \(s-|d|=2\min(x,y)\ge4\). By rational bisection choose \(0\le\alpha\le1\) with

\[
               |\alpha-\sqrt t|\le \frac{2^{-b-8}}{N(E+j)} .
\]

Replacing \(\sqrt t\) by \(\alpha\) changes each factor by relative error at most \(2^{-b-10}/(E+j)\), since \(|d|\le N\). Applying \(|\log(1+u)|\le2|u|\) to both factors shows that even after raising their product to power \(-(E+j)\), the pointwise log error is at most \(2^{-b-8}\). The bisection needs only polynomially many bit operations in \(b+L+\log(E+j+1)\) and the encoding of \(t\).

Use the fine-relative scalar Gram algorithm on this lattice segment with the two rational affine factors \(s\pm\alpha d\), reciprocal powers \(E+j\), and polynomial row \(d^j\). Its squared mark is exactly \(d^{2j}\). Writing the polynomial in \(x\) takes polynomial work in \(j,L\). The algorithm gives relative error \(2^{-b-5}\) on each nonzero line sum and returns an exact zero for a vanishing mark. It charges the bit lengths of both powers. [Fine-relative Gram theorem for real affine powers, including lattice segments](fine-relative-grams-for-real-affine-powers-on-lattice-polygons.md)

Sum the positive line answers in scientific notation and multiply by the common scale in (1). Compute that scale from \(E\log(4N)+\log\Gamma(E+j)-\log\Gamma(E)\), allowing extra bits for cancellation of the logarithms. It has polynomial-bit log evaluation in \(b,L,\log(E+j+1)\). Budget an additional \(2^{-b-4}\) relative error for scale and summation combined, using guard bits for the number of lines. Together the omitted mass, affine approximation and line errors give relative error below \(2^{-b}\). These numerical procedures also apply on the direct enumeration branch. [Compact evaluation of the rising-factorial scale](semiprime-recovery-2026-12-01/beta-mixture-of-convex-affine-queries.md)

For ordinary relative error \(\varepsilon\) there is an elementary line evaluator. On each side of \(2x=s\), order sites from largest \(|d|\) downward. For \(t\ge0\), \(d^{2j}q_t^{-(E+j)}\) is nonincreasing in this order. From rank \(l=1\) use each first value for a block of \(1+\lfloor\varepsilon l/16\rfloor\) sites, shortened at the end. It overcounts every initial segment by at most an \(\varepsilon/16\) fraction. Integration over level sets gives the same bound for the weighted sum, using \(O((1+L)/\varepsilon)\) evaluations per half-line and assigning the diagonal only once. The affine-power evaluator above replaces this numerical inverse-tolerance dependence by polynomial cost in \(b\). [Rank quadrature proof](canonical-power-tails-by-row-integration.md)
 
## Other ranges with convex upper levels

For rational \(t\le0\) work on each sign half with \(u=|d|\) affine. An upper level is specified by \(\sqrt{s^2+|t|u^2}\le c\,u^{j/(E+j)}\) for \(c>0\). The left side is convex and the right side concave on \(u\ge0\). At \(j>0\) remove \(u=0\), and at \(j=0\) use the norm constraint alone. This yields a deterministic relative scheme with binary \(E,j\).

For rational \(0<t\le1\), let \(0<r_*\le1\) bound \(u^2/s^2\) on the real domain. For \(j>0\) satisfying \(j\ge Et r_*\), put \(a=j/(E+j)\). On each sign half the upper level has the form \(s\le f(u)=\sqrt{tu^2+c u^{2a}}\). Its necessary condition \(u/\sqrt{r_*}\le f(u)\) selects an interval in \(u>0\), since \(f(u)/u\) decreases. Set \(w=tu^2/f(u)^2\). Direct differentiation gives

\[
             \frac{u^2 f''(u)}{f(u)}=(1-a)(1-w)((1-a)w-a).
\]

Throughout that interval \(w\le tr_*\le j/E=a/(1-a)\). Hence \(f\) is concave there. Its hypograph on the interval, intersected with the convex word domain, gives exactly the desired upper level. One may always take \(r_*=1\). Apply the convex-level algorithm to the positive polynomial readings \(u,q_t\) on the nonempty sign halves, imposing the integer condition \(u\ge1\) for positive grades. At \(j=0\) include the diagonal exactly once. The work on the ranges with proven convex levels is polynomial in the domain description, the bit lengths of \(t,E,j\) and \(1/\varepsilon\) for ordinary relative tolerance \(\varepsilon\). This last algorithm does not supply the low positive derivatives at \(t=1\). [Convex-level algorithm for products with binary powers](convex-levels-of-products-with-binary-powers.md)
