# First-normalized dyadic divisor jets through positive affine charts

Supply \(q=2^m\), \(m\ge1\), odd \(1\le r<q\), positive rational \(v\), an integer \(s\ge3\) in binary, and an accuracy integer \(b\ge1\). Put
\[
 F_{s;q,r}(v)=\sum_{\substack{n\ge1\\n\equiv r\ (q)}}\frac{\sigma_1(n)}{(n+v)^s},
 \qquad Z_{s;q,r}(v)=(v+r)^sF_{s;q,r}(v).                                \tag{1}
\]
There is a deterministic evaluator for \(Z\) to absolute error \(2^{-b}\), and hence relative error \(2^{-b}\), with cost
\[
                         (1+\sqrt q)\operatorname{poly}(H,b),            \tag{2}
\]
where \(H\ge2\) is the full binary input length apart from \(b\). It also returns \(F\) with relative error \(2^{-b}\) in compact scientific notation. There is no numerical-order loop and no numerical \(s\log(1+r/v)\) precision requirement. The numerical square-root-modulus inventory remains explicit.

This is a direct positive alternative to the additive normalized-jet evaluation in [normalized dyadic divisor jets](normalized-dyadic-divisor-jets.md). The physical reciprocal-power terminal is the existing [fine polygon theorem from one-sided polynomial bounds](../fine-polygon-sums-from-one-sided-polynomial-bounds.md). The inverse-linear chart construction and the first-normalized tail estimate were proposed in the current root discussion. No unpriced special-function integration or variable-modulus residue aggregate is invoked.

## 1. A public scale and an order-independent box cutoff

Let \(R=v+r\). Every positive integer \(n\equiv r\pmod q\) satisfies \(n\ge r\). Therefore, for \(s\ge3\),
\[
 0<\left(\frac R{n+v}\right)^s
       \le\frac{R^3}{(n+v)^3}\le\frac{R^3}{n^3}.
\]
The actual physical word \((x,y)=(1,r)\) contributes exactly one to \(Z\). Since
\(\sum_{n\ge1}\sigma_1(n)n^{-3}=\sum_{x,y\ge1}x^{-2}y^{-3}<4\),
\[
                            1\le Z<4R^3.                                \tag{3}
\]
No factor of \(r\) is needed to acquire this scale.

The elementary divisor bound
\(\sigma_1(n)/n=\sum_{d\mid n}d^{-1}\le1+\log n\)
gives, for every integer \(U\ge r\),
\[
 \sum_{n>U}\sigma_1(n)\left(\frac R{n+v}\right)^s
       \le R^3\sum_{n>U}\frac{1+\log n}{n^2}
       \le R^3\frac{\log U+2}{U}.                        \tag{4}
\]
The last inequality is integral comparison with a decreasing function. Truncate physical operands to \(1\le x,y\le U\). Any omitted pair has \(xy>U\), so (4) bounds the omitted first-normalized mass, even though some divisors of a product above \(U\) may still be retained.

For a concrete binary cutoff take
\[
 u=16(b+H+2)^2,\qquad U=2^u.                                                \tag{5}
\]
The convention for \(H\) gives \(R\le2^{H+1}\), so \(U\ge r\) and (4) is below \(2^{-b-20}\). Its proof uses only the numerical precision and input lengths; \(u\) is polynomial in those lengths. Thus writing the integer box endpoints costs polynomial work, although the box itself is not enumerated. In particular the cutoff does not grow with the numerical exponent \(s\).

## 2. The complete inverse graph is a square-root list of affine lattices

Let \(S=2^{\lceil m/2\rceil}\), so \(q\mid S^2\). For each odd residue \(a\) with \(1\le a<S\), compute \(a^{-1}\pmod q\). The expansion
\[
 (a+Sz)^{-1}\equiv a^{-1}-S a^{-2}z\pmod q                               \tag{6}
\]
is exact for every integer \(z\). The points satisfying \(xy\equiv r\pmod q\) and \(x\equiv a\pmod S\) are therefore exactly
\[
 x=a+Sz,\qquad y=ra^{-1}-rS a^{-2}z+qw,\qquad (z,w)\in\mathbb Z^2.          \tag{7}
\]
Use integer representatives for the coefficients; changing them by multiples of \(q\) only reparametrizes \(w\). The map is injective and has nonzero determinant \(Sq\). All positive solutions of the product congruence have odd operands, so these \(S/2\) disjoint charts cover the entire graph. They work also for \(m=1\). Euclid and rational linear algebra acquire every written chart in polynomial work in \(m\); enumerating the \(S/2=O(\sqrt q)\) charts is explicitly charged.

The physical square \([1,U]^2\) pulls back under (7) to a bounded rational parallelogram. Its input heights are polynomial in \(H+u\). The lattice period is not further expanded into residue classes. Empty charts give exact zero.

## 3. Binary reciprocal powers with the linear divisor mark

On the positive quadrant the rational-coefficient polynomial
\[
                              P(x,y)=xy+v                                \tag{8}
\]
is positive and quasiconcave. Indeed a superlevel is either the whole positive quadrant or \(y\ge(t-v)/x\), the epigraph of a convex function when \(t>v\). This property is inherited by every affine chart and convex subdomain. The fine one-sided polynomial theorem consequently acquires relative sums of \(P^{-s}\), and of \(|p|^2P^{-s}\) for written ordinary polynomial marks \(p\), on each supplied chart in polynomial bit work in \(H,u,b,\log s\). Its output uses compact binary scales; it does not expand \(P^s\).

The desired mark is \(x\). To remain literally within the squared-mark source, write
\[
 x=\frac{(x+1)^2-(x-1)^2}{4}.                                               \tag{9}
\]
On one nonempty chart let \(W=P^{-s}\), \(X=\sum xW\), and \(Y_\pm=\sum(x\pm1)^2W\). If both squared-mark sums have relative errors at most \(\varepsilon\), with exact zero handled by the source, the difference in (9) has absolute error at most
\[
 \frac\varepsilon4(Y_++Y_-)
    =\frac\varepsilon2\sum(x^2+1)W
    \le\varepsilon U X,\qquad 1\le x\le U.                               \tag{10}
\]
Thus only \(O(\log U)\) extra bits pay this cancellation. For example put
\[
 p_0=b+3H+20,\qquad
 p_1=p_0+u+\lceil\log_2(S+1)\rceil+10.                                    \tag{11}
\]
Request relative \(2^{-p_1}\) for the two squared marks. Perform their subtraction with the same polynomial guard budget. Equation (10) gives a positive compact approximation to \(X\) with relative error below \(2^{-p_0-4}\); one may clip a rounded negative value to zero without increasing the absolute error. The stated margin in fact keeps the approximation positive whenever \(X>0\).

Sum these positive chart values in compact form. If scientific exponents differ by more than the requested mantissa bits plus \(\lceil\log_2(S+1)\rceil+O(1)\), the smaller contribution can be discarded within the error allowance. Otherwise align only the necessary mantissa bits. Comparing binary integer exponents and performing these additions have polynomial bit cost in the input and requested precision. Relative errors of positive summands add proportionally to their total, so the chart sum has relative error below \(2^{-p_0-2}\). This is not a signed aggregate with an unknown cancellation scale.

The known multiplier \(R^s\) is also acquired compactly to the same relative precision: compute \(s\log R\), adding \(O(\log(s+1))\) fractional guard bits before multiplication by \(s\), and use a rational mantissa with a binary integer exponent. A large numerical exponent costs its written length. Multiplying the positive chart sum by this scale gives the truncated \(Z\) with relative error at most \(2^{-p_0}\), after fixed slack for rounding. By (3) and the choice of \(p_0\), this is an absolute error below \(2^{-b-10}\). The tail (4) and final ordinary output rounding then yield the promised absolute \(2^{-b}\) answer. Since \(Z\ge1\), the same answer has relative error at most \(2^{-b}\). Dividing the compact answer by the known scale, with guard bits, gives the claimed relative approximation to \(F\).

All source degrees here are two for \(P\) and one for each squared-mark feature. The precision parameters \(u,p_0,p_1\), polygon heights, and binary scale descriptors are polynomial in \(H+b\). Multiplying their cost by the explicitly written \(S/2\) charts proves (2).

## 4. Scope

This source acquires the first-normalized positive scalar directly, including tiny raw values for binary-large \(s\). It therefore avoids the numerical precision cost that would arise by first acquiring \(v^sF\) only to an absolute tolerance and then multiplying by \((1+r/v)^s\). That avoidance uses a new relative source, not a reinterpretation of the additive-error contract.

The chart inventory is still \(O(\sqrt q)\). If \(q\) is chosen larger than a target integer so that its first residue is the target itself, that inventory remains numerical. No useful parameter choice or all-input \(L_N[1/4,O(1)]\) factoring bound is asserted. The positive acquisition is the complete first-normalized scalar with a proved public scale, an order-independent physical truncation, and a charged affine-chart sum.
