# Complex divisor resolvents at the first progression site

Let \(q=2^e\), \(0\le r<q\), \(g=\gcd(q,r)\), and let \(r_*\) be \(r\) when \(r>0\) and \(q\) otherwise. Suppose \(t=v+ih\), with \(v,h\) rational, \(h>0\), and \(v\ge-r_*-q/2\). For any integer \(s\ge3\) written in binary the signed sum
\[
 \sum_{\substack{n\ge1\\ n\equiv r(q)}} \sigma_1(n)
                 \left(\frac{r_*+t}{n+t}\right)^s
\]
is computable to absolute error \(2^{-b}\) in
\[
 (1+\sqrt{q/g})\,\operatorname{poly}
 (b,\log(2q),\log(2s),\operatorname{bits}(v),\operatorname{bits}(h))
\]
deterministic bit operations. This includes a pole centered exactly at the first product level, an arbitrarily small nonzero imaginary part, and centers through the midpoint to the second level. The accuracy is measured after the indicated first-site normalization. Earlier work in the discussion supplied the positive-anchor affine charts. The extension here removes a local linear phase before Taylor expansion. [Positive-anchor chart construction](semiprime-recovery-2026-12-01/first-normalized-dyadic-divisor-jets-by-affine-charts.md)

## Physical domain and first-site ownership

Write \(n=xy\) and use the mark \(x\). For every allowed \(n\), \(|n+t|\ge|r_*+t|\). For \(n>r_*\) this follows by squaring and using \(n\ge r_*+q\) and \(n+r_*+2v\ge0\). Let \(M=2+r_*+|v|+h\). Use a power-of-two box bound \(U\ge 2^{b+10}M^3\) with \(\log U=O(b+\log M)\). Outside \([1,U]^2\), \(n>U\ge2|t|\) and the ratio has modulus at most \(2M/n\). Keeping three powers and bounding the rest by one gives a tail at most
\[
  (2M)^3\sum_{x>U\ {\rm or}\ y>U}x/(xy)^3\le 4(2M)^3/U .
\]

Here is the chart count explicitly. When \(0<r<q\), set \(g=2^j,\ q'=q/g,\ r'=r/g\). Write \(x=2^i a,\ y=2^{j-i}d\) for \(0\le i\le j\), with \(a,d\) odd and \(ad\equiv r'\bmod q'\). For each odd class \(a_0\bmod R\), \(R=2^{\lceil\log_2(q')/2\rceil}\), put \(a=a_0+Rz\). Since \(q'\mid R^2\), one has \(d\equiv r'(\bar a_0-\bar a_0^2 Rz)\bmod q'\). The chart is one affine lattice in the physical square. These disjoint classes have total count \(O((1+\log q)\sqrt{q/g})\). For \(r=0\), use the disjoint rectangles of congruences \(v_2(x)=i,\ 2^{e-i}\mid y\) for \(0\le i<e\), together with \(q\mid x\) and unrestricted \(y\). Each is one affine lattice. This also covers \(q=1\).

On each nonempty chart construct the integer hull of its box points. The function \(\log(xy)\) is strictly concave on every nonconstant segment in the positive quadrant. Thus \(xy\) takes its minimum at an actual vertex, and every site with \(xy=r_*\), if present, is a vertex. Record each such site with contribution exactly \(x\). Remove all these vertices by cuts in injective integer lattice coordinates. For each choose an integer exposing functional, tighten the maximum by one, and intersect the cuts. All other sites survive. In dimension two one can add the two primitive outward facet normals at a vertex to get the functional; endpoints of segments use their one-dimensional coordinate. A singleton can be handled directly. The cut description, integer hulls and number of vertices per chart have polynomial bit cost in fixed dimension. After rebuilding the hull \(K\), every remaining vertex has product at least \(r_*+q\); hence every real point in \(K\) does also, by concavity of \(\log(xy)\). This accounts for the extension through the first half-gap. [Integer-hull and cell construction](fine-polygon-sums-from-one-sided-polynomial-bounds.md#computing-panels-and-sums)

## Removing the phase on one Taylor cell

Put \(m=\min_K xy\), a known vertex value. Then \(m+v\ge0\), \(|r_*+t|\le |m+t|\). Let \(c\) be the product at the rational center of a barycentric Taylor cell in the hull, and write \(z=xy-c\) on its complex extension. The degree-two quasiconcave polynomial \(xy\) satisfies the one-sided disk bound on the containing simplex. With a fixed extra shrinking of the cell mesh, its doubled complex polydisk therefore satisfies
\[
 |z|\le (c-m)/16 .
\]
This bound holds on segments too. If \(c=m\) the product is constant on that disk and the estimate below follows directly. [One-sided complex polynomial bound, inequality (1)](fine-polygon-sums-from-one-sided-polynomial-bounds.md#a-one-sided-bound-for-the-complex-taylor-polynomial)

Define \(\Delta=c-m\), \(A=c+v\ge\Delta\), \(D=|c+t|^2\), and \(\beta=\Im[1/(c+t)]\). On the disk use the holomorphic amplitude
\[
 B(z)=\left(\frac{r_*+t}{c+t+z}\right)^s e^{is\beta z}.
\]
At every real site the original term is \(B(z)e^{-is\beta z}\). To see the uniform bound, first note
\[
 \log\frac{|c+t|}{|m+t|}
 \ \ge\ \frac{\Delta(c+m+2v)}{2D}\ \ge\ \frac{A\Delta}{2D}.
\]
Indeed \(-\log(1-u)\ge u\) applied to \(u=(D-|m+t|^2)/D\) gives the first inequality. In \(-\log(1+z/(c+t))+i\beta z\) the linear coefficient is real and equals \(-A/D\). Since \(|z/(c+t)|\le1/16\), the real part of this entire expression is at most \((A|z|+2|z|^2)/D\). This is less than \(A\Delta/(2D)\) for positive \(\Delta\). Consequently \(|B(z)|\le1\) on the doubled disk for every numerical value of \(s\).

Taylor truncation through \(T=b+O(\log U+\log(2q)+1)\) in each variable gives per-site error \(O(2^{-T})\), with enough guard for the mark, all sites and panels. To obtain its coefficients, keep the scalar \(((r_*+t)/(c+t))^s\) separate. The remaining jet through total order \(2T\) comes from the negative binomial series for \((1+z/(c+t))^{-s}\) and the exponential series for \(e^{is\beta z}\). All their coefficients and affine substitutions have polynomial bit heights in the stated input, \(\log U,T\). Rounded binary exponentiation of the separate complex scalar costs polynomial work: its base has modulus at most one, so bounded-precision multiplies need only \(O(\log(2s))\) extra guard bits for propagation, in addition to guards for the known jet size. No exact power with numerical exponent \(s\) is expanded.

Finally sum the resulting polynomial times \(x e^{-is\beta(xy-c)}\) on the owned chart polygon. The phase is quadratic after the affine lattice change. For a terminal accepting rational phases in turns, approximate \(-s\beta/(2\pi)\) by a rational, using \(|xy-c|\le 2U^2\) on the physical cell and the known polynomial and mark bounds to assign an absolute error budget. The necessary number of bits includes the written size of \(s\beta\). The marked quadratic-character algorithm then supplies the cell sum at that precision. Summing disjoint cells and charts with extra \(O(\log(2q)+\log(T+2)+\log U)\) guards, or using their actual count, and adding the recorded minimum sites proves the bound. [Polynomial marks on a quadratic character](semiprime-recovery-2026-12-01/quadratic-phases-at-the-integer-energy-scale.md#numerical-degree-polynomial-marks-on-a-quadratic-character)
