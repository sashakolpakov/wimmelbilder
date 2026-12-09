# Fine interior symmetric jets from an acquired convex minimum

A fine relative supplier at every rational parameter \(t<1\) has a cost controlled by an explicitly acquired deficit. The deficit is measured on the actual constrained word set. It is not assumed small on every input or on a covering family of parameters.

Let \(N\ge4\), \(L=\operatorname{bitlen}(N)\), let the binary integer \(E\ge N\), and let the rational number \(\delta=A_0/B_0>0\) be written in lowest terms. First consider the ordered domain
\[
 \Omega=\{(x,y)\in\mathbb Z^2:a\le x\le A,\ c\le y\le C,
                   \ 2\le x<y<N,\ xy\ge N\},
\]
where rational rectangle endpoints are tightened to integers. Put \(d=y-x>0\), \(s=x+y\), and
\[
 F_\delta(x,y)=\frac{s^2}{d}+(\delta-1)d
             =\frac{4xy}{d}+\delta d,\qquad
 W_\delta(x,y)=F_\delta(x,y)^{-2E}.                         \tag{1}
\]
The desired sum is \(Z_\delta=\sum_\Omega W_\delta\). Empty domains return zero. On a nonempty domain define
\[
 C_*=\min_\Omega F_\delta,\quad M_c=(16\delta N)^{-E},\quad
 D_*=\log\frac{M_c}{\max_\Omega W_\delta}
     =2E\log C_*-E\log(16\delta N).                         \tag{2}
\]
The algorithm acquires \(C_*\) exactly and \(D_*\) to bounded absolute error in polynomial bit work. For each integer \(b\ge1\), it computes \(Z_\delta\) to relative error \(2^{-b}\) in bit work polynomial in
\[
 D_*+b+L+\log(E+1)+\operatorname{height}(\delta)
                       +\text{the rectangle encoding}.    \tag{3}
\]
The dependence on \(D_*\) is numerical. A supplied cap on it can be tested before row enumeration. Positive outputs use binary scientific notation, not expanded powers.

## Exact reference acquisition

After clipping the rectangle to \([2,N-1]^2\), return zero if either coordinate interval is empty. Otherwise set \(x_0=\max(a,\lceil N/C\rceil)\). Nonemptiness is exactly \(x_0\le\min(A,C-1)\); then \((x_0,C)\) is a known admitted word.

The function \(s^2/d\) is convex on \(d>0\). Adding the linear term \((\delta-1)d\) preserves convexity, including when \(0<\delta<1\). Its epigraph, intersected with the rectangle and the positive convex cap \(xy\ge N\), is convex semialgebraic. At integer words,
\[
 F_\delta=\frac{B_0s^2+(A_0-B_0)d^2}{B_0d}.
\]
Since \(1\le d<N\), distinct values differ by at least \(1/(B_0^2N^2)\). Let \(H=B_0^2N^2+1\). Introduce one integer variable \(z\), and minimize \(z\) subject to the original domain and
\[
 H\{B_0s^2+(A_0-B_0)d^2\}\le B_0dz,\qquad
 0\le z\le\lceil H F_\delta(x_0,C)\rceil.                   \tag{4}
\]
This is exactly the epigraph \(z\ge H F_\delta\) with a finite upper bound. It has three integer variables, degree-two defining inequalities, and polynomial coefficient bit lengths. Khachiyan--Porkolab's [Theorem 1.2, p. 208](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Khachiyan/00230207.pdf#page=2) therefore finds an optimal integer point in polynomial bit work. Every minimizing lifted word minimizes \(F_\delta\) exactly: a larger value would differ by more than \(1/H\), forcing a larger integer \(z\). No enumeration of denominators or lattice sites is used.

AM--GM gives \(F_\delta\ge4\sqrt{\delta xy}\ge4\sqrt{\delta N}\), so \(D_*\ge0\). Compute (2) by certified logarithms to absolute error \(1/4\), with guard bits for the binary multiplier \(E\). Choose a nonnegative integer upper bound
\[
                         D_*\le\overline D\le D_*+2.         \tag{5}
\]
No exact rounding of a transcendental is required. Given a cap \(B\ge0\), a certified lower bound greater than \(B\) returns \(D_*>B\); otherwise \(\overline D\le B+3\) is available. Thus the capped version either certifies excess deficit or performs work polynomial in \(B+b\) and the written bit parameters. It never rejects when \(D_*\le B\).

## A uniformly short inventory of smaller-operand rows

For a word put \(p=xy\), \(z=\delta d^2/(4p)>0\), and \(q=\log(M_c/W_\delta)\). Direct algebra gives
\[
 \frac{W_\delta}{M_c}
   =\left(\frac Np\right)^E
      \left(\frac{4z}{(1+z)^2}\right)^E,\qquad
 \frac qE=\log(p/N)-\log\frac{4z}{(1+z)^2}\ge0.              \tag{6}
\]
The continuous equality point is public:
\[
 x_*=\frac{\sqrt N}{\sqrt{1+1/\delta}+1/\sqrt\delta},\qquad
 y_*=\sqrt N\{\sqrt{1+1/\delta}+1/\sqrt\delta\}.              \tag{7}
\]
It has \(p=N,z=1\). It need not be integral or belong to the rectangle.

Set \(A_*=\overline D+b+2L+20\). If \(A_*\ge E/4\), retain every possible smaller-operand row. This costs at most \(N\le E\le4A_*\) rows. Otherwise put \(a_*=A_*/E<1/4\). A word with \(q\le A_*\) satisfies
\[
 1\le p/N\le e^{a_*},\qquad
 \left|\frac{z-1}{z+1}\right|\le\sqrt{a_*},\qquad
 \frac13\le z\le3,\quad |\log z|\le\tfrac83\sqrt{a_*}.       \tag{8}
\]
The second inequality follows from \(4z/(1+z)^2=1-[(z-1)/(z+1)]^2\) and \(-\log(1-v)\ge v\). For the last inequality use \(\operatorname{arctanh}u\le4u/3\) on \(0\le u\le1/2\).

Write the smaller coordinate as \(x=\sqrt p\,f_\delta(z)\), where
\[
 f_\delta(z)=\frac1{\sqrt{1+z/\delta}+\sqrt{z/\delta}}
           =\exp[-\operatorname{arsinh}\sqrt{z/\delta}].
\]
Uniformly for every \(\delta,z>0\), \(0<f_\delta\le1\) and
\[
 \left|\frac{\partial f_\delta}{\partial\log z}\right|
 =\frac{f_\delta(z)}2\sqrt{\frac{z/\delta}{1+z/\delta}}
 \le\tfrac12.
\]
Together with \(\sqrt p-\sqrt N\le\sqrt N a_*\), equations (8) imply
\[
 |x-x_*|\le\sqrt N\{a_*+\tfrac43\sqrt{a_*}\}
             <2\sqrt{NA_*/E}\le2\sqrt{A_*}.                \tag{9}
\]
This bound has no loss as \(\delta\) tends to zero. Approximate (7) to absolute error at most one using certified fixed-degree algebraic arithmetic. Retain every integer row in a radius \(4\sqrt{A_*}+3\) about that approximation, intersected with the original \(x\) range. There are \(O(\sqrt{A_*}+1)\) attempted rows. For each retain its ENTIRE legal cofactor interval
\[
                   \max(c,x+1,\lceil N/x\rceil)\le y\le C.  \tag{10}
\]
Empty intervals are detected. There is no restriction to a small \(y\)-box and no counting of a curved set.

Every omitted admitted site has \(q>A_*\). Since fewer than \(N^2\) sites exist and \(Z_\delta\ge M_c e^{-D_*}\), their mass is at most
\[
 N^2M_c e^{-A_*}
 <2^{-b-15}M_c e^{-D_*}\le2^{-b-15}Z_\delta.                \tag{11}
\]
In the large-\(A_*\) branch no row is omitted.

## A paid fine sum on each retained row

At fixed \(x\), the weight on (10) is exactly
\[
 (y-x)^{2E}\{4xy+\delta(y-x)^2\}^{-2E}.                    \tag{12}
\]
Its two rational polynomial readings have degrees one and two, coefficient heights polynomial in the input, and are strictly positive on the admitted interval. Its signed integer exponents are binary-written. The [fine one-dimensional signed-power theorem](../fine-relative-sums-of-signed-binary-powers-on-an-integer-interval.md) therefore evaluates the entire row to relative error \(2^{-b-10}\) in deterministic bit work polynomial in \(b,L,\log(E+1)\) and \(\operatorname{height}(\delta)\). That source partitions integer intervals by polynomial signs, approximates the log weight, and exactly sums a clipped Taylor exponential; it does not enumerate the numerical interval length or the exponent.

All row masses are positive. Their relative errors add against the retained mass, and positive scientific summation needs only an additional logarithmic guard for the number of rows. Exponent gaps can be discarded with their positive error charged. Combining this with (11) gives the relative \(2^{-b}\) guarantee. No absolute approximation at a scale \(e^{-D_*}\) is requested from a row oracle. The deficit is paid through the explicit row inventory, not through an unmentioned high-accuracy normalizer.

For the symmetric resolvent \(G(t)=\sum_\Omega(4N)^E[(x+y)^2-t(y-x)^2]^{-E}\),
\[
                  G^{(E)}(1-\delta)=(4N)^E(E)_E Z_\delta.  \tag{13}
\]
The common scalar is priced by the compact logarithmic Gamma procedure in the [beta-source note](beta-mixture-of-convex-affine-queries.md). The diagonal contributes zero. An unoriented axis rectangle, or the full proper cap, is split into the two strict orientations and handled by swapping coordinate roles. Use the smaller of their nonempty minimizing values, hence the better global reference, to set \(\overline D\) and the common row cutoff. Formula (9) then applies to the smaller coordinate in both orientations, and (11) applies to their union. This avoids paying a large separate deficit for a negligible orientation. The two parts are disjoint.

## A tie-safe factor-or-center-gap query

The exact minimizing value has a separate arithmetic readout. Solve the rational quadratic
\[
                         \delta d^2-C_*d+4N=0.             \tag{14}
\]
For each positive integer root, test whether \(d^2+4N\) has an integer square root \(s\) of matching parity. Form \((x,y)=((s-d)/2,(s+d)/2)\), and verify properness, the supplied rectangle and orientation, and \(xy=N\). Integer-root and square tests take polynomial bit work. This finds every admitted true pair on the minimizing face, even if the optimizer returned a tied false word. In the unoriented version test both orders. Perfect-square inputs can separately be checked by an integer square root; the diagonal is absent from these positive-order jets.

If (14) yields no admitted factor pair, every minimizing word has \(xy\ge N+1\). Therefore
\[
 C_*^2\ge16\delta(N+1),\qquad
                       D_*\ge E\log(1+1/N).               \tag{15}
\]
Furthermore, every admitted off-diagonal true pair has \(F_\delta>C_*\). Its center \(\delta_f=4N/d^2\) lies outside the CLOSED algebraic interval
\[
 \left[\frac{(C_*-\sqrt{C_*^2-16\delta N})^2}{16N},
       \frac{(C_*+\sqrt{C_*^2-16\delta N})^2}{16N}\right].  \tag{16}
\]
Indeed, on a true pair,
\[
 \frac{F_\delta}{4\sqrt{\delta N}}
       =\cosh\!\left(\tfrac12\log(\delta/\delta_f)\right).
\]
The interval is centered at \(\log\delta\) in logarithmic coordinates. Its half-width is at least \(2\operatorname{arcosh}\sqrt{1+1/N}=2\operatorname{arsinh}(1/\sqrt N)\). Its endpoints are degree-two algebraic numbers of polynomial encoding length. The exclusion concerns all admitted pairs on the given domain; on the full proper cap it concerns every off-diagonal true pair. It is an acquired factor-or-exclusion operation, not a small-cover theorem.

At the center of an admitted true pair, one has \(D_*=0\), and the minimizing-value test finds a factor. More generally the low-deficit family gives a fine interior sum with the reference discovery, failed rows, full cofactor sums, and guard tests charged. Selecting or covering useful parameters for every input remains unproved. The exact center itself already specifies \(d^2=4N/\delta_f\), so its existence is not an arithmetic discovery theorem. Neither an all-input quarter-cost integral nor a factorization bound is inferred.
