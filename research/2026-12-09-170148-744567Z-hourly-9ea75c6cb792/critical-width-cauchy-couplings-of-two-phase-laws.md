# Exact sampling of Cauchy couplings at the grid-spacing scale

Let \(\mu\) be a finite probability law from which an exact sample is already available with expected cost polynomial in a charged bit bound \(L\). Its output \(x\) has at most \(L\) bits. Suppose an oracle computes a complex number \(A_x\), promised to satisfy \(|A_x|=1\), to absolute error \(2^{-p}\) in \(\operatorname{poly}(L+p)\) bit work. No algebraic description of \(A_x\) is required in the first theorem. Let \(n\ge1\) and \(\delta>0\) be binary integer and rational inputs. The desired retained-pair law is proportional to
\[
 \mu(x)K_\delta(A_x,e_n(y)),\qquad 0\le y<n,\qquad
 K_\delta(u,v)=\frac{\delta^2}{\delta^2+|u-v|^2}.                 \tag{1}
\]
The input bound includes \(\log n\), the rational encoding of \(\delta\), and all oracle parameters.

If \(n\delta\ge c>0\), an exact sample of (1), retaining both \(x\) and \(y\), costs
\[
                 O(1+c^{-2})\operatorname{poly}(L)             \tag{2}
\]
in expectation. For a fixed positive \(c\), this is polynomial bit work, with logarithmic rather than numerical dependence on the width. Below this scale the conditional draw of \(y\) remains paid at every positive width. The remaining marginal is displayed exactly below; no fine scalar contraction of that marginal is inferred from the sampler.

## The row mass and rejection

Define
\[
 r=\frac{2}{2+\delta^2+\delta\sqrt{\delta^2+4}},\qquad
 \epsilon=1-r,\qquad a_r=\frac{1-r}{1+r},\qquad q=r^n.
\]
Thus \(0<r<1\), \(\delta^2=(1-r)^2/r\), and for unit \(u,v\),
\[
 K_\delta(u,v)=a_r P_r(u/v),\qquad
 P_r(z)=\frac{1-r^2}{|1-rz|^2}.
\]
The absolutely convergent Poisson series and finite orthogonality give the exact identity
\[
 Z(u):=\sum_{y=0}^{n-1}K_\delta(u,e_n(y))
       =n a_r P_q(u^n).                                       \tag{3}
\]
In particular,
\[
 n a_r\frac{1-q}{1+q}\le Z(u)\le
 Z_{\max}:=n a_r\frac{1+q}{1-q}.                              \tag{4}
\]
Draw \(x\sim\mu\), accept it with probability \(Z(A_x)/Z_{\max}\), and then draw \(y\) from its normalized row. The accepted marginal is exactly proportional to \(\mu(x)Z(A_x)\). Acceptance is at least \(((1-q)/(1+q))^2\).

For \(0<\delta\le1\), \(\epsilon\ge\delta/2\), so \(q\le e^{-n\delta/2}\); the expected number of proposals is \(O(1+c^{-2})\). For \(\delta\ge1\), the original kernel lies between \(1/5\) and 1, and direct rejection from \(\mu\) times uniform \(y\) costs at most five proposals. All powers in (3) are evaluated by rounded binary powering. Computing \(A_x^n\) to \(p\) bits needs only \(O(\log n)\) extra input accuracy. Since \(1-q\ge1-r\), the displayed denominators have charged logarithmic guards. No exponentially large exact numerator of \(r^n\) is constructed.

## A conditional draw at every width

Here is an elementary exact row sampler which does not require a trace algorithm. If \(r<1/2\), the row kernel lies between \(1/9\) and 1; uniform \(y\) with rejection suffices. Assume \(r\ge1/2\), and put \(h=n\epsilon\). Acquire a positive dyadic \(h_0\) with \(h\le h_0\le2h\), and a rational circular center \(c_0\) whose distance from \(c=n\arg(u)/(2\pi)\bmod n\) is at most \(h_0/64\). A certified argument calculation uses only \(O(\log n+\log^+(1/\epsilon))\) bits; choose a nonsingular argument chart from finitely many fixed charts. No exact test against an irrational endpoint is used.

Write \(d_0(y)\) for circular distance from \(y\) to \(c_0\). Partition the canonical integers into
\[
 B_0=\{d_0\le h_0\},\qquad
 B_j=\{2^{j-1}h_0<d_0\le2^j h_0\}\quad(j\ge1),              \tag{5}
\]
stopping once \(2^j h_0\ge n/2\). Empty bins are omitted. There are \(O(1+\log^+(n/h_0))\) bins. Each is a union of a constant number of rational-endpoint integer intervals, so its exact count and a uniform integer draw are polynomial-bit operations.

Use envelope values \(U_0=1\), \(U_j=4^{1-j}\) for \(j\ge1\). If \(d(y)\) is distance from the true center, the chord bounds on \([0,n/2]\) give
\[
 \frac{h^2}{h^2+4\pi^2d(y)^2}
 \le K_\delta(u,e_n(y))
 \le\frac{h^2}{h^2+8d(y)^2}.                                 \tag{6}
\]
The center error, \(h\le h_0\le2h\), and (5) imply, on every nonempty bin,
\[
        \frac1{1024}\le\frac{K_\delta(u,e_n(y))}{U_j}\le1.    \tag{7}
\]
Choose a bin with rational probability proportional to \(|B_j|U_j\), choose a uniform site in it, and accept with the exact probability in (7). This has absolute constant expected retries at every \(\delta>0\). The rational bin probabilities have polynomial encoding length, even when their normalizer is very small.

All acceptance decisions use a uniform binary tape and certified approximations. The kernel denominator is at least \(\delta^2\). Its sensitivity to the supplied unit argument, and division by the smallest \(U_j\), cost only \(O(\log n+\log^+(1/\delta))\) extra bits. The probability that a uniform comparison remains undecided at accuracy \(2^{-p}\) is \(O(2^{-p})\); geometric refinement therefore gives polynomial expected work. Events of exact equality have probability zero. Equations (3)–(7) prove (2), including the actual conditional draw.

For arbitrarily small \(\delta\), (3) gives an exact separation of tasks: a sampler for the marginal
\[
                  \mu(x)P_{r^n}(A_x^n)                       \tag{8}
\]
followed by the paid conditional above yields (1); conversely, forgetting \(y\) in (1) yields (8). When \(n\delta\ll1\), the preceding uniform-parent rejection has its stated numerical cost and does not acquire (8) at polynomial bit cost. A two-by-two matrix for a Möbius iteration does not compute this trace for free: \(A(z)^n\) is a pointwise power, not the iterate \(A^{\circ n}(z)\).

## A second rational circle map

The retained-pair operation extends to a written finite Blaschke product
\[
 B(w)=\eta\prod_{j=1}^{D}\frac{w-b_j}{1-\overline b_jw},
 \qquad |\eta|=1,\quad |b_j|<1,                               \tag{9}
\]
with Gaussian-rational parameters and charged numerical degree \(D\). Replace the second phase in (1) by \(B(e_n(y))\). Put \(\beta=B(0)\) and acquire a rational upper bound
\[
 T_B\ge\sum_j\frac{1+|b_j|}{1-|b_j|},                         \tag{10}
\]
within a fixed factor of the right side when \(D>0\). All its bit lengths, and the logarithmic guards \(\log(1/(1-|b_j|))\), are polynomial in the written parameters. The constant-map case \(D=0\) is a direct one-variable tilt and is not covered by the derivative-dependent conclusion below.

For unit \(u\), let
\[
 F_n(u)=\frac1n\sum_{y=0}^{n-1}K_\delta(u,B(e_n(y))),\qquad
 I(u)=a_r\frac{1-r^2|\beta|^2}{|u-r\beta|^2}.                 \tag{11}
\]
The function \(I\) is the exact continuous-circle average of the same kernel. Indeed the Poisson series is absolutely convergent, and the mean of \(B(e^{it})^k\) is \(B(0)^k\), by the elementary mean-value identity for a holomorphic function on the closed disk.

The angular derivative of \(B(e^{it})\) has modulus at most \(T_B\). In a grid Voronoi cell its angular displacement from its center is at most \(\pi T_B/n\). The triangle inequality and \(|u-rB(w)|\ge\epsilon\) therefore compare the kernel at any point of that cell and its center by a factor at most \((1+\pi T_B/(n\epsilon))^2\) in either direction. Hence any certified rational
\[
 C_B\ge(1+\pi T_B/(n\epsilon))^2
 \quad\hbox{satisfies}\quad C_B^{-1}I(u)\le F_n(u)\le C_BI(u).
                                                                    \tag{12}
\]
For \(\delta\le1\), one may use \(C_B=(1+8T_B/(n\delta))^2\), since \(\epsilon\ge\delta/2\). For \(\delta\ge1\), direct rejection from the uncoupled parents again costs at most five proposals.

Suppose the tilted parent law proportional to \(\mu(x)I(A_x)\) has an exact paid sampler. Propose from that law, accept with probability \(F_n(A_x)/(C_BI(A_x))\), and draw the conditional \(y\) row. Equations (11)–(12) give at most \(C_B^2\) expected proposals. Thus \(n\delta\ge cT_B\) gives polynomial expected work in \(L\) and \(1/c\), retaining both coordinates. This applies to two unrelated disk automorphisms, including ones with large written distortion when the grid and width satisfy this condition.

The tilted-parent premise is substantive. It is acquired when \(\mu\) is an eligible nonnegative rational-product law on a fixed-dimensional affine grid and \(A\) is a charged rational function of one of its phases, with \(|A|=1\) on the admitted sites. Then \(I(A)\) is one more strictly positive univariate rational factor, and [the affine product sampler](exact-sampling-of-rational-products-on-affine-cyclic-grids.md) supplies the actual tilted parent. If \(\beta=0\), however, \(I\equiv a_r\), and the original arbitrary paid parent and pointwise unit-valued oracle suffice. An arbitrary parent sampler does not otherwise imply a sampler for its tilt.

For every fixed \(u\), the row sum and all row prefixes in (11) are paid by the same univariate rational source, with degree polynomial in \(D\). This also supplies the exact conditional \(y\) draw at every positive width, independent of (12). To justify its use with computable rather than Gaussian-rational coefficients, approximate \(u\) by a Gaussian rational \(u_p\), with \(|u_p|\le2\), and apply the source to
\(\delta^2/[\delta^2+|u_p-B(w)|^2]\).
After clearing the known denominator of \(B\), this is an ordinary rational function on the unit circle. Its cleared denominator is at least \(\delta^2\prod_j(1-|b_j|)^2\); its value is at least \(\delta^2/(\delta^2+9)\). The kernel has sensitivity \(O(1/\delta)\) to \(u\), so \(p+O(\log n+\log^+(1/\delta))\) coefficient bits suffice for \(p\)-bit absolute row or prefix accuracy. Certified refinements converge to the true computable row. Positive mass guards and lazy CDF comparisons therefore give its exact normalized draw. No algebraic minimal polynomial for \(u\) is needed.

The quadratic parameter \(r\) in \(I(A)\) is treated by the same guarded rational-approximation procedure. Its denominator has gap \(1-r|\beta|\ge\epsilon\), and \(I\) has a polynomial-bit positive lower bound. The charged rational-grid parent has its own support test, witness bound and mass upper bound. These pay the coefficient and normalization precision; Gaussian-rational-only source theorems are not applied directly to unspecified computable coefficients.

## An explicit Möbius row

For \(B(w)=\eta(w-b)/(1-\bar b w)\), put
\[
 g_0=\frac{u-r\eta b}{u+r\eta b},\qquad
 v=\frac{u\bar b+r\eta}{u+r\eta b},\qquad
 C=\frac{2ur\eta(1-|b|^2)}{(u+r\eta b)^2}.
\]
Then direct division and finite geometric orthogonality give
\[
 \frac{u+rB(w)}{u-rB(w)}=g_0+\frac{Cw}{1-vw},\qquad
 F_n(u)=a_r\Re\left(g_0+\frac{Cv^{n-1}}{1-v^n}\right).        \tag{13}
\]
For \(n=1\), the power of exponent zero is 1, including at \(v=0\). Moreover,
\[
 |v|\le\frac{r+|b|}{1+r|b|}<1,\qquad
 \Re g_0=\frac{1-r^2|b|^2}{|u+r\eta b|^2},\qquad
 \frac{|C|}{2\Re g_0}=\frac{r(1-|b|^2)}{1-r^2|b|^2}\le1.    \tag{14}
\]
Thus (13) computes the actual acceptance row by binary powering, with logarithmic guards from \(1-r\) and \(1-|b|\), rather than an \(n\)-term list. It does not automatically sum those rows over the first coordinate.

The first theorem also applies on a complete affine torus fibre: for allowed labels \(y=sx+t+gj\pmod n\), \(g\mid n\), \(0\le j<n/g\), replace \(A_x\) by \(A_xe_n(-sx-t)\) and the grid size by \(n/g\), then return the actual canonical \(y\). Generic hard clips or arbitrary coupled affine restrictions are not asserted.

The exact Möbius row and finite-Blaschke continuous mean were independently derived in the norm-one source audit; the dyadic conditional, retained-parent rejection and cell comparison were checked in the paired source discussion. [Matched rational residuals](matched-rational-residuals-on-affine-phase-grids.md) provide a different trace source at every width through special factorization identities. Here both coordinates are retained by an actually paid normalized draw. No all-input factor visibility, free rare-event conditioning, or \(L_N[1/4,O(1)]\) factorization is inferred.
