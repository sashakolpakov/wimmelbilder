# Exact high-carrier banks with a coprime residue and coarse physical rank

Alexander Kolpakov — Thanksgiving 2026

Let \(n\ge25\) be composite and coprime to 6, let \(p\) be its least prime factor, and put \(q=n/p\). Supply a positive integer \(C\), coprime to \(n\), such that \(m=nC\) has the same least prime \(p\). A supplied prime \(C>\sqrt n\) coprime to \(n\) suffices. Write \(Q=qC\) and \(s=(p-1)/2\). From one uniform physical rank \(U\in[0,1)\), take
\[
 x=Q+\lfloor(m-Q)U\rfloor,\qquad
 y=3Q+\lfloor(m-3Q)U\rfloor,\qquad
 A=[3x-y]_m.
\]
The report in this note retains the full residue \(r=[A]_C\), any written bank of interval labels of \([(1+n h_i)A]_m\), and coarse labels of the **same actual production rank** \(U\). The integers \(h_i\) may have arbitrary binary magnitude. Every row multiplier is a unit modulo \(n\). The algorithm is exact, takes no native factors as inputs, and prices its occasional factorization branch.

For explicitly listed partitions with a total of \(K\) circular boundaries, including the requested rank partition, the expected bit cost is polynomial in their written size. More precisely, let \(F(n)\) be a verified full-factorization bit bound. The factorization contribution is
\[
 O\!\left(F(n)\min\{1,K/\sqrt n\}\right).                    \tag{1}
\]
A regular \(b\)-bit rank label \(\lfloor2^bU\rfloor\) need not list its boundaries. If the other rows have \(K\) written boundaries, the bound becomes
\[
 \left[1+F(n)\min\left\{1,\frac{K+2^b}{\sqrt n}\right\}\right]
       \operatorname{poly}(\text{written bits}+b).                \tag{2}
\]
The numerical \(2^b\) in (2) is the probability cost of the repair gate, not a loop over the rank labels. The theorem also holds conditional on any prescribed \(r\in\{0,\ldots,C-1\}\).

## A uniform residue and a common angular coordinate

Put \(D=y-x\) and \(W=x+sD-m\). The exact physical law has
\[
 W=R_0-R_1,\quad R_0\sim\operatorname{Unif}\{0,\ldots,s-2\},\quad
 R_1\sim\operatorname{Unif}\{0,\ldots,s-1\},
\]
with independent uniforms. The variable \(T=[-D]_Q\) is uniform modulo \(Q\) and independent of \(W\), and
\[
 A=[pT+2W]_m.                                                    \tag{3}
\]
These are the exact integer coordinates of the prior common-rank law. [Two broad probabilities, shared-rank and conditional-grid sections](https://github.com/sashakolpakov/wimmelbilder/blob/1f4aae3c42b8ce78497a709e948263b3d288360b/research/2026-12-12-163637-386030Z-hourly-d29f5dcba31c/two-broad-probabilities-of-common-rank-divisor-gap-sites.md).

Since \(p\) is invertible modulo \(C\), \(r\) is uniform modulo \(C\) and independent of \(W\). Conditional on \(r,W\), set
\[
 v=[p^{-1}(r-2W)]_C,\qquad \rho=[pv+2W]_{pC}.
\]
For a fresh uniform \(V\in[0,1)\), define
\[
 \theta=\frac{\lfloor qV\rfloor+\rho/(pC)}q.                     \tag{4}
\]
This is exactly the conditional law of \(A/m\), and
\( |\theta-V|\le1/q\). No inversion modulo a native prime power is used: the sole inverse is modulo the coprime public pad \(C\).

For every carrier,
\[
 \frac{[(1+n h_i)A]_m}{m}
       =\left\{\theta+\frac{h_i r}{C}\right\}.                  \tag{5}
\]
Thus all rows share the same error \(\theta-V\). The large carrier multiplies the known exact residue, rather than the coupling error. Given \(r\), the reference bank \(\{V+h_i r/C\}\) is computable with polynomial bit work in the binary carriers and the written partitions.

## Recovering the physical rank on the repair branch

The original physical rank has extra information beyond \(\theta\), and it must be restored with its conditional law. Write
\[
 g=\lfloor2QU\rfloor,\qquad u=\{2QU\}.
\]
The variables \(g\) and \(u\) are independent uniforms on their integer and real domains. Put
\[
 J=\lfloor su\rfloor,\qquad I=\lfloor(s-1)u\rfloor.
\]
Then
\[
 W=sI-(s-1)J,\qquad D=2Q-g+I-J.
\]
For each possible \(W\), the two integers and the conditional interval of \(u\) are explicit:
\[
 J=[W]_s,\quad I=\frac{W+(s-1)J}{s},\quad
 u\in E_W=
 \left[\max\left\{\frac J s,\frac I{s-1}\right\},
       \min\left\{\frac{J+1}s,\frac{I+1}{s-1}\right\}\right).
                                                                    \tag{6}
\]
The interval is nonempty, and its length is precisely the triangular probability of \(W\). Given \(W\), \(u\) is uniform there. Also \(g\equiv T+I-J\pmod Q\), leaving a fair independent choice of its two lifts modulo \(2Q\).

Consequently an exact completion, with a fair independent bit \(\beta\), is
\[
 \delta=\frac{I-J+u-2W/p}{Q},\qquad
 U=\left\{\frac{\theta+\delta+\beta}{2}\right\}.                \tag{7}
\]
The integer carry from reducing \(\theta\) only relabels the fair bit. The identity
\[
 p(I-J+u)-2W=3\{su\}-\{(s-1)u\}
\]
gives \(|\delta|<3/m\). Equivalently, replacing the original \(U\) by \(U+1/2\) leaves \((A,[n(x-y)]_m)\) unchanged and supplies this literal independent half-lift.

Use the reference physical rank \(U_0=(V+\beta)/2\). In circular distance, the coupling satisfies
\[
 \|U-U_0\|_{\mathbb R/\mathbb Z}
       \le\frac1{2q}+\frac3{2m}.                               \tag{8}
\]
The seam at zero is a boundary of an ordinary rank partition and is included in the gate. Equation (8) does not identify the full real rank with a freely supplied public uniform: it only certifies the requested labels away from their boundaries.

## Exact gate and its invoice

Draw the uniform residue \(r\), or use its prescribed value, then draw \(V,\beta\). For each row, test whether its reference angle is farther than \(1/\lfloor\sqrt n\rfloor\) from every written boundary. For the physical rank use the collar radius
\(1/(2\lfloor\sqrt n\rfloor)+3/(2m)\). If all these tests clear, return the reference labels. They agree with every possible completion of the hidden \(W,u\).

Otherwise factor \(n\) using the chosen verified algorithm and identify \(p\). Draw \(R_0,R_1\) to obtain \(W\), and then draw \(u\) uniformly in (6). Use the **same retained** \(V,\beta\) in (4), (5) and (7). The opening decision depended only on public data and these retained uniforms; pretending that \(W,u\) were drawn before it proves exactness. Sampling \(W\) takes two uniform-integer draws, not an enumeration of its possible values. Once the factors are known, completion costs polynomial bit work in the written data.

The union of the public collars has probability \(O(K/\sqrt n)\); using the unavailable true \(q\) in the gate is unnecessary. This proves (1) and (2). A supplied public lower bound \(q_0\le q\) can replace \(\lfloor\sqrt n\rfloor\) in the radii and gives \(O(K/q_0+K/m)\) instead. Trivial probability truncation at one is understood.

For a regular rank partition, test the fractional distance of \(2^b U_0\) to an integer. This takes polynomial bit work in \(b\), without scanning \(2^b\) boundaries. Its collar probability is \(O(2^b/\sqrt n)\). A finite initial prefix of the ticket, with ambiguous prefixes sent to repair, adds at most the number of boundaries times the prefix width. Taking \(O(\log n+b+\log(K+1))\) initial bits makes this no larger than the displayed gate bound. During repair, refine tickets until all rational comparisons and requested rank bits are decided. The endpoints have polynomial bit length; the usual union bound near finitely many endpoints gives polynomial expected refinement, including a regular partition represented by its bit count.

The construction uses any rigorously paid factorization bound. For example Harvey and Hittmeir prove deterministic full factorization in \(n^{1/5}\operatorname{polylog}n\) bit operations, including arbitrary composites. With this choice, \(b=\lfloor(3/10)\log_2n\rfloor\) regular bits of the actual rank, together with a polynomial-size bank and full \(r\), have polynomial expected bit cost. [Harvey–Hittmeir, Theorem 1.1 and its all-input reduction](https://arxiv.org/pdf/2105.11105#page=1). More generally a budget \(Q_0\) permits \(2^b\le Q_0\sqrt n/F(n)\), up to polynomial bit factors, as well as the corresponding written-bank allowance. This uses rare full factorization; it does not claim that a particular repair is cheap.

Using the rigorous expected bound \(F(n)=\exp((1+o(1))\sqrt{\log n\log\log n})\) instead permits \(b=\lfloor\tfrac12\log_2n-c\sqrt{\log n\log\log n}\rfloor\), clipped below at zero, for any sufficiently large fixed \(c\), with polynomial expected work and a polynomial-size bank. [Lenstra–Pomerance, rigorous expected factoring bound](https://doi.org/10.1090/S0894-0347-1992-1137100-0). The factorization randomness is fresh after the gate, so its expected invoice multiplies the gate probability.

## What the report retains

The construction works at unbalanced and repeated native inputs. It preserves the full public-pad residue and the dependence between every listed carrier and every listed coarse physical-rank mark. It does not retain the full coordinate \(v=[T]_C\).

The latter distinction has arithmetic content. If \(C\ge n\), an unconditioned report of both full \(r,v\) gives \(r-pv\equiv2W\pmod C\), with \(|2W|<p\). Put \(S=\lfloor\sqrt n\rfloor\). List \(2\le d\le S\) with circular distance \(\|dv-r\|_C\le S\), using Euclidean floor sums and interval bisection, then verify candidates by division. The least prime is present. For \(d\ne p\), uniform \(v\) makes \((d-p)v\) uniform on the multiples of \(\gcd(d-p,C)\le S\); admission therefore has probability at most \(5S/C\). The expected list size is at most \(1+5n/C\). Thus that fuller unconditioned report already factors in polynomial expected postprocessing. This statement does not assume that \(v\) remains uniform after prescribing \(r\).

No fine scalar normalizer or all-input quarter-time factor supplier is obtained here. The positive operation is an exact joint sampler with a stated repair invoice, including numerical rank precision and binary high carriers.

## Finite forward controls

The companion protocol compares literal physical floor laws with (3)–(7) using exact rational arithmetic on five rough native/pad pairs, including repeated powers. It retains full \(r\), all five carriers \(0,1,-1,2^{80}+3,-2^{129}-7\), and either three or sixteen bins of the actual physical rank. Every joint mass agrees. The scripts also verify the fair lift, the conditional interval, and the correction bound, with the circular seam included in the public collar calculation. They are forward-law controls with known grading factors, not a benchmark of the cited fast factorization algorithm.
