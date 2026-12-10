# Mixed interval cycles with a partial totient residue

Let \(n\ge3\) be odd, \(B=\varphi(n)\), \(L=\lceil\log_2(2n)\rceil\). Starting with \(n\) independent positive geometric waits \(G_i\) of rate \(1/B\), reveal successive minimum layers with their raw values and all their original indices. Stop from the reported history and independent caller randomness. Write \(h\) for the number of reported sites and \(g\) for the last reported value (zero initially). The remaining waits in order are independent \(g+G'_i\) with \(G'_i\) fresh positive geometric waits of rate \(1/B\). [Minimum layers and surviving waits](minimum-layers-and-the-surviving-centered-waiting-path.md)

Fix a binary modulus \(m\ge1\), a supplied divisor \(d\mid m\), and \(b=[B]_d\), with \(d=1\) requiring no totient information. Write \(M=m/d\). The caller asks for the centered sum \(\sum_{a<i\le c}(G_i-B)\) either as an integer or modulo \(m\). The choice of type and endpoints may depend on all previous answers. At the ranks \(u,v\) of its prefix cuts (the numbers of survivors through those cuts), draw an edge \(u\to v\) with label \(w_e\) equal to the number of reported sites in the interval. Count each label with its traversal sign when taking a cycle sum, including for loops and parallel edges.

**The online sampler is exact if every cycle using only integer requests has label sum zero and every cycle of the entire graph has label sum divisible by \(M\).** Through any declared cap \(Q\) on the number of requests it costs \((1+\mathbb E h)\operatorname{poly}(Q+1,L,\log(2m))\) expected bit work for the full joint experiment. For \(d=1\), this prices congruence-compatible modular requests interleaved with compatible integer requests on the original input. The case \(d=m\) allows arbitrary modular requests and is also supplied by the full-residue construction. [Exact adaptive interval source](compatible-interval-observations-after-revealing-the-minimum-layers.md) · [Full-residue source for modular outputs](mixed-exact-and-modular-intervals-after-minimum-layers.md)

## Small cycle sums or bounded potentials

A simple cycle through at most \(Q\) edges has absolute label sum at most \(Qh\). If \(M>Qh\), divisibility forces the sum to vanish as an integer on every simple cycle. Treat every request internally as an integer request using the exact interval sampler and reduce the designated outputs modulo \(m\). Its virtual caller feeds only the requested reductions back to the actual caller. This branch includes \(h=0\). Also if \(h\ge\lfloor\sqrt n\rfloor\), trial factorization costs \(O((1+h)\operatorname{poly}(L))\) on this outcome; the common survivor path and known \(B\) give all requested answers. Below assume \(M\le Qh\) and \(h<\lfloor\sqrt n\rfloor\).

Construct potentials on the ranks touched so far and on zero. First integrate all labels modulo \(M\) by traversing a spanning forest, choosing residue zero at each root and rooting at zero when present. The second cycle condition is exactly what makes these residues \(r_i\) consistent. Next choose a root \(j\) in each component of integer edges, again choosing zero when present. Put \(q_j=[r_j]_M\) at that root and set \(q_i\) by summing the ordinary signed integer labels along the component's tree from \(j\). The first cycle condition makes every integer equation exact. Isolated vertices are included. This gives
\[
 q_0=0,\quad |q_i|\le M+Qh,\quad
 q_v-q_u=w_e\text{ on integer edges},\qquad q_v-q_u\equiv w_e\pmod M
 \text{ on all edges}.
\]
Untouched ranks have potential zero. Recompute these bounded potentials when a new edge arrives, counting newly touched ranks as isolated in the preceding graph.

Let \(X_i=\sum_{j\le i}(G'_j-B)\) on the surviving ranks, with \(X_0=0\) and one extra independent gap at a private final rank. Keep a numerical field \(Y_i=X_i-q_i B\) on a sparse table over one lazily accessed initial centered path. The field is sampled in these coordinates without evaluating \(q_i B\) from \(n\). To the known raw sum of reports in the interval and \(g(v-u)\), add \(Y_v-Y_u\) for an integer request. For a modular request add, modulo \(m\),
\[
                         Y_v-Y_u+(q_v-q_u-w_e)b .                       \tag{1}
\]
Indeed the coefficient of \(b\) is divisible by \(M\), while \(B-b\) is divisible by \(d\).

## Changing coordinates when the caller adds an edge

Let \(q,q'\) denote the old and proposed bounded potentials. On each component of the old graph using all its edges, \(q'_i-q_i\) has a single residue modulo \(M\). On each component using only the old integer edges, it has one exact integer value. Transform the old potentials in two steps.

1. Translate each old all-edge component by the least nonnegative representative of its common change modulo \(M\). It is zero on the component containing rank zero. For each nonzero translation, resample the component's common coordinate offset while fixing the exterior field and the within-component differences. All old edges incident to this component lie inside it, so every earlier answer is preserved.
2. In each old integer-edge component \(C\) add the remaining common change \(\Delta\), now a multiple of \(M\). Skip unchanged components. The one containing rank zero has no remaining change. Again fix the exterior field and all internal differences. This time also preserve the physical prefix field modulo \(m\) during this move. If \(i_0\in C\) and \(z\) is the new coordinate at \(i_0\), impose
\[
                       z\equiv Y_{i_0}-\Delta b\pmod m.                  \tag{2}
\]
Because \(\Delta(B-b)\equiv0\pmod m\), this is the known residue of the old physical state expressed in the new coordinate. It retains the unknown physical residues at every rank without reporting them. All integer edges crossing the component boundary are absent; old modular edge answers across it stay fixed.

Each move is made on its current field before proceeding to the next. Initially all potentials vanish and the field comes from the ordinary centered path. The private final rank and rank zero are always outside the moving component. At intermediate steps the potentials have magnitude at most \(2M+Qh\). There are \(O(Q+1)\) moves per request.

To specify the conditional transition, put \(e_i=Y_i-Y_{i_0}\) on the moving component and write the new coordinates there as \(e_i+z\). At the post-move potentials \(\tilde q\) the inequalities
\[
            Y^{\rm new}_j-Y^{\rm new}_{j-1}+(1+\tilde q_j-\tilde q_{j-1})B\ge1
\]
give an integer interval \([\ell(B),u(B)]\) for \(z\). Its endpoints are a maximum of integer affine lower bounds and a minimum of integer affine upper bounds; all slopes have magnitude at most \(D=1+2(2M+Qh)\). Both boundary types exist. With the private total fixed, all feasible positive compositions of the raw geometric total have equal probability. Conditioning additionally on the retained exterior field and internal differences therefore gives the uniform law on this interval for step 1, and, in step 2, uniform on its members in the class (2). The old physical state written in the new coordinates is always a feasible member. The retained data have the same interpretation in these two coordinate systems: exterior coordinates are unchanged, within-component differences are unchanged, and for step 2 the residue of the old common offset is translated by the known amount in (2). This establishes the correct physical posterior after every move. The new answer then uses (1) or its exact counterpart. Keeping previous replacements even if their potentials return to zero implements the field with the original lazy path and a sparse table. [Conditional uniform component transitions](compatible-interval-observations-after-revealing-the-minimum-layers.md#keeping-the-previous-interval-answers-fixed)

## Sampling an offset with only partial residue information

The unrestricted step 1 uses the preceding interval search. For step 2 write \(N=u(B)-\ell(B)+1\), let \(N_m\) be its number of admissible lattice sites, and let \(r\in[0,m)\) represent (2). We have \(N_m\ge1\) and \(mN_m\ge N/2\) by nonemptiness and counting full periods. Put \(z=r+mk\) and \(B=b+dt\). A lower bound \(z\ge A+jB\) becomes
\[
              k\ge\left\lceil\frac{A+jb-r}{m}+\frac jM t\right\rceil .
\]
An upper bound uses a floor. Over integer values of \(t\) each rounded bound, and hence each new extremal endpoint, is \(D_*=\lceil D/M\rceil\)-Lipschitz: one integer step moves the rounded value by at most \(\lceil |j|/M\rceil\).

At each dyadic cutoff \(X\le n\), trial division gives the upper partial totient \(x_X\) with \(0\le x_X-B\le nL/X\). Intersect this enclosure with \(b\bmod d\), obtaining a nonempty integer range \([t_-,t_+]\) for \(t\), of width \(\delta_X\le nL/(dX)\). A singleton gives \(B\) immediately; the cutoff \(n\) gives it in all cases. Enclose the true integer endpoints for \(k\) by expanding the interval at \(t_+\) by \(D_*\delta_X\) on each side. It contains the required \(N_m\) sites and has at most \(4D_*\delta_X\) extra sites. Start proposing from this outer interval when its site count is at least \(8D_*\delta_X\), or draw directly with known \(B\) if it becomes available first. The initial search ends by a cutoff of order \(1+D_* nL/(dN_m)\), since the surplus guard need only fall below \(N_m/8\).

Draw a uniform integer from the frozen outer interval, accepting on membership in the target at \(t=(B-b)/d\). The chance of acceptance is at least one half. At a finer cutoff \(Y\), ambiguity puts this held candidate within \(2D_*\delta_Y\) of a true endpoint. Before resolution \(\delta_Y\) is an integer at least one, so the chance per proposal is \(O(\min(1,D_* nL/(dYN_m)))\), including endpoint rounding. If the parameter becomes known during the test, finish the held decision before a fresh trial following rejection. These reach probabilities pay the dyadic searches through \(O(L)\) levels. The resulting conditional search work is at most
\[
 \left(1+\frac{D_*n}{dN_m}\right)\operatorname{poly}(L)
       \le\left(1+\frac{2(D+M)n}{N}\right)\operatorname{poly}(L).        \tag{3}
\]
The term \(M\) from integer rounding is absorbed by \(Qh\) on this branch, regardless of the binary length of \(m\).

For the adaptive invoice, in the physical state before any one uniform-offset update the unrestricted width \(N\) is the smallest incoming gap plus the smallest outgoing gap minus one. Given the reported layers, each substep has the same joint law of its current physical path and past visible transcript as an untouched path with that transcript. Its component vertices and all their immediate rank neighbors come from the previously requested endpoints, the current ones, and their neighbors. Thus the expected \({\bf1}_{\rm move}n/N\) at each named substep is \((Q+1)\operatorname{poly}(L)\). To see this on the untouched path, expose totals of deterministic \(O(L)\)-length blocks for analysis, followed by full block interiors only on first endpoint visits. The probability any total is below half its mean is \(O(n^{-3})\). Under good totals, each fresh interior is a uniform positive composition with single-gap atom at most \(C/B\), giving expected reciprocal gap \(O((1+L)/B)\). The unrestricted reciprocal width is bounded by the sum of those reciprocal gaps over the \(O(Q+1)\) visited blocks. Each block is selected while its interior is still fresh; mixed interval outputs on the untouched path can be computed using their endpoints and the block totals. This argument is applied to each substep separately. The binary arithmetic with endpoints, gauges, supplied residues, and the sparse base path has polynomial expected cost in \(Q+1,L,\log(2m)\), apart from the already charged layer data. Together with (3) and \(M\le Qh\), this yields the stated bound. [Adaptive reciprocal-width estimate](compatible-interval-observations-after-revealing-the-minimum-layers.md#paying-for-ranks-chosen-from-earlier-answers)

## What a fixed menu reveals

For a menu specified before its interval answers, suppose the integer-only cycles have zero sums. Choose a cycle basis from a spanning forest of the entire graph and let \(t_1,\ldots,t_k\) be its ordinary signed label sums. Define
\[
                         d_* = \frac m{\gcd(M,t_1,\ldots,t_k)} .
\]
Equivalently this is the least common multiple of \(d\) and the \(m/\gcd(m,t_i)\). A forest has \(d_*=d\). Reducing each adjusted observation around a basis cycle modulo \(m\) yields \(-t_i B\bmod m\). Bézout coefficients for \(M,t_1,\ldots,t_k\) combine these with \(MB\equiv M b\bmod m\) to give \(\gcd(M,t_1,\ldots,t_k) B\bmod m\), which determines \(B\bmod d_*\). Conversely, supplying that residue makes every cycle sum divisible by \(m/d_*\) and the construction samples the whole menu. This is an exact equivalence for the indicated input and menu. It does not assert that this residue could not already be obtained from \(n\) by another method. An incompatible integer-only cycle instead gives \(B\) itself by summing its original adjusted integer answers.

For example, outside odd prime powers one has \(4\mid\varphi(n)\), and an odd prime power can be recognized and handled directly. For modulus eight with no advice, arbitrary compatible integer edges and mixed cycles with even signed label sums are therefore available. A mixed cycle of odd defect gives \(B\bmod8\). [Unconditional modulus-four input](mixed-exact-and-modular-intervals-after-minimum-layers.md)
