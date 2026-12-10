# Exact lattice sampling from integer support and residue classes

Let \(K\) be a bounded, nonempty, origin-symmetric rational polytope described by linear inequalities in a lattice of rank \(D\). Give an exact membership test for a target \(S\) and a public rational \(0<\alpha\le1\) such that
\[
           (\alpha K)\cap\Lambda\ \subseteq\ S\ \subseteq\ K\cap\Lambda.         \tag{1}
\]
There is an exact uniform sampler on \(S\). Setup costs \(D^{O(D)}\operatorname{poly}(s)\) bit work, where \(s\) is the written length of the inequalities, lattice basis and parameters. After setup the expected number of membership tests per sample is at most \(\lceil6r/\alpha\rceil^r\), where \(r\) is the dimension of the span of the lattice points of \(K\). Other work per trial is polynomial in \(s\). When \(r=0\) the output is the origin. Thus for fixed \(\alpha\) and a polynomial-cost test the whole sampler takes \(D^{O(D)}\operatorname{poly}(s)\) expected bit work. The proof uses exact integer linear optimization to find the support directions, and compares cardinalities by residue classes. ROOT suggested this argument for height-cut affine sections. [Blocked-radix affine sections](blocked-radix-affine-sections-for-consecutive-norm-fields.md)

## Finding an enclosing parallelepiped

Substitute the given independent lattice basis so that \(\Lambda=\mathbb Z^D\). A supplied affine center can be added after sampling. All integer linear programs below have at most \(D\) variables. We use the bound \(D^{O(D)}\operatorname{poly}(s')\) for a program of binary encoding length \(s'\). Bounded linear optimization reduces to feasibility by clearing the objective denominator and using binary search on its attainable integer values. Rational linear programming gives sufficiently large coordinate bounds of polynomial bit length on the initial bounded polytope. They also suffice for objective bisection and for extracting a maximizing point by coordinate feasibility if needed. These operations allow lower-dimensional polytopes. [Kannan's integer programming theorem](https://doi.org/10.1287/moor.12.3.415) · [Binary encoding bound, Dadush, Eisenbrand and Rothvoss](https://link.springer.com/content/pdf/10.1007/s10107-024-02084-1.pdf#page=2)

Starting with no columns, find linearly independent points of \(K\cap\mathbb Z^D\) until they span this set. To test a current span, take a rational basis for its annihilator and maximize each corresponding functional on the integer points of \(K\). By symmetry, a point outside that span exists precisely when some maximum is positive. Add a maximizing point and repeat. This uses \(O((1+D)^2)\) optimizations. Call the final real span \(W\), of dimension \(r\). In the rest of the proof use integer coordinates for the saturated lattice \(\Lambda'=W\cap\mathbb Z^D\), supplied by integer kernel computation with unimodular transformations. The \(r\) independent points already found give the columns of a nonsingular integral \(r\times r\) matrix \(B\) in these coordinates. [Kannan and Bachem on Smith normal form](https://doi.org/10.1137/0208040)

Maximize each coordinate of \(B^{-1}x\) on \(x\in K\cap\Lambda'\). If a maximum exceeds two, replace the corresponding column of \(B\) by an attaining \(x\). This more than doubles \(|\det B|\) by Cramer's rule. Sign symmetry covers negative coordinates. All columns used are integer points of the original bounded polytope, so their coordinates, also in the fixed basis for \(\Lambda'\), have polynomial bit length. Hadamard's bound puts a polynomial bound on the number of doublings, starting at an integer determinant of magnitude at least one. Each new rational objective has polynomial bit length as well. Termination gives
\[
          K\cap\Lambda\ \subseteq\ \mathcal E=B[-2,3)^r\cap\Lambda'.
\]
The half-open upper endpoint covers an integer point even when the optimum coordinate is exactly two.

The number \(E\) of lattice points in \(\mathcal E\) is exactly \(5^r|\det B|\). To take a uniform point, find Smith representatives for the quotient \(\Lambda'/B\mathbb Z^r\) and draw one with independent uniform residue ranks. For any such representative \(z\), subtract \(B\lfloor B^{-1}z\rfloor\) coordinatewise to get its unique representative in \(B[0,1)^r\). Add \(Bv\) with independent coordinates of \(v\) uniform on \(\{-2,-1,0,1,2\}\). These choices give each point of \(\mathcal E\) exactly once. All group orders and ranks are handled in binary.

## The cardinality and rejection bound

Every column of \(B\) is in \(K\). By convexity and symmetry, \(\mathcal E\subseteq 3rK\). Choose \(M=\lceil6r/\alpha\rceil\). Partition the proposal set into classes modulo \(M\Lambda'\), and fix any representative \(x_0\) in each nonempty class of the proposal. For that class the map
\[
                 x\longmapsto (x-x_0)/M
\]
is injective into \((\alpha K)\cap\Lambda'\). Indeed each difference lies in \(6r K\), and divisibility holds in the saturated working lattice. There are at most \(M^r\) classes. Consequently
\[
          E\le M^r |(\alpha K)\cap\Lambda'|\le M^r |S|.
\]
The partition and its representatives are needed only for the proof. The algorithm proposes one uniform point of \(\mathcal E\), returns it if it passes the target test, and redraws otherwise. This proves the claimed law and cost, including cases where some directions of the original polytope contain no nonzero lattice point.

## Uniform sampling over several sections

Suppose there are \(J\ge1\) written charts with targets \(S_i\) of this form, and each chart maps its lattice points injectively to its labeled outputs. Perform setup for each chart. Let \(E_i\) be its known envelope size, taking \(E_i=1\) in rank zero, and let \(A\) bound \(E_i/|S_i|\) for every chart. Draw \(i\) with weight \(E_i\), then make **one** envelope proposal in chart \(i\). On failure restart at the chart selection. Each accepted pair \((i,x)\) has the same trial probability \(1/\sum_i E_i\), so the output is uniform on the labeled union, with at most \(A\) expected proposals. This also samples the chart with weight equal to its actual target cardinality, using only the envelope cardinalities.

If chart membership is decidable from the physical output \(x\), compute \(m(x)=|\{i:x\in S_i\}|\) on a successful proposal. Accept with probability \(1/m(x)\) and otherwise restart globally. Each member of the ordinary union now has equal mass. There are at most \(JA\) expected proposals, and the multiplicity test uses at most \(J\) chart tests per accepted labeled proposal. All normalizations use binary integers. In particular a very small individual target does not require a new inverse-probability factor beyond these bounds.

## Application to the blocked-radix fields

In each consecutive-norm chart write \(F=F_c+x\) in its public lattice, where \(\|F_c\|_\infty\le H/2\), and use \(K=\{x:\|x\|_\infty\le2H\}\) in lattice coordinates. Every height-eligible \(F\) has \(x\in K\), while every lattice point in \(K/4\) gives \(\|F\|_\infty\le H\). Membership is the written coefficient-height test. Thus \(M=24r\) suffices. Membership of an output polynomial in another chart is determined by its affine equations, congruences, integer evaluation and height. Consequently either uniform union law above applies to the entire published clean-chart bank, including its overlaps at different primes. [Chart equations, public center and bank](blocked-radix-affine-sections-for-consecutive-norm-fields.md#the-public-section)

With \(L=\lceil\log_2(2N)\rceil\), let \(r_0\) denote the number of radix blocks targeted in that construction. It gives \(D\le6r_0-2\), a polynomial number of charts, and height \(N^{O(1/r_0)}\) on the native degree scale. The present construction reduces the work to \(\exp(O(r_0\log(2r_0)))\operatorname{poly}(L)\) per sample, including whole-bank setup. Choosing \(r_0\asymp\log L/\log\log L\) gives polynomial expected work at height \(N^{O(\log\log L/\log L)}\). Even \(r_0\asymp k\asymp(L/\log L)^{1/4}\) gives work \(\exp(O((L(\log L)^3)^{1/4}))\) for the height law. The earlier support and verified split readouts hold for the union. Finding a split in the sampled union still depends on its incidence there.
