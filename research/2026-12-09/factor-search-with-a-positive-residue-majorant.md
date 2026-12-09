# Factor search with a positive residue majorant

A positive upper bound on each target residue can give deterministic factor recovery even when its total has too much slack to count the factors. Suppose a compact physical domain has unit residue labels \(r\bmod M=3^m\), with \((M,N)=1\). Call a label a target when it contains a proper pair \(xy=N\) of interest. Assume that each target has true endpoint weight at least one. A smaller supplied positive lower bound can be scaled to one. Domains with several factor-size bands require the corresponding coverage and costs for those bands.

On each cell of a supplied or acquired partition into \(C\) ternary residue balls, let \(H_r\ge0\) satisfy \(H_r\ge1\) on targets. Assume the cell formula supplies sums on descendant balls within absolute error \(1/8\). Write \(B=\sum_r H_r\). The bound below charges for obtaining the partition and these formulas. The value of \(B\) itself can be unknown to the algorithm.

## A polynomial upper bound from denominator moments

For the regularized endpoint formula, a full residue has \(W_r=U_r/D_r\) at least its true endpoint weight. With \(x_r=D_r/d_0\ge1,\ \omega_r=U_r/d_0\ge0\) and any real polynomial \(P\) satisfying \(P(0)=1\), put
\[
           H_r=\omega_r\left[\frac{1-P(x_r)^2}{x_r}+P(x_r)^2\right]
                =W_r+\omega_r(1-x_r^{-1})P(x_r)^2.
\]
The bracket is a polynomial. Thus \(H_r\) is an admissible positive upper bound, and its subtree sums come from polynomial operations when the underlying profiles and circuit meet the source hypotheses. The denominator-moment fit gives one choice of \(P\) for an entire cell, with charged coefficient bits and numerical degree. This construction needs only an upper bound to search. It permits a large gap between \(H_r\) and \(W_r\) wherever the search can afford the resulting total. [Denominator-moment fit](joint-reciprocal-sums-from-denominator-moments.md) and [polynomial subtree sums](semiprime-recovery-2026-12-01/polynomial-operations-on-full-residue-profiles.md)

## Traversal and completion

Test the partition cells. For any ball, retain it when its estimated mass is at least \(3/4\). Every ball containing a target survives, and a surviving ball has actual mass at least \(5/8\). At every fixed depth, surviving balls are disjoint and have total mass at most \(B\). There are therefore at most \(8B/5\) of them. Split surviving balls into children until reaching a chosen depth \(j\), where \(J=3^j\). A partition cell already below that depth can be processed at its actual finer stride. Include those initially deep cells in the \(C\) tests. The total number of subtree tests is \(O(C+m(1+B))\).

At a surviving terminal, list the proper divisors in the indicated residue progression and verify them by division, also inspecting the physical-domain conditions if the particular target is required. The established progression algorithm costs \((1+N^{1/4}/J)\operatorname{poly}(\log N,\log M)\) per terminal under the stated coprimality hypothesis and covers all operand sizes. The disjoint terminal balls, including initially deep terminals, have total mass at most \(B\), so the number of completions is at most \(8B/5\). This proves recovery of every target covered by the partition. The work also includes the actual cost of each subtree query and the partition construction. [Progression completion and its uniform interval argument](sharp-divisor-heat-sums-in-supplied-operand-residues.md)

The same count allows refitting at a descendant ball after an initial partition has been acquired. Compare the new polynomial majorant's total on that ball with the inherited polynomial's total there. Replace the inherited formula only if certified enclosures prove that the new total is no larger. Both choices dominate every target on the ball. The sum of the actual totals of the child formulas is then at most the actual total assigned to their parent. This gives the same counting argument at every depth, and on disjoint terminal balls by induction up the tree. Testing proposed refinements incurs their construction and comparison costs.

## Full labels and half-modulus prefixes

For a restriction on this complexity bound, put \(J_0=3^{\lceil m/2\rceil}\) and \(n=M/J_0\). On a single unit ball \(r=r_0+J_0t\), the exact expansion
\[
        Nr^{-1}\equiv Nr_0^{-1}-J_0Nr_0^{-2}t\pmod M
\]
makes each graph character \(e_M(ur+vNr^{-1})\) a constant times an ordinary character of \(t\bmod n\). If \(f\) on the ball combines at most \(s\ge1\) such characters, its value at any point is reproduced by the kernel formed from the distinct one-dimensional frequencies. That kernel has magnitude at most \(s\) with normalized averaging. Thus \(\max |f|\le (s/n)\sum|f|\), at arbitrary carrier heights.

Suppose a positive majorant has such an approximation on the half-modulus ball of an actual target, with total absolute error \(\delta<1\) there. It follows that \(B\ge n(1-\delta)/s-\delta\), because the approximant has magnitude at least \(1-\delta\) at the target and absolute mass at most \(B+\delta\). Different half-modulus balls may have different coefficients and different frequency sets. This lower bound concerns the mass parameter in the traversal estimate. It gives no lower bound for the number of branches actually visited. In particular a law can distribute its mass over many full labels inside one successful prefix. Finding a generally affordable partition or using other information to find such a prefix remains open.
