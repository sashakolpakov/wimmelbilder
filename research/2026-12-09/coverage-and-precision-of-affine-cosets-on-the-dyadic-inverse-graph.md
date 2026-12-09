# Coverage and precision of affine cosets on the dyadic inverse graph

Let \(R=2^L\), \(L\ge1\), and \(N\) be odd. In \(T=(\mathbb Z/R)^2\), consider the graph
\[
              \Gamma=\{(x,Nx^{-1}):x\bmod R\text{ odd}\}.
\]
A proposed reading is a union of explicitly counted affine cosets in \(T\), each with index at least \(\Delta\), where \(1\le\Delta\le R^2\). The index is that of the subgroup in the **finite torus**. For a written integer lattice, first take its image modulo \(R\), or equivalently add \(R\mathbb Z^2\) before computing its integer index. A choice of lift cannot increase the index used in the theorem.

Allow a supplied odd address class \(x=c_0\bmod m_0\), where \(2\le m_0\mid R\) is a power of two. Taking \(m_0=2\) gives all odd addresses. There are \(R/m_0\) graph points on this class. For \(0<\alpha\le1\), require the union to contain at least an \(\alpha\) fraction of them. Require also **precision** at least \(0\le\gamma\le1\), meaning that at least this fraction of the pairs in the union, counted without multiplicity, are on the addressed graph. One may intersect every coset with the address class first. Nonempty intersections are again cosets, their indices can only increase, and this restriction preserves coverage and can only improve precision. The same conclusions hold when precision is measured conditionally inside the address class.

Set
\[
        D=\max\{1,\Delta^{1/3},\Delta/R,\sqrt{\gamma R}\}.
\]
The minimum number of cosets is, up to absolute constant factors,
\[
                        \max\{1,\ \alpha D/m_0\}.                  \tag{1}
\]
In particular the cost of covering the whole odd graph with no precision requirement is of order \(\max(\Delta^{1/3},\Delta/R)\). Requiring the union to consist entirely of graph pairs changes the order to \(\max(\sqrt R,\Delta/R)\). Below we give the exact count for this latter requirement, including small \(R\).

## How many graph points one coset contains

In the integer preimage of a torus coset, put its lattice into row Hermite form
\[
          x=x_0+a z,\qquad y=y_0+s z+B w,\qquad z,w\in\mathbb Z .
\]
Containment of \(R\mathbb Z^2\) gives \(a\mid R,\ B\mid R,\ B\mid sR/a\). Its index is \(aB\); for every occupied input it reports exactly \(R/B\) outputs. If a graph point is in the coset, then
\[
                 (x_0+az)(y_0+sz)-N=0\bmod B .
\]
Conversely for odd \(x=x_0+az\) this congruence suffices, since \(x\) is a unit modulo \(B\). Write \(n_C=|C\cap\Gamma|\). The local quadratic normalization gives at most two classes of \(z\) modulo one power of two \(M\), with \(B\mid(aM)^2\). Briefly, the coefficient content removed at two has valuation at most \(2\,\operatorname{ord}_2(a)\). A primitive quadratic modulo \(2^h\) has at most two compact root classes of a common period at least \(2^{h/2}\), by simple-root lifting or completing the square. Keeping the two indicated classes when their union could be merged preserves this period bound. For \(B=1\) use \(M=1\). [Local normalization and all dyadic cases](normalizing-lattice-periods-for-coherent-divisor-windows.md)

Using one canonical input interval \(0\le x<R\), each retained class gives at most \(1+R/(aM)\) addresses. Since \(\max(a,\sqrt B)\le R\), this gives
\[
 n_C\le \frac{4R}{\max(a,\sqrt B)}
       \le\frac{4R}{(aB)^{1/3}},\qquad
 n_C\le |C|=\frac{R^2}{aB}.                                      \tag{2}
\]
Both bounds hold for every odd \(N\), every shear, every offset, and after intersecting with the supplied address class.

## Precision with overlapping cosets

Suppose the union \(U\) of \(J\) cosets covers \(n\ge\alpha R/m_0\) distinct graph points in the address class. After the restriction above, \(|U\cap\Gamma|=n\). By (2), \(J\ge n\Delta^{1/3}/(4R)\) and \(J\ge n\Delta/R^2\).

If \(\gamma>0\), then \(|U|\le n/\gamma\). For the slice \(U_x=\{y:(x,y)\in U\}\), at least half of the \(n\) covered inputs have \(|U_x|\le 2/\gamma\), since the sum of these slice sizes is at most \(|U|\). Any coset contributing at such an input has \(R/B\le|U_x|\), hence \(B\ge\gamma R/2\). By (2), each such coset covers at most \(4\sqrt{2R/\gamma}\) graph points. Thus \(J\ge n\sqrt{\gamma R}/(8\sqrt2 R)\), even if different cosets overlap extensively on incorrect pairs. Together with \(J\ge1\) this proves the lower bound in (1).

For the matching construction choose \(m\) to be the smallest power of two at least \(\max(m_0,D)\) and put \(B=\min(m^2,R)\). Since \(D\le R\), these are divisors of \(R\). For each used odd \(c\bmod m\) extending \(c_0\bmod m_0\), take the coset
\[
 x=c\bmod m,\qquad y=Nc^{-1}-Nc^{-2}(x-c)\bmod B,
\]
with inverses at modulus \(B\). Its index is \(mB\ge\Delta\). Indeed \(m^3\ge\Delta\) when \(B=m^2\), and \(mR\ge\Delta\) when \(B=R\). Since \(B\mid (x-c)^2\), the displayed \(y\) equals \(N/x\bmod B\) at every such input. This coset covers all \(R/m\) graph points in its class and has precision exactly \(B/R\ge\gamma\). The cosets have disjoint input classes. Taking any \(\lceil\alpha m/m_0\rceil\) of them proves the upper bound, including integer rounding. For written rational thresholds, comparisons for \(m\) can use integer powers, and enumerating and writing the selected cosets costs their count times polynomial bit work in the input lengths. The output \(y\) is fully determined modulo \(R\) only on the \(B=R\) branch.

## Exact count when every reported pair must be correct

Let \(a_*\) be the smallest power of two at least
\[
              \max\{m_0,\ 2^{\lceil(L-1)/2\rceil},\ \Delta/R\}.
\]
At precision one the minimum count is exactly \(\lceil\alpha a_*/m_0\rceil\). Indeed every nonempty contributing coset in the restricted domain must itself be contained in the graph. Thus \(B=R\). Its projection step is a power \(a\ge m_0\), and \(B\mid sR/a\) gives \(s=a h\) for an integer \(h\). On \(x=x_0+az\) its unique output is \(y_0+a h z\). For purity the product must equal \(N\bmod R\) at every \(z\). The first difference from 0 to 1 and the second difference at 0 are
\[
                 a(y_0+h(x_0+a)),\qquad 2a^2 h .
\]
If \(a<R\), the first equality modulo \(R\) forces \(h\) odd because \(x_0,y_0\) are odd and \(a\) is even. The second then gives \(2a^2=0\bmod R\), so \(a\ge2^{\lceil(L-1)/2\rceil}\). This bound is automatic for \(a=R\). Also \(aR\ge\Delta\). Therefore each pure coset covers at most \(R/a_*\) target addresses.

Conversely take \(a=a_*\). For each selected \(x_0\bmod a\) set \(y_0=Nx_0^{-1}\bmod R\), and choose
\[
               h=-y_0(x_0+a)^{-1}\bmod (R/a)
\]
when \(a<R\); any \(h\) works when \(a=R\). The defect at \(z=0\) and its first difference vanish modulo \(R\). The remaining defect is \(a^2h z(z-1)\), divisible by \(R\) since \(2a^2\) is divisible by \(R\). Each such coset is pure and covers the entire input class. Selecting the required number of classes attains the exact count. For \(R=2\) the single odd address and its output give one coset as the formula prescribes.

The earlier inverse-graph result already gives the degree-one coverage order for polynomial pieces, including affine congruences in either orientation. Here the free vertical period of a torus coset also counts in its index and controls the number of reported outputs. This permits the precision bound for a union and distinguishes agreement on chosen inputs from purity of every reported pair. Formula (1) counts an explicit family on the uniform address population for a fixed \(N\), even if the family is constructed from \(N\). A divisor distribution on those addresses needs a separate hypothesis to turn that fraction into a factor-selection probability. [Earlier polynomial-piece bounds and affine congruences](polynomial-covers-of-a-dyadic-inverse-graph.md)
