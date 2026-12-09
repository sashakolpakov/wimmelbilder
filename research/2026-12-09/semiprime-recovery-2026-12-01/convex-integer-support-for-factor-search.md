# Exact convex integer support queries and the remaining factor-search gap

This is a finite, classical supplier theorem for an explicitly written positive integer box. It does not prove an all-input factoring bound. No arithmetic experiments are used.

## 1. Paid exact supplier

Let N>0 be an integer and let B=[l_x,u_x] times [l_y,u_y], with integer endpoints and l_x,l_y>=1. Allow also an explicitly written finite list of rational affine inequalities or equalities. Their intersection with

    K_N = {(x,y) in B : xy >= N}

is convex: on x>0 it is the epigraph of the convex function N/x, intersected with affine halfspaces. The polynomial N-xy need not itself be globally convex; the theorem below requires convexity of the described real set.

Given a rational linear objective alpha*x+beta*y, clear denominators to obtain integers A0,B0 and introduce t=A0*x+B0*y. The resulting feasible set in (x,y,t) is convex and has a quantifier-free description by degree-at-most-two integer polynomials. Its ambient dimension is three, independently of N and the number of supplied affine constraints. The written box makes every nonempty integer feasible set finite. Maximization is obtained by negating the objective.

Khachiyan--Porkolab, *Integer Optimization on Convex Semialgebraic Sets*, Discrete Comput. Geom. 23 (2000), Theorem 1.2, p.208, therefore finds an exact optimal integer point or proves integer infeasibility in deterministic polynomial bit time in the total binary input length. In particular, it is polynomial in log N, the endpoint and rational-coefficient heights, and the number of written affine constraints. This pays optimization over any supplied rational cap; it does not enumerate all integer values of its linear form.

Primary source: https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Khachiyan/00230207.pdf . The exact feasibility reduction and lower-dimensional handling are explicit on p.222 (Section 4); the latter also uses Theorem 3.4. No positive-volume, interior-radius, or separation-from-tangency promise is required. Empty, thin, and lower-dimensional feasible sets are included.

There is no free real-number oracle hidden in this application: the input is the written degree-two formula. For completeness, at a positive rational point (x0,y0) with x0*y0<N, the supporting inequality

    N*x + x0^2*y >= 2*N*x0

separates that point from the epigraph. Clearing denominators has polynomial bit cost in log N and the query length. Box and affine-constraint violations have ordinary rational separating inequalities. The exact symbolic theorem, rather than a numerical approximate optimizer, handles boundary decisions.

Clearing the constantly many denominators of one objective or cap increases coefficient bit length by at most their summed input lengths. Thus normals and cap levels of H written bits cost poly(log N+H+box length), with all other constraints counted. An algorithm issuing many queries must pay their total construction, encoding, optimization, and verification work; polynomial cost for one call is not a bound on the number or heights of attempted calls.

The same supplier accepts a genuine explicitly supplied affine lattice coset z0+Lambda in Z^2: write Lambda=V Z^2 with an integer nonsingular basis V and substitute (x,y)=z0+V*u. Affine inverse images preserve convexity, and u remains two integer variables. Charge the basis and offset bit lengths, their construction if needed, transformed coefficient lengths, and lattice-membership checks. The index D=abs(det V) alone is not an encoding. An arbitrary Boolean-affine restriction on binary digits is not, merely by being called affine, such an integer lattice coset.

## 2. What support optimization preserves, and what it does not decide

If p,q are positive integers and pq=N, then throughout the positive epigraph

    q*x+p*y >= 2*sqrt(N*x*y) >= 2*N,

with equality only at (p,q). Consequently every proper-factor point in the supplied box is a uniquely exposed vertex of its integer hull. The exposing normal (q,p) has O(log N) bits, but depends on the unknown factors. More generally, any supplied normal in a normal cone that uniquely exposes this point suffices; no such cone-selection law is assumed.

There is also tie-safe extraction from the minimum objective VALUE. Let (A0,B0) be a nonzero integer normal and let C be the exact minimum of A0*x+B0*y. Every factor point on its minimizing face satisfies

    A0*x^2-C*x+B0*N=0.

If A0!=0, compute the discriminant, test its exact integer square root, and test the at most two integer roots. For each positive root x, require x|N and set y=N/x. If A0=0, then B0!=0; test y=C/B0 for positive integrality and divisibility into N, and set x=N/y. Verify properness, the written box, every cap, any lattice constraint, and the objective value. All this is polynomial in the already charged bit lengths. Thus a query succeeds whenever its MINIMIZING FACE contains a proper factor point, independently of which tied optimizer the supplier returns. It need not return that factor point itself.

Another paid one-sided certificate uses the same objective, box, caps, and lattice at thresholds N and N+1. Write their minima as m_N and m_(N+1), using +infinity for an empty integer feasible set. If m_N is finite and m_N<m_(N+1), every N-minimizer has xy=N, since any larger integer product would remain feasible at N+1. Requiring x,y>=2 excludes trivial pairs. The normal (q,p) gives such a strict gap whenever its factor point is admitted. Finding a useful normal or integrating these gaps is not supplied; face extraction above can still succeed when a nonfactor ties a factor and the gap is zero.

An arbitrary support query can instead return a point with xy>N. Such an output does not certify that the box has no factor point. Adding xy<=N to enforce equality generally makes the real feasible set nonconvex, outside this supplier's guarantee. Likewise, optimization is not exact counting. In a fixed written box, if C_v counts its integer points satisfying xy>=v, then

    C_N-C_(N+1) = #{(x,y) in B : xy=N}.

The source itself makes the optimization/counting distinction on p.210, observing that exact integer-point counts in these convex hyperbolic regions recover divisor counts. No such count supplier follows from Theorem 1.2.

## 3. A conditional normal-cone bound on a supplied lattice coset

Suppose an explicitly supplied affine lattice coset of index D contains a factor point (p,q), pq=N, with p>=16D and q/p<=C0 for a fixed constant C0. Put

    h = D*ceil(sqrt(p/D)),
    x_+ = p+h,   x_- = p-h,
    y_+ = q+D*ceil((N/(p+h)-q)/D),
    y_- = q+D*ceil((N/(p-h)-q)/D).

Every index-D sublattice contains D Z^2, so both points (x_+,y_+) and (x_-,y_-) belong to the same coset. Writing y_+=N/(p+h)+r_+ and y_-=N/(p-h)+r_-, ceiling gives 0<=r_+,r_-<D. Thus both points are positive and satisfy xy>=N. The lemma additionally REQUIRES both points to satisfy the written box and every other allowed constraint; clipping them away invalidates the following comparison.

If (p,q) minimizes s*x+y among these feasible integer points, comparison with the two companions gives

    q/(p+h)-D/h <= s <= q/(p-h)+D/h.

Indeed the exact comparison bounds are s>=(q-y_+)/h and s<=(y_--q)/h, and the displayed interval follows from the two rounding remainders. Its width is

    2*q*h/(p^2-h^2)+2*D/h.

Since sqrt(p/D)>=4, we have sqrt(p*D)<=h<=(5/4)*sqrt(p*D) and h/p<=5/16<1/2. Consequently the interval width is at most

    (10*C0/3+2)*sqrt(D/p).

These are proof-only comparisons involving the unknown factor; they are not an algorithm for constructing its companions without knowing it. Their role is to bound its possible exposing slopes, including slopes where the minimum has ties.

The probability statement can use actual rational queries. For a fixed factor, coset, and feasible region as above, suppose the slope law has interval anti-concentration

    Pr{s in J} <= K*(length(J)+epsilon)

for every real interval J. Then the probability that THIS SPECIFIED factor lies on the minimizing face is at most K*((10*C0/3+2)*sqrt(D/p)+epsilon). For fixed rational endpoints s0<s1, take s=s0+(s1-s0)*j/2^b with j a uniform b-bit integer. This grid has mesh epsilon=(s1-s0)/2^b and satisfies the condition with K=1/(s1-s0), because any interval contains at most length(J)/epsilon+1 grid points. Sampling uses exactly b random bits; the rational slope has O(b) encoded bits. No continuous sampling oracle is needed.

In particular, for p comparable to sqrt N, D=exp(O(Q_N)), K=O(1), and epsilon<=sqrt(D/p), the upper bound is N^(-1/4)*exp(O(Q_N)), much smaller than exp(-O(Q_N)); here Q_N is defined in Section 5. Such a fine grid is realizable with O(log N) bits. This limits a well-spread attempt to reach that specified factor under the companion-feasibility hypotheses. It is not a bound on coarse grids, concentrated atoms, target-concentrated or general adaptive selectors, boundary boxes/caps excluding a companion, or general factoring algorithms; it is not a claim about the total probability of hitting any of several other factors.

## 4. Specialized hull navigation is already paid

Alcantara--Blanco--Criado--Santos, *On the convex hull of integer points above the hyperbola* (2025), Theorem 1.3, finds the next vertex of the complete positive hyperbola integer hull in O(log N) arithmetic operations, when there is a next vertex. Proposition 1.7 finds the first vertex with x>=x_start in O(log^2 N) arithmetic operations; take a written rational x_start in [1,N] and charge its encoding. Remark 1.6 explicitly charges multiplication, division, and square-root operations to convert the arithmetic bounds to bit complexity. These are exact hull-navigation results, independent of an enumeration of all tangent levels.

Primary source: https://arxiv.org/html/2501.19193v1 . These particular navigation statements concern the complete hull; arbitrary additional caps are covered instead by the convex integer supplier above.

Balog--Barany, *The integer hull of the set {(x,y):xy>=N}*, published 28 November 2026, Theorem 1.1, proves that the complete positive hull has Theta(N^(1/3) log N) vertices:

https://link.springer.com/article/10.1007/s44146-026-00287-w .

Enumerating all these vertices and verifying their products does find all factor pairs. The stated vertex count is a numerical output-size cost for that full enumeration. It is not asserted as a matching lower bound for every balanced or tight factor box, for every adaptive support-query strategy, or for general factoring algorithms. A different strategy may bypass most hull vertices; no sufficiently cheap all-input strategy is supplied here.

## 5. The actual missing per-input guarantee

A further theorem would need to select and encode normals, convex caps, and any boxes so that, for every applicable composite N, a query's minimizing face contains a proper-factor point (recoverable from its value as above), or the queries yield another verifiable factor certificate, within the claimed total work. Merely knowing that every factor has an O(log N)-bit exposing normal is insufficient.

One sufficient precise formulation is a randomized trial which, for each such N, has a charged worst-case budget exp(O(Q_N)), including every failed query, where Q_N=(log N)^(1/4)*(log log N)^(3/4), and returns a verified proper factor with probability at least exp(-O(Q_N)). Independent retries then give expected exp(O(Q_N)) work. Equivalent directly bounded expected-work formulations are possible. The guarantee must be per input, must include normal/cap discovery and their bit heights, and must not assume access to a factor-dependent normal or average success over an input distribution.

The convex integer theorem discharges the exact cost of each explicitly supplied query, including degeneracy. It does not discharge this selection or coverage guarantee. In particular, no all-input expected L_N[1/4,O(1)] factor-search result is claimed.
