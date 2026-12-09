# Adjacent hyperbola hulls: an exact receiver, not an acquired selector

This note concerns the already paid exact support queries at thresholds N and N+1. It supplies no new all-input factoring bound. All arguments are symbolic; no arithmetic experiments are used.

## 1. The actual equality question is exactly boundary absence

Fix a finite written positive integer box, rational affine caps, and, if used, a supplied genuine affine lattice coset. Keep these constraints identical at the two thresholds. Let

    S_v = {(x,y) in Z^2 : the fixed constraints hold, xy>=v},
    P_v = conv(S_v),

with conv(empty)=empty. Then exactly

    P_N=P_(N+1)  iff  no admitted integer point has xy=N.

If there is no such point, the integer sets coincide. Conversely, for any admitted (p,q) with pq=N,

    q*x+p*y >= 2*sqrt(N*x*y) >= 2*N

on the positive epigraph, with equality only at (p,q). Every point of S_(N+1) has strictly larger objective. Since the sets are finite, (p,q) cannot be in P_(N+1). This proves the equivalence, including empty or lower-dimensional hulls. Use x,y>=2 to exclude trivial factor pairs.

Consequently a hypothetical paid hull-equality DECISION for arbitrary subboxes already yields a factor receiver. For composite N use the full integer lattice, no additional caps, and start with

    [2,floor(sqrt N)] times [2,floor(N/2)],

which contains a proper factor pair. Bisect the x interval, query equality in one child, and retain a child with unequal hulls. If the queried child has equal hulls, retain the other, since the parent is known to contain a boundary point. After O(log N) decisions x is fixed; verify x|N and return it. All query endpoints have O(log N) bits. The total cost is the sum of the actual decision/acquisition costs plus polynomial bit work. This is an exact reduction, not an algorithm for those decisions.

A discrepancy NORMAL is also sufficient; define a minimum over an empty set as +infinity. If the minimum C of a nonzero integer objective A*x+B*y is smaller at N than at N+1, every N-minimizer has xy=N. Even without a strict gap, any factor on the N-minimizing face can be extracted from A*x^2-C*x+B*N=0 by testing its at most two integer roots; handle A=0 directly. Both operations are already paid once a useful normal is supplied.

## 2. Why support optimization and navigation do not provide that decision

Each support function m_v(s)=min{s*x+y:(x,y) in S_v} is concave and piecewise linear when S_v is nonempty. Its nonnegative difference m_(N+1)-m_N is a difference of concave functions, with no resulting convexity or monotonicity guarantee. Searching for its positive value is not another convex integer support query. Nor is searching for a point in P_N outside P_(N+1) a convex feasibility problem. Introducing directions and direction-times-point products does not preserve the real-convex formula required by Khachiyan--Porkolab; their real quantifiers do not silently quantify over another hull's lattice points.

The primary exact-optimization theorem is Khachiyan--Porkolab (2000), Theorem 1.2, p.208 and Section 4, p.222; p.210 explicitly separates optimization from divisor-sensitive integer-point counting:
https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Khachiyan/00230207.pdf .

In Alcantara--Blanco--Criado--Santos (2025), Corollary 3.11/Algorithm 1 charge next-vertex work per TOTAL hull vertex. Proposition 3.12, Corollary 3.13 and Theorem 3.14 initialize at a supplied x-position. No N-versus-N+1 chain-equality certificate or algorithm costing (#factor points+1)*poly(log N) is stated:
https://arxiv.org/html/2501.19193v1 , Sections 3.2.3--3.2.4.

A common vertex with xy>N survives passage to N+1, and an edge with both endpoints surviving also survives. If the same common point minimizes both hulls at two normals, it minimizes them at every convex combination of those normals, certifying equality throughout that normal segment. These are valid local skip certificates, but do not bound how many common vertices/segments must be visited. A difference algorithm costing (#factor points+1)*poly(log N) on proper-factor boxes would already factor semiprimes in polynomial time; this describes its strength, not its impossibility.

## 3. Secondary caveat: a generic oracle reduction cannot use only difference size

Here is a separate two-dimensional example, NOT an arithmetic embedding. For an integer m>=1 let M=3m+1, v_i=(i,i^2), and P=conv{v_i:0<=i<=M}. For a hidden j in {1,...,m}, delete k=3j and set Q_j=conv{v_i:i!=k}. The removed cap is the triangle v_(k-1),v_k,v_(k+1) below the chord y=2kx-k^2+1. It has area 1; at its only interior integer x-coordinate k the chord is at k^2+1. Hence the only deleted lattice point is v_k. The candidate caps have disjoint x intervals [3j-1,3j+1], and all coordinates have O(log m) bits.

Use exact support oracles returning value plus the smallest-index optimizing vertex. On the null transcript Q=P, a support query can change for at most the one j deleting that returned vertex. For membership/separation, a point inside P meets at most one removed cap; outside P return the same P-separator for all Q_j. These are legal rational oracles. Public P's support is cheap: minimize A*i+B*i^2 by rounding/clipping -A/(2B) when B>0 and testing endpoints otherwise. Separation uses y<=M*x and the lower segment y>=(2i+1)x-i(i+1) at i=min(M-1,floor x), plus 0<=x<=M. All work and response heights are polynomial in log m and query length.

For normalized objectives the discrepancy is explicitly

    min_(Q_j)(s*x+y)-min_P(s*x+y)=max(0,1-abs(s+2k)).

It is one triangular bump at an unknown position; candidate bump supports are disjoint. This also illustrates the failure of a monotone binary search or a generic convex-gap optimization reduction.

Fix random coins and follow q null-path queries. At most q deletions can alter the transcript. One final difference witness (point, strict-gap normal, or deleted vertex) can be correct for at most one remaining j. Thus success on uniform j is at most (q+1)/m; randomized fixed-confidence witness search needs Omega(m) oracle calls. For yes/no detection add the null error to q/m. Equivalently, error <=1/3 on null and every deletion requires at least m/3 expected NULL calls, by coupling until an affected query.

This is only an oracle-model statement with a succinct public P. An explicit Q_j description may reveal j; polynomial work in a full Theta(m)-vertex input is not contradicted. An output list must pay its length. The known arithmetic input N, its special threshold relation, and all algorithms exploiting it remain outside this example. No lower bound on actual hyperbola discrepancy or factoring is asserted.

## 4. Remaining obligation

The stronger arithmetic primitive would be an acquired range-wide hull-equality/discrepancy decision, or a different verified way to select a useful normal, from the written N at the claimed total cost. A skip used to certify range-wide equality must cover the entire skipped interval; agreement at selected positions or normals does not suffice. A randomized selector may instead skip without an absence certificate if a separately proved per-input success guarantee pays that choice. The reviewed support and navigation theorems do not discharge that selection cost.
