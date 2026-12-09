# Constructive patches outside polynomial bands

This supplements [polynomial bands on convex lattice caps](polynomial-bands-on-convex-lattice-caps.md), without changing that frozen theorem. NO band-cover premise is assumed here. Use the same paid integer feasibility/support contract for a bounded convex cap E in a supplied planar affine lattice. Its sections are complete. Supply m≥1 real rational polynomials P_i of degree at most d, taking d≥1 even if all are constant, and an integer s≥0. All degrees are numerical.

Write S for the cap's lattice sites and K=conv(S). The algorithm returns one of:

1. an empty set or at most one line covering S in the degenerate cases;
2. an index i and the rational coefficient certificate |P_i|≤B on a written outer parallelogram O_phys, with K⊂O_phys⊂o_phys+20(K−o_phys);
3. at most 1+96d²B(s+1) explicit parallel lattice lines covering S;
4. an ACTUAL (s+1) by (s+1) affine lattice interpolation patch inside E, every site of which satisfies |P_i|>1 for every i.

Here
\[
 B=(2^{14}m)^{2d}.                                          \tag{1}
\]
A supplied nonzero polynomial mark R of degree at most s cannot vanish at every point of the fourth output. Exact evaluations therefore acquire a site outside all bands with R≠0. Rational-complex marks are allowed. Formal zero restrictions and lower-dimensional caps are treated separately; no two-dimensional interpolation patch is claimed on a line.

## Normalization and the thin alternative

Acquire the same support triangle a,b,c as in the linked theorem and use v=A^(−1)(z−a), A=[b−a,c−a]. In the full-dimensional case its integer hull contains the unit triangle, is within radius 3 of o=(1/3,1/3), and lies in O=[−2,2]². Put I=o+[-1/12,1/12]²=[1/4,5/12]². For each transformed P_i compute the exact tensor-Chebyshev coefficient sum U_i on O. The linked proof gives
\[
 \sup_O|P_i|\le U_i,\qquad
 \frac{|\{v\in I:|P_i(v)|\le tU_i\}|}{|I|}
 \le2048t^{1/(2d)}.                                        \tag{2}
\]
A zero polynomial or any U_i≤B gives output 2. Henceforth all U_i>B.

Let λ be the shortest nonzero dual-lattice length, acquired by planar Gauss reduction. If
\[
 \lambda\le16d^2B(s+1),                                    \tag{3}
\]
the dual integer coordinate has width at most 6λ. Two supports give its exact extreme levels, yielding output 3. Empty levels may be retained. This is a literal, charged inventory independent of a covering promise.

## A finite rational mesh acquires the center

Suppose λ>16d²B(s+1). By (2), each set |P_i|≤4U_i/B occupies fraction at most 2048·4^(1/(2d))/(2^14 m)≤1/(4m) of I. Their union occupies at most one quarter of I. Some real v_*∈I therefore has |P_i(v_*)|>4U_i/B simultaneously for every i. This existence argument justifies the following EXPLICIT scan.

Set Δ=1/(128d²B), N=ceil(1/(6Δ)), and scan the endpoint-inclusive rational mesh
\[
 \mathcal G=\{(1/4+a/(6N),\,1/4+b/(6N)):0\le a,b\le N\}.   \tag{4}
\]
Its step δ=1/(6N) is at most Δ. On O, Markov gives |∂_jP_i|≤d²U_i/2. A nearest mesh node to v_* changes each coordinate by at most δ/2, hence changes P_i by at most d²U_iδ/2≤U_i/(256B). The scan must therefore find a rational node v satisfying the exact inequalities
\[
 |P_i(v)|>3U_i/B\quad\hbox{for every }i.                   \tag{5}
\]
There are O(d⁴B²) mesh nodes. Each test is an exact rational polynomial evaluation and comparison, with its input/degree bit work charged. No continuous optimizer, random-real oracle, or nonconvex integer feasibility call acquires v.

## Rounding a whole interpolation patch

Let b_1,b_2 be a Gauss-reduced basis of Λ=A^(−1)Z². Each has length at most 2/λ, and rounding v in that basis produces z_0∈Λ with |z_0−v|≤2/λ. Form
\[
 \mathcal P=\{z_0+a b_1+b b_2:0\le a,b\le s\}.             \tag{6}
\]
Every patch point z is within 4(s+1)/λ of v. By the strict reverse of (3), this is less than 1/(4d²B), hence less than 1/24. Since v∈I, z has positive coordinates and coordinate sum at most 11/12. Thus the whole patch lies inside the unit triangle, hence in K and the actual cap.

The same Markov bound, on the segment from v to z inside O, gives
\[
 |P_i(z)-P_i(v)|\le4d²U_i(s+1)/\lambda<U_i/(4B).
\]
Together with (5), this implies |P_i(z)|>(11/4)U_i/B>1 at every patch site. Pulling (6) back gives actual lattice sites: A b_1,A b_2 form an integer basis in the supplied coordinates. The written patch has (s+1)² distinct sites.

A nonzero degree-at-most-s polynomial cannot vanish on this entire tensor grid in independent directions. Apply the univariate root bound first along its s+1 rows and then across those rows. Exact evaluations of a supplied formal nonzero mark R therefore find a nonzero patch value. For a rational-complex mark, test both rational parts. This is an actual witness, stronger than a certificate that band coverage fails.

## Invoice and an optional line terminal

All support-triangle substitutions, Chebyshev sums, Gauss reduction and mesh coordinates have polynomial bit length in the written input and numerical degrees. The mesh has O(d⁴B²) nodes, each using m polynomial evaluations with polynomial input/degree cost. The patch uses O((s+1)²) evaluations of an optional mark. The thin branch lists at most 1+96d²B(s+1) lines. Total work is polynomial in the written input,m,d,s,B, plus the separately paid support calls. No numerical coordinate extent or lattice index is scanned.

A nonzero-outside-band decision on the listed lines is also paid. Parameterize each complete integer section. Isolate all real roots of the restricted P_i−1, P_i+1 and the nonzero mark (or |R|² for a complex mark), together with the section endpoints. On each open interval the strict band inequalities and mark nonvanishing have constant truth values. Exact algebraic endpoint rounding tests whether an admitted integer exists and supplies one. Test integer boundary sites separately; band-boundary roots fail their strict inequality and mark roots fail nonvanishing. Identically zero restrictions and empty sections are handled directly. This costs polynomial work per line in the numerical degrees and coefficient heights. It does not make the bounded-polynomial outcome a decision of outside-band emptiness.

The operation has no cover hypothesis. Its alternatives are a bounded polynomial, a paid thin-line inventory, or a certified actual patch outside all bands, with separate degenerate cases. A bounded polynomial may coexist with outside-band sites and gives no emptiness conclusion. The theorem does not by itself merge a coherent bank, acquire a stable Gram, or select a useful factoring parameter. Full convex-cap and complete-section hypotheses remain essential.
