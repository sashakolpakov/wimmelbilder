# Joint folded labels at slopes with a common dyadic factor

Let \(B=2^\ell\), \(\ell\ge1\), \(M=B^2\), and \(N\) be odd. On the complete canonical inverse graph \(xy=N\bmod M\) supply integer slopes \(\beta_i=Bk_i\), \(1\le i\le J\). The readings at different slopes are taken on the **same word**. Write
\[
 x=a+Bu,\quad 1\le a<B\ \text{odd},\quad 0\le u<B,\qquad
 v=[N/a]_B,\quad
 c_i=[x+Bk_i y]_M=a+B h_i,\quad h_i=[u+k_i v]_B .
\]
In the uniform word measure \(u\) is uniform and independent of \(a\), while \(a\mapsto v\) permutes the odd residues. This gives acquired joint sums beyond the single-label histogram. For fixed \(J\) the high digits \(h_i\) alone have a polynomial-bit algorithm. Including the common low digit \(a\) costs at most \(O(1+\sqrt D)\) affine charts, where
\[
       D=\frac{B}{\gcd(B,k_2-k_1,\ldots,k_J-k_1)}
\]
and \(D=1\) if all slopes agree. With only \(a\bmod A\) observed, \(2\le A\mid B\) dyadic, the chart count improves to \(O(1+\sqrt{\gcd(A,D)})\). These bounds price exact polynomial moments, and fine sums for the weight classes specified below. Constructing all charts is part of the cost. [Even-slope labels and recovery](even-slopes-and-physical-sums-on-the-dyadic-inverse-graph.md) · [Single-label polynomial banks](semiprime-recovery-2026-12-01/global-polynomial-banks-on-folded-inverse-sums.md)

## High digits and the public true-pair slice

Keep the integer variables \(u,v,h_1,\ldots,h_J\) in \([0,B)\), with \(v\) odd, and impose \(h_i-u-k_i v=0\bmod B\). This is an explicitly supplied affine lattice in a cube. Every lattice site gives one physical word by \(a=[N/v]_B,\ x=a+Bu,\ y=[N/x]_M\); conversely every word yields one site. The retained variables automatically account for the fibers of the map onto the tuple of high digits. In particular the tuple distribution is uniform on a coset of the image subgroup modulo \(B\), and its multiplicities are independent of \(N\). For two slopes with \(D>1\), the sole condition on their difference is
\[
 h_2-h_1\equiv \gcd(B,k_2-k_1)\pmod {2\gcd(B,k_2-k_1)}.
\]
Each compatible tuple has \(B/D\) physical words. Equal slopes give the diagonal with multiplicity \(B/2\).

If \(B>N\), every exact divisor pair lies on the public slice \(u=0\). On this slice \(h_i=[k_i v]_B\), so the same construction with fixed \(u\) directly prices any eligible high-digit bank there. If a bank direction had positive energy on proper true pairs, restricting to this slice keeps that energy and can only increase its fraction. Given a sampled \(v\) one can check whether it divides \(N\) and verify the word. The whole slice also contains false words. This gives a distribution on candidate divisors whose concentrations must still be proved for a successful bank.

## Retaining full labels

Given \(a\), the first high digit \(h_1\) ranges over the whole interval as \(u\) does. The other readings satisfy
\[
 h_i-h_1=(k_i-k_1)v\bmod B.
\]
Since \(B\mid D(k_i-k_1)\), these differences use only \(v_D=[N/a]_D\). For \(D>1\), put \(S=2^{\lceil(\log_2D)/2\rceil}\). Enumerate odd \(0<a_0<S\) and write \(a=a_0+Sz\). As \(S^2=0\bmod D\), throughout this progression
\[
 v_D=\eta+\sigma z\bmod D,\qquad
 \eta=[Na_0^{-1}]_D,\quad \sigma=[-NSa_0^{-2}]_D .
\]
Thus the variables \(z,h_1,\ldots,h_J\) satisfy the affine inequalities \(1\le a_0+Sz<B,\ 0\le h_i<B\) and the linear congruences
\[
              h_i-h_1=(k_i-k_1)(\eta+\sigma z)\pmod B,\quad 2\le i\le J .
\]
Each admitted tuple corresponds to exactly one original word: \(a,h_1\) give \(v=[N/a]_B\), \(u=[h_1-k_1v]_B\) and then \(x,y\). These charts are disjoint. For \(D=1\) use the single odd-\(a\) progression and the equations \(h_i=h_1\). On each chart the full readings \(c_i=a+B h_i\) are ordinary affine polynomials.

The slice \(u=0\) can also be imposed with full low-digit information by adjoining slope \(k_0=0\), whose high digit equals \(u\), then setting that digit to zero. Here the relevant denominator is \(D_0=B/\gcd(B,k_1,\ldots,k_J)\). It can exceed \(D\), even for a single slope.

## Partial precision of the common low digit

Put \(\widehat a=[a]_A\), \(G=\gcd(A,D)\). For \(D\ge2\) keep \(v_D\) as an odd integer coordinate \(1\le v_D<D\). The compatible pairs \(\widehat a,v_D\) are exactly those satisfying \(\widehat a v_D=N\bmod G\). Indeed the two nested congruences on \(a\) are \(a=\widehat a\bmod A\) and \(a=N/v_D\bmod D\). They agree modulo \(G\), and every compatible pair has exactly \(B/\max(A,D)\) odd lifts. For each lift and \(h_1\), the preceding inverse map gives the word. In the chart impose \(h_i-h_1=(k_i-k_1)v_D\bmod B\) at every slope. Only the one inverse congruence modulo \(G\) remains. Enumerate the odd \(\widehat a\) base classes at stride \(2^{\lceil(\log_2G)/2\rceil}\) and linearize the inverse modulo \(G\) as above, now constraining \(v_D\) just modulo \(G\). All other conditions are affine. Multiplying each chart sum by the known lift count accounts for every physical word. At \(D=1\), no \(v_D\) is needed, \(h_i=h_1\), and every odd \(\widehat a\) has \(B/A\) lifts. Taking \(A=2\) discards all useful low-digit information and recovers the high-digit cost.

The eligible inputs in this version depend on \(\widehat a,h_1,\ldots,h_J\), not on unobserved bits of \(a\). A site sampled with its multiplicity can be turned into a uniform physical lift by filling the unprescribed bits of the corresponding residue class and then using \(a,h_1\). No numerical-size fiber is enumerated.

## Bit costs and eligible weights

Linear congruences in the displayed bounded regions can be put in affine lattice coordinates by Smith or Hermite normal form, with polynomial input-bit work. Their right-hand sides, substitution maps and bounds have polynomial bit height. In fixed dimension the exact sum of any written polynomial costs polynomial bit work in its coefficient heights, numerical degree and the domain description. This gives joint moments, including products of features at different slopes. [Polynomial lattice sums in fixed dimension, Lemma 3.1](https://www.math.ucdavis.edu/~deloera/RECENT_WORK/fptasNLIP.pdf#page=3)

Fine relative sums and polynomial Grams apply, for example, to positive quasiconcave polynomial reciprocal powers, positive quasiconvex polynomial powers, exponentials of quasiconvex polynomials and the certified mixed-logarithm class on each chart. The binary power parameters enter through their bit lengths. Here the fixed-dimensional extension of the polygon proof is needed: triangulate in dimension \(n\le J+3\); on each face a largest barycentric coordinate is at least \(1/(n+1)\). Use semiaxes \(c_i/[4(n+1)]\) for the others and a bin ratio \(1+\rho/[16(n+1)]\) for the acquired complex radius \(\rho\). The box stays in the simplex and all bin displacements are at most half the complex radii. One-sided polarization on each real diameter still gives the complex estimate. For mixed weights the acquired factor regularity radius must refer to these padded boxes in dimension \(n\). The quasiconcave-factor proof is dimension independent on a real unit box; for the Bernstein certificate the chosen semiaxes bound every barycentric relative variation, including the dependent coordinate, by the complex radius. A separately supplied radius must satisfy that same condition in the dimension used. A rectangular Taylor series has at most \((T+1)^n\) retained monomials, its tail at half-radius is at most \(n2^n2^{-T}\) times the bound, and total degree \(nT\) suffices for the jets. The support hull of a nonzero polynomial mark is discovered by binning \(n+1\) barycentric coordinates at ratio \(1+1/(d_{\rm mark}+1)\); one of the \(d_{\rm mark}+1\) forward extrapolations of two sites in a common cell retains a nonzero mark. This recovers all extreme marked sites using polynomially many cells for fixed \(n\). These steps supply the same vertex scale and pivot Gram construction as in dimension two. Finite input triangulations, part ownership, regularity certificates and the total number of charts must be charged. [One-sided polynomial bounds and scientific output](fine-polygon-sums-from-one-sided-polynomial-bounds.md) · [Mixed weights and their regularity conditions](mixed-log-gradients-and-fine-polygon-sums.md)

For a positive scalar law, successive clipping of chart coordinates and comparison with certified masses gives exact normalized sampling in expected polynomial precision per decision. In the Gram construction one uses the *same global pivot frame across charts*. Additively accurate normalized entries then sum over chart clips, and their leverage masses can be sampled by an ordered cumulative distribution over the charts and their fixed-dimensional lattice sites. The number of possible thresholds has polynomial logarithm in the written input and \(J\). A uniform random comparison therefore needs only polynomial expected precision by a union bound over those thresholds. Work includes the chart count and polynomial factors for fixed \(J\); arbitrary joint real weights need their own summation source.

There is also a variable-\(J\) alternative for full labels and modest \(D\). Enumerate the \(O(1+D)\) odd classes of \(a\bmod D\) (one progression when \(D=1\)). The shifts \(s_i=[(k_i-k_1)v_D]_B\) are then known constants. As \(h_1\) varies, \(h_i=[h_1+s_i]_B\) changes affine formula at most once. Sorting the \(J\) breakpoints gives \(O(J+1)\) disjoint intervals and a two-dimensional lattice rectangle for each. The cost is \(O((1+D)(J+1))\) planar charts times the actual per-chart polynomial invoice. Thus many written slopes whose differences have small common denominator can be measured jointly without a fixed-\(J\) assumption, when the supplied polynomials remain affordable after substitution. None of these sums constructs a bank whose true words carry the necessary fraction on every input.
