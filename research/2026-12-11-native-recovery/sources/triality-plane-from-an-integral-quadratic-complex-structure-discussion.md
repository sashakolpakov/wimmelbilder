# An acquired triality plane from an integral quadratic complex structure

LOCAL static continuation. Supply an integral skew matrix Γ in M₈(Z), with Γ²=−nI₈ and n>0. The [rank-seven gluing source](/tmp/rank-seven-gluing-of-free-native-hermitian-shapes-discussion.md) supplies precisely such a matrix, retaining the original rank-three native Hermitian lattice. The construction here produces an actual integral binary plane in polynomial bit work. It does not assert that this plane gives a useful private-class relation, or that its ideal class is random.

## Fixed rational half-spin maps

Use the ordinary rational octonion algebra with its standard orthonormal basis 1,e₁,…,e₇ and integral signed multiplication table. This can be defined once by Cayley–Dickson doubling of the Hamilton quaternions. Let Cᵢ be the 8-by-8 matrix of left multiplication by eᵢ. Alternativity, polarized in the first two arguments, gives

    Cᵢᵗ=−Cᵢ,       CᵢCⱼ+CⱼCᵢ=−2δᵢⱼI.                (1)

These are fixed integral signed permutation matrices. Put E_ab=e_ab−e_ba, with indices 0,…,7. Define two rational Lie-algebra representations by

    ρ±(E₀ᵢ)=±Cᵢ/2,       ρ±(Eᵢⱼ)=−CᵢCⱼ/2, i<j.       (2)

The commutator relations follow directly from (1); for example [E₀ᵢ,E₀ⱼ]=−Eᵢⱼ. These are the two half-spin representations of the compact rational eight-dimensional quadratic space. The Clifford normalization and explicit half-integral triality maps also appear in [Knus–Parimala–Sridharan, On generic triality, §§2–4, Example 2.3 and table (9)](https://www.math.uni-bielefeld.de/lag/man/055.pdf). Formula (2), rather than a transcribed 28-entry table, fixes the algorithm and its signs.

Compute A±=2ρ±(Γ). Both are integral skew matrices, with entries fixed signed sums of entries of Γ. Exactly one has rank two. Indeed, in a real oriented orthogonal Cartan chart Γ has four rotation parameters λⱼ=±√n. The half-spin weights are (i/2)Σⱼεⱼλⱼ, with the two parities of the εⱼ. One parity has values +2i√n, −2i√n and six zeros; the other has four copies each of +i√n and −i√n. Therefore the two integer matrices have respectively

    rank A=2,  A³=−16n A;       A_other²=−4nI₈.        (3)

Select A by exact rank. No square root of n, spin-group lift of a numerical change of basis, or unknown-prime calculation is performed. The Cartan chart proves (3); it is not an algorithmic subroutine.

## The exact integral binary output

Compute the saturated plane P=(image_Q A) intersect Z⁸ by HNF/SNF, and choose an oriented integral basis a,b. The alternating matrix A is a rational scalar multiple of a bᵗ−b aᵗ. Since P is saturated, the gcd of the two-by-two minors of its basis matrix is one. It follows that, after possibly reversing the basis orientation,

    A=c(a bᵗ−b aᵗ),       c=gcd of the entries of A>0.  (4)

This is an equality of the actual written matrices. On its nonzero image the square of the right side is −c² det(G_P), where

    G_P=[[a·a,a·b],[a·b,b·b]].

Consequently

    c² det(G_P)=16n.                                  (5)

All HNF ranks are fixed and all entries have polynomial bit size in log n and the supplied matrix. In fact ΓΓᵗ=nI bounds every input entry by √n. Thus this is a deterministic polynomial-bit compiler from Γ to a,b,c and their exact positive binary Gram.

For squarefree n, c has no odd prime factor and c∈{1,2,4}; hence det(G_P) is one of 16n,4n,n. For arbitrary n, equation (5) remains exact. A proper gcd of c with the odd input supplies a verified factor, but no useful gcd probability is asserted. Content and conductor corrections for the binary form must still be retained: the native quadratic label cannot be identified merely by looking at its rational determinant.

At odd primes the plane has an acquired action of θ=√−n: on P_Q take θ=A/4. Equation (3) gives θ²=−n on this plane. The lattice P+θP is θ-stable, and differs from P only at two. It is an explicit rank-one O=Z[θ] lattice in the rational quadratic line. A rational K-coordinate chart, its multiplier order, and the resulting quadratic ideal are obtainable by fixed-dimensional linear algebra and HNF. In the squarefree native case n=2M the order O is maximal. For nonmaximal orders one must retain the existing factor-or-invertibility check; this paragraph does not presume a DVR at a conductor prime.

## A synchronized finite ruling, not a local selector

There is a useful scope check independent of triality. Put ε=Pf(Γ)/n², so ε=±1. Identifying Γ with its alternating two-form, one has the exact identity

    *(Γ wedge Γ)=ε(Γ wedge Γ).                         (6)

This follows in the same oriented Cartan chart: complementary pairs of rotation parameters differ by the common product sign ε. It is then a rational tensor identity in the original coordinates. If Γ has Smith form (1,1,1,1,n,n,n,n), as in the strengthened gluing source, its reduction at every odd p|n has rank four. Its nonzero exterior square spans the fourth exterior power of image(Γ mod p). This image is maximal isotropic, and (6) fixes its ruling by the SAME sign ε at all input primes. Comparison with a reference having one global ruling sign therefore gives a constant relative sign. For an arbitrary written reference, the relative bits are precisely its existing ruling bits multiplied by ε; a mixed reference may already encode a factor. This is an exact statement, not an estimate for an uncomputed distribution.

## The class question retained by the compiler

The source retains a free O-module and an explicit determinant trivialization through its native rank-three shape and the gluing. The associated pure-spinor determinant relation is the relevant next arithmetic comparison. Freeness of a maximal isotropic module by itself must not be silently promoted to a specified principal generator of its half-spinor line: a square-root ambiguity can lie in Pic(O)[2], and dyadic lattice corrections remain in the concrete plane above. This note does not use an unproved class identity as a factoring step.

If a subsequent exact comparison certifies that the output ideal is an ambiguous class, ordinary binary-form reduction can inspect that class with polynomial bit work. The missing question would then be its actual rule or distribution under the public carrier and gluing choices. Neither its being a square root of a principal determinant nor the existence of nontrivial ambiguous classes proves productive incidence. The current acquired output is the explicit plane (4)–(5), its quadratic action, and the synchronized-ruling identity (6).

The triality proposal and determinant-incidence caution were developed with ROOT; the native supplier supplied the strengthened Smith and free-module information. No arithmetic experiments, executable mathematical tests, archive changes or Git operations are used.
