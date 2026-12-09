# Dyadic lattice trees and full binary Hurwitz frames

9 December 2026. Publication manuscript. This gives a polynomial-bit exact sampler for the dyadic maximal-isotropic component of EVERY positive binary integral Hurwitz Gram matrix. Combined with the frozen odd-component supplier, it acquires the full uniform two-row Hurwitz frame law for arbitrary determinant, with an explicit equal-point raw ticket. No determinant factorization, numerical dyadic enumeration, physical Lipschitz assertion, or factor-readout probability is assumed. No arithmetic experiment was used.

The odd-component dependency is [Full two-row Hurwitz frames with odd determinant](full-two-row-hurwitz-frames-with-odd-determinant.md),14743 bytes,SHA256 `7050d7dc4e1b082ff5d06b73b9ed16b75a7df366c94b1c63e063a736e384900c`. The diagonal dyadic graph sampler is already acquired in [the small-first-norm source](two-row-hurwitz-frames-with-a-small-first-norm.md),15135 bytes,SHA256 `ccb0c621933a6e13f56d69c89af0ca5e831b0e5962eb1bb79cf604dac8f831c0`. The new step replaces that source's numerical inventory for a scaled primitive even block by a literal finite lattice walk. Frozen sources are unchanged.

Throughout, O is the Hurwitz order, Pi=1+i, and h is a positive binary quaternion Hermitian form with right-module conventions. In the local proof D_2 is the quaternion division algebra over Q_2, O_2 its valuation ring, and O_2/Pi O_2=F_4. Right multiplication by Pi preserves right lattices because Pi normalizes O_2. Its norm is2, conjugation induces Frobenius on F_4, and every right ideal of O_2 is a power of Pi. All actual algorithmic lattices below are finite rational/HNF objects; no infinite2-adic vector is output.

## 1. The ambient division-lattice tree and its fixed subtree

Consider rank-two right O_2-lattices modulo the equivalence L~L Pi^j. Two classes are adjacent when representatives satisfy

    L Pi strictly contained in K strictly contained in L,
    |L/K|=|K/L Pi|=4.                                  (1)

This is the ordinary division-DVR lattice tree, which has degree5. Here is the elementary reason, to distinguish it from the unitary subtree we actually use. Row and column elimination at a least-valuation pivot gives elementary divisors for any pair of lattices. After the unique scaling that puts K inside a fixed L but not inside L Pi, the relative exponents are(0,d),d>=0. The quotient L/K is cyclic of length d. For d>0 its unique neighbor one step closer to L is K+L Pi^(d-1); all other neighbors are one step farther. This proves connectedness and absence of cycles by induction on d. The neighbors at L are precisely the five F_4-lines of L/L Pi. The same elimination proof works for the noncommutative valuation ring because all its one-sided ideals are powers of Pi and pivots have inverses in D_2.

Hermitian duality L-->L# is an isometric involution on this tree. It reverses inclusions and

    (L Pi^j)#=L# Pi^(-j),                              (2)

where a conjugate Pi gives the same lattice, differing by a unit. The fixed-vertex set is nonempty and is a connected convex subtree: the unique path between two fixed vertices is fixed pointwise. Nonemptiness follows, for example, from a self-dual lattice in the binary Hermitian space, supplied by the existing rank-two realization/standardization theorem. Thus no fixed edge is inverted. A fixed class has a unique representative of one of the two types

    type0: L#=L;
    type1: K#=K Pi^(-1).                               (3)

Indeed if L#=L Pi^j, scaling changes j by an even integer. These are actual normalized lattices, not an assertion that the entire degree5 tree is unitary.

A type0 lattice L has exactly THREE neighbors in the fixed subtree. The possible K in(1) correspond to lines in L/L Pi. The reduction of h is a nondegenerate Hermitian form on F_4^2; precisely three lines are isotropic. For these and only these lines, h(K,K) is contained in Pi O_2, and duality plus indices gives K#=K Pi^(-1).

A type1 lattice K has exactly FIVE neighbors in the fixed subtree. They are the intermediate lattices

    K contained in L contained in K Pi^(-1), |L/K|=4.  (4)

The quotient K Pi^(-1)/K is F_4^2. Since h(K,K) is contained in Pi O_2, every vector of K has even integral norm. Every vector of K Pi^(-1) therefore has integral norm. Each of the five cyclic O_2-submodules in this quotient is isotropic: the pairing on the span of one vector consists of its integral scalar norm multiplied on the left and right by integral quaternions. Its cardinality4 is the square root of the perfect discriminant cardinality16, so the lifted lattice L is self-dual. Equivalently the quotient pairing, after multiplying by Pi, is a perfect alternating F_4-pairing; no Hermitian three-line count is used at this vertex.

Consequently the actual normalized lattice graph is a biregular tree of valencies3 and5. This is consistent with the quaternionic rank-one tree described by Choucroun, [Analyse harmonique des groupes d'automorphismes d'arbres de Bruhat-Tits](https://www.numdam.org/item/MSMF_1994_2_58__1_0/),printed page37,type(q^2,q). The finite lattice proof above supplies the algorithmic interpretation needed here, rather than importing a sampler from that description.

## 2. Exact containment balls

Let K be type1. For a self-dual L, take its two elementary-divisor exponents relative to K. Their sum is-1: K has index4 in a self-dual neighbor, and every self-dual lattice has the same covolume. Write the exponents in increasing order. Thus for a unique j>=0 they are

    (-j-1,j), and distance(K,L)=2j+1.                  (5)

In particular, for S=K Pi^t,

    S contained in L  if and only if  j<=t.             (6)

The implication uses the ACTUAL lattices: in an elementary-divisor basis containment is exactly the upper-exponent inequality j<=t. It is not inferred from a total count. Since the fixed subtree is convex in the ambient lattice tree, the distance in(5) is also its own graph distance.

The self-dual vertices at distance2j+1 from K number

    5 times8^j.                                        (7)

There are five first choices; thereafter a nonbacktracking path has two forward choices at each type0 vertex and four at each type1 vertex. The path to each endpoint is unique. Therefore the total number of self-dual overlattices of K Pi^t is the explicit integer

    Z_even(t)=5 sum_(j=0)^t 8^j
              =5(8^(t+1)-1)/7.                       (8)

There is a parallel check around a type0 L_0. Relative self-dual exponents are(-j,j), so the self-dual lattices containing L_0 Pi^t are exactly the even-distance ball of radius2t. Its counts are1 at distance0 and12 times8^(j-1) at distance2j,j>=1. Their sum is(12 times8^t-5)/7, matching the already acquired diagonal finite-module count. Unequal diagonal exponents will continue to use that prior sampler; no additional ball assertion is required for them.

## 3. A literal uniform walk with finite precision

For the ball in(6), first draw j in0,...,t with probabilities proportional to the known integers5 times8^j. Take a uniform first edge among the five choices from K. At each subsequent vertex choose uniformly among its fixed neighbors except the preceding vertex, for2j further edges. By(7), conditional on j every endpoint has probability1/(5 times8^j); hence the final endpoint is exactly uniform over ALL self-dual lattices containing S.

All neighbors are acquired, not treated as a group-action oracle. Represent a right lattice by an integer HNF in a written rational basis. Quotients in(1) and(4) have only16 elements. Enumerate their five O-stable subgroups of size4 using the right Hurwitz action. At a type0 vertex keep the three isotropic choices; at a type1 vertex all five choices pass. Lift by HNF. The preceding lattice is removed by exact HNF equality. This is constant-size finite enumeration per edge.

Only the local2-primary component is being changed. It can be represented globally by requiring the lattice outside2 to agree with the given S. Multiplication by Pi is a unit operation at every odd prime. Every neighbor has an explicit lift whose denominator is a power of2; finite quotient computations and inverse images keep the other localizations unchanged. Integrality tests are2-adic divisibility tests on rational numbers with written denominators, or exact discriminant-pairing tests on the2-primary component. No factorization of odd denominators is needed.

There are at most2t+1 edges. Each changes an index by4, so a global HNF has denominator valuation and entry bit length at most the input height plus O(t). Fixed-rank normal forms therefore give polynomial total bit work. Choosing the shell weights in(8) needs O(t) written entries, all with O(t) bits; exact integer categorical sampling is paid. The output is the actual maximal-isotropic subgroup L/S of the input discriminant module. Its isotropy, size and source-coordinate inclusion may be checked again by HNF. Unique paths, not stationarity or an unproved mixing estimate, give uniformity.

## 4. Every dyadic binary input

For G=[[A,q],[conjugate(q),B]] put delta=AB-|q|^2>0 and let c be its central Hurwitz content. Compute t=v_2(c) and G_0=G/2^t. This is finite gcd/division arithmetic. The usual bounded residue test gives two possibilities.

If G_0 has an odd-norm vector, a unit pivot and local elimination diagonalize the2-primary form with exponents t and E-t, where E=v_2(delta)>=2t. The already acquired two-plane graph sampler uses residual exponents0,...,t and exact weights H_2(j), where H_2(0)=1 and H_2(j)=12 times8^(j-1) for j>=1. It is polynomial-bit even for large t, and its total count is

    Z_2=(12 times8^t-5)/7.                              (9)

The unit pivot can be found by inspecting O/2O: either a diagonal is odd, or the perfect trace pairing of a unit cross entry supplies a tested vector(1,z) of odd norm. The finite local norm-one torsors in the prior source already include all dyadic lift precision.

Otherwise the primitive block G_0 has even diagonals and q_0 in Pi O minus2O. Hence v_2(det G_0)=1 and E=2t+1. In the input Hermitian space set

    K=S Pi^(-t), S=O^2 with Gram G.                    (10)

Its Gram is Pi^t G_0 Pi^(-t). Conjugation by Pi^t preserves O_2 and its valuation ideals, so it preserves the primitive-even type; it need not be conjugation by an O_2 unit. Consequently K is type1: K#=K Pi^(-1) locally at2. Concretely its Gram entries are divisible by Pi and the determinant has valuation one, which forces precisely that dual relation by the inverse matrix. The desired2-primary self-dual overlattices contain S=K Pi^t. Sections1--3 therefore give their complete uniform law and exact count

    Z_2=5(8^(t+1)-1)/7.                                (11)

This removes the numerical2^(2t+1) HNF inventory. For t=0 it returns exactly the five maximal isotropic F_4-lines of the primitive even block; it does not replace them by three lines. All statements use the actual Gram and its source coordinates, so no canonical-glue preservation is assumed from an unrelated alignment.

## 5. Full frame sampler and common point ticket

Write delta=2^E d with d odd. The odd-primary discriminant has order d^4 and at most two right-O generators. Apply Sections1--4 of the frozen odd source directly to that finite component: its factor-free Morita chart and alternating Smith algorithm acquire cyclic orders a|b with ab=d, and the full odd maximal-isotropic law. Those steps only use the component pairing, so they do not require the original whole determinant to be odd. Put L_a=bitlen(a),L_b=bitlen(b),both at least1.

Independently select the uniform dyadic module by Section4. CRT combines the two into the uniform maximal isotropic module of the whole discriminant. Lift to a unimodular overlattice, standardize in fixed quaternion rank two, and choose a uniform one of1152 ambient automorphisms, exactly as in the frozen source. Every frame has one unique overlattice and1152 distinct ambient images. Thus this is the normalized uniform law on

    F_2(G)={C in O^(2 by2): C* C=G}                    (12)

for EVERY positive binary integral Hurwitz G, including all nonprimitive strata, in expected polynomial bit cost.

The raw version makes one odd-component harmonic attempt and, on success, the uniform dyadic and ambient choices. Every frame has exactly the written one-attempt probability

    1/[1152 Z_2 L_a^2 L_b a^2 b].                      (13)

The total attempt success remains at least1/(2 L_a^2 L_b), because the dyadic selector is normalized. Z_2 is the explicitly computed integer(9) or(11), with O(bitlen G) bits. This gives an acquired count scale, actual final point and full normalized law without evaluating the unknown odd divisor sums.

The source refreshes both columns of a two-row block. It does not infer the normalized law with one arbitrary large first column prescribed, simultaneous physical Lipschitz output, a useful component change, or a factoring success probability. A state-dependent final physical map has its actual pushforward law, not an automatically inherited native distribution.

Review receipt: author, ROOT and independent primary-supplier whole reads passed the complete13342-byte draft, SHA2565c7af627c27dd00dd6cbc7a31de87d83466b5d8e68d424fa202d2e9a58361201. The independent reader also read the entire14743-byte odd source and15135-byte small-first-norm source. No mathematical correction was required. Publication changes only the opening status and this receipt. The complete final bytes were read back and local dependency links checked; the odd predecessor remains frozen.
