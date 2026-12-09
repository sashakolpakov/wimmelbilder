# Full two-row Hurwitz frames from central content

9 December 2026. Publication manuscript. A positive binary integral Hurwitz Gram matrix G admits an exact uniform sampler on all two-row frames C with C* C=G at expected cost c^O(1) polynomial in the written bits, where c is the CENTRAL content of G. Every centrally primitive input therefore has a polynomial-bit full-frame supplier, even with unfactored determinant and noncyclic dyadic discriminant. No factor-readout probability is inferred. No arithmetic experiment was used.

This refines [Two-row Hurwitz frames with a small first norm](two-row-hurwitz-frames-with-a-small-first-norm.md),15135 bytes, SHA256 `ccb0c621933a6e13f56d69c89af0ca5e831b0e5962eb1bb79cf604dac8f831c0`. That source remains unchanged. Its finite two-plane sampler, dyadic enumeration, uniform overlattice-to-frame map, and final point coin are reused with a smaller exceptional-prime set.

Write

    G=[[A,q],[conjugate(q),B]], delta=AB-|q|^2>0,
    c=gcd(A,B,the four Z-coordinates of q in a Hurwitz basis). (1)

Equivalently c is the largest positive integer with G/c integral over O. This means q in cO, not divisibility of possibly half-integral ordinary real coordinates. It is basis-independent and computed by ordinary integer gcds.

## 1. The exceptional local exponents

At an odd prime p remove p^a with a=v_p(c). The remaining primitive binary Hermitian form has a unit-norm vector. If a diagonal is a unit, use its axis. Otherwise the nonzero cross entry and perfect odd-prime quaternion trace pairing give a vector(1,t) of unit norm, as in the predecessor. Eliminate the cross term by the unit inverse to get

    G locally equivalent to <p^a u> perpendicular <p^b v>,
    a=v_p(c), b=v_p(delta)-a>=a, u,v units.               (2)

An invertible integral basis change preserves central content, so the first exponent is exactly a. Hence every odd prime not dividing c has a cyclic discriminant component, including primes at which A itself is not a unit. A first-coordinate pivot is unnecessary.

At2 put t=v_2(c) and divide G by2^t. If the primitive form has an odd-norm vector, it diagonalizes with smaller exponent t; the predecessor's two-plane sampler handles every larger exponent at polynomial bit cost. Otherwise both diagonals are even and the cross entry is in Pi O minus2O, Pi=1+i. Then

    v_2(delta)=2t+1, delta_2=2^(2t+1)<=2c^2.             (3)

The exceptional dyadic discriminant is within the numerical c budget. Its fixed-rank HNF enumeration costs c^O(1) polynomial bit work. For c=1 this component has order16, a bounded finite calculation; it is not assumed cyclic.

## 2. The unfactored cyclic remainder

Factor ONLY c by trial division if needed, at numerical cost c^O(1). Obtain the full valuations in delta of those known odd primes, and separate its power of2. Let d be the remaining factor, so gcd(d,2c)=1. Leave d unfactored.

Smith/Hermite arithmetic splits D(S)=S#/S into these coprime components, where S=O^2 has Gram G. By(2), the good component D_d is cyclic O/dO. This is also verified by the frozen factor-free test: its additive Smith type is four copies of d. Odd-prime Morita equivalence identifies that type with the stated right-module type.

For d>1 acquire a generator v of D_d by uniform class sampling and the exact HNF test that its right-O span has cardinality d^4. At each prime the success probability is the matrix-unit probability(1-1/p)(1-1/p^2); their product is bounded below by an inverse polynomial in log(d+2). Thus expected generator cost is polynomial-bit without factoring d. Its norm has a written unit numerator modulo d because the pairing is perfect. It need not be normalized to A. For d=1 the component is trivial.

The existing cyclic saturation construction samples a uniform maximal isotropic module in D_d from a uniform Hurwitz quaternion of norm d. There are exactly sigma(d) labels, each with24 unit fibers. This is independent of the generator's particular unit norm numerator and does not evaluate sigma(d).

At each known odd p dividing c use the exact two-plane count and sampler with exponents(2). Handle the dyadic part by its diagonal sampler or bounded enumeration(3). Independent local choices, joined by CRT, give exactly the uniform law on ALL self-dual isotropic right-O submodules of D(S), including every nonprimitive stratum.

## 3. Full frames and a raw ticket

Let K be the product of the computed counts on the known exceptional components; an absent component contributes1. Form the selected unimodular overlattice S', standardize it in fixed quaternionic rank two, and apply a uniform ambient automorphism to the original two columns. The1152-element ambient group acts freely on a full-rank ordered pair, and each frame determines S'. Therefore

    #F_2(G)=1152 K sigma(d), C uniform on F_2(G),          (4)

with expected work

    c^O(1) poly(written bit length of G).                 (5)

K is computed and has polynomial bit length. No numerical delta inventory or factorization occurs. In particular c=1 supplies every centrally primitive positive input in polynomial bits, including the primitive even dyadic exception.

For a raw ticket put L=bitlen(d)>=1. Draw j uniformly from0,...,L-1 and n uniformly from[2^j,2^(j+1)); require n|d and accept with probability2^j/n. This coin has exact probability sigma(d)/(Ld). Following it by(4) gives every particular frame the same one-attempt mass

    1/(1152 K L d),                                      (6)

with total success at least1/L. At d=1 the coin is certain. This is a written denominator and actual final-point output, not a count-only assertion.

The fixed-first-column conditional is unchanged in scope. The earlier constrained-shell invoice depends on that column's numerical norm, not merely on c. Small central content does not make rejection to an arbitrary fixed column free. A block refresh in a larger frame has the stated conditional law when BOTH columns of the two-row block may change.

Review receipt: author, ROOT and independent primary-supplier whole reads passed the complete6163-byte draft, SHA25659789c30d1afae10855463ed226290b234105fc39d7859552ae6fc60ae0f63b5. The independent reader also read the entire frozen15135-byte predecessor. Publication changes only the opening status and this receipt. The complete final bytes were read back and the workspace dependency checked. The frozen predecessor remains unchanged.
