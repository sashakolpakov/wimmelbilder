# Independent finite controls for translated Kummer signs and native Frobenius

Frozen protocol, 2026-12-12. These are exact finite algebraic controls for a
research discussion. They do not acquire an unknown native-prime sign, implement
the formal elliptic sampler, or establish a factoring running time.

## Inputs and separation of roles

All tested fields and curves are public fixtures. The curve is
`E: y^2 = x^3 - 34^2 x`, separately over the prime fields 59 and 79. All curve
points will be enumerated from the displayed equation, including infinity.
The three rational nonzero 2-torsion points have abscissas 0, 34 and -34 modulo
the field prime. No search for a favorable curve or replacement fixture follows
the results.

For a torsion point with abscissa e, the extended Kummer value is x(P)-e away
from P=O and P=(e,0), is 1 at O, and is the product of e minus the other two
torsion abscissas at (e,0). Its quadratic sign is always +1 or -1. Special
values are part of the experiment; ordinary character zero at a torsion point
is not silently used as this extended value.

## Prespecified checks

1. Exhaustively test the elliptic group formula and enumerate all doubles.
   For each of the three torsion coordinates and every pair P,Q, check the
   exact sign identity delta(P+Q)=delta(P)delta(Q). Equivalently the matrix
   indexed by P and the translation Q is the nonzero outer product of one
   sign vector with itself and has rational rank one. Record point counts,
   special values, sign populations, all matrix-entry counts and the joint
   three-coordinate image and kernel. Compare that kernel to the set of
   doubles. Record arithmetic translation signs separately from the common
   geometric squareclass.
2. Compare n=77,a=2 in the quadratic algebra (Z/77)[T]/(T^2-2). Compute the
   native character signs independently over 7 and 11, CRT their coefficient,
   and compare with the ordinary public power a^((77-1)/2). Verify the native
   coefficient gives a well-defined algebra automorphism and a proper gcd,
   while the ordinary power does not satisfy the same quadratic substitution
   identity. Check its actual T^77 and (1+T)^77 powers by pair arithmetic.
   This explicitly uses the known factors only as a reference; it is not a
   method for producing the CRT Frobenius from the bare input.
3. As a dimension sanity check only, for k=0,...,8 list the monomial basis of
   Sym^k of a two-dimensional space and the subbasis fixed by the explicitly
   specified involution (X,Y)->(X,-Y). Check dimensions k+1 and floor(k/2)+1.
   Also record that symmetric powers of a one-dimensional Kummer fiber still
   have dimension one. No claim about a different Frobenius-invariant space
   will be inferred from this combinatorial check.

The checker uses only the Python standard library, exact integers, modular
arithmetic and rational fractions if needed. It will print deterministic JSON.
After the first run, a fresh replay must agree byte for byte. The final receipt
will report any failed or narrowed claim and will distinguish finite evidence
from the associated general mathematical argument. Source, protocol and output
are public-clear for the parent-authorized discussion archive.
