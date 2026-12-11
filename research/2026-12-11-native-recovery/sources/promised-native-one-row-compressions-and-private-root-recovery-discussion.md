# Promised native one-row compressions and private-root recovery

This LOCAL static companion to [the two-row norm source](/tmp/shared-norm-lifts-in-two-quaternion-rows-and-the-pure-compression-condition-discussion.md), frozen at 7023 bytes / SHA256 18b2f6243837571ad6b7579acb2b82c31594294a08080c9921d047a40ee75f8b, removes its existence objection on a specified input family. ROOT proposed the promise and two-call comparison; the ramified-sector co-reader independently checked the native roots, height argument and conditional signs. The result is a promised-source receiver, not an algorithm for the compression.

## 1. Promised input and private targets

Keep the written Hamilton order O=Z+w(Z^3), pure Gram G of Smith type (1,N,N), determinant N^2, and rational pure space promised isometric to I_3. Remove factors two and three and exact prime powers before the comparison. Suppose additionally that the acquired etale native quotient E is SPLIT at every prime power dividing N. No splitting isomorphism or idempotent is supplied.

A written unit-pivot chart, or a proper factor exit, gives

    G=diag(c,0,0) mod N,

with c a unit. The trace-zero generator eta of E then satisfies eta^2=-c, so the splitting promise says that -c has a unit square root modulo the FULL N. The algorithm does not request that root.

Privately draw a uniform unit r modulo N and require 1-r^2 to be a unit. A proper gcd may exit; the completed law rejects every nonunit. At each p at least five, only two of the p-1 unit residues are excluded, so the product rejection cost is polynomial in log N. Publish the least positive integer b satisfying

    b=-r^2 mod N,       b=1 mod 8,

and put a=b+1. Thus b<8N, both a and b are positive native units, and all target heights are logarithmic in N. Conditional on b, the private r is uniform over all roots of -b modulo N: the rejection depends only on r^2 and the CRT lift is a deterministic function of that square. Its local signs are independent uniform.

Use the already acquired native unit norm lift to make the actual public H^2 pair A=(1,gamma),B=(0,gamma), Nm(gamma)=b. This is a factor-or-pair operation depending only on the public b and fresh public randomness. It preserves the private conditional signs. The exact real Gram is [[b+1,b],[b,b]].

## 2. Existence and polynomial height do not supply the witness

Every target just described has a native-integral pure norm-b representation EXISTENTIALLY. First b=1 modulo eight is representable by three integer squares, so the I_3 promise implies that the rational form

    Q(x,Y)=x^t Gx-bY^2

is isotropic. This uses only the existence assertion of the three-square theorem, not a supplied isometry or a supplied representation. See [Pollack, Theorem 4.9](https://www.pollack-math.net/NABDofficial.pdf#page=147).

Second, the split-E promise gives a root rho^2=-c modulo N. With this proof-only root, z=r/rho satisfies c z^2=b. In the written unit chart, (z,0,0,1) is a smooth isotropic target modulo N; its Y derivative is the unit -2b. Thus there is a native-integral affine local point at every input prime power.

The height promise is polynomial as well. Cassels' small-zero theorem supplies, for the isotropic integral four-variable form Q, an EXISTENTIAL nonzero integer zero whose coordinate logarithms are O(log(2+max|G_ij|)+log N). The fixed-rank coefficient exponent suffices here. The theorem is stated explicitly in [Pfister's introduction](https://pdfs.semanticscholar.org/a53a/595b2dbe19ba1896087b323b61a0bd999157.pdf#page=1), crediting [Cassels' original result](https://doi.org/10.1017/S0305004100030188). Positivity of G forces Y nonzero.

Apply, only for this existence and height proof, the rank-at-least-three smooth-target repair in [the congruence source](/tmp/ramified-congruence-conditions-on-binary-hermitian-unit-vectors-discussion.md) to that zero and the proof-only target. The form has rank four and the target is smooth, so the required target precision is exactly N. Its fixed-rank height bound produces an isotropic point whose Y coordinate is a native unit, with the same linear logarithmic bound up to an absolute constant. Dividing by Y gives a pure representation in O_p at every p dividing N.

Neither the Cassels zero nor rho is acquired by this argument. Using a constructive repair with EXISTENTIALLY supplied inputs proves existence of a bounded witness; it does not execute that repair on missing inputs. Equivalently, ordinary quadric weak approximation explains existence, while the small-zero-plus-repair argument gives the explicit height bound. Consequently one-row native compressions of these actual H^2 pairs are always promised to exist with polynomial-bit output.

## 3. Two public compressions recover an original private word

Suppose a proposed contractor, on each of these public promised inputs, returns a proper factor or a ONE-row pair A',B' with the same REAL Gram and native-unit denominators. The previous note gives

    v=bar(A'-B') B',

which is pure, native-integral and of norm b. Extracting its first coordinate in the fixed unit chart yields a public unit z with

    c z^2=b mod N.                                             (1)

Make two calls with independent private r_1,r_2 and their corresponding public b_1,b_2. The calls may use arbitrary public randomness and previous public outputs, but never either private r. Conditional on the entire public transcript, the two private sign sets remain independent. By (1),

    (z_1/z_2)^2=b_1/b_2=(r_1/r_2)^2 mod N.                     (2)

Compare the public ratio z_1/z_2 with the retained private ratio r_1/r_2 by gcd. If N has at least two distinct prime factors, the success probability is

    1-2^(1-omega(N)) >= 1/2.

This holds for ANY choice law of the proposed compression points. No uniform point, LLL output or conic root law is assumed. Earlier proper factor exits are already successes. The source family and the public-only transcript, not an assumed random compression output, provide the independent signs.

One call also has a useful interpretation: r/z is a privately randomized square root of -c. It gives the E-idempotent (1+eta/(r/z))/2. Conditional on the public transcript it is uniform over the possible native sign choices. Two calls expose the ordinary scalar comparison without presupposing an initial root of -c.

All sampling, target construction, actual two-row acquisition, verification and final gcd work have polynomial overhead. A uniform expected bound for the proposed promised compression therefore transfers through two calls and independent complete restarts. For a general supplied G this statement retains the split-E promise. The next section constructs a particular eligible G from every remaining N.

## 4. An acquired all-input benchmark, needing only one compression

ROOT proposed the following explicit specialization. The paid unit modular norm solver gives u,v modulo N with

    u^2+v^2=-1 mod N,

or a proper factor. Choose integer representatives, put z=(u,v,1), and take

    C=[[1,0,0],[0,1,0],[-u,-v,N]],       G=C^t C.                (3)

Its columns generate exactly Lambda={x in Z^3:z dot x=0 mod N}; det C=N, so det G=N^2. The rational I_3 isometry is now explicit. Its inverse has denominators dividing N, so this isometry does not by itself preserve native integrality in the Lambda coordinates.

The Smith invariants are exactly (1,N,N), including all powers. The full-modulus rank-one identity below makes every two-by-two minor divisible by N. Among the minors are Nu, -Nv and N^2. Since gcd(u,v,N)=1, their joint gcd, and hence the gcd of ALL two-by-two minors, is N. The Gram has a unit value modulo N, supplied by the vector g below; therefore no prime of N divides all its entries. No other prime can divide their gcd because det G=N^2. Thus its first Smith invariant is one, its first two have product N, and its last invariant is N. This is a direct integer-minor verification with no factorization of N.

There is also a direct full-modulus identity in the written coordinates:

    x^t Gx=-(v x_1-u x_2)^2 mod N.                             (4)

Indeed 1+u^2=-v^2 and 1+v^2=-u^2 modulo N, while the third row and column of G vanish there. The vector g=(v,-u,0) in the ambient standard lattice lies in Lambda and has norm u^2+v^2=-1 modulo N. It supplies a trace-zero generator of E whose square is 1 in E. Thus the native etale algebra is explicitly split in this benchmark; no unknown splitting isomorphism is used to create G.

The written quaternion order can also be constructed directly. Adjoin scalars to the standard pure lattice Lambda. It is closed under the quaternion product: if c_1,c_2,c_3 are the columns of C, then

    c_1 cross c_2=C(u,v,(1+u^2+v^2)/N),
    c_2 cross c_3=C(N,0,u),
    c_3 cross c_1=C(0,N,v).

All displayed coordinates are integers. Hence this supplies the actual order and its norm s^2+x^tGx in polynomial bit work, with all matrix entries having O(log N) bits. It is the same canonical norm-order type required by the two-row source.

Now use ONE private r and public b from Section 1, and acquire the actual public two-row pair of Gram [[b+1,b],[b,b]]. The global existence and polynomial-height argument of Section 2 applies to this G. A proposed public one-row compression with native-unit denominators gives a pure quaternion w(x) of norm b. By (4) its written coordinates give

    s=v x_1-u x_2 mod N,       s^2=-b=r^2 mod N.               (5)

All denominators in this formula are units by the compression contract. Conditional on the entire public transcript, r is still uniform over the roots of -b. Thus gcd(s-r,N) and gcd(s+r,N) give a proper factor with probability 1-2^(1-omega(N)), at least one half after the prime-power exits. No initial private class, supplied native G or unknown split promise is needed in this specialized reduction.

The global point and a compatible native target remain EXISTENTIAL inputs to the compression, even though the rational isometry C is written. For example the private residue r g has the desired norm modulo N, but supplying that private target to the contractor would violate its public-only input contract and invalidate the sign comparison. Likewise an arbitrary standard three-square representation of b can acquire N denominators under C^(-1); it is not automatically a native-integral representation.

Consequently a uniformly priced public contractor for these promised REAL one-row Gram compressions would factor arbitrary odd inputs after the stated elementary exits, with polynomial overhead and constant success per complete restart. This is a concrete all-input receiver with bounded-height promised outputs. It does not acquire that contractor. No all-input factoring algorithm follows from the existence proof alone. Static mathematics only; no arithmetic experiments, executable mathematical tests, archive edits or Git operations were used.
