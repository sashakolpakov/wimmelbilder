# Small-rank integralization and deletion of a known quaternion line

9 December 2026. These are two constructive companions to [Integralization with factored small-prime denominators](integralization-with-factored-small-prime-denominators.md), 11456 bytes, SHA256 `14fca76af84a512bc5384a2eb7fc18a004fa8d6d8e3fa1a79dadee06c75eddcc`. The first removes the factorization hypothesis in rank at most four. The second extends deletion of a supplied quaternion line to a supplied small-prime factorization of its norm. Neither statement acquires a new line or an exact reconditioning of a transported vector into another structured joint law. No arithmetic experiment was used.

## 1. A whole unfactored denominator in rank at most four

Let 1<=d<=4 and supply v=beta/D in Q^d with integer squared norm. No factorization of D is required. Cancel gcd(D,beta_1,...,beta_d). The zero vector and D=1 are immediate; otherwise

    gcd(D,beta_1,...,beta_d)=1,
    |beta|^2=0 modulo D^2.

Choose b=beta modulo D^2 with coordinates in a fixed interval of length D^2, and form

    L_0={z in Z^d: b dot z=0 modulo D},
    Lambda=L_0+Z(b/D).                                  (1)

The linear congruence is surjective because the displayed gcd is one, so L_0 has index D. The class b/D has exact order D modulo L_0: a smaller multiple cannot even be integral, while b belongs to L_0. Its squared norm and all inner products with L_0 are integers. Therefore Lambda is a positive integral unimodular lattice. It contains v, since beta=b+D^2t and Dt belongs to L_0.

The open radius-sqrt(2) ball has volume greater than 2^d for d<=4; in rank four its volume is 2pi^2>16. Minkowski's theorem supplies a nonzero vector of squared norm below2 in Lambda, hence one of norm1 by integrality. It splits off an orthogonal Z summand, leaving an integral unimodular complement. Repeating yields an orthonormal lattice basis E. Hermite/Smith form constructs (1), and exact shortest-vector computation in these fixed ranks finds the unit vectors in polynomial bit work. The reduced b keeps all input basis heights polynomial in log D.

Thus R=E^t is an explicitly acquired rational orthogonal matrix, Rv is integral, and the denominators of R divide D. Indeed Lambda is contained in D^(-1)Z^d and each unit basis vector has coordinates of absolute value at most1. The full algorithm is deterministic polynomial in the ordinary binary input length, without factoring D or enumerating D residues. The supplied rational point is essential: this does not construct a rational representation from its norm alone.

## 2. A supplied quaternion line with priced prime bases

Supply a nonzero integral quaternion vector w in H^t, with r=4t real coordinates, and let m=|w|^2. Supply the prime factorization of m. The real matrix W whose columns are w,iw,jw,kw satisfies

    W^t W=m I_4.                                       (2)

An integer quaternion q of norm m is available with numerical-prime cost already within the base theorem's invoice. For each supplied prime p, enumerate three coordinates up to sqrt(p) and test whether the remaining square completes norm p. The four-square theorem guarantees success; this costs O(p^2) elementary operations as a safe bound. Multiply these prime-norm quaternions to the supplied exponents, using the multiplicativity of the quaternion norm. All output and intermediate heights are polynomial in log m and the written factorization. The prime2 can use 1+i.

Let L(q) be the integer four-by-four matrix of left multiplication by q. Then

    F=W L(q)^t/m,       F^t F=I_4.                     (3)

Its span is the SAME supplied line H w. Its denominator support divides m. The fixed-four-frame extension of the base theorem acquires an orthogonal rational matrix R_0 aligning F with four coordinate axes, at bit cost polynomial in

    r, log m, input bits,
                          1+sum_(p odd dividing m) v_p(m)p^5. (4)

Every denominator introduced is supported on2 and the supplied primes dividing m. A large prime in that factorization retains its numerical charge.

Now supply an integral long vector U satisfying H(w,U)=sum_j w_j conjugate(U_j)=0. This is equivalent to U being orthogonal to all four columns of W. Consequently R_0 U vanishes on the four aligned axes. Its remaining coordinates are rational, their squared norm is the integer |U|^2, and their denominator factorization is supported on the same known set. Apply the base integralization theorem on ONLY those remaining coordinates. In rank at most four, Section1 may instead use its factor-free terminal. Extend that operation by the identity on the four zero axes, and then delete those axes.

This acquires an integral vector U' in r-4 real dimensions with |U'|^2=|U|^2, together with every rational orthogonal map used. The r=4 case has U=0 and is immediate. The overall cost is polynomial in (4) and the long-vector bits. There is no enumeration of a large residue shell and no sampling assertion.

If U is the tail of a physical vector (a_0,U,x), both a_0 and x may be kept untouched throughout. All supplied short vectors or other marks can be transported by the same written matrices. Their images remain explicitly known rational vectors; this does not assert that every transported short vector is integral or in canonical quaternionic form.

## 3. Marking and a more general supplied frame

If the input has the primitive odd norm-N marking used in the shared-frame sources and gcd(m,N)=1, every transformation above is integral and invertible at every prime dividing N. The deleted frame is a unit orthogonal summand at those primes. Hence the inherited order-N discriminant identification is the synchronized positive one: the marked long vector is sent to its output. The only possible lattice discrepancies are supported on2m. A factor of gcd(m,N) is explicitly visible; this case is not silently treated as a unit transport. No mixed action is supplied.

The same conditional construction applies to an ALREADY SUPPLIED rational four-frame A with

    A^t A=(a/b)I_4,       a,b positive integers,

when the entry denominators and a,b have supplied small-prime factorizations. Construct q of norm ab and normalize by A L(q)^t/a. This is an orthonormal rational frame with priced denominator support. Align it by the base theorem and integralize a known perpendicular integer-norm long vector after fixing the four zero axes. It again deletes an already-known span.

For example, if a known core gamma of squared norm h-1 is projected off a known difference line w, put sigma=H(w,gamma). The projected full frame has scalar norm

    h_W=h-|sigma|^2/m=(hm-|sigma|^2)/m.                (5)

The factorization of m alone does not price the new numerator hm-|sigma|^2. If that numerator and the required entry denominators are separately supplied with affordable prime bases, the preceding construction can delete this additional known projected frame. It does not produce a frame outside the span already supplied.

## 4. What is retained of the structured law

The exact conditional and density issues in [Reconditioning after a dyadic four-frame deletion](reconditioning-after-a-dyadic-four-frame-deletion.md), 8775 bytes, SHA256 `5108c5ea6f37600b5226e3b20d2f0e4fa2a9fa90995e3d2776020930254f40a6`, persist. The broader denominator support changes the price of aligning known objects. It does not by itself supply a point in the next short-core fiber or change the deletion pushforward into the next direct joint marginal.

There is also a coordinate issue. A general real orthogonal alignment need not commute with the standard quaternionic operators. It transports them to explicitly known rational operators on the retained invariant complement; it need not leave the standard integral blockwise quaternion action. Accordingly an arbitrary transported four-frame of a known scalar norm is not automatically the canonical matrix [I;C(c')] required by the direct family. Neither the numerical norm nor an integral first column proves this template assertion.

A simple case has an exact positive law identity. In the uniform fixed-w joint source [Uniform joint shells with a fixed quaternion line](uniform-joint-shells-with-a-fixed-quaternion-line.md), 10735 bytes, SHA256 `0b60f8d257c00446a799c5226ab887d4a5e390ef7aeff11c5d297d791f2de595`, take w supported on one coordinate quaternion block. Then U has that block identically zero. Write gamma=(y,c), U=(0,V). The uniform joint equations become

    |y|^2+1+|c|^2=h,
    a_0=-H(c,V),
    |a_0|^2+|V|^2+|x|^2=N.                            (6)

Deleting the zero long block yields precisely the earlier free-y structured family, with its short completion y retained as an ancillary variable. If y is forgotten, each retained core is weighted by

    r4(h-1-|c|^2).                                    (7)

This is a statistical law identity. To use the height-h frame [I;C(c);L(y)] of the free-y construction requires adjoining back the four physical zero coordinates paired with y. The identity therefore does not supply that frame within the retained vector. It is not the direct y=0 family. Conditional on a fixed new height h'=1+|c|^2 with nonempty y-completion, (6) is a direct height-h' law times the uniform sphere |y|^2=h-h'. The identity does not acquire that radial conditioning on a prescribed transported vector. Resampling y alone cannot change h', and independently initializing the conditioned family would discard the transported-vector coupling.

Thus the enlarged prime support supplies genuine deterministic normalization and deletion operations, including some cases previously restricted to powers of two. It does not yet supply a new structured frame, a correctly weighted next-instance reconditioning, or a useful all-input factor event.

Review receipt: the complete 10043-byte draft, SHA256 `604eacc4c31344a863cd8da9cd83c00831ef789955c696b69905023093da4a9c`, received author, ROOT, independent dyadic-agent and independent structured-frame-agent whole-file passes. The final changes update status and replace the pending-review paragraph with this receipt; the proof and scope are unchanged. The frozen base integralization source was not edited.
