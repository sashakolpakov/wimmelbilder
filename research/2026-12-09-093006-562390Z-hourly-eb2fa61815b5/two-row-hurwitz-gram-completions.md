# Exact two-row Hurwitz Gram completions

9 December 2026. Reviewed source. A positive binary Hurwitz Gram matrix with cyclic discriminant has an exact uniform completion using TWO quaternion rows, including all nonprimitive frames. The algorithm is polynomial in the written bits in expectation and needs no factorization of its determinant. Its equal-point ticket uses the odd part of that determinant, so a large two-adic valuation does not silently cost a numerical rejection factor. No arithmetic experiment was used.

Use the right-module conventions of [Uniform primitive binary Hurwitz frames](uniform-primitive-binary-hurwitz-frames.md), 14713 bytes, SHA256 `90dd1491f39d04c495e2fad53e7c4bb91ffda9dc90a5f66fb9ddd9f28e3b4d35`, and [Full binary Hurwitz frames with cyclic discriminant](full-binary-hurwitz-frames-with-cyclic-discriminant.md), 12377 bytes, SHA256 `8eee8eddefb6b8bfa12dfb232afefa3b27781c80fc84b92d926c08f235ed89e1`. The second source supplies the exact saturation-ideal classification, not a free inference of uniformity under compression.

Let S=O^2 have a supplied positive definite integral Hermitian Gram G, let delta=det_M G, and suppose D(S)=S#/S is O/delta O. Cyclicity is decided by the predecessor's factor-free Smith/Pi-image test. Its generator v satisfies

    |v|^2=u/delta, gcd(u,delta)=1.                       (1)

Write delta_odd for the odd part of delta and L=bitlen(delta_odd), with L=1 when delta_odd=1. The target finite set is

    F_2(G)={ C in O^(2 by 2): C* C=G }.                  (2)

We acquire its exact uniform law and an equal-point ticket of known probability

    Pr(one attempt returns any specified C)=
            1/(1152 L delta_odd).                       (3)

The ticket succeeds with probability at least1/L. It is valid on every cyclic input, with no primitivity restriction on C. The output is a written Hurwitz frame; simultaneous ordinary integer-coordinate output for a general G is not asserted.

## 1. The exact unimodular-overlattice list

A full-rank frame in O^2 pulls the ambient lattice back to a unique integral unimodular O-overlattice S' of S. Conversely each such S' is isometric to O^2 by the fixed-dimensional Hurwitz-lattice reduction, and all its standardizations give frames(2). Thus one must sample the actual unimodular overlattices, not only construct one.

In the cyclic discriminant generator coordinates, the full saturation source proves that every integral overlattice has a unique isotropic module H=vI/S with

    I=(delta/f) conjugate(q)O,
    f divides delta, |q|^2=f,
    [S':S]=f^2, det_M(S')=delta/f.                      (4)

Therefore the unimodular case is exactly f=delta. It is represented by

    I=conjugate(q)O, |q|^2=delta,
    S'_q=S+v conjugate(q)O.                             (5)

Two quaternions q give the same right ideal and the same S' precisely when they differ by a left Hurwitz unit. Each fiber has24 elements. The number of distinct overlattices is consequently

    sigma_odd(delta)=sum_(d|delta,d odd)d.               (6)

The published full-saturation proof also gives the orthogonal quotient explicitly: H perpendicular/H is O/(delta/f)O. For f=delta it is zero, so these are exactly the maximal isotropic modules, with no omitted local type.

## 2. Exact law and cost

Draw q uniformly among Hurwitz quaternions of norm delta. This is a paid polynomial-expected-bit operation: at odd norm the ordinary uniform four-square shell followed by a uniform Hurwitz unit has constant eight preimages per output; at powers of2 multiply the odd shell by the corresponding power of Pi=1+i. The resulting q is uniform, so(5) is uniform on the actual overlattices by its24-element fibers.

Realize S rationally in H^2 by choosing ordinary integer quaternions alpha,beta of norms A,delta for G=[[A,q_G],[conjugate(q_G),B]] and using the columns

    s_1=(alpha,0),
    s_2=(alpha q_G/A, beta conjugate(alpha)/A).          (7)

Adjoin the four right Hurwitz multiples of v conjugate(q) and compute a rational Z-basis of S'_q by Hermite form. Its real covolume is1/4 and it is Hermitian-integral. The fixed rank-two unimodular Hurwitz-lattice compiler acquires an orthonormal O-basis using exact SVP and integral kernels in real dimension at most eight. The coordinates of the original two labeled S-columns give one C in(2).

Apply a uniform ambient automorphism of O^2: a uniform permutation of its two coordinates and an independent one of the24 Hurwitz units on the left of each coordinate. There are

    |Aut(O^2)|=2 times24^2=1152                         (8)

such automorphisms, and these are all the automorphisms because a norm-one column has exactly one unit coordinate. A full-rank labeled two-column frame has trivial pointwise stabilizer. Hence each S' produces exactly1152 actual frames, each with equal probability after this final randomization. Distinct S' produce disjoint frame sets, since a frame determines its pulled-back ambient lattice. Therefore

    #F_2(G)=1152 sigma_odd(delta),                       (9)

and the whole sampler is exactly uniform on(2).

All rational coordinates in(7) and all generators have polynomial written height. The lattice calls have fixed real rank; no determinant residues or ideal list is enumerated. The two normalizations used in the proof are literal equal fibers, so no representation count is needed by the sampler. Even when a particular standardization algorithm is deterministic, the ambient randomization supplies the uniform orbit law.

## 3. A raw ticket with the correct two-adic scale

Draw j uniformly from0,...,L-1 and then n uniformly from[2^j,2^(j+1)). Accept n with probability2^j/n, then test n|delta_odd. Each integer in the covered interval has pretest mass1/(Ln), and every divisor of delta_odd is covered. Thus this exact coin succeeds with probability

    P=sigma_(-1)(delta_odd)/L
      =sigma_odd(delta)/(L delta_odd).                  (10)

The probability is at least1/L and at most1 because it was constructed as a coin. It costs polynomial bit work: j<=L-1, the written n has at most L+1 bits, and the remaining operations are a rational coin and one divisibility test.

On coin success acquire one normalized frame by Section2; otherwise return failure. Equations(9)–(10) give exactly(3). This is one raw component suitable for a larger mixture. If a caller specifically wants denominator1152 L delta instead, add an independent known coin delta_odd/delta; that optional scaling loses acceptance at large powers of2 and is not required by this source.

## 4. What a prescribed first column would additionally require

The new normalized whole-frame law does not automatically give the conditional law at a supplied first column. The distinction already realizes large-modulus Hurwitz four-square residue fibers.

Fix a positive integer M and put m=M^2+1. Supply T>0 and lambda in O with |lambda|^2=T modulo m. Choose q_G in O with q_G=M lambda modulo m and put

    B=(T+|q_G|^2)/m,
    G=[[m,q_G],[conjugate(q_G),B]], det_M G=T.            (11)

The integer B is positive because M^2=-1 modulo m. If gcd(T,m)=1, this Gram has cyclic discriminant: its second dual-basis class has norm m/T with unit numerator and generates the whole discriminant module.

At the particular first column c_1=(M,1), a second column y is equivalent to

    Z=m y_1-M q_G,
    |Z|^2=T, Z=lambda modulo mO.                        (12)

Indeed the cross equation is M y_1+y_2=q_G, and completing the square gives(12). The exact inverse is

    y_1=(Z+M q_G)/m,
    y_2=(q_G-M Z)/m.                                   (13)

The stated congruence makes both coordinates Hurwitz-integral, and the norm equation makes |y|^2=B. Thus conditioning the whole-frame sampler on this one first column would acquire the corresponding constrained four-square law. Its conditioning probability is exactly

    # {Z in O: |Z|^2=T, Z=lambda mod mO}
           / [1152 sigma_odd(T)].                       (14)

The new sampler supplies no uniform lower bound for(14). Literal rejection retains that probability in its cost. A rational or dyadic alignment depending on a sampled first column cannot be assumed to preserve the named residue in(12); its actual transported lattice and glue must be tracked. This is a supplier boundary, not an impossibility statement for another joint construction.

## 5. Noncyclic input scope

A noncyclic initial discriminant can still have many two-row frames, so its rejection is not an emptiness claim for(2). For example, at a known odd prime p the Gram pI_2 has discriminant (O/pO)^2. Under the split matrix algebra's Morita correspondence its maximal isotropic right modules are the Lagrangian planes in a four-dimensional symplectic F_p-space. There are(p+1)(p^2+1) such planes: every line is isotropic, each line lies in p+1 Lagrangians, and each Lagrangian contains p+1 lines. Therefore this Gram has1152(p+1)(p^2+1) two-row frames. By contrast the cyclic Gram diag(1,p^2), with the same determinant, has1152(1+p+p^2) frames by(9). The cyclic count cannot simply be reused for the noncyclic case.

For native G=diag(4^e,N), N odd, the explicit discriminant generator(1/4^e,1/N) verifies cyclicity. The source gives its FULL two-row Hurwitz frame law, but that particular fiber has an exact coordinate-axis collapse. Choose the short column as2^e times a norm-one coordinate vector in O^2; there are48 choices. Its quaternionic orthogonal complement is the other coordinate, and any one Hurwitz quaternion of norm N supplies the long column. This explicit family has48 times24 sigma(N)=1152 sigma(N) frames, exactly the ENTIRE count(9), because delta_odd=N. It therefore exhausts the native fiber. Its uniform law is simply the independent uniform axis/unit choice and ordinary uniform Hurwitz four-square draw. No new native orientation is hidden in the general completion algorithm.

The constructive gain concerns general cyclic residual Grams. A subsequent physical-coordinate compiler gives its actual pushforward, not an automatically uniform physical first-column fiber or a noncyclic Gram sampler. Weighted high-rank prefix acquisition, noncyclic initial modules, and a useful all-input factor readout remain separate.

Review receipt: author, ROOT, and structured-frame independent whole reads passed the9609-byte predecessor, SHA256 `c8a8c8cbffbceca4551e076b3fbda9426b2454451d8eeaaf11bea30dd133c32b`. ROOT and structured then passed the complete Hurwitz-wording/native-axis scope diff to10283 bytes, SHA256 `3e8116e834db0fbc8b0f2c4fa80687e3f037b38b5d904d1d4193bcb65ee1dcc1`. Final publication changes only status and this receipt.
