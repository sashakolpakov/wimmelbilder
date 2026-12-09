# Physical partial-frame laws and prescribed-component completions

9 December 2026. Reviewed publication source. This note acquires exact uniform physical free prefixes of up to three columns in real dimension eight, and exact completion of any supplied such prefix in one prescribed maximal orthogonal component. These are actual normalized laws, not merely finite residue samples. The resulting GLOBAL uniform free-pair law has real complement-class return probability O(2^omega(N)/N^2). No corresponding uniform-in-first-vector degree or class-return assertion is made. A deliberately nonuniform correlated companion remains a separate possibility. No arithmetic experiment was used.

The dependencies are [Full real eight-frames and orthogonal component readout](full-real-eight-frames-and-orthogonal-component-readout.md),10494 bytes,SHA256 `6ea42892262c83ce63967391245de2ed0a004df9f2af06a43a30f136af3b63c8`; [Isotropic flags over an unfactored modulus](isotropic-frames-over-unfactored-moduli.md),18215 bytes,SHA256 `e1fc0749dae371bd9a30c8bcb22b012f6b70db1772630add281221319c47af6e`; and the complete cyclic-glue comparison in [Physical quaternion companions](real-complement-comparisons-for-physical-quaternion-companions.md),9568 bytes,SHA256 `e1ff393fcb38582cbfb25b05c6f5bd918b49d83225bbe46f322ec0a5fc5be6c2`. The real-frame source invokes Griess's rank-at-most-eight unimodular classification. No frozen source is changed.

## 1. Inputs and supplied-prefix completion

Let N>1 be odd and R=Z/N. For 0<=s<=4, call B in Z^(8 by s) a free physical prefix if

    B^t B=N I_s,
    B mod N spans a free rank-s direct summand of R^8.          (1)

The second condition is checked without factoring: compute the integer Smith form of B and test that its s nonzero invariant factors are units modulo N. It is equivalent to rank s modulo every prime divisor of N. All complexity below is expected polynomial in log N and the written input. The ranks are fixed.

Supply such a B and a root r_0^2=1 modulo N specifying the IMAGE component through the ordinary Hodge-star convention of the full-frame source. For s<=3, one can sample exactly uniformly from all physical matrices A with

    A^t A=N I_8,
    Smith(A)=diag(I_4,N I_4),
    first s columns of A equal B,
    Hodge component of im(A mod N) equal r_0.                  (2)

Here is an explicit construction. Put U=span(B mod N). The quotient U^perp/U is a free split nondegenerate quadratic module of rank 8-2s. It is computably identified with the corresponding residual of a reference hyperbolic basis. Indeed the frozen determinant-one line-transport algorithm can match the successive flag levels of U: at each stage project the next column into the residual and transport its line there. Changing it by earlier columns does not change the flag. The accumulated map has determinant one and carries the reference rank-s space onto U. Every residual at which a transporter is required has rank at least four. Thus no factorization or unspecified Witt-basis oracle is needed.

In that residual, use the frozen exact maximal-plane sampler in the requested determinant component, translated to r_0 by the known reference Hodge sign. Taking its preimage gives an exact uniform maximal isotropic direct summand L containing U in the requested component. At s=3 the residual is binary, and its last-axis choice is precisely the supplied root; no new root is acquired.

Let P_L be the integer preimage of L and Lambda_L=N^(-1)P_L with metric N times the ordinary dot product. As in the full-frame source, Lambda_L is odd integral unimodular and isometric to Z^8. The vectors B_i/N are known orthonormal units in this lattice. Split these units FIRST, using their integral pairings. The remaining lattice is integral unimodular of rank 8-s, hence isometric to Z^(8-s). Exact fixed-rank shortest-vector search, integral kernels and HNF produce an orthonormal basis in polynomial bit work. Multiply its remaining columns by an independent uniform signed permutation; multiply all basis columns by N. This produces (2).

The same construction at s=4 has no finite-label draw: L=U is already maximal. Check its Hodge sign against r_0 and return EMPTY if they differ; otherwise perform the unit splitting and completion. In particular this supplied-prefix operation does not sample a new half-frame or its component. The separate half-frame census may use this terminal.

## 2. Exact fibers and the normalized conditional

Write G_j=2^j j!, and put d=4-s. For s<=3, the number of maximal labels containing any fixed U in any prescribed component is

    J_s(N)=product_(p^a exactly dividing N)
        p^((a-1)d(d-1)/2) product_(i=1 to d-1)(p^i+1).         (3)

This is the maximal-isotropic count in the rank-2d residual. It is independent of U and of the component. The quantities certify the law and are not evaluated by the algorithm. Each label has exactly G_(8-s) completions with the first s columns fixed: these are all ordered orthonormal bases of the standard remaining lattice. Conversely every A in (2) gives its unique image label L and exactly that basis. Therefore the sampler is exactly uniform, and every free prefix has precisely

    J_s(N) G_(8-s)                                           (4)

extensions in a specified component. At s=4 the corresponding number is G_4 in its already determined component.

In particular a supplied scalar-primitive v in Z^8 of norm N is eligible at s=1. No order-primitivity relative to a quaternion action is required. The operation is a new conditional on the actual physical vector; it does not change v or replace its complement by an unrelated lattice.

## 3. Uniform physical prefixes, with a constant rejection bound

Draw A from the acquired uniform full-frame law in any one prescribed IMAGE component. For s<=3, retain its first s columns if they satisfy (1), and otherwise repeat. By (4), the accepted prefix is exactly uniform on ALL free physical8-by-s prefixes. Every such prefix admits extensions in every prescribed component, so this accepted law is independent of the initially chosen component. We now price the rejection.

First identify the KERNEL distribution correctly. Let star act on the fourth exterior power of the ordinary eight-space, and write sigma=det(A)/N^4 in {+1,-1}. The similitude identity gives

    star wedge^4(A)=sigma wedge^4(A) star.                    (5)

Modulo N, wedge^4(A) has free rank one: this follows directly from Smith(A)=diag(I_4,N I_4). Its image is the exterior line of im A, and the image of its transpose is the exterior line of ker A=im A^t. Since star is self-adjoint, (5) shows that their Hodge roots obey

    r_image=sigma r_kernel.                                  (6)

For a fixed kernel label K, all full frames form one free fiber of left signed-permutation changes, of size G_8. Exactly half these changes have each determinant. Thus, under the fixed-image-component law, K is an equal mixture of the two uniform kernel components r_0 and -r_0. This is NOT uniformity across all 2^omega(N) components.

At an odd p dividing N, the prefix loses rank exactly when K mod p meets the standard coordinate s-space E_s nontrivially. Every such intersection contains an isotropic projective line of E_s. There are none for s=1, either zero or two for s=2, and exactly p+1 for s=3, by the elementary finite-field quadratic count. In either maximal orthogonal component of the eight-space, a fixed isotropic line is contained with probability

    (p+1)(p^2+1)/[(p+1)(p^2+1)(p^3+1)]=1/(p^3+1).           (7)

Reduction from prime powers is uniform, since each residual plane has equal lift counts. The kernel mixture has the same bound. Hence the total rejection probability is at most

    sum_(p|N) (p+1)/(p^3+1)
      =sum_(p|N)1/(p^2-p+1)
      <sum_(n=3 to infinity)1/[n(n-1)]=1/2.                  (8)

The exact uniform physical-prefix sampler therefore uses fewer than two full-frame draws on average. At s=1 there is no rejection: a standard coordinate vector has norm one and cannot belong to the isotropic kernel. This also proves scalar primitivity of every column of a free full frame.

## 4. Exact free-pair count and its actual class correlation

For s=2 the rank-failure event has an exact local probability. The coordinate plane E_2 has two isotropic lines if p=1 modulo4, and none if p=3 modulo4. In the first case the two lines pair nontrivially, so an isotropic K cannot contain both. The local success probability is therefore 1-2/(p^3+1). The reductions are independent across primes in each prescribed kernel component, and these probabilities are the same in both mixture components. Put

    eta_2(N)=product_(p|N, p=1 mod4) [1-2/(p^3+1)].           (9)

It is at least1/2 by (8). Combining the full-frame count with the constant fiber (4), where J_2(N)=N product_(p|N)(1+1/p), gives the EXACT number of free ordered physical pairs:

    |B_2|=224 N^5 product_(p|N)(1+p^(-2))(1+p^(-3)) eta_2(N). (10)

Similarly the number of scalar-primitive norm-N vectors is

    |V_N|=16 N^3 product_(p|N)(1+p^(-3)).                     (11)

These equalities concern physical integer points, including repeated prime powers. Formula (11) also follows from the ordinary eight-square formula and scalar-content removal.

For a fixed v in V_N, write K_v=v^perp intersect Z^8. Its determinant and cyclic discriminant order are N. The number of oriented physical vectors w with K_w isometric to K_v is at most

    G_8 2^omega(N).                                         (12)

Indeed identify an abstract copy of K_v. To glue its cyclic discriminant to a normal line of norm N, a fixed valid anti-isometry has exactly 2^omega(N) possible multiples, the roots of one modulo N. Each unimodular gluing which embeds as the standard odd lattice has at most G_8 ambient orthonormal identifications. Quotienting by automorphisms can only reduce this upper bound. This is the same exact cyclic-glue mechanism as the frozen complete physical comparison test; it does not assume any conditional class sampler.

Count all matched ordered pairs by summing (12) over v, ignoring the additional orthogonality and free-prefix conditions. Dividing by (10) yields, for the ACTUAL acquired global uniform free-pair law,

    Pr[K_v isometric to K_w]
      <= G_8 2^omega(N) /
         [14 eta_2(N) N^2 product_(p|N)(1+p^(-2))]
      <= (G_8/7) 2^omega(N)/N^2 = N^(-2+o(1)).               (13)

No lower bound on the number of companions of each individual v was used. The fixed-v degree need not be constant. In particular (13) is not a statement about a chosen nonuniform first-vector distribution, a deliberately correlated companion, or an evolving history. It prices and tests this specific newly acquired joint law. Its complete real comparison cannot by itself give the requested quarter-scale factoring probability.

## 5. A supplied-prefix extension with a factor exit

There is also a useful exact sequential interface. Given B as in (1), 1<=s<=3, sample a completion (2), and take its next signed column w. Test the enlarged prefix by Smith form. Its first s Smith entries are units modulo N. If g is the gcd of the last entry with N, then g=1 is a free extension, 1<g<N is a verified proper factor, and g=N means failure at every prime dividing N.

Every individual full completion has at most s remaining coordinate axes that can fail at ALL these primes. To see this, fix any p|N and identify B with A E_s. If b distinct remaining axes fail there, write e_j-u_j in K=ker(A mod p) with u_j in E_s. Pairwise isotropy gives U^t U=-I_b for the s-by-b matrix U of these u_j. Therefore b<=s. The axes failing at all primes form a subset of these b axes. Signs do not change the test.

The completion law is uniform under signed permutations of its 8-s remaining columns. Thus each trial returns either a factor or a free extension with probability at least

    (8-2s)/(8-s)>=2/5.                                     (14)

Repeat only after g=N. On the free-extension branch, the equal completion fibers of Section2 give the exact uniform law on free physical extensions compatible with the supplied image component. Proper-factor branches can stop immediately; conditioning on the draw branch does not distort its law. This is a factor-or-extension operation, not a lower bound on the factor probability. At s=3 its fourth column remains restricted to the prescribed maximal component.

Review receipt: author, ROOT and the independent primary-supplier reviewer completely read and passed all 12571 bytes of the draft, SHA256 `3b73ca799c717225d96c09e4aefc1741d4b11513afb7a01041088efbb8ec0fa2`. The published source changes only its status and this receipt. Final bytes were read back, dependency pins and local links checked, and the source queued through the established archive workflow. No earlier source or scheduler was changed.
