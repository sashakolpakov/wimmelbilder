# Free real half-frames: exact extensions and component-conditioned sampling

9 December 2026. Publication manuscript. Every supplied free physical8-by4 norm-N half-frame has exactly384 full real eight-frame extensions, and those extensions are acquired in polynomial bit work. The uniform half-frame law in a SUPPLIED orthogonal component is also acquired, with logarithmic expected rejection overhead. Its full component census is exact: unrestricted uniform half-frames have independent fair local component signs and therefore retain the same factoring-equivalent missing selector as full frames. No unrestricted half-frame supplier is inferred. No arithmetic experiment was used.

The full-frame source is [Full real eight-frames and orthogonal component readout](full-real-eight-frames-and-orthogonal-component-readout.md),10494 bytes,SHA256 `6ea42892262c83ce63967391245de2ed0a004df9f2af06a43a30f136af3b63c8`. It supplies every prescribed-component full-frame law, its exact maximal-isotropic label count, fixed-rank standardization and the Hodge sign readout. Its statements remain unchanged; the separate half-frame census requested there is proved below.

Let N>1 be odd, R=Z/N, and let F_N be the full integer8-by8 frames A with A^t A=N I_8 and Smith form diag(I_4,N I_4). Put

    H_N={B in Z^(8 by4): B^t B=N I_4,
                        rank(B mod p)=4 for every p dividing N}.

The rank condition is checked without factoring: the gcd of the70 four-row minors is coprime to N, or equivalently the corresponding integer Smith invariants are all units modulo N. Such a B is called free here. Its image modulo N is a free maximal isotropic direct summand of R^8, with the Hodge component sign defined in the cited source.

## 1. The actual384-element completion fiber

The integral column lattice S=B Z^4 is saturated in Z^8. At p dividing N this follows from the rank condition. At p not dividing N it follows from the invertible Gram N I_4. Thus its real orthogonal complement

    K={x in Z^8:B^t x=0}

has rank four and determinant det K=det S=N^4, by unimodular primitive-complement duality. Integer kernels compute a basis of K in polynomial bit work.

Modulo N, the image L of B is maximal isotropic, so L=L^perp. Every x in K reduces into L. Therefore the inner product of ANY two vectors of K is divisible by N. The Gram of K divided by N is consequently integral, positive definite and unimodular of rank four. It is isometric to Z^4. This is the rank-four case of [Griess, Positive definite lattices of rank at most8, Theorem3.4](https://sites.lsa.umich.edu/rlg/wp-content/uploads/sites/1335/2024/09/uniqe8.pdf), which was reopened for this argument; the theorem excludes an even unimodular alternative below rank eight.

Use exact shortest-vector search in fixed rank four to find a norm-one vector in the scaled Gram, split it off by its integral pairing, and repeat. This produces an ordered basis D_0 of K with D_0^t D_0=N I_4. The matrix

    A_0=[B,D_0]

belongs to F_N: its Gram is N I_8, and modulo every p dividing N the first four columns already have rank four, the maximum possible isotropic rank. Every other full completion is exactly

    [B,D_0 P], P in O_4(Z),

because any orthogonal norm-N four-tuple in K has Gram determinant N^4=det K and hence is a whole basis. There are

    |O_4(Z)|=2^4 times4!=384                            (1)

such completions. Choosing P uniformly gives the exact uniform completion conditional on the supplied B. The rank, all integer kernel and Gram heights, and every output bit length are polynomial in log N and the written input. No numerical shell enumeration or factorization is used.

This may also be seen inside the source's lattice Lambda_L: the four vectors B/N are orthonormal units, so they split off and leave an integral unimodular rank-four complement. The direct K proof above keeps the physical integer output explicit.

## 2. A row test is exactly the graph chart

Let E_col be the subset of F_N whose first four columns belong to H_N, and let E_row be its transpose. Transposition is a bijection between these sets.

For A in F_N, let L=im(A mod N). The first four rows have rank four at every p dividing N if and only if the coordinate projection

    L to R^4, (x,y) to x

is an isomorphism. Indeed A maps R^8 onto the free rank-four L; the top-row matrix is its composition with this projection. Surjectivity of a map between equal-rank free modules over every local factor is equivalent to invertibility. Thus row eligibility is EXACTLY the condition

    L=L_G={(x,Gx):x in R^4}, G^t G=-I_4.               (2)

This is an equivalence, not merely a sufficient family of eligible labels. It is also not a statement that each maximal-isotropic label has the same number of eligible column halves.

The ordinary rank-four form is split at every odd prime. Its anti-isometry matrices in(2) form a torsor under O_4^+(R). Nonemptiness can be witnessed without factoring: a four-square representation of N-1 gives a quaternion left-multiplication matrix G_0 with G_0^t G_0=-I_4 modulo N.

At p^a exactly dividing N,

    |O_4^+(Z/p^a)|=2 p^(6a)(1-p^(-2))^2.

For clarity, the mod-p order follows by choosing an ordered hyperbolic pair and an orthogonal hyperbolic pair: the nonzero isotropic-vector count is (p-1)(p+1)^2, the compatible isotropic partners with pairing one number p^2, and O_2^+(F_p) has order2(p-1). Each additional odd-prime digit contributes p^6, the dimension of the skew tangent matrices. The two determinant fibers have equal size, interchanged by a reflection. Their corresponding graph components are the two orthogonal Grassmannian components: relative to G_0, the map diag(I_4,G G_0^(-1)) is orthogonal and its determinant gives precisely that component change. CRT therefore gives

    #graph labels in EACH component
       =N^6 product_(p|N)(1-p^(-2))^2.                 (3)

The factored expressions in(3) prove counts; the algorithm does not evaluate them from unfactored N.

## 3. Exact orientation accounting and the half-frame census

Put

    g_8=|O_8(Z)|=2^8 times8!,
    eta_N= product_(p|N) [(1-p^(-2))^2 /
                ((1+p^(-1))(1+p^(-2))(1+p^(-3)))].     (4)

Every image label in the full source has exactly g_8 full frames. By(2)--(3), E_row has fraction eta_N in EACH prescribed image component. To transfer the same assertion to image components of E_col, the image/kernel distinction must be retained.

For A in F_N write epsilon_im and epsilon_ker for its two Hodge signs. Then

    epsilon_im epsilon_ker=det(A)/N^4 in {+1,-1}.       (5)

Here is an integral verification. On fourth exterior powers let C_4(A) be the70-by70 compound matrix and star the integral Hodge operator. Complementary-minor duality gives

    star C_4(A) star=(det A) C_4(A^(-t))
                       =(det A/N^4) C_4(A).

Modulo N, Smith form makes C_4(A) a primitive rank-one outer product of generators for the image and row exterior lines. The row space is im(A^t)=ker(A) modulo N. Applying star on its two sides multiplies this outer product by epsilon_im epsilon_ker, proving(5) without choosing a globally invertible Plucker coordinate.

Within every fixed image label, right multiplication by an orientation-reversing signed permutation pairs the g_8 bases into equal positive and negative orientations. It leaves row eligibility unchanged because row eligibility depends only on that image label. Thus the kernel signs over a graph label are its image sign and its GLOBAL negative, each with g_8/2 bases. Graph labels have equal counts in every component by(3). For each specified kernel sign, contributions from those two image components are equal and their sum is g_8 times the count in(3).

After transposition this proves that E_col has equal counts in every IMAGE component, and has exact fraction eta_N in each full-frame image component. Dividing by the constant completion fiber384 in(1) yields

    #H_N in EACH component
       =26880 N^6 product_(p|N)(1-p^(-2))^2,
    #H_N=26880 times2^omega(N) N^6
                         product_(p|N)(1-p^(-2))^2.    (6)

In particular uniform free physical halves have independent fair signs at the distinct odd prime powers. The exact mixed-sign probability is1-2^(1-omega(N)), the same as in the full-frame source. No assumption of equal half-frame counts above INDIVIDUAL maximal labels entered the proof.

## 4. What is actually sampled

Supply a root r_0^2=1 modulo N specifying the desired IMAGE component. Draw full A uniformly in that image component using the frozen source. Test whether its first four columns are free, by Smith form or the70 minors. On success return those columns; otherwise retry the WHOLE full-frame draw. Its exact acceptance is eta_N. Every retained B has the same384 preimages, so the output is the exact uniform H_N law in the supplied component. Transposition is used only in the counting proof, not required in this implementation.

The rejection overhead is uniformly polynomial. Since zeta(2)<2 and zeta(3)<2,

    product_(p|N)(1-p^(-2))^2>=zeta(2)^(-2)>1/4,
    product_(p|N)(1+p^(-2))(1+p^(-3))<4.

Also product_(p|N)(1+1/p) is the sum of1/d over squarefree divisors d of N, at most the harmonic sum through N. Consequently

    eta_N>=1/[16(1+log_2 N)].                          (7)

Neither eta_N nor any unknown factorization is evaluated by the sampler. The repeated exact full calls and fixed-rank completion all retain expected polynomial bit cost.

Conversely, a uniform H_N draw without a prescribed component would already give the same factor readout as a full frame, now with exact rate from(6). The Hodge sign uses the70 maximal minors of B directly, since they are jointly unimodular modulo N. Given factors, uniformly choose the local signs and run the supplied-component sampler. Thus unrestricted half sampling is factoring-equivalent at polynomial overhead, while the SUPPLIED-component half sampler and the384-way extension of a written half are genuinely acquired operations.

This does not turn a sampled rank-one, rank-two or rank-three finite isotropic flag into a half-frame with unknown mixed component. A normalized source for that final component choice remains separate. No mixing or useful bias is inferred from the existence or uniformity of the completion fiber.

Review receipt: author, ROOT and the independent primary-supplier reviewer completely read and passed all10521 bytes of the draft,SHA256 `2c692494ab68df263c7c7959beb8e424f6b6bd42c6bce9bb635a3c38c289ab85`. The Griess primary classification was reopened directly. Publication changes only status and this receipt. The final source was fully read back, its frozen dependency pin and links checked, and the exact bytes queued for the archive. No earlier manuscript was changed.
