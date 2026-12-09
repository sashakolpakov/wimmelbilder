# Full real eight-frames and orthogonal component readout

9 December 2026. Reviewed source. Exact uniform real frames with one prescribed orthogonal component are acquired in expected polynomial bit work. Uniform sampling across all components is equivalent, up to polynomial overhead, to factoring the odd input. The distinction is the half-dimensional orthogonal Grassmannian; no analogous extra choice occurs in the already acquired higher-codimension flag sampler. No arithmetic experiment was used.

We use the exact finite-module source [Isotropic flags and ordered frames over an unfactored odd modulus](isotropic-frames-over-unfactored-moduli.md),18215 bytes,SHA256 `e1fc0749dae371bd9a30c8bcb22b012f6b70db1772630add281221319c47af6e`, and the exterior-component conventions of [Components of integral frames and rational spinor norms](discriminant-components-and-rational-spinor-norms.md),17320 bytes,SHA256 `0454d8da3f24036ce2a4ce071d6647bfdf769d6fb1d2d8309429c6b3baca3f78`. Their finite-component results are not new here. The additional operation is the exact lift to the physical integer eight-frame law, with constant fibers and a fixed-rank algorithm.

## 1. The full physical frame law

Let N>1 be odd and put R=Z/N. Define F_N to be all integer8-by8 matrices A satisfying

    A^t A=N I_8,
    rank(A mod p)=4 for every prime p dividing N.                 (1)

The second condition has a factor-free exact certificate: the integer Smith form of A is diag(1,1,1,1,N,N,N,N). Indeed A A^t=N I and N A^(-1)=A^t. Every Smith entry divides N, and the entries are paired by d_i d_(9-i)=N. Rank four at every p gives four unit elementary divisors and four of depth v_p(N), proving the stated global form. Conversely that form implies the rank condition. Matrices failing it are outside F_N.

For A in F_N, both im(A mod N) and ker(A mod N)=im(A^t mod N) are free maximal isotropic direct summands of R^8. Conversely let L be ANY such summand and set

    P_L={x in Z^8 : x mod N belongs to L},
    Lambda_L=N^(-1) P_L,     B_L(x,y)=N x dot y.                 (2)

The module L has N^4 elements. Thus P_L has index N^4 in Z^8, and the Euclidean covolume of Lambda_L is N^(-4). Scaling its bilinear form by N makes its Gram determinant one. Isotropy of L says that x dot y is divisible by N for x,y in P_L, so B_L is integral. The lattice contains every ordinary coordinate vector e_i, whose squared norm for B_L is the ODD integer N. Therefore it is odd, positive definite, integral and unimodular of rank eight.

Every such lattice is isometric to Z^8. This is exactly the odd case of [Griess, Positive definite lattices of rank at most 8, Theorem3.4](https://sites.lsa.umich.edu/rlg/wp-content/uploads/sites/1335/2024/09/uniqe8.pdf). The even E8 alternative cannot occur because of the displayed odd-norm vectors. If b_1,...,b_8 is an ordered orthonormal basis of Lambda_L, the integer columns a_i=N b_i form A in F_N with image L modulo N. Conversely every such A supplies precisely that basis. Hence

    # {A in F_N : im(A mod N)=L}=|O_8(Z)|=2^8 8!.               (3)

This is a literal constant fiber, including all repeated prime powers. Transposition is a bijection of F_N, so the kernel labels also have the same constant fibers.

## 2. Counting and reading the components

At p^a exactly dividing N, the ordinary form on eight coordinates is split: its discriminant is one and the even half-rank is four. Over F_p the number of maximal isotropic four-planes in EACH of the two orthogonal components is

    (p+1)(p^2+1)(p^3+1).

One elementary derivation uses the intersection census in the cited isotropic-frame source: choose the intersection with a fixed maximal plane, then an alternating graph on the quotient; the two parity sums of the Gaussian binomial expansion are equal. Each plane has exactly p^6 lifts per additional p-adic digit. In a hyperbolic basis all lifts are graphs of alternating4-by4 matrices with entries in p times the residue ring. Consequently the total label count is

    2^omega(N) N^6 product_(p|N) (1+p^(-1))(1+p^(-2))(1+p^(-3)). (4)

Its 2^omega(N) components have equal size. These counts certify distributions; the algorithms below need not evaluate them without factors.

Here is an explicit readout requiring no factorization or choice of one globally invertible minor. Compute a Smith form U A V=diag(I_4,N I_4), retaining V. Its last four columns, reduced modulo N, give a basis X of ker(A mod N). Form the70 Plucker coordinates w_I=det(X_I), indexed by four-element subsets I of {1,...,8}. Since X is a basis of a direct summand, their entries are jointly unimodular: gcd(N, all w_I)=1. Extended gcd gives integers c_I with sum c_I w_I=1 modulo N.

For the ordinary oriented dot product let star denote the integral Hodge operator on fourth exterior powers. Thus (star w)_I is the signed complementary coordinate w_(I^c), and star^2=1. As L=L^perp, star preserves its free exterior line: star w=r w for a unit r in R. This follows in a hyperbolic basis, or by the defining exterior pairing. Therefore

    r=sum_I c_I (star w)_I mod N,       r^2=1 mod N.             (5)

The result is independent of the chosen generator w. Its two values modulo each odd prime power distinguish the two local components, up to one harmless reference sign. Under a uniform draw from F_N, these signs are independent and fair by (3)--(4). A mixed result yields a proper divisor gcd(r-1,N), and its exact probability is

    1-2^(1-omega(N)).                                          (6)

The SNF,70 minors and extended gcd all have polynomial bit cost. In particular no numerical enumeration of N labels and no primary decomposition of R is used to read the sign.

## 3. The acquired prescribed-component sampler

Given a supplied root r_0^2=1 modulo N, the cited isotropic-frame algorithm samples uniformly from a prescribed maximal component in expected polynomial bit work. It also supplies a hyperbolic basis of the ordinary eight-coordinate form without factoring N, by two primitive quaternion four-square blocks. Its determinant-component convention is translated to (5) by computing the Hodge sign of that reference plane once. Thus it samples exactly the requested Hodge component, not an unspecified sign.

For a sampled image label L, compute an integer HNF basis H of P_L from N Z^8 and lifted generators of L. The Gram matrix H^t H/N is integral and unimodular, with polynomial bit length. Find an orthonormal basis of Lambda_L by exact shortest-vector search in real rank at most eight, splitting off each norm-one vector by its integral pairing. Theorem3.4 ensures a unit vector at every stage. Fixed-rank exact lattice search and the integer kernels have polynomial bit cost in log N; this is not numerical norm enumeration. The rank is eight throughout and does not grow with the input.

The resulting frame A_0 has image L. Multiply it on the right by an independent uniformly chosen signed permutation matrix. This chooses all 2^8 8! bases of Lambda_L uniformly. Equation(3) proves exact uniformity on the full frames with the prescribed IMAGE component. If a prescribed KERNEL component is wanted, transpose the result. The two conventions are kept explicit because image and kernel signs differ by the global orientation of A.

Thus a large family of non-quaternionic real frames is genuinely acquired. The finite-module algorithm makes only determinant-one transports before its last binary residual plane. At that last plane, the choice of one axis at every prime power is exactly the supplied component root. The construction does not acquire independent unknown signs there.

## 4. All-input equivalence and remaining supplier

Given the factorization of N, choose one fair sign independently at each prime power, combine them by CRT, and run the preceding sampler. This samples all of F_N uniformly in expected polynomial bit work. Conversely a uniform F_N sampler factors every odd input with polynomial overhead: primality and exact perfect-power tests dispose of primes and pure prime powers; every remaining composite has at least two distinct primes and (6) gives success at least1/2. Verify each gcd and recurse on smaller factors. The expected number of sampler calls is polynomial in the input bit length. The same reduction preserves an assumed monotone subexponential sampling invoice up to polynomial factors; no such all-component invoice is asserted here.

The factor-producing direction is stronger: it also applies to a uniform draw from ALL integer matrices A with A^t A=N I_8, with no rank promise or rejection. Every Smith entry d divides N. If any entry satisfies 1<d<N, it is already a proper factor. Otherwise all entries are1 or N, and |det A|=N^4 forces exactly four of each, so A belongs to F_N. Conditioned on this latter event, an unfiltered uniform draw is uniform on F_N. After the same prime and prime-power preprocessing, the total splitting probability is therefore at least1/2, irrespective of the mass of F_N in the unfiltered law. No lower bound on that mass and no acquisition of the unfiltered sampler are assumed.

One may instead request all free maximal isotropic labels, all free ordered maximal frames over R, or full physical matrices in F_N. The exact constructions above equate these normalized operations at polynomial overhead. A single already written mixed label is immediately a factor witness.

An integer8-by4 matrix B with B^t B=N I_4 and rank four at every p dividing N also gives a maximal isotropic label and the readout(5). This observation alone does NOT equate its uniform physical law with the full-frame law: numbers of eligible half-frames above labels require a separate census. Likewise, uniformly sampled vectors, quaternion frames, finite SO transports in one component, and the higher-codimension isotropic flag sampler do not supply the missing distribution over maximal components.

Review receipt: author, ROOT and the independent structured-frame reviewer whole-read the9422-byte predecessor,SHA256 `06d678c4c9bd52e99b9e5b89d100341dd050820e1843d92690b40ffb8454aa68`, including the primary Griess theorem and finite-component dependencies. ROOT and the independent reviewer then checked the complete literal diff to the10299-byte draft,SHA256 `f0a26d92f7041bc033d4bcdcabec062b7529a7a1402e0ea4ab0e40ab8723c145`, adding only the unfiltered-frame Smith test and receipt. Final publication changes only status and this receipt; no arithmetic experiment was used.
