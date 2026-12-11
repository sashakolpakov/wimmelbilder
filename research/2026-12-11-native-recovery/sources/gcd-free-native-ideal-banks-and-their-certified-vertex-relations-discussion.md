# Gcd-free native ideal banks and their certified vertex relations

LOCAL symbolic research toward the all-input classical L[1/4,O(1)] goal. The acquired native edge ideals admit a deterministic polynomial-work factor-or-support compiler, including odd prime powers in N. No rational ideal norm is factored. The compiler measures exactly which additional vertex relations follow from ideal identities and the saved triangle principalizers. It does not prove that a sampled native bank supplies enough such relations.

The general refinement algorithm is already in the archive: [gcd-free ideal refinement](/Users/sasha/rumor/semiprime-publication-2026-12-02/notes/gcd-free-ideal-refinement.md) and, with computed overorders, [factor-free ideal and norm-point reduction](/Users/sasha/rumor/semiprime-publication-2026-12-02/notes/factor-free-ideal-and-norm-point-reduction.md). The additions here are the native factor exit at every genuine overorder enlargement, and the exact graph-to-vertex relation calculation. Native edges and compatible principalizers are supplied by [the relative Picard compiler](/tmp/exact-relative-picard-classes-and-native-triangle-relations-discussion.md), 18778 bytes, SHA256 `272ec8abecf736792907e270a90888a833dfa001960449ae1a1a29071f8c0025`. No experiments or executable mathematical tests were used.

## 1. Native input and the nonmaximal factor exit

Let N>1 be odd and coprime to 34. Work in either displayed quadratic order of discriminant −8N or −136N, with its explicit integral basis. The native primitive embeddings and all ideal coordinates are held in this one order O. Let I_1,...,I_e be the integral invertible ideals of a written connected native edge bank. Other supplied integral invertible ideals may be refined jointly if desired; in Sections 3–5, E means the columns belonging to the graph edges. The bit lengths of every supplied lattice and cochain remain charged.

For two current invertible integral ideals I,J, form G=I+J. If G is not invertible, compute its multiplier order O'=(G:G) by rank-two rational lattice arithmetic. In a quadratic order, proper and invertible are equivalent, so O' strictly contains O. This classical fact, the inverse formula, and multiplicativity of norms are stated and proved in [Sutherland, Lecture 17, Theorem 17.10 and Corollary 17.12](https://math.mit.edu/classes/18.783/2023/LectureNotes17.pdf).

The integer t=[O':O]>1 is computed from the two lattice bases. It obeys disc(O)=t² disc(O'). The displayed native discriminant has 2-adic valuation three. An even t would leave valuation one in disc(O'), which is impossible for a quadratic-order discriminant; thus t is odd. In the −136N branch it also is prime to 17 because 17∤N. Consequently t² divides N. Thus 1<t≤sqrt(N)<N, and t itself is a verified proper factor. No conductor factorization or maximal-order oracle has entered.

Therefore the algorithm either returns a proper factor at its first noninvertible sum, or all subsequent refinement takes place in the original O. In particular, it never silently changes the Picard group or discards its conductor support.

## 2. Complete opaque support with powers and overlaps

On the no-factor branch, if G=I+J is nonunit, replace I,J by

    G,  I G^(-1),  J G^(-1),                           (1)

omitting unit occurrences. All are integral: I,J⊂G and multiplication by the invertible G^(-1) gives the inclusions into O. No local discrete-valuation assertion is needed. Save the substitutions I=G(IG^(-1)) and J=G(JG^(-1)) in the exponent records. Equal inputs simply merge after their two unit quotients are omitted. Unequal powers and repeated overlaps are resolved by further applications of (1).

The potential Φ=Σ log₂ Norm(B), over active nonunit occurrences B, drops by log₂ Norm(G)≥1 at each replacement. Thus at most W=Σ_i bitlength(Norm(I_i)) replacements occur. The list length is at most its initial length plus W. Every active ideal norm is at most an original norm; its HNF and inverse denominator therefore have polynomial bit length. A naive scan of all active pairs after each replacement is sufficient for polynomial total work. The norm identities bound every final exponent by the corresponding original norm bit length.

The output is a list of nonunit pairwise comaximal integral invertible ideals B_1,...,B_s and a nonnegative integer matrix E with

    I_i = ∏_j B_j^(E_ji).                              (2)

The bases need not be prime ideals, rational-prime powers, or squarefree ideals. Their actual lattices, not a claimed prime decomposition, define their compatible support.

For every integer vector u, including signed exponents,

    ∏_i I_i^(u_i)=O  if and only if  Eu=0.              (3)

To prove the nontrivial direction, localize at a maximal ideal containing B_j. Every other B_k becomes a unit ideal. Since B_j is invertible, it is generated locally by a nonunit. A nonzero integer power of that generator cannot be a local unit. Hence (Eu)_j=0. This works in the original nonmaximal order as well. It proves faithfulness for literal ideal identities, not a test for principality of arbitrary products.

All operations in (1) are HNF sums, products, colons and exact comparisons in rank two. The multiplier order and the index in Section 1 use the same operations. Intersections can be included but are not required. This is a polynomial invoice in the full written bank and log N; an exp(O(Q)) bank with polynomial-height entries remains within exp(O(Q)) total work.

## 3. Triangle principalizers in the same support coordinates

Orient one variable for each named unoriented graph edge. Reversal means the inverse fractional ideal, with the explicit principal correction retained if a separately computed reverse edge is used. Let D be the reduced signed incidence matrix, obtained by deleting the root vertex row. It has v−1 rows and rank v−1. A spanning tree supplies an integer cycle-basis matrix C whose image is ker_Z D. The native compiler supplies, for each column C_l, a written nonzero element α_l with

    ∏_i I_i^(C_il) = α_l O.                            (4)

A star tree keeps the original cycle lengths bounded; arbitrary supplied path lengths remain charged. The signed exponent vector of the principalizer ideal α_l O in (2) is exactly E C_l. Thus adding these particular principalizer ideals to the support refinement cannot expose a previously missing ideal support. Their coordinates and all overlaps are already certified by (2) and (4). If α_l is fractional, its signed coordinates need not be made nonnegative by introducing denominators.

This statement concerns the principalizers acquired from these cycles. An independently acquired principal relation may add information and must be entered as another actual record.

## 4. Exact additional vertex relations

Compute the integer kernel K=ker_Z E. For k∈K the corresponding edge product is literally O. Its boundary Dk is therefore a relation among the v−1 rooted vertex classes. The entire lattice acquired by combining these literal identities with the known cycles is

    R_vertex = D ker_Z E  ⊂ Z^(v−1).                  (5)

This image is obtained by integer kernel and HNF operations. Its rank and its full invariant-factor data are computed exactly. It need not be saturated, and saturation is not licensed as a class relation.

There are explicit principal certificates. Let T:Z^(v−1)→Z^e be the integer tree section with DT=Id. For a kernel vector k, the vector k−TDk is a cycle, say Cb. By (3) and (4),

    ∏_i I_i^((TDk)_i) = (∏_l α_l^(−b_l)) O.          (6)

The right side is returned as a power product in the already supplied α_l, with binary integer exponents. This is a polynomial-size exact certificate. Expanded field coordinates of an element with numerically enormous exponents are not asserted to have polynomial size. The saved identities and exponent vectors verify the certificate without such expansion.

The precise remaining rational rank is

    rank(E) − rank(EC),                               (7)

and the rank of newly acquired vertex relations is

    (v−1) − rank(E) + rank(EC).                        (8)

Indeed the edge presentation after using cycles and literal ideal identities is Z^e/(ker_Z D+ker_Z E), whose free rank is dim_Q im(E)−dim_Q E(ker D). Equivalently it is Z^(v−1)/R_vertex. These formulas remain valid when some principalizer ideals are units or cycle images are dependent.

This finitely presented quotient maps onto the actual subgroup generated by the vertex classes. It is not asserted to be the full class-group presentation. If (7) is positive, unresolved free directions remain in this acquired presentation even though the actual Picard group is finite. If (7) vanishes, the computed finite presentation still may have additional unknown relations in its kernel to the actual class subgroup.

Additional written principal records are handled exactly. Refine any extra integral principal ideals β_j O jointly with the edges. Let P have their acquired coordinate columns and the columns EC; the latter may be signed. Then acquire

    L_P={u∈Z^e : Eu=Pv for some integer v},
    R_P=D L_P.                                        (9)

This is an integer kernel of [E,−P] followed by an image calculation. The remaining free rank is rank([E P])−rank(P). Keeping the integer image, rather than its rational saturation, is essential. A kernel witness (u,v), together with the cycle decomposition of u−TDu, supplies a principalizer power product as in (6). Taking P=EC recovers (5)–(8).

## 5. An explicit ramified-support test

The principal ideal (N) may be included as one extra input with its known generator. At every computed ideal norm, the ordinary gcd with N can be tested and a proper result returned. On a branch with no such factor, there is at most one final basis ideal B_j that meets the support of (N).

Indeed any such B_j has gcd(Norm(B_j),N)>1, hence this gcd equals N on that branch. It therefore is supported at a maximal ideal above every rational p|N. But O/pO is a quadratic algebra with one repeated root, since its discriminant is divisible by p; it has a unique maximal ideal. Two distinct basis ideals meeting (N) would share that maximal ideal, contradicting their comaximality. This argument covers the nonmaximal conductor primes as well. Every support component meeting (N) occurs in its acquired factorization column, so none is omitted by the test.

Thus the algorithm either acquires an actual proper divisor from a support separation, or certifies that the currently acquired basis has kept all ramified rational support in one opaque component. It does not assume that the next sampled edge splits it. Equation (9) can use the known principal generator N regardless of which case occurs.

## 6. Partial torsion and the full-rank stopping test

The finite part of the acquired presentation can be used before full rank. Compute the SNF of Z^(v−1)/R_P, retain its finite cyclic generators, and map their explicit words to actual ideal classes g_j. If the corresponding invariant factor is d_j, the relation d_j g_j=0 is verified by class composition. Let H_0 be the subgroup generated by these images. This is an acquired finite subgroup even when free coordinates remain in the presentation; those free coordinates are not assigned an order by this step.

Write d_j=2^(ν_j)e_j with e_j odd and put h_j=g_j^(e_j). These generate the 2-primary subgroup of H_0 and have orders dividing 2^(ν_j). The order-decreasing algorithm in the supplied-relation receiver cited below, using the native diagonal unitary-cut labels, returns independent involution ends spanning exactly H_0[2]. This is polynomial work in the written presentation and log N and needs no odd-index hypothesis. Each returned cut is tested for a proper gcd with N. The output is the 2-torsion of the actual image subgroup H_0, not merely the image of the presentation's elements of order two; those can differ when relations remain unknown. A nonproductive output does not dispose of the unresolved free coordinates or guarantee future progress.

Suppose the acquired R_P has full rank v−1. Its HNF gives a nonsingular square matrix W of genuine relations among the rooted vertex classes. Verify these columns independently by binary class composition and definite-form reduction. Their exact principalizers need not be expanded. The determinant has polynomial bit length in the written matrix; if H is the generated class subgroup, then |H| divides |det W|. The odd part of this determinant kills H's odd component, and powering the named generators by it produces generators of H's 2-primary subgroup.

The polynomial-rank extraction algorithm is already proved in [quadratic factor readout from a supplied relation lattice](/Users/sasha/rumor/quadratic-factor-readout-from-a-supplied-relation-lattice.md). Its stated discriminants are odd; here its group algorithm applies using the exact even-discriminant labels proved in Section 6 of the native relative-Picard note. For discriminants −8N and −136N, every ambiguous primitive reduced form is diagonal [a,0,c], with ac=2N or 34N and gcd(a,c)=1. Its cut a selects entire prime-power factors. Multiplication is symmetric difference modulo complementation, because (a,θ)^2=(a) for each such unitary cut. Thus gcd refinement of these written cuts gives exact binary dependencies among all involution ends, including conductor prime powers.

The archived order-decreasing procedure consequently applies unchanged: dependent involution ends permit a generator replacement that strictly lowers one 2-power order while preserving the subgroup. At most polynomially many replacements give independent ends spanning H[2]. If [Pic(O):H] is odd, then H[2]=Pic(O)[2]. With at least two distinct prime divisors in N, some basis cut separates two of them, and its gcd with N is a proper divisor. Primes and pure powers are handled before this step. Known factors 2 and 17 do not affect the separation argument. This proves a deterministic polynomial postprocessing invoice once both full rank and the odd-index condition hold; no full relation lattice or determinant factorization is required.

The matched primitive-label bank supplies odd index only as a Monte Carlo event, with the explicit failure bound in Section 7 of the relative-Picard note. Conditional on its root class, the other relative vertex classes are independent uniform classes, so the same bound applies to this rooted bank. Passing the finite-matrix verification certifies the supplied relations, not odd index. In particular, conditioning on a rare full-rank event does not preserve a claimed high-probability odd-index bound automatically. No bound on the cost or probability of reaching full rank is supplied here.

## 7. What native geometry supplies and what is still needed

The norm identity for a non-antipodal triangle can be made entirely explicit. For u,v,w of common norm n, set

    S=n+u·v+v·w+w·u,  T=u·(v×w).

With the relative compiler's conjugator order,

    (w+u)(v+w)(u+v)=2(T−S u).                          (10)

It follows that the product of the three edge norms equals 4(T²+nS²). This is a useful compatible principal record, and (4) already includes it. It is not an additional vertex relation after cycle elimination. Antipodal edges use the separately supplied perpendicular conjugator and retain their original certificates.

An actual extra relation occurs precisely when some acquired k∈ker_Z E has nonzero boundary Dk. An overlap I_i+I_j≠O may or may not create such a k. Even rank loss in E can lie entirely in the cycle space, in which case it does not reduce (7). Adding edges on a fixed vertex set can only enlarge (5), provided all old actual records are retained: any old kernel identity persists under a faithful new support refinement. This gives a measured monotone progress statistic for a supplied growing bank.

Neither the sphere norm equations nor the triangle principalizers shown here establish enough nonzero-boundary kernel identities in exp(O(Q)) samples. No smoothness assumption, unknown class order, principalization oracle, or prime decomposition is inserted. The concrete remaining acquisition problem is a source of native edges or independent principal records that produces useful finite torsion, or reduces (7) enough for the conditional stopping test, with all sampler work charged. The factor-or-support compiler makes both the finite presentation and its remaining rank fully observable on every acquired bank, including all odd powers of N.
