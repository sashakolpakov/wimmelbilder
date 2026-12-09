# Relative masses of real Hurwitz complement classes

9 December 2026. Reviewed publication. Under the exact uniform SCALAR-primitive odd-norm sphere in O^2, ratios of probabilities of supplied marked real complement classes are computable in polynomial bit work, without factoring the norm. The ratio is a ratio of fixed-rank automorphism-group orders. An unmarked version has an additional constant-size dyadic gluing count. This does not acquire an absolute class probability, a draw inside a named class, or the order-primitive companion class law.

Here O is the Hurwitz order, L=O^2, B(x,y)=2 Re H(x,y), and Q(x)=B(x,x)/2. Thus L is the even real lattice D4 perpendicular D4, of rank8 and determinant16. Let N>1 be odd. Scalar primitivity means primitivity in the underlying rank-eight Z-module, weaker than H(v,L)=O. The latter is the law in [Real complement comparisons for quaternion companions](real-complement-comparisons-for-quaternion-companions.md),13709 bytes,SHA256 `72867df278ff6416c3ee8c7d039477aec93c20275f95b7b7709248efccc53011`. No arithmetic experiment was used.

## 1. The one-class ambient

Every positive even rank-eight lattice of determinant16 and level2 is isometric to L. In particular its genus has one class. Level2 means that twice the inverse Gram is integral with even diagonal; rank and determinant alone are insufficient.

For such a lattice M, theta_M(tau)=sum_x exp(2 pi i Q(x)tau) lies in M_4(Gamma_0(2)). The modularity statement is [Voight, Quaternion Algebras, Theorem40.4.4 and paragraph40.4.5](https://link.springer.com/chapter/10.1007/978-3-030-56694-4_40); Gamma_1(2)=Gamma_0(2) and the determinant character is trivial. The identity

    M_4(Gamma_0(2))=span(E_4(tau),E_4(2tau))             (1)

is stated explicitly on printed page2 of [Gritsenko--Wang, Powers of Jacobi triple product](https://arxiv.org/pdf/1710.10025). Both primary statements were reopened for this note.

The constant of theta_M at infinity is1. Poisson summation gives theta_M|_4 S=(det M)^(-1/2)theta_(M*), with constant1/4. The constants at infinity and zero for E_4(tau) are1,1, and for E_4(2tau) they are1,1/16. Therefore

    theta_M=(E_4(tau)+4E_4(2tau))/5.                    (2)

Thus M has exactly48 vectors of squared B-length2. Its roots form an ADE system of rank at most8. From the elementary counts A_r:r(r+1), D_r:2r(r-1), E_6:72, the only such systems with48 roots are D4+D4, D5+A2+A1, and A6+A2. All have rank8. The last two have determinants24 and21; a full-rank root sublattice R must satisfy det R=16[M:R]^2, excluding them. D4+D4 has determinant16 and index one, proving the assertion. For example D6+A1+A1 has a different level and is not included.

## 2. The acquired scalar-primitive sphere and mark

Draw uniformly on the ordinary integer eight-square shell of norm N, then apply a uniform left Hurwitz-unit phase to the unique odd-norm quaternion block. Every target Hurwitz vector has eight inverse phase preimages, giving the uniform full Hurwitz sphere. This phase argument and its supplier are in Section1 of the companion-comparison source. Reject unless the coordinates in a fixed Z-basis of O^2 have gcd one.

Equation(2) gives48 sigma_3(N) full sphere points for odd N. Removing scalar contents d with d^2|N gives

    S_N=48 sum_(d^2|N) mu(d)sigma_3(N/d^2)
       =48 N^3 product_(p|N)(1+p^(-3)).                 (3)

This is a count, not an algorithm evaluating an unfactored Euler product. The primitive factor at p^a is p^(3a)+p^(3a-3) for every a>=1. Compared with sigma_3(p^a), the acceptance is at least product_(p|N)(1-p^(-6))>=1/zeta(6). The actual rejection sampler therefore costs expected polynomial bit work.

Every scalar-primitive v with Q(v)=N has B-divisibility one. At odd primes this follows from det L=16 and primitivity. If all B(v,L) were even, tests against1,i,j,k would make each quaternion coordinate integral, and tests against omega=(1+i+j+k)/2 would make each block's coordinate sum even. Both block norms would be even, contradicting odd N.

Compute K_v=v^perp cap L and z in L with B(v,z)=1. Then K_v is even of rank7 and determinant32N. Put

    gamma_v=[z-v/(2N)] in A(K_v), eta_v=N gamma_v.       (4)

Gamma_v has order2N and quadratic value -1/(4N) modulo Z. Eta_v has order two and is independent of z. The odd discriminant part is cyclic of order N; the dyadic part has order32. A marked class means an integral isometry class of (K_v,eta_v). The vector is oriented: v and -v are distinct outputs.

## 3. Every gluing is realized

Fix a supplied marked complement (K,eta) from Section2, and T=Z e with B(e,e)=2N. Even overlattices of determinant16 that keep K and T primitive are graphs of anti-isometries from A(T) into A(K). The original vector supplies one. On the odd part all alternatives are its multiples by

    r modulo N with r^2=1 modulo N,                    (5)

of which there are2^omega(N). On the dyadic part, requiring eta fixes the graph: e/2 maps to eta. Primary decomposition makes these choices independent. This counts the roots; it does not list them, factor N, or acquire a fresh anti-gluing.

Every resulting overlattice Gamma has determinant16, trivial odd discriminant and the same dyadic discriminant form as L. Hence it is even of level2, so Section1 gives Gamma isometric to L. EVERY root pattern is thus realized in the same ambient integral class.

Write a_L=|Aut(L)| and a(K,eta)=|Aut(K,eta)|. Each Gamma has a_L isometries to L. Sending the distinguished e to its sphere vector and forgetting the identification of K has exactly a(K,eta) fibers. Consequently

    n(K,eta)=a_L 2^omega(N)/a(K,eta).                    (6)

There is no division by two: e is fixed as an oriented generator. For a fixed output vector the identifications of the supplied marked K with its complement are exactly its a(K,eta) isometries.

For the marked complement law pi_N under the scalar-primitive sphere, two supplied classes therefore satisfy

    pi_N(K1,eta1)/pi_N(K2,eta2)
        =a(K2,eta2)/a(K1,eta1).                         (7)

This holds for the underlying distribution even if the supplied classes were chosen from previous observations; it does not assert independence of those observations.

## 4. Actual ratio computation and unmarked classes

Integer kernels and Smith forms compute K and eta. Enumerate Aut(K), then retain those fixing eta. This has polynomial bit cost at fixed rank7: use the shortest-vector/projected-basis recursion in [Frame collisions and discriminant factor readout](semiprime-recovery-2026-12-01/frame-collisions-and-discriminant-factor-readout.md),Section3, at this fixed rank, or the complete isometry theorem cited in [High-rank short pairs and cyclic discriminant readout](semiprime-recovery-2026-12-01/high-rank-short-pairs-and-cyclic-discriminant-readout.md),Section4. Thus(7) is an acquired exact rational output without an inverse-probability or root inventory.

For unmarked K enumerate its order32 dyadic discriminant group. Count its nonzero order-two elements eta with q_K(eta)=-N/4 modulo Z such that the isotropic graph with e/2 leaves, in H_perp/H, the finite quadratic discriminant form of L. Call the count c_2(K). All groups have at most64 elements, so this is constant-size exact arithmetic after Smith reduction, without odd factorization. At least one eta qualifies for an actual supplied complement. Counting all dyadic graphs gives

    n(K)=a_L c_2(K)2^omega(N)/|Aut(K)|,
    pi_N(K1)/pi_N(K2)
      =c_2(K1)|Aut(K2)|/[c_2(K2)|Aut(K1)|].              (8)

The finite comparison uses QUADRATIC discriminant forms, not merely bilinear forms. Its dyadic graph has order2 and its residual group has order16. Equivalently sum(6) over Aut(K)-orbits of eligible eta; orbit-stabilizer gives(8).

## 5. What this does and does not supply

The common normalization is a_L 2^omega(N)/S_N. The count identities do not finely evaluate that scalar from N alone. Nor does(7) sample inside a named class: the proof counts all anti-gluings, whereas the algorithm computes only automorphism orders. Independent retries still pay the actual class probability.

The law is SCALAR-primitive. Filtering further for H(v,L)=O gives the different companion law. The full N I_2 frame source also has a content-tilted first marginal, as shown in [Full two-row Hurwitz frames with odd determinant](full-two-row-hurwitz-frames-with-odd-determinant.md),14743 bytes,SHA256 `7050d7dc4e1b082ff5d06b73b9ed16b75a7df366c94b1c63e063a736e384900c`,Section6. Neither conditional class bias is replaced by(7). A small global total-variation difference would not justify relative accuracy inside a rare class. No useful lower bound for companion class matches or all-input quarter-exponent factoring follows here.

Review receipt: ROOT proposed the mass question and independently checked the genus-one outline, orientation factor and primitive sphere total. The structured-frame reviewer supplied the marked refinement and this proof. Author, ROOT and the independent supplier reviewer read the complete9005-byte draft, SHA256 `a7918bc869404ab8d1a4572160fb71734b30557af9778615079358f12d426dbf`. Both independent whole reviews passed the theta/cusp/ADE proof, scalar-primitive census, oriented gluing fibers and finite dyadic ratio algorithm. The independent supplier reviewer also reopened both primary modular-form statements. Publication changes only the opening status and this receipt; the predecessor is preserved.
