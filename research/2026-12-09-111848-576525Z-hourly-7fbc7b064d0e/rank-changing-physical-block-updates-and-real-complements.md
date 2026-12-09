# Rank-changing physical block updates and real complements

9 December 2026. Publication manuscript. A paid singular two-row conditional changes the split quaternionic rank at EVERY odd prime dividing the input, with constant probability and no factorization. For this particular initialization, however, the resulting real complement almost never stays in the starting integral isometry class. These are exact statements about one specified kernel, not a mixing claim or an obstruction to other coupled updates. No arithmetic experiment was used.

The normalized physical block supplier is [Uniform physical two-row quaternion frames](uniform-physical-two-row-quaternion-frames.md),17537 bytes,SHA256 `3977ce193c9419be6e429814dced4632e839d94f71b2c575f2d1c96615cc87d3`. It handles every positive-semidefinite residual binary Gram, including the singular case. The seed is supplied by [Primitive seeds and uniform four-square conditionals](semiprime-recovery-2026-12-01/primitive-seeds-and-uniform-four-square-conditionals.md),11557 bytes,SHA256 `75887683cb40a4185471ed506adf54e9790ba6aa2ad9267bd967da8582b1e053`. The physical eight-sphere count and order-primitivity test are recorded in [Real complement comparisons for physical quaternion companions](real-complement-comparisons-for-physical-quaternion-companions.md),9568 bytes,SHA256 `e1ff393fcb38582cbfb25b05c6f5bd918b49d83225bbe46f322ec0a5fc5be6c2`. Frozen dependencies are unchanged.

## 1. An actual singular-block update

Let N>1 be odd. Write O for the Hurwitz order, O_L for its integer-coordinate suborder, and h(v,w)=sum conjugate(v_i)w_i. Acquire a scalar-primitive q in O_L of norm N. Here scalar-primitive means that its four integer coordinates have greatest common divisor one; the cited seed source supplies this on every odd input in expected polynomial bit work.

In three quaternion rows take

    v=(q,0,0), w=(0,q,0), C=(v,w), C* C=N I_2.       (1)

Fix the middle row and update rows1 and3 using the full physical conditional. Their residual Gram is diag(N,0). The new second-column entries must be zero, while the new first column is exactly a uniform ordinary integer eight-square representation u=(u_1,u_2) of N. Thus the actual updated frame is

    v'=(u_1,0,u_2), w'=(0,q,0).                        (2)

Every u on that sphere occurs once. No postselection or altered conditional is used in(2). All work is expected polynomial in log(N+2).

Put H_N=N^3 product_(p|N)(1-p^(-2)). The full integer eight-sphere has16 sigma_3(N) points, and exactly16H_N have h(u,O^2)=O. The latter condition is tested by an integer normal form, without factoring N. Consequently

    Pr(u is order-primitive)=H_N/sigma_3(N)
          >=1/[zeta(2)zeta(3)].                        (3)

The ratio is used to prove the probability bound, not evaluated by the algorithm. Indeed sigma_3(N)<=N^3 product_(p|N)(1-p^(-3))^(-1). The primitive condition implies scalar primitivity but is stronger.

## 2. Simultaneous local rank change

For each odd p dividing N, choose a split identification O/pO=M_2(F_p) for the PROOF ONLY. It turns a three-by-two quaternion matrix into a six-by-four scalar matrix. Its rank is independent of the chosen split chart.

Since q is scalar-primitive, its reduction at p is nonzero and has determinant N=0. It therefore has rank one. The initial matrix in(1) has scalar rank two: the two rank-one blocks have disjoint row and column supports.

If u is order-primitive, the four-by-two scalar stack of u_1,u_2 has rank two at every such p. To verify this equivalence, the row map [conjugate(u_1),conjugate(u_2)] is surjective precisely when the right ideal h(u,O^2) is all O; in the split chart quaternion conjugation is the symplectic adjoint, which preserves the relevant stack rank. In(2), this rank-two first-column stack and the rank-one q in the middle row have disjoint row supports. Hence

    rank_Fp(C before)=2, rank_Fp(C after)=3
               for EVERY odd p dividing N.            (4)

Thus one acquired update changes an actual N-local module invariant with probability at least the absolute constant(3), even for prime powers. This is not merely a rational ambient rotation or a claimed asymptotic support argument.

With four quaternion rows, start with q in row1 of column1 and q in row2 of column2, all other entries zero. Update rows1,3 and then rows2,4. The two independent singular conditionals give disjoint-support uniform eight-spheres u and t. On the event that both are order-primitive, of probability at least [zeta(2)zeta(3)]^(-2), the eight-by-four split scalar matrix has rank four at EVERY p dividing N. No assertion about the stationary distribution or a useful real discriminant action follows from this construction.

The singularity matters. For an invertible two-row block B, replacing it by B' with the same Gram gives the rational quaternion-unitary map T=B'B^(-1). Its denominators divide the Moore determinant delta of B*B. If gcd(delta,N)=1, this map and its inverse are integral at every p dividing N, so the full split scalar rank cannot change there. Equations(1)--(4) bypass this argument through a rank-one residual Gram; no inverse B is used.

## 3. Exact real class loss in this kernel

For a nonzero integer vector z in Z^d put K_z={x in Z^d:z dot x=0}. Its norm-one vectors are exactly the signed coordinate vectors whose coordinates of z vanish. Thus

    #{x in K_z:|x|^2=1}=2(d-support(z)),               (5)

where support counts nonzero REAL integer coordinates. This count is invariant under every integral real lattice isometry, without a marking assumption.

In(1), both K_v and K_w lie in Z^12 and have at least16 norm-one vectors, because q uses at most four real coordinates. In(2), K_v' has2(12-support(u)) such vectors. If support(u)>4, this is at most14. Therefore

    support(u)>4 implies K_v' not isometric to K_v
                    and K_v' not isometric to K_w.     (6)

The starting complements K_v and K_w are isometric by the row swap. The failure in(6) holds for the COMPLETE integral isometry relation, not just for one convenient rational comparison or a restricted isometry family.

A union over the70 coordinate four-planes in Z^8 gives

    Pr(support(u)<=4)
       <=70 r_4(N)/r_8(N)
        =35 sigma_1(N)/sigma_3(N)
       <=35(1+log N)/N^2.                             (7)

Here r_4(N)=8 sigma_1(N) and r_8(N)=16 sigma_3(N) for odd N. Also sigma_1(N)<=N sum_(d<=N)1/d and sigma_3(N)>=N^3. Lower-dimensional supports are covered by the same union; overlaps only increase the upper bound.

Combining(3),(6),(7), the single paid transition simultaneously increases the local rank at all primes dividing N and leaves the starting real complement class with probability at least

    1/[zeta(2)zeta(3)]-35(1+log N)/N^2.                (8)

Its new companion-pair class-return probability Pr(K_v' isometric to K_w) is at most the right side of(7). In particular an integral complement isometry cannot be transported along EVERY realization of this rank-changing update. This does not rule out another coupled update, an additional paid class selector, or a different initialization. The four-row disjoint-support construction similarly supplies local rank four but has not been given a useful marked class-return estimate.

The local rank in(4), the global real isometry class in(6), and the induced automorphism of a cyclic discriminant group are distinct data. This note acquires the first change and bounds one specific class-return event; it acquires no mixed square root of one modulo N and no new all-input factor probability.

## 4. The natural nonsingular transport has an explicit factor test

This separate lemma applies to a block-supported ambient comparison. Write a physical norm-N vector as v=(a,c), with a its eight real coordinates in the updated two quaternion rows and c the unchanged coordinates. Suppose a rational orthogonal map

    T=R direct-sum I, T v=v' in Z^d                    (9)

is proposed as an integral transport of the real complement: T(K_v) is contained in Z^d. The actual map B'B^(-1) of an invertible quaternion block is one example. The following argument does not assume that its displayed denominator is minimal.

For every integer x, the vector Nx-(v dot x)v belongs to K_v. Applying T and using the integrality hypothesis gives

    N T x=T[Nx-(v dot x)v]+(v dot x)v' in Z^d.          (10)

Hence the reduced common denominator of T divides N. If c is nonzero, put g=gcd(c_1,...,c_(d-8))>0. For each block coordinate e_j, Bezout's identity for c provides an integer outside vector y with c dot y=-g a_j. Thus (g e_j,y) belongs to K_v. Its image is (g R e_j,y), proving g R integral. Together with(10),

    reduced denominator(T) divides gcd(N,g).           (11)

Since c is nonzero and |c|^2<=N, one has1<=g<=sqrt(N)<N. If gcd(N,g)>1, this is already a proper factor of N, directly computable from the unchanged coordinates before acquiring the transport. If gcd(N,g)=1, (11) forces T to be an integral orthogonal matrix, hence an ambient signed permutation. On primitive real complements its discriminant action is the global plus sign for the extension v to v'; it cannot supply a new mixed sign.

If c=0, this argument deliberately makes no assertion beyond(10): the whole nonzero vector lies in the updated two-row block, and its complement splits off the unchanged coordinate lattice. That is the original low-rank comparison problem, not a higher-rank transport gain.

Consequently this natural block-supported transport either has an already visible proper factor in the unchanged-coordinate content or extends ambiently. The criterion does NOT cover an arbitrary nonlocal isometry K_v to K_v' discovered after the block update, nor a separate coupling that transports a different marked lattice. Those remain distinct possible operations.

Review receipt: author, ROOT and the independent primary-supplier reviewer completely read the7781-byte predecessor, SHA256 `91be85d3abc7428d460fa504eb1e25cabcccf9006867ce9a9953c08e37a00bf5`. ROOT and the independent reviewer then passed the complete literal change to10287 bytes,SHA256 `e572ed320f44f1d656482a6fa4651b8309307a4a7e18cc1274cb7b7c8eb4dba9`: portable relative links, Section4 and receipt. Publication changes only status and this receipt. The final source was read back in full, dependency pins and links checked, and its exact bytes queued for the archive. Frozen dependencies remain unchanged.
