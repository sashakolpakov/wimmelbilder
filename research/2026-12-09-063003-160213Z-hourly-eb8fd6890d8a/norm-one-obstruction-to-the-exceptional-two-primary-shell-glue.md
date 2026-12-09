# A norm-one obstruction to the exceptional two-primary shell glue

Finalized 9 December 2026 after complete author, root, and independent review. This gives a precise obstruction for one acquired complement. It does not bound useful target automorphisms of the original long-vector complement.

Use the uniform joint law and adjustable parameters from [uniform joint orthogonal shells with a primitive short core](uniform-joint-orthogonal-shells-with-a-primitive-short-core.md) and [primitive shell census and quarter rank stationary gibbs](primitive-shell-census-and-quarter-rank-stationary-gibbs.md). Thus k>=64, h=2^(16 ceil(L/k)), and

    alpha=(a,x,0), v=(b,0,y) in Z^(k+8),
    alpha^2=N odd, v^2=h, alpha.v=0, gcd(b)=1.

If alpha is not primitive, its content gives a proper factor of N. Otherwise put A=alpha-perp intersect Z^(k+8) and K=v-perp intersect A. Then A=L_alpha orthogonal-sum Z^4, with L_alpha=(a,x)-perp intersect Z^(k+4). The frame is saturated, det A=N, det K=Nh, and D(K) is cyclic.

## Exact exceptional glue

Choose z in A with z.v=1 by Smith form and put kappa=z-v/h. An automorphism psi of K acts on [kappa] by a root delta of delta^2=1 mod h. The four possibilities are +/-1 and +/-(1+h/2). The first two extend to A by assigning the corresponding sign to v. For an exceptional action compose with -Id_K if necessary to take delta=1+h/2. This only globally negates the target sign pattern.

The explicit glue calculation in [auxiliary shell complements and discriminant gluing](semiprime-recovery-2026-12-01/auxiliary-shell-complements-and-discriminant-gluing.md) makes psi orthogonal-sum Id_(Qv) an isometry A to

    A_delta=(K orthogonal-sum Zv)+Z(delta kappa+v/h).

Write A_0={u in A:u.v even}, Z_0={u in Z^(k+8):u.v even}, and g=z-v/2. Then

    A_delta=A_0+Zg,     U_delta=Z_0+Zg,
    A_delta=alpha-perp intersect U_delta.                 (1)

For the first equality, A_0=K+Zv+2Zz, h z-v is in K, and twice the new glue generator is 2z+(h z-v). Also that generator differs from g by (h/2)z in A_0. The ambient U_delta is integral unimodular: Z_0 has index two, 2g is in Z_0, g is outside Z^(k+8), g^2=z^2-1+h/4 is integral, and g pairs integrally with Z_0. Finally alpha is in Z_0 and alpha.g=0, proving the last equality in (1). No even-lattice quadratic refinement is used.

## A completely explicit unit deficit

Let S={i:v_i odd} and w=|S|. Since h=0 mod4, w is a positive multiple of four. The half-integral coset of U_delta has half-integer coordinates precisely on S and therefore squared norm at least w/4. For w>=8 it contains no norm-one vector. The norm-one vectors in Z_0 are exactly +/-e_i for i outside S. Thus

    #{u in A:u^2=1}=2 #{i:alpha_i=0},
    #{u in A_delta:u^2=1}=2 #{i:alpha_i=0 and v_i even}.    (2)

If some alpha_i=0 and v_i is odd, these counts differ. In the actual sparse frame any odd coordinate of y suffices. Therefore, under the checkable conditions

    w>=8,                 y has an odd coordinate,        (3)

EVERY automorphism of K has auxiliary action +/-1 and extends to A. Its order-N action is already induced by Aut(L_alpha): free norm-one summands do not enlarge that image. This is containment, not equality, because an arbitrary base automorphism need not preserve v.

Reducing the half-integral coset modulo Z identifies U_delta with one chirality of D_w^+ orthogonal-sum Z^(k+8-w); a coordinate sign change exchanges the chiralities. For w=4 the new half-coset has norm-one vectors and D_4^+ is isometric to Z^4 by a Hadamard matrix divided by two. Thus the norm deficit argument genuinely requires w>=8. The potentially new auxiliary branches of the unfiltered source are confined to

    y entirely even, OR w=4.                              (4)

No small probability is asserted for the first branch. Given b, y is uniform on the four-square shell m=h-b^2. Its exact all-even probability is zero for 4 not dividing m, 1/3 for m=4 mod8, and one for m=0 mod8 (including zero). Jacobi's formula proves the 1/3, and the squares modulo eight prove the last assertion. Conditioning onto (4) may be affordable and is not covered by the obstruction.

## The obstructed subfamily is actually acquired

The direct radial proof supplies at least vol(B_k(R_+))/8 primitive inner b with sum b_i odd, where R=sqrt(h), R_+=R+sqrt(k)/2. Their residual m is odd and at least h/(2k).

For a fixed parity pattern the side-two cells bound its point count inside B_k(R) by vol(B_k(R+sqrt(k)))/2^k. The ratio of this volume to vol(B_k(R_+)) is at most two when R>=64k^3. Consequently the number of b with at most seven odd coordinates is at most

    2^(1-k) sum_(j=0)^7 binom(k,j) vol(B_k(R_+))
       <=2^(1-k) 8k^7 vol(B_k(R_+))
       <vol(B_k(R_+))/16                 for k>=64.

Removing these leaves at least vol(B_k(R_+))/16 primitive good b. Each has at least nine odd coordinates; its odd residual forces y to have an odd coordinate. Hence every completed pair from this subset satisfies (3).

In one whole attempt the subset has radial probability at least 1/(32 A_rad), A_rad=1+sqrt(k)/2. The short Jacobi ticket accepts with probability at least 1/(2 L_h k), and the long one-attempt shell construction with probability at least 1/(96 L_N(k-1)). The joint one-attempt probability of (3) is at least

    1/[6144 A_rad L_h L_N k(k-1)].                        (5)

Total one-attempt acceptance is at most one, so the exact uniform J law assigns at least (5) to (3). Rejection on these parity tests acquires the exact conditional subfamily in polynomial expected bit work. This is a statement about the actual source law, not a random-lattice surrogate.

## Status

At quarter rank complete Aut(K) enumeration remains paid. On the explicitly acquired subfamily (3), however, its N-image was already present in the base L_alpha. No input-uniform lower bound for a mixed base action was found, and no useful event was established on the remaining branches (4). This is a scoped structural obstruction, not a global impossibility result. The all-input expected classical L_N[1/4,O(1)] factoring target remains unproved.

Review record: the author, root, and independent reviewer each read the entire 5938-byte mathematical predecessor (SHA256 632487a9549adaf87a146486818152fdebf4b4f3cf98d956fd28316fcc2253af). Final changes replace draft wording, make dependency links explicit, and add this record; no mathematical text changes.
