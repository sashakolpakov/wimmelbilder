# Physical-coordinate repair of quaternionic pairs

9 December 2026. A simultaneous Hurwitz-integral output need not admit simultaneous ordinary integer coordinates. This note supplies two exact positive repairs, an explicit Gram obstruction valid in every ambient rank, and a separate dyadic obstruction with an odd short-core norm in quaternionic rank three. The statements concern the specified maps and data; they do not assert an algorithmic hardness result or the frequency of these examples under an acquired shell law. No arithmetic experiment was used.

Use the right-module conventions of [Quaternion-preserving integralization](quaternion-preserving-integralization.md), 15476 bytes, SHA256 `fc1d3d946fd2a3804e008288c5bd327be3353bb5a6f2157a0234840ebdb5747a`: O is the Hurwitz order, O_L is the ordinary integer-coordinate quaternions, <u,v>=sum conjugate(u_j)v_j, and quaternion-unitary matrices act on the left. The simultaneous theorem in [Three-block quaternionic integralization](three-block-quaternionic-integralization-with-an-unfactored-denominator.md), 10019 bytes, SHA256 `2afe7d8acd11cea9be64afc832011a90e3c7f773885fd21b4ea2800639ac110c`, promises Hurwitz outputs and a physical finish for one distinguished column. It remains unchanged.

## 1. A positive odd-column repair in rank two

Put pi=1+i and P=pi O=O pi. The quotient O/P is F_4. The suborder O_L is the inverse image of its F_2 subfield. Indeed P is the integer-coordinate lattice with even coordinate sum, so O_L/P has two elements. A Hurwitz quaternion has odd norm exactly when its residue modulo P is nonzero. The Hurwitz units surject onto F_4^*, for example using powers of omega=(1+i+j+k)/2. These are fixed finite coordinate facts and require no integer factorization.

Suppose u,v belong to O^2, |u|^2 is odd, and <u,v> belongs to O_L. Then exactly one coordinate of u has nonzero residue modulo P. After possibly swapping coordinates, multiply the first row by a Hurwitz unit so that u_1 becomes1 modulo P. Its first coordinate is now in O_L, and u_2 is in P, hence also in O_L. The cross product is unchanged by this common unit phase. Modulo P its value is now precisely the residue of v_1, which must therefore lie in F_2. Thus v_1 is in O_L too.

Finally multiply the second row by a Hurwitz unit that sends its v_2 residue to1 if it is nonzero; use the identity if it is zero. This leaves u_2 in P and makes v_2 integral. Both columns are now in O_L^2. The transformation is a diagonal unit phase and a possible block permutation, found by testing the fixed24-element unit list. It has deterministic polynomial bit cost and no prime search. The same conclusion holds if the second column has odd norm, by interchanging their roles.

More generally, this same rowwise construction works in any rank when the chosen column has exactly one nonzero residue modulo P. Odd total norm alone only forces an odd number of such rows, and does not give this stronger support premise beyond rank two.

## 2. An even/even Gram obstruction in every rank

Let

    omega=(1+i+j+k)/2,       eta=(1+i+j-k)/2,
    u=(1,1,0,...),          v=(omega,eta,0,...).

These Hurwitz columns satisfy

    |u|^2=|v|^2=2,       <u,v>=1+i+j,
    |<u,v>|^2=3.                                      (1)

Their positive Hermitian Gram matrix even has entries in O_L and Moore determinant4-3=1. Nevertheless NO pair of Lipschitz columns in ANY ambient rank has this Gram matrix.

To prove this, a Lipschitz column u' of norm two has precisely two nonzero real coordinates, each equal to+1 or-1. If these belong to the same quaternion block, that block has norm two. Its cross product with v' is conjugate(u'_j)v'_j and has squared norm2|v'_j|^2, which is even and cannot be three.

Otherwise u' has two distinct nonzero blocks, each a Lipschitz unit. After multiplying the corresponding coordinates of v' by the inverse unit phases, its cross product is x+y for integer-coordinate quaternions x,y with

    |x|^2+|y|^2<=|v'|^2=2.

If one norm is two, the other is zero and |x+y|^2=2. If only one is one, the sum norm is one. If both are one, x and y are among the eight Lipschitz units and their sum has squared norm0,2 or4. The remaining case gives zero. Thus the possible cross norms are0,1,2,4, never three. Extra coordinates cannot change this argument.

Consequently no quaternion-unitary map, even with arbitrary rational denominator and arbitrary zero padding, can turn the pair(1) into two physical integer-coordinate columns: such a map would preserve its full Gram matrix. This is an existence obstruction for this pair, not a general complexity lower bound.

## 3. A distinct odd-core obstruction to dyadic repair in rank three

Let h=4^e with e>=1, and supply an integer-coordinate quaternion z of norm h-3. Such z exists by the four-square theorem. Consider

    U=(1,1,0),       gamma=(omega,conjugate(omega),z).

Then

    |U|^2=2,       |gamma|^2=h-1 is odd,
    <U,gamma>=1,
    G=[[2,1],[1,h-1]],       det G=2h-3 is odd.        (2)

There is no R in U_3(O[1/2]) that sends both columns into O_L^3. The restriction to dyadic denominator support and this ambient rank is part of the statement.

We first establish the needed local fact directly. Over Q_2, a primitive four-coordinate vector beta in Z_2^4 has norm valuation zero when one or three coordinates are odd, valuation one when two are odd, and valuation two when all four are odd. In the last case its norm is4 modulo8. This proves both that the Hamilton algebra is a division algebra over Q_2 and that

    O_2={q:v_2(Norm q)>=0},                            (3)

where O_2 is the local Hurwitz order. For(3), clear the smallest power of two from the coordinates: the only nonintegral coordinates with integral norm are the all-half-integer Hurwitz case. In particular pi has norm valuation one and every element of valuation zero is a unit of O_2.

In a one-dimensional right quaternion space choose a basis e with nonzero Hermitian norm a in Q_2. Any full right O_2-lattice is e pi^j O_2 for one integer j. Indeed choose a coefficient alpha of minimum norm valuation in the lattice. Every other coefficient beta has alpha^(-1)beta in O_2 by(3), so alpha generates the lattice; elements of a given valuation generate the same valuation ideal pi^j O_2. For the Hermitian O_2-valued dual one has

    (e pi^j O_2)^#=e pi^(-j-2v_2(a))O_2.              (4)

Thus this quaternion line has a UNIQUE selfdual lattice, with j=-v_2(a). This is a local uniqueness statement, not a sampling or prime-factorization operation.

Return to(2). In the standard selfdual lattice L=O_2^3 let

    M=U O_2+gamma O_2.

Its Gram determinant is a2-adic unit, so its Gram inverse is integral and M is selfdual in its two-dimensional span. In any Hermitian-integral selfdual lattice L' containing M, the projector

    z -> [U gamma] G^(-1) [U gamma]* z

has coefficients in O_2 and lands in M. Hence L'=M orthogonal-sum K', with K' a selfdual lattice in the one-dimensional orthogonal complement. The same decomposition holds for L itself. Uniqueness(4) therefore forces L'=L.

Suppose now that a dyadic quaternion-unitary R makes both displayed columns Hurwitz-integral, a weaker condition than the desired physical finish. The selfdual lattice R^(-1)O_2^3 contains M, so it equals O_2^3. Therefore R and its inverse are integral at2. Its dyadic entries are already integral at all odd primes, whence R belongs to U_3(O).

Every rational quaternion-unitary matrix in U_3(O) is monomial. Each column has total norm one; its Hurwitz entry norms are nonnegative integers, so exactly one entry is a Hurwitz unit. Orthogonality gives a permutation of the occupied rows. Such maps only permute rows and multiply both columns in a row by a common left Hurwitz unit. They preserve the row cross products conjugate(U_j)gamma_j, up to permutation. One of these is omega, which is not in O_L. If both transformed columns were Lipschitz, every row cross product would lie in the multiplicatively closed O_L, a contradiction.

The Gram matrix(2) itself DOES have a physical representative in the same rank: take U'=(1,1,0), gamma'=(1,0,z'), where z' is an integer quaternion of norm h-2. The four-square theorem supplies such z'. Thus this failure belongs to the supplied pair's dyadic orbit, not to Gram representability. In particular, a known same-rank dyadic quaternion-unitary ancestry from a physical pair would exclude this example. A rank deletion changes that premise and cannot silently retain it.

## 4. A paid escape using one common zero block

The particular odd-core family in Section3 has an explicit dyadic repair after adjoining ONE quaternion block that is zero in BOTH columns. Write

    U=(1,1,0,0),       gamma=(omega,conjugate(omega),z,0).

Since |z|^2=h-3 is1 modulo four, exactly one of its four integer coordinates is odd. Choose a Lipschitz unit r so that rz=1 modulo 2O_L. Testing the eight Lipschitz units finds one. Then

    q=(1+rz)/2 belongs to O_L,
    a=(1,1,conjugate(r),1)^t,       |a|^2=4,
    R=I-aa*/2,                     R*R=I.             (5)

This is a written quaternion-unitary reflection with dyadic entries. Direct calculation gives a*U=2 and a*gamma=1+rz=2q, hence

    RU=(0,0,-conjugate(r),-1),
    Rgamma=(omega-q,conjugate(omega)-q,
             z-conjugate(r)q,-q).                    (6)

The last two coordinates of each column are already Lipschitz. On each of the first two rows the long column is zero, so the single-coordinate Hurwitz-unit finish can make the corresponding gamma coordinate Lipschitz while leaving that zero unchanged. This obtains a simultaneous physical finish of this exact family in deterministic polynomial bit work.

The extra row must be a common zero row, not merely a row where U vanishes. If no such row is already supplied, this operation adds four physical real coordinates. It neither supplies an arbitrary nonzero helper row nor proves a net dimension decrease after later deletions. It makes no assertion about the law of a transported shell state. The construction shows concretely why the rank-three obstruction cannot be extended to this padded family.

## 5. An actual supplied-line deletion from a physical pair

Let U_0,gamma_0 denote the four-row padded pair in Section4 and let T be the complete repair matrix there, including its final row phases. Thus

    U_phys=T U_0,       gamma_phys=T gamma_0

are both Lipschitz. The reflection has ordinary denominators dividing two and the phases have denominators dividing two, so T has ordinary denominators dividing four. Consequently

    w=4T e_4 belongs to O_L^4,       |w|^2=16.          (7)

It is orthogonal to BOTH physical columns. The explicit dyadic map T* aligns w with4e_4 and returns the padded pair. Deleting the common zero coordinate produces the rank-three obstruction, with the core norm h-1 unchanged.

In fact NO dyadic quaternion-unitary alignment of this same supplied line can simultaneously retain physical coordinates for both columns after deletion. Suppose A maps wH onto the fourth coordinate line and both transformed columns are physical. Write Aw=e_4 q with |q|^2=16. A dyadic unit-norm phase on that removed coordinate sends q to four; this does not affect either column because both are perpendicular to w. Thus we may assume Aw=4e_4. Then AT fixes e_4, so it is the orthogonal block sum of a dyadic quaternion-unitary B in rank three and the identity on the fourth coordinate. Its action on U_0,gamma_0 would make the rank-three pair physical, contradicting Section3.

This is a supplied, integral, norm-sixteen line and a physical input pair. Its proof covers all dyadic quaternion-unitary alignments of that line. It makes no assertion about odd-denominator alignments, different supplied lines, a rank-population bound, or the probability of this input under a shell source. Adding back the common zero block as in Section4 repairs this exact example but charges back four physical coordinates.

## 6. Scope for the next structured state

The first obstruction has even column norms and persists in every ambient rank and for arbitrary denominator support. The second has an odd core norm and Lipschitz cross product, but only rules out a DYADIC map in quaternionic rank three. With additional blocks its orthogonal complement is no longer a line; with odd denominator support the passage from local integrality to global U_3(O) no longer follows. No extension of that second obstruction is claimed here.

These examples do not claim positive probability under a particular deletion pushforward or shell sampler. They show that a promised integral Gram, or an odd core norm by itself, is insufficient for the indicated physical-finish interface. A new realization of the same Gram, a map with enlarged denominator support, and a reconditioning that retains a prescribed long operand are different operations. The acquired rank-two odd-column repair is a genuine finite operation on the supplied pair, and its precise hypothesis is retained.

Review receipt: the 11474-byte predecessor, SHA256 `fbb431aa6b40e665d55b4b4fbbfb139d622c51a8ea11d8fce486e990525f245c`, received a ROOT whole-file pass. The complete 13304-byte final draft, SHA256 `2af50f8ce8f55442de682a8dd256e90abfc9af7ef65c3384ad1f583f22bb84f8`, received author and independent dyadic whole-file passes; ROOT checked its complete supplied-line-deletion append diff. ROOT and dyadic supplied the examples and positive repairs; structured supplied the elementary local valuation proof and assembled the scope checks. Publication changes only status and this receipt.
