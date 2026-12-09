# Quaternion-preserving integralization

Publication manuscript, 9 December 2026. This constructs right-quaternion-linear orthogonal integralization maps. Quaternionic rank at most two needs no denominator factorization; arbitrary rank uses supplied denominator primes with an explicit numerical charge. The output has integer real coordinates. No new short vector, norm representation from scratch, joint conditional, or factorization algorithm is inferred. No arithmetic experiment was used.

Let O be the Hurwitz order and O_L=Z+Zi+Zj+Zk. Vectors are columns in a RIGHT O-module, with

    <x,y>=sum_j conjugate(x_j)y_j,
    |x|^2=<x,x>,       A*=conjugate(A)^t.

Matrices act on the left and are unitary when A*A=I. Their underlying real matrices are orthogonal and commute with right multiplication by i,j,k. Earlier left-module conventions can be converted by coordinatewise conjugation.

## 1. Statements and invoice

Supply v in H_Q^n of integer squared norm, in an ordinary binary rational representation with common denominator D. In quaternionic rank n<=2, a deterministic polynomial-bit algorithm, WITHOUT factoring D, produces a unitary R with Rv in O_L^n and denominator support contained in2D.

In arbitrary rank, supply D=2^(e_2) product_(p odd) p^(e_p) with its factorization. The algorithm has bit work and written heights polynomial in

    n, input bits, 1+sum_(p odd) e_p p^12.              (1)

The numerical p^12 charge is retained. All transformations are explicit and use only the supplied denominator primes and2. At primes of an odd marked norm N coprime to this support they are integral and invertible and map the marked vector to its output, preserving the inherited synchronized identification. No mixed-sign conclusion is asserted.

## 2. Dyadic quaternion-unitary gates

Hurwitz rounding has squared covering radius at most1/2: in a centered integer cube, the better of its integer and all-half translates has that bound. This gives left and right norm-Euclidean division. In particular finite-rank right O-submodules are free, and primitive vectors extend to O-bases.

Put pi=1+i. The two-sided ideal pi O=O pi is the integer-coordinate lattice with even coordinate sum. An element lies in this ideal exactly when its norm is even. Moreover O/pi O=F_4 and pi^2O=2O. The 24 Hurwitz units surject onto the 12 units of O/2O, with kernel{+1,-1}. These statements follow directly from the integer/half-integer coordinate descriptions: there are16 residue classes modulo2O and4 in its maximal ideal; two distinct Hurwitz units agree only when antipodal.

Use block swaps, diagonal Hurwitz-unit phases, and the two-block gate

    A=pi^(-1)[[1,1],[-1,1]],       A*A=I.              (2)

The scalar acts on the left in every entry. Let v be dyadic of integer squared norm and choose E>=0 with beta=pi^E v in O^n; ordinary denominator2^s permits E=2s. If E>0, |beta|^2 is even, so an even number of entries have odd norm. Pair them. For each pair a,b choose a unit epsilon with epsilon b=a modulo2O. Both a+epsilon b and -a+epsilon b lie in2O, and (2) sends the pair into pi O. Previously even-norm entries already lie in pi O and are untouched.

Let G be the product of these phases and pair gates. Then beta'=pi^(-1)G beta belongs to O^n, and the actual unitary map on v is

    R_E=pi^(-E)G pi^E,
    R_E v=pi^(-(E-1)) beta'.                           (3)

Entrywise conjugation by pi^E depends only on E modulo4, since pi^4=-4 is central. Thus (3) uses a fixed finite set of dyadic gates and lowers E by one. The zero vector is immediate. There are O(nE) constant-height gates and polynomial written heights.

An individual output Hurwitz quaternion can be made Lipschitz integral by one more unit phase. If q=b/2 has four odd integer entries, choose a in{+1,-1}^4 with a=b modulo4. Then epsilon=a/2 is a unit and conjugate(epsilon)q=conjugate(a)b/4 is in O_L. Applying these phases coordinatewise preserves right-quaternion linearity and finishes physical integer coordinates.

These operations also generate U_n(O[1/2]). Reduce the first unit column of a supplied unitary matrix by (3); an integral Hurwitz column of norm1 has exactly one unit entry. A phase and swap send it to the first coordinate. Other columns vanish there, and induction handles the remaining unitary block. The finite generators are phases, swaps, gate(2), their inverses, and the four entrywise conjugates in (3). This will certify finite residue reachability, not an infinite-group navigation oracle.

## 3. An odd-denominator neighbor without a full-image assumption

For d<=2 supply beta in O^d and an ODD integer D such that |beta|^2 is divisible by D^2. Define

    L_0={z in O^d:<beta,z> in DO},
    Lambda=L_0+(beta/D)O.                              (4)

No scalar primitivity or factorization of D is needed. Modulo D put S(a)=beta a and T(z)=<beta,z>. The trace pairing Trd(conjugate(a)b) on O/DO is perfect for odd D: its Gram determinant on an integral Hurwitz basis is4. Direct sums have the same property, and S,T are adjoint. Annihilator counting therefore gives

    |image S|=|image T|,       [O^d:L_0]=|image T|.      (5)

The added quotient has order |image S|. Indeed beta a/D is integral exactly when S(a)=0 modulo D, and any such integral added point already belongs to L_0 because

    <beta,beta a/D>=|beta|^2a/D in DO.                  (6)

The cross terms with L_0 and all self-pairings of the added span are in O. Thus Lambda is Hermitian-integral and has the same covolume as O^d by (5)--(6); it is selfdual and unimodular. Surjectivity of T onto O/DO was not assumed.

For a single p this explicitly includes a rank-one local image. Identify O/pO=M_2(F_p) and stack beta into a 2d-by-2 matrix B of rank s. Both B*Z and BA have F_p-dimension2s, so both indices are p^(2s), whether s=1 or2. Equation(6) is what makes the cancellation valid.

The lattice(4) is acquired by integer kernel and Hermite computations in fixed real rank at most8. One may reduce beta modulo D^2O first; the norm congruence and inclusion of beta/D are preserved. No local splitting or factorization is needed by the actual computations.

## 4. Effective rank-two unimodular splitting

In quaternionic rank one, a free selfdual Hermitian O-lattice has a unit basis. In rank two find a shortest nonzero v_0 in Lambda by exact SVP in its real rank-eight rational lattice. Its norm a is a positive integer. It is right-primitive: a common nonunit RIGHT divisor of its two O-basis coordinates would divide its norm by at least2 and produce a shorter vector. Hurwitz Euclidean row reduction therefore extends it to an O-basis (v_0,z).

Write its Gram matrix [[a,b],[conjugate(b),c]]. Unimodularity gives the Moore determinant ac-|b|^2=1: the real covolume ratio to O^2 equals (ac-|b|^2)^2. Replace z by z-v_0 q, taking q in O within squared distance1/2 of b/a. Then |b'|^2<=a^2/2 and the second norm becomes

    c'=(1+|b'|^2)/a<=1/a+a/2<a,       if a>=2.

This contradicts shortestness, so a=1. Its right O-line splits orthogonally and integrally, leaving a rank-one unimodular complement and hence a second unit vector. Thus Lambda has an orthonormal O-basis E. The existence of a primitive extension above is a proof step, not an unpriced module-basis subroutine: after the first SVP, integer linear algebra computes the Hermitian orthogonal kernel, and fixed real-rank-four SVP finds its second unit. All operations are polynomial-bit.

The unitary E* sends beta/D into O^d. Its entries lie in D^(-1)O and have quaternion norm at most1, so their real-coordinate heights are O(log D). For arbitrary unfactored D=2^eD_odd, apply this odd-denominator construction to 2^e v. Its norm is still integral. The resulting v is dyadic Hurwitz, and Section2 finishes. The ramified two-primary trace pairing was not used. This proves the factor-free low-rank statement.

## 5. Three-block finite search for higher rank

For a supplied odd prime p, the compact rational group U_3(H) is connected, simply connected and absolutely almost simple of type C_3. It is noncompact at2: q=(1,1,2,sqrt(-7)) over Q_2 has quaternion norm -1, so (q,1,0) is isotropic. [Kneser--Platonov strong approximation, Rapinchuk Theorem2.3](https://library.slmath.org/books/Book61/files/70rapi.pdf), with S={infinity,2}, gives every integral odd-prime reduction while imposing integrality at all other odd primes. At odd p the Hurwitz model is smooth and split, and its reduction is Sp_6(F_p).

The finite dyadic generating set proved in Section2 consequently realizes all these reductions. A three-quaternion column modulo p has p^12 coefficient states. Breadth-first search under the fixed three-block generators costs polynomial in p^12 and log p and returns a word of length at most p^12-1 in its orbit. Generation is used at fixed rank3; no polynomial height bound for the variable-rank full-matrix synthesis induction is required.

The required target is supported in TWO quaternion blocks, not one. Under O/pO=M_2(F_p), a quaternion column becomes a six-by-two matrix. Its columns have a prescribed alternating Gram matrix. Their span has dimension at most2 and embeds isometrically into the first four symplectic coordinates: a nondegenerate pair uses one hyperbolic plane, an independent isotropic pair uses a two-dimensional isotropic space in four dimensions, and rank one keeps its column relation. Symplectic Witt extension supplies an element of Sp_6(F_p) making the third quaternion block zero. Different rank-one column relations are not claimed to be one orbit. This proves exactly the reachability needed by the search.

For a longer numerator keep two pivot quaternion blocks containing a nonzero residue, and process each external block with this three-block search. Earlier zeros remain untouched. After clearing the word's powers of two, the numerator gamma is supported modulo p in the pivot, and its total norm is divisible by p^2. Exterior p-divisible coordinates contribute norms divisible by p^2, so the pivot norm is also divisible by p^2. Apply the d<=2 neighbor(4) with D=p to that pivot; it may use the pivot residue modulo p^2O, keeping its basis bits polynomial in log p. Its unitary E* sends the pivot into pO^2. Outside it, the numerator was already in pO. Thus the current physical vector is transformed by a quaternion-unitary map and its denominator loses one factor p; only powers of two are introduced. A wholly zero residue permits ordinary cancellation instead.

Repeat for all supplied odd denominator primes. The finite words have total length O(n sum e_p p^12). Neighbor entries lie in p^(-1)O and hence introduce only p and2. Odd denominator exponents decrease step by step, while dyadic exponents grow additively by these word lengths and fixed-rank neighbor denominators. Numerators and transformation matrices have polynomial heights in (1). This proves the full invoice. The final dyadic reduction and block phases retain quaternionic linearity. A fixed number of supplied quaternion-orthonormal columns can likewise be aligned successively; fixed columns are preserved and only a constant number of the height recurrences is used.

## 6. Scope for the structured-shell problem

This acquires simultaneous standard quaternion action and physical integrality for ONE supplied vector. In particular, after a separately acquired straightening of transported rational quaternion operators with priced support, the present operation makes the long vector U integral while preserving the now-standard operators. The factor-free rank-two terminal also handles arbitrary binary odd denominators, including rank-one local images. These are point-conditioned constructive operations.

Other transported vectors undergo the same known unitary maps, but their integrality is not asserted. A short core gamma can remain rational although its norm and <gamma,U> are preserved. Deleting a supplied line w changes its full-frame scalar to

    h_W=(hm-|H(w,gamma)|^2)/m,

in the earlier left-module convention, where m=|w|^2. The new numerator need not have a supplied affordable factorization, and neither its integrality nor its suitability as a next height is automatic. Simultaneous integralization of gamma and U is a separate two-vector Gram problem, not an output of the one-vector theorem.

No new core is acquired and no post-deletion density identity is supplied. The exact next-fiber and weighting requirements in [Reconditioning after a dyadic four-frame deletion](reconditioning-after-a-dyadic-four-frame-deletion.md) remain distinct. The real small-prime compiler [Integralization with factored small-prime denominators](integralization-with-factored-small-prime-denominators.md) and its [small-rank/known-line companion](small-rank-integralization-and-known-quaternion-line-deletion.md) remain unchanged. No all-input factorization conclusion follows.

## 7. Deleting one supplied quaternion line with standard action retained

Supply w in O_L^t, m=|w|^2>0, and an integral U with <w,U>=0. Supply a priced factorization of m. Construct q in O_L with |q|^2=m by enumerating a four-square representation of each supplied prime and multiplying; the numerical prime cost is within (1). Put xi=w q^(-1). Then |xi|^2=1 and its denominator divides m. The compiler makes xi physically integral; a unit phase and block permutation give a quaternion-unitary R with R xi=e_1 and Rw=e_1 q. The second identity follows from RIGHT linearity.

Orthogonality gives conjugate(q)(RU)_1=0, so the first block of RU vanishes. Apply the compiler only on the remaining blocks, whose squared norm is the integer |U|^2. Freeze the first block and delete it. The result U' is physically integral, its norm is unchanged, and its quaternion action is still the STANDARD right action. When t=1, orthogonality forces U=0. Scalar coordinates a_0 and x in a larger marked vector are unchanged.

Cost is polynomial in t, input bits, and 1+sum_(p odd) v_p(m)p^12. Denominator exponents in the second invocation are polynomially bounded by the first invoice. No denominator prime other than2 and the supplied primes of m appears. The synchronized identification at N is preserved when this support is coprime to N. This operates on the same supplied line and long vector.

Apply the same maps to a core gamma with |gamma|^2=h-1 and <gamma,U>=-a_0, and write its post-map coordinates as (y,c). Then

    |y|^2+|c|^2=h-1,       <c,U'>=-a_0,
    |y|^2=|<w,gamma>|^2/m,
    1+|c|^2=h-|<w,gamma>|^2/m.                       (7)

These are exact pushforward equations. In general c is rational, |c|^2 need not be integral, and the second integralization can depend on U. Consequently (7) is not an identity with the already-acquired uniform INTEGER free-completion law. The original coordinate-block case has that law identity separately. This compiler supplies no corresponding reweighting or joint reconditioning for an arbitrary w; the scalar and next-fiber requirements in Section6 remain.

Review receipt: Author, ROOT, dyadic and structured whole-read the 13348-byte predecessor, SHA256625d87fdde048b12191395fd3df5172da407052e7941fcf58a1e0156de2a7e23. ROOT, dyadic and structured independently read the complete Section7/receipt diff to the 15205-byte draft, SHA256ff528ac38aee9ed502310804a6b023e386d358ea42e74655afa36d93b9fdf29e. All passed. Publication changes only the opening status and this receipt; the complete published bytes were read back and every workspace dependency was checked.
