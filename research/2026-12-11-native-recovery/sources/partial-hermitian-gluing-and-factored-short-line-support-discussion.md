# Partial Hermitian gluing and factored short-line support

This LOCAL continuation gives an actual quarter-budget acquisition from a written odd-rank native Hermitian lattice. It produces a small integer together with a saturated ideal line whose norm divides that integer. The integer and hence the line support can be factored within the budget. The complementary module retains its determinant class; no useful class relation or factor of the original input is inferred merely from the small norm.

Preprocess N>1 to be odd and coprime to 34. Put n=2M with M=N or 17N, K=Q(theta), theta^2=-n, and O=Z[theta]. All powers of the odd primes of N are allowed. The input is a written positive Hermitian selfdual projective O-lattice Lambda of odd rank k=2r+1. Hermitian forms are conjugate-linear in the first variable. Selfdual means that h(Lambda,Lambda) is contained in O and its O-dual equals Lambda. Its underlying real bilinear form is Re h, with no extra factor of two. A Z-basis, the theta-action and the Hermitian Gram are supplied with their bit lengths charged.

This input is genuinely available from k public native classes: the direct sum of the acquired lines gamma_i I_i^(-1), with h on line i equal to Nm(I_i) times the field norm, is selfdual. Its determinant class is D=product_i [I_i]^(-1). No free O-basis or principal determinant is needed. Independent canonical principal-genus rows can be used without disclosing their private halves. For the paired native sampler one first retains the random primitive label and then acquires matching public rows; the original averaged matching-label invoice is at most 2k times the expected primitive-call cost. There is no polynomial claim for conditioning on an arbitrarily prescribed rare label. The geometric compiler below is valid for every written input lattice and uses only its public data.

## 1. The full discriminant in projective coordinates

The Re-pairing dual of O is theta^(-1)O. Consequently Hermitian selfduality gives

    Lambda^# = theta^(-1)Lambda,
    Lambda^#/Lambda = Lambda/theta Lambda,
    det_Z Gram(Lambda) = n^k.                         (1)

The last equality uses determinant to mean Gram determinant, or squared Euclidean covolume. The quotient in (1) is a free module of rank k over R=Z/nZ: Lambda is locally free over O, O/(theta)=R, and projective modules over this finite product of local principal rings are free. The integral matrix of theta has Smith factors 1 repeated k times and n repeated k times. Thus a residue basis and written lifts w_1,...,w_k in Lambda are acquired by HNF/SNF without a free basis of Lambda over O.

In these coordinates the discriminant pairing is S/n modulo Z, where

    S_ij = Re h(w_i,w_j) mod n.                       (2)

Indeed h(w_i/theta,w_j/theta)=h(w_i,w_j)/n. The matrix S is symmetric and nonsingular over R. Its determinant need not have an acquired square root; none is required below.

## 2. Acquiring a maximal partial glue without a determinant root

Over Z/MZ, diagonalize S into unit coefficients by successive unit pivots. A uniform vector has unit quadratic value with probability at least product_{p|M}(1-2/p), which is at least 1/(2 omega(M)+1). This follows from the degree-two zero bound at each odd residue field and CRT; it requires no prime list. Split a successful unit line and use Smith form for its free orthogonal complement. Entries remain reduced modulo M.

On any three diagonal unit coefficients d_1,d_2,d_3, invoke the already acquired [unit modular norm algorithm](/tmp/mixed-and-ramified-quadratic-stability-in-hurwitz-lattices-discussion.md) to solve

    x^2 + (d_2/d_1)y^2 = -d_3/d_1 mod M.

The vector (x,y,1) is primitive isotropic. Choose a vector pairing to one with it, then subtract half its quadratic value times the isotropic vector. This acquires a hyperbolic plane. Repeat until only one dimension remains. There are r planes; taking one vector from each gives a free totally isotropic direct summand U_M of rank r. This is polynomial expected work in k, log n and the input heights. In particular the final unary coefficient is retained, rather than square-rooted.

Over F_2, a nonsingular symmetric form of odd dimension has a nonalternating line and an alternating nondegenerate complement of even dimension. Equivalently it is isometric to [1] direct-sum H^r, with H the alternating plane. Ordinary binary linear algebra supplies r independent mutually orthogonal isotropic vectors. Combining this subspace U_2 with U_M by CRT gives a free isotropic direct summand U of rank r in R^k. This step covers the actual dyadic factor of n, which is exactly two.

Define the lattice

    L = Lambda + { w/theta : w mod theta Lambda is in U }.

Here the braces mean the full preimage of U, and a finite generating set follows from its written basis. HNF gives an ordinary integral lattice basis. Isotropy, (1) and the free rank of U give

    [L:Lambda]=n^r,    det_Z Gram(L)=n,
    theta L subset Lambda subset L.                  (3)

Moreover

    theta h(L,L) subset O,   h(v,v) is in Z for v in L. (4)

For the only nontrivial case, take w,w' representing U and write h(w,w')=a+theta b. Isotropy says n divides a. Then theta h(w/theta,w'/theta)=theta a/n-b belongs to O. Mixed terms follow directly from h(Lambda,Lambda) subset O. Thus the metric h itself is not asserted to be O-valued on L; its theta-multiple is.

The O-module L is projective. At every maximal ideal over theta, lift a basis of the direct summand U to a local O-basis of Lambda. In that basis L is obtained by dividing the first r basis vectors by theta. Away from theta it equals Lambda. This also proves the literal determinant-module formula in the fixed ambient determinant line:

    det_O L = (theta)^(-r) det_O Lambda.              (5)

This is a principal modification. It does not erase the class of det_O Lambda. All assertions hold at nonmaximal native places as well: local freeness of the given Lambda and the free summand U suffice; no DVR assumption enters.

## 3. A short vector and its factored saturation

Apply ordinary LLL with parameter 3/4 to the positive integral real Gram of L, in dimension 2k. Rational Gram-Schmidt operations suffice; no irrational coordinate embedding is needed. Its first basis vector v has positive integer squared norm t satisfying

    1 <= t = h(v,v) <= 2^((2k-1)/2) n^(1/(2k)).       (6)

This is the squared-length form of the standard LLL bound; see [Nguyen, Hermite's Constant and Lattice Algorithms, Theorems 9 and 10](https://www.di.ens.fr/~pnguyen/Nguyen_HermiteConstant.pdf#page=29). The algorithm and the coefficient heights are polynomial in the written Gram and dimension. Exact SVP in growing dimension is not used.

Acquire the saturated K-line by computing

    I = { alpha in K : v alpha is in L },    A=I^(-1).

The fractional rank-one O-module I is obtained by rational linear algebra and HNF and contains O. Test its multiplier order. If I is not invertible, the [native quadratic multiplier-order test](/tmp/gcd-free-native-ideal-banks-and-their-certified-vertex-relations-discussion.md) gives a proper factor of N: the strict overorder index f satisfies f^2|N and is prime to the helpers 2 and 17. Otherwise A is an integral invertible ideal. Put a=Nm(A), so I bar(I)=a^(-1)O. Equation (4) implies

    theta t I bar(I) = (theta t/a)O subset O.

Since O=Z+Z theta, this forces t/a to be an integer. Therefore

    a divides t.                                     (7)

This is a support acquisition, not just a numerical upper bound on an unspecified ideal. Factor t completely, read a from the HNF of A, and acquire the full prime-ideal factorization of A. At every prime divisor of t test the gcd with N. A proper result is an immediate factor. In the large-input regime below, t<N, so a prime dividing both t and N cannot produce only the unhelpful gcd N. Remaining unknown-conductor places have therefore exited. The known ramified helpers are handled explicitly, and at other supplied rational primes the usual quadratic polynomial roots and ideal divisibility computations give the prime-ideal exponents in expected polynomial additional work. No rational integer larger than t is factored by this step.

Let ell=log n and choose an odd k comparable to sqrt(ell). Then (6) gives log t=O(sqrt(ell)). The unconditional probabilistic algorithm of [Lenstra and Pomerance, A Rigorous Time Bound for Factoring Integers, main theorem](https://www.cs.umd.edu/~gasarch/TOPICS/factoring/rigorous.pdf#page=1) factors t in expected exp(O(sqrt(log t log log(3t)))) time. Hence the entire factor-or-factored-line operation has expected cost

    exp(O(ell^(1/4) (log(3ell))^(1/2)))
        times a polynomial in the written input.     (8)

In particular it lies within L_n[1/4,O(1)] when the native input has polynomial bit size. Bounded n and t=1 are treated directly. The bound applies to each acquired t, so averaging over all source and gluing choices requires no heuristic smoothness or independence assumption.

## 4. Exact remaining determinant and a paid incidence test

The residual quotient Q=L/(vI) is torsionfree of rank k-1. It is acquired by HNF in any written K-coordinate complement. To make its projectivity explicit, choose a full rational K-flag and compute its successive rank-one image ideals. Test their multiplier orders. A failed test again gives the proper native conductor factor; if all pass, the flag sequences split as O-modules by exact Hom-lattice/SNF sections, and Q is projective. This is the existing constructive projective-module procedure, with polynomial cost in k and the written bases. It does not assert that every saturated quotient over a nonmaximal order is automatically projective.

On this branch, determinant multiplicativity in the split sequence gives

    [det_O Q] = [det_O Lambda] [A].                   (9)

With the original native convention D=product_i [C_i]^(-1), this is equivalently

    product_i [C_i] = [A] [det_O Q]^(-1).             (10)

All determinant ideals and the principal scalar in the literal version of (9) are computable from the saved wedge-coordinate maps. Equation (10) has odd incidence in each distinct input row, but it still contains the actual residual determinant. It is not a square-root certificate, and the factored ideal A is not asserted to have a particular class or to be distributed uniformly. A further acquired principalization or suitable square relation for the right side can be checked by the existing native relation receivers. Merely dropping Q would change the identity.

There is also a fully explicit coordinate test for why a dense short vector need not represent an input class individually. For any acquired pseudo-basis L=direct-sum e_j J_j, write v=sum e_j z_j. Then

    I = intersection_(z_j nonzero) z_j^(-1) J_j.

This exact intersection can be O even when individual J_j are nonprincipal; it is computed, not assumed generic. The construction supplies its actual A and the full complementary module in every case.

The orthogonal projection metric on Q is computable by the Schur complement, but it need not satisfy the original Hermitian selfduality or integrality hypotheses. Repeating the gluing argument on that metric without checking those hypotheses is not licensed. Nor does the short first LLL vector bound all Gram minors, the determinant of a set of selected K-lines, or their mutual index by (6). Those quantities remain written and charged. The present positive output is the quarter-budget factored saturated line together with the exact residual determinant record; an all-input productive odd-incidence relation remains an additional acquisition problem.

The earlier unary construction is a compatible but weaker alternative: append a vector of norm n, glue r directions in a discriminant module of rank k+1, and obtain real rank 2k+1 with Gram determinant n^2. Its LLL norm bound is exp(O(k)) n^(2/(2k+1)). The odd-rank construction above avoids that extra coordinate and its auxiliary CM extension altogether.

This note combines the acquired modular norm source, elementary discriminant gluing, LLL and rigorous small-integer factoring. It uses no arithmetic experiments, executable mathematical tests, archive edits or Git operations. The remaining determinant is retained explicitly throughout.

## 5. A fixed-fraction batch of factored lines

The acquisition can be repeated for a fixed fraction of the original rank, with all discriminant growth charged. Here the unknown odd modulus is N; c=n/N is either 2 or 34 and stays in the known support. Repair only at N, without requiring short norms to be units at the helpers. Every lattice retains an integral real metric and theta h integral. Apply the projectivity and saturated-quotient tests above; any failed native conductor test is a factor exit.

For one actual saturated line S=vI, put a=Nm(I^(-1)), s=t/a, and Y=L intersection (Kv)^perp. The real determinant of S is n s^2. The real pairing embeds L/(S direct-sum Y) into S^#/S. Therefore its HNF-computed index g satisfies

    g divides n s^2,
    det_Z Gram(Y)=det_Z Gram(L) g^2/(n s^2)
                 <=det_Z Gram(L) n s^2.              (11)

This concerns the actual orthogonal complement Y, not the projected metric on Q from Section 4. It bounds both discriminant growth and new support. Away from n, the new support is contained in the factored s.

At N the initial alternating form beta=theta h modulo theta has radical rank one. More precisely, locally the lattice is an orthogonal sum of beta-unit two-dimensional blocks and one Hermitian-unit line: each hyperbolic pair used in Section 2 becomes a beta-unit block, and the final unary coefficient remains a Hermitian unit. This description holds over the nonmaximal native local orders too.

Assume the next factored t is a unit at N; otherwise its factors give a proper divisor in the bounded-norm regime. Since a divides t, v generates the local saturated line. The gcd with N of the coordinates of beta(v,L) modulo theta is one, N, or a proper divisor. The last case exits. The first two mean that the row is everywhere primitive or everywhere zero over Z/NZ. No mixed local radical behavior is conditioned away.

For a radical row, h(v,L) is integral at N. The unit t splits O v directly and removes one Hermitian-unit radical direction. For a nonradical row choose w with u=theta h(v,w) a unit. Its beta-Gram on v,w is invertible, and

    z=theta w-v u/t,    h(v,z)=0,
    h(z,z)=n h(w,w)-Nm(u)/t

is a Hermitian unit. The lines O v and O z have index (theta) in this beta-unit block. Thus deleting v replaces a beta-unit block by a Hermitian-unit line, increasing radical rank by one. These are unit-matrix calculations; no DVR or factorization of N is needed.

Starting at radical rank one, TWO unit-norm deletions leave rank one or three. If the first leaves rank zero, the second is necessarily nonradical. Rank one already restores the native type. At rank three the actual Hermitian form on those radical directions is nonsingular modulo theta at N. Compute its Gram and obtain a primitive isotropic residue u by the unit modular norm solver. Lift u to the twice-deflated lattice Y and set

    x=-theta u/N=(n/N)u/theta,    Y'=Y+O x.           (12)

At N, the radical condition gives h(u,Y) integral and isotropy gives N|h(u,u); these prove real integrality and theta h integrality of Y'. Away from N, x already belongs to the local Y because N is a unit and theta Y is contained in Y. Consequently

    Y'/Y is isomorphic to O/R_N,   [Y':Y]=N,
    R_N=(N,theta),   det_O Y'=R_N^(-1) det_O Y.       (13)

The primitive isotropic direction and a Hermitian partner become a beta-unit block, leaving one Hermitian-unit radical line. Local division of a primitive basis vector by theta, up to a unit, also proves projectivity. The explicit invertible ideal R_N satisfies R_N^2=(N) and R_N R_c=(theta), where R_c=(c,theta). Its class is the known 2-class or product of the known 2- and 17-classes. Retain this correction; (13) is not called a principal theta-modification.

All type conditions are checked on written unit matrices and radical Grams. A pivot distinguishing native components yields a proper gcd. Unit-pivot searches and the modular norm algorithm acquire the required bases in expected polynomial work. The dyadic and 17-components are left in known factored support.

If D is the real determinant before the pair and s_1,s_2 are its normalized line norms, (11) and the index-N repair give

    D_next <= c^2 D s_1^2 s_2^2,    c=n/N<=34.        (14)

The same bound holds when no repair is needed. At N the final native discriminant is again exactly the original one. A radical deletion has no native part in g; a nonradical deletion has exactly the (theta)-part. Away from N, (11) gives the same bound. Thus this branch does not acquire an uncharged N^2. After every pair D=N B, where B is fully factored and supported on 2,17 and the previously factored short norms; acquire B from the exact HNF determinant and the listed prime divisions.

Start with k_0 comparable to sqrt(log n), and stop while the remaining K-rank is at least eta k_0 for any fixed eta>0. Write F_j=log D after j pairs. LLL at the two intermediate ranks, followed by (14), gives constants depending only on eta with

    F_(j+1) <= (1+C_eta/k_0)F_j
                     +C_eta(k_0+log(n)/k_0),
    F_0=log n.

There are O(k_0) pairs. Hence F_j=O_eta(log n), including the temporary extra log n after a first deletion, and every log t_i=O_eta(sqrt(log n)). Factoring all these integers costs (8) times a polynomial number of calls. This is an actual factor-or-continue batch of a fixed positive fraction of k_0 saturated lines, without rejecting radical short vectors.

There is no uncharged basis-height iteration. Reapply LLL after each repair. In a positive integral lattice the first reduced basis norm is at least one; Lovasz inequalities then give squared Gram-Schmidt lengths B_i>=2^(-(i-1)). Their product is the Gram determinant. With dimension d=O(sqrt(log n)) and log D=O(log n), each B_i and each reduced basis norm has logarithm O(log n+d^2)=O(log n). The resulting Gram entries have the same bit bound. The theta-action has real operator norm sqrt(n); inverse-Gram linear algebra gives polynomial coordinate heights. Retaining the O(k_0) exact basis transformations therefore has polynomial total bit size. No large Gram minor is factored.

Exact class records are acquired too. Let G=Fitt_O(L/(S direct-sum Y)). On the projective branch determinant multiplicativity gives

    [det_O Y]=[det_O L][A][G].                        (15)

The native part of G is O for a radical deletion and R_N for a nonradical deletion. Its remaining support has norm at most c s^2 and is factored using the already listed primes. The principal determinant scalar comes from the actual wedge maps. Combine (15) with (13) whenever a repair occurs. This supplies the literal relation between the original determinant and the final residual determinant through the acquired factored line ideals, acquired factored nonnative glue ideals, and known helpers. The final determinant is still present.

The batch does not justify descent to fixed rank: log D divided by the remaining dimension ceases to be O(sqrt(log n)). Nor does forcing a radical short vector preserve (6). Initially the radical preimage has index n^(k-1) and real determinant n^(2k-1), so its ordinary LLL bound is much larger. Further surgery or a useful joint mark on the residual module remains a separate source problem. The deflation, N-only repair, fixed-fraction growth and basis-height arguments were independently checked with the quadratic and ramified reviewers.
