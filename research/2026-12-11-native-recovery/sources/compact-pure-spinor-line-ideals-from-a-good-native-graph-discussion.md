# Compact pure-spinor line ideals from a good native graph

LOCAL static discussion. An explicitly written maximal isotropic module in a split quadratic space has a pure-spinor line. The usual chart lists exponentially many sub-Pfaffians. Here its actual fractional line ideal is acquired by polynomial-size lattice operations, without enumerating those coordinates or factoring a large determinant norm. A chart integral at the unknown conductor primes is essential. The resulting determinant identity retains the reference module and all known-support corrections; it is not by itself a productive two-torsion or factoring probability theorem.

Put O=Z[theta], theta^2=-n, n=2M, M=N or17N, with N odd and prime to34. The conductor of O is supported on N; the known ramified primes2, and17 when M=17N, are maximal local places. All linear algebra is exact over K=Q(theta) and over underlying Z-lattices. The local Pfaffian interpretation is classical: the square of the pure-spinor line is the relative determinant line, and the graph coordinates are principal sub-Pfaffians. See Balogh--Harnad--Hurtubise, equation(2.25), Theorem6.4, [primary paper](https://arxiv.org/pdf/2007.03586). The computational ideal identities below are proved directly by alternating normal form over DVRs.

## 1. The acquired input and reference must be explicit

First suppose a free hyperbolic reference lattice is supplied:

    H = P direct-sum P*,       P=O^k,
    <(x,y),(x',y')> = x^t y' + y^t x'.               (1)

Supply a rank-k maximal isotropic K-subspace E_K and its saturated lattice E=E_K intersection H. Require E to be a direct projective summand locally at every p dividing N. This is a verifiable native condition, not a field-rank substitute.

The relevant native instance is an actually supplied integral unimodular real glue with projective theta-action T, followed by the [real unit-neighbor orthonormalization](/tmp/real-unit-neighbors-and-rational-orthonormalization-of-native-glues-discussion.md). It gives Gamma^2=-nI, Gamma^t=-Gamma on rational standard space and a factored denominator-support integer Q. A proper gcd(Q,N) is a factor exit. On the N-unit branch, Gamma has rank k modulo each unknown residue prime: the original projective O-module is locally a sum of multiplication-by-theta blocks, and the real change of lattice is an isomorphism there. Thus ker(Gamma-theta) is locally a free direct summand, as Gaussian elimination on a unit k-minor shows. The condition remains valid for arbitrary powers in N. A full gcdN is not declared a factor or an N-unit branch.

For real ranks divisible by8 a free hyperbolic reference over O[1/2] is acquired from a supplied primitive native ternary pole. The elementary construction is as follows. If a^2+b^2+c^2=n, then u=(a,b,c,theta) is isotropic in I4. Integer Bezout gives u dot w=1; w-q(w)u/2 splits a free hyperbolic plane over O[1/2]. Its binary complement is projective, selfdual and has a known oriented determinant minus a square. The metric and that orientation define an integral involution with square one. The idempotents(1+J)/2 and(1-J)/2 give complementary projective isotropic lines. Thus I4=H(O direct-sum I), with I retained as an actual invertible ideal, not assumed principal.

In a second copy choose the dual Lagrangian. Then I8=H(P0 direct-sum P0*) with P0=O direct-sum I. The pair I direct-sum I^-1 is explicitly free: choose two generators g1,g2 of I and b1,b2 in I^-1 with g1b1+g2b2=1. The matrix with rows(g1,g2) and(-b2,b1) has determinant1 and is an isomorphism O^2 to I direct-sum I^-1, with inverse rows(b1,-g2) and(b2,g1). This is valid after localization at2. It gives a rational free hyperbolic reference with only dyadic lattice discrepancy. No principalization of I or free Hamilton-order assumption is used. Direct sums give (1); the dyadic discrepancy is retained below. The complete acquisition and basis invoice are in the [free hyperbolic eight-block source](/tmp/a-free-hyperbolic-eight-block-from-a-native-ternary-seed-discussion.md).

In a free reference, the component of E_K is determined by the parity of dim(E_K intersection P). If necessary interchange the first free hyperbolic basis pair. This is an actual integral isometry of H; it preserves the isomorphism class of E and puts it in the component of P. Keep this map and its induced determinant scalar. The module hypothesis ensures that the same component holds on every odd residue fiber. Merely knowing a rational eigenplane without this integral module condition would not justify that conclusion.

## 2. A good graph is acquired by factor-or-pivot sampling

Trial-divide the input by rational primes at most2k, returning any proper factor and applying the ordinary prime/power exits as needed. On the remaining branch every p dividing N exceeds2k. Choose a skew k-by-k matrix S over O by sampling the two integer coefficients of each independent upper entry uniformly modulo N. The integral upper unipotent

    g_S = [[I,S],[0,I]]                               (2)

preserves (1). Compute the image U_S in P of the top projection of g_S E. If its K-rank is k, compute the exact integer index d_S=[P:U_S] by HNF; otherwise set d_S=0.

For each p dividing N, in any local basis of E the top determinant is a polynomial of degree at most k in the independent entries of S. It is nonzero because E and P are in the same component. One elementary proof puts the pair into the form E=span(e1,...,er,f_(r+1),...,fk); the remaining skew block has even size k-r and may be made invertible. The statement is invariant under the local changes of basis. The sampled residue variables are uniform, so failure at that prime has probability at most k/p.

If gcd(d_S,N)=1, the projection is an isomorphism at every unknown input prime. If the gcd is proper, return that factor. Only gcd(d_S,N)=N restarts, and that event is contained in failure at the largest p dividing N, hence has probability less than1/2. This prices at most two expected trials to a factor or a good chart. It is not conditioning on the intersection of independently favorable prime events.

On the good branch compute the rational graph matrix Z from the top and bottom projections. It is skew, and

    g_S E_K = {(x,Zx):x in K^k},
    Z is integral over O locally at every p dividing N. (3)

All matrix and lattice heights are polynomial in the written input, k and logN. A numerator gcd test or finite-index test is retained exactly; rational transversality alone is not substituted for (3).

## 3. Recover the Pfaffian content through one determinant ideal

Define, only for the proof, the fractional ideal

    C = sum_(I even) O Pf(Z_I),                        (4)

where I runs through principal even subsets and the empty Pfaffian is1. These coordinates are not enumerated. Form the rank-k O-module

    A = O^k + Z O^k,
    D = det_O A                                       (5)

in the fixed coordinate volume. It is projective: at the conductor places (3) makes it O^k, and elsewhere the order is maximal. HNF computes its underlying lattice. Its determinant ideal is acquired in polynomial written work, for example by the coordinate flag: project A intersection{x1=...=x_(i-1)=0} onto coordinate i, and multiply the resulting invertible rank-one image ideals. These kernels and images are computed from the original lattice by integer linear algebra. At the conductor the coordinate flag is standard; elsewhere all torsionfree rank-one ideals are invertible. No exponential list of minors or growing product of untracked splitting maps is needed.

At every maximal local place, alternating congruence over the DVR puts Z into blocks [[0,z_i],[-z_i,0]] and zero blocks by integral unimodular changes. Pfaffian content is invariant under these changes. In those coordinates the content is product_i(O+(z_i)), whereas the determinant of A is product_i(O+(z_i))^2. This normal form uses a least-valuation alternating pivot and no division by2, so it is also valid at the known dyadic maximal place. At conductor places both C and D are O by (3). Therefore, literally,

    D=C^2.                                           (6)

This equality identifies the actual Pfaffian-coordinate content, not just its class.

Here is the exact polynomial extraction of C. Choose a positive rational-integer denominator q, coprime to N, clearing D. Then q^2D is integral and qC is integral: this is checked valuationwise at maximal places, and both are units at the conductor. Put J=q^2D and compute its rational content c, the largest integer with J subset cO, from the two-coordinate HNF. Remove from c the known ramified helper powers, writing

    c = 2^e2 17^e17 s^2,                              (7)

where the17 factor is used only in the M=17N branch. The remaining factor is a perfect square; no factorization of it is used. The primitive ideal I=J/c has square integer norm a^2. Exact integer square roots acquire s and a. With R2=(2,theta), and R17=(17,theta) when applicable, set

    Ccandidate = q^(-1) (s) R2^e2 R17^e17 [ I+(a) ].  (8)

At an unramified split prime the primitive I has a single branch of even exponent; adding(a) halves it. At an inert prime all content was rational and is removed. At a known ramified helper, a rational p^e in c has root R_p^e. These statements prove (8) at every maximal prime. At the unknown conductor both candidates are O. Thus Ccandidate=C. Verify its square against D by exact ideal multiplication and HNF. The large integers c and a are never factored.

The good-conductor hypothesis cannot be dropped. The [independent literal-square audit](/tmp/literal-pfaffian-ideal-square-roots-and-conductor-guards-audit.md) gives O=Z[theta], theta^2=-18, where distinct invertible graph contents (1/3)O and Z+(theta/9)Z have the same literal square(1/9)O. Determinant data alone would lose the actual content there. Our chart condition makes the content a unit at every such place before (8) is used.

## 4. The line ideal and the exact determinant ledger

Let B={x in O^k:Zx in O^k}. The actual saturated graph is graph(B), not the generally nonintegral graph(O^k). The map x mapped to Zx gives

    O^k/B isomorphic to A/O^k,
    det B=D^(-1)=C^(-2).                              (9)

The pure-spinor line in the exterior reference module has scalar ideal Jspin=C^(-1): a scalar t makes every coordinate t Pf(Z_I) integral exactly when t belongs to C^-1. Consequently Jspin^2=det B, with the displayed graph volume supplying the cochain. This acquires its actual ideal and its square relation using polynomially many coordinates; no exterior module of rank2^k is constructed.

For a supplied projective reference P=direct-sum_i a_i e_i, the same proof uses the weighted content C=sum_I Pf(Z_I) product_(i in I)a_i, the module A=P*+ZP, and D=det(A)/det(P*). Local scaling by the a_i makes diag(a_i) Z diag(a_i) skew. Equations(6)-(8) apply whenever the graph is good at N. The resulting relative identity is

    Jspin^2 = det(E)/det(P).                          (10)

This reference factor is not discarded or presumed principal. The free doubled reference above is one acquired way to remove it.

Finally retain the actual native input module. If M is projective over O with real theta-action T, the map

    x mapped to theta(x tensor1)+(Tx tensor1)         (11)

identifies M with ker(T-theta) in M tensor_Z O. On each local O-basis block it sends e to(theta,1), which generates the entire kernel, including at nonmaximal places. Hence this eigenmodule has exactly the original determinant class, with a written determinant transport.

Passing to the rational real orthonormal coordinates and then to the hyperbolic reference changes the ambient integral lattice only at the explicitly factored support2Q. Intersect the common eigen-K-space with both ambient lattices; HNF gives their exact relative Fitting ideals and scalar maps. All primes in these comparison ideals are already in2Q. Compose these records with (9), the component swap and the unipotent isomorphism. The output is a literal identity

    Jspin^2 = (alpha) det_O(M) F / det(P),            (12)

where F is the acquired known-support comparison ideal, with its orientation and exponents retained, and alpha is the saved nonzero K-scalar. The sign of each correction is fixed by the actual lattice inclusions, not guessed from the rational norm. In the free-reference case det(P)=O.

If the other factors in (12) are independently supplied squares, this can be converted to a certified two-torsion class or to a public half with the stated source incidence. Otherwise they remain in the bank ledger. No assertion that F has even exponents, that the torsion is nonhelper, or that a useful receiver accepts with positive all-input frequency follows from this contraction. Every construction uses only the public input and public choices; no private half is used to select the graph.

The contractor after the written input has expected polynomial bit cost. In the native rank O(sqrt(logN)) regime, optional acquisition of the denominator support2Q has the separately proved quarter-budget invoice. This is an actual compact line-ideal operation; it neither supplies an unacquired full even-rank glue nor removes the full-glue orientation condition. No experiments, executable mathematical tests, archive changes or Git operations were used.
