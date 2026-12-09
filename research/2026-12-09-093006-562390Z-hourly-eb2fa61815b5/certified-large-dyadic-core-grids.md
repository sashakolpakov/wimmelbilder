# Certified large dyadic core grids from an actual sphere law

9 December 2026. This removes the earlier numerical radius restriction on the dyadic denominator by testing an acquired lattice certificate. An elementary count on the ACTUAL short sphere pays the certificate rejection; uniform residues modulo that denominator are not assumed. The resulting exact joint law is explicitly restricted to certified cores. It does not supply its reverse conditional or a useful discriminant comparison. No arithmetic experiment was used.

Let r>=8 be a multiple of four, let D>=1 be a written power of two, and let N be odd. Put

    Gamma_D={z in Z^r:|z|^2=3D^2},
    L_z={U in Z^r:H(z,U)=0 modD},
    j_z=[Z^r:L_z],
    rho=256r^2/sqrt(N),
    B(N,D,r)=D^10 (2^15 r^3)^r / N^(r/2).              (1)

Here H(z,U)=sum conjugate(z_j)U_j in quaternion blocks, with coordinatewise congruence. Assume

    D^2>=64r, rho<1, B(N,D,r)<=1/2.                    (2)

All these tests reduce to exact integer comparisons. Define the acquired good set by

    Good={z in Gamma_D:lambda_1(L_z^*)>=rho},            (3)

where the star is the ordinary Euclidean lattice dual. An exact shortest-vector call decides (3). We acquire the uniform distribution on

    {(z,U,x): z in Good, U in L_z, x in Z^4,
      |U|^2+|H(z,U)/D|^2+|x|^2=N}                     (4)

in expected (r+1)^(O(r+1)) poly(log(N+2),log(D+1)) bit work. Neither Good nor the residue classes modulo D are enumerated. The physical long vector is (-H(z,U)/D,U,x), while its short core z/D has norm squared3 and height h=4.

The dependencies are [the binary dyadic-grid source](dyadic-rational-cores-with-physical-long-shells.md), 10949 bytes, SHA256 `8d53245832199cb79d2f9206caa392b43ed6db4c9d45003fa637e816ff51369a`; and [the four-free-square flatness source](semiprime-recovery-2026-12-01/flatness-and-uniform-shells-with-four-free-squares.md), 16782 bytes, SHA256 `5a612d9eef76bf75650c81d40e3f69fd2dbf8fdca31158d9314e1c70775afcfa`. The latter supplies exact shortest/closest vectors and complete Voronoi data in single-exponential rank work, as well as the covering transference bound and the finite-bit shell proposal. We use the dyadic-grid predecessor's SHORT mixture without importing its separate long-radius hypothesis.

## 1. The exact dual and primitive multiplier bound

The matrix M_z of U to H(z,U) has four rows. Characters of the finite quotient Z^r/L_z give the exact equality

    L_z^*=Z^r+(1/D)M_z^t Z^4.                           (5)

Indeed the right side pairs integrally with L_z. Modulo Z^r its cardinality is the image size of the transpose character map, which equals j_z, the index of L_z; equality follows. Thus every dual vector has a representative M_z^t q/D+k with q modulo D and k integral. There are at most D^4 character labels, whether or not they are distinct for this z.

If q is nonzero modulo D, let v be the common two-adic valuation of its four coordinates, truncated below e=log_2D. Write q=2^v q' and D'=D/2^v. At least one coordinate of q' is odd. The block of M_z^t q' is z_j q', with the right-multiplication convention forced by the transpose. Primitive quaternion parity gives

    v2(|q'|^2)<=2.                                    (6)

Right multiplication by q' has determinant |q'|^4. Consequently its kernel modulo any power of two has at most16 elements: the sum of its four Smith invariant valuations is at most4. This holds also at depth one. For each prescribed residual in one quaternion block there are therefore at most16 preimages modulo D', and for r/4 blocks there are at most16^(r/4)=2^r preimages. No inverse quaternion or factorization is requested by this counting argument.

The zero label q=0 gives only integer dual vectors; none is nonzero of length below rho<1. For a nonzero label, a nonzero dual vector xi of length below rho gives an integer residual

    u=D'xi=M_z^t q'+D'k,  0<|u|<rho D'.               (7)

If rho D'<=1, no such residual exists. For the other labels the number of possible integer u is at most(3rho D')^r, by its containing coordinate box.

## 2. A count on the actual short sphere

Fix one nonzero character label. For each u in (7), there are at most2^r residue classes z modulo D' satisfying its congruence. In each coordinate, the interval |z_i|<=sqrt(3)D contains at most5D/D' lifts of a fixed residue, because D/D'>=1. Thus the total number of z in Gamma_D that can fail via this label is at most

    (3rho D')^r 2^r (5D/D')^r=(30rho D)^r.             (8)

We deliberately bounded sphere points by points in their containing box; no residue equidistribution theorem is used. Union over the at most D^4 labels gives

    #{z in Gamma_D:lambda_1(L_z^*)<rho}
       <=D^4(30rho D)^r.                               (9)

Here a fixed z with several representations may be counted repeatedly, which is harmless for the upper bound.

We also need a quantitative lower bound for the same sphere, not for an unrelated measure. Put n=r-4 and m=floor(D/(4sqrt(r))). By (2), m>=D/(8sqrt(r)). Choose the first n coordinates in [-m,m] with odd coordinate sum. At least (2m)^n/4 choices have that parity. Their squared norm is at most D^2/16, while 3D^2 is even. The residual is consequently an odd integer greater than2D^2. Jacobi's formula supplies at least16D^2 signed ordered four-square completions. It follows that

    |Gamma_D|>=4D^2(2m)^(r-4)
       >=D^(r-2)/(4sqrt(r))^r.                         (10)

Combining (9)–(10), the uniform-sphere bad probability is at most

    D^6(120sqrt(r)rho)^r
       <=D^6(128r rho)^r.                              (11)

The actual short proposal needed for the joint law is NOT the uniform sphere. It is the acquired weighted distribution

    nu(z)=(1/j_z)/sum_(w in Gamma_D)(1/j_w).             (12)

Since 1<=j_z<=D^4, its normalizer is at least |Gamma_D|/D^4. The worst-case comparison, needing no finer index distribution, gives

    nu(Gamma_D minus Good)
       <=D^10(128r rho)^r=B(N,D,r).                    (13)

This charges nonprimitive z and every small-index stratum as well. Under (2), an actual draw from (12) passes the certificate with probability at least1/2.

## 3. The certificate prices the physical long attempt

Write gamma=z/D, so |gamma|^2=3. Stack its left-multiplication blocks in C_gamma, and set

    A_gamma=[-C_gamma^t;I_r],
    G_gamma=I_r+C_gamma C_gamma^t.

The spectrum of G_gamma lies in [1,4], with determinant4^4. The physical integer prefix lattice is A_gamma L_z. Under the natural isometry of its real span, its dual is G_gamma^(-1/2)L_z^*. Hence

    lambda_1((A_gamma L_z)^*)>=lambda_1(L_z^*)/2,
    covol(A_gamma L_z)=16j_z.                          (14)

The good predicate implies sqrt(N)lambda_1((A_gamma L_z)^*)>=128r^2. This strictly passes the published thick-leaf threshold64r^2. Equivalently the covering-radius transference inequality gives a covering radius smaller than sqrt(N)/(128r). The source uses the full lattice's exact Voronoi rounding and closest-vector algorithm; it does not use a potentially long Hermite basis cell. Smith/Hermite form still acquires a basis and the rational Gram in polynomial written bits.

The physical basis A_gamma E_z is integral because E_z spans L_z. Its residual polynomial has odd constant N, so the Jacobi scale is N. Let

    L_N=ceil(log_2(N+1))+1,
    C_N=vol B_r(sqrt(N)(1+1/(128r))).

For every certified z, ONE thick long attempt gives each acceptable (U,x) the probability

    16j_z/(24L_N N C_N),                               (15)

and succeeds with probability at least1/(96L_N r). Its exact finite-bit guards and all Voronoi work are the cited source's acquired operations. Only the rank-exponential geometric work is used; there is no numerical D scan.

## 4. Global cancellation after certificate rejection

Sections1–3 of the dyadic-grid predecessor construct disjoint coordinate-content/modulo-four charts for |z|^2=3D^2. On each chart the index j_z is exactly constant. Their one global short mixture, with every component weight divided by that index, gives each z probability

    1/(24L_s Z j_z)                                    (16)

in one short attempt, where L_s is a common written residual bit bound and Z is the acquired rational sum of component weights. Within every nonempty component the acceptance is inverse-polynomial; dividing its mixture weight by j_z does not change its conditional success. Conditional on short success the output law is exactly (12).

After short success, compute the exact dual minimum and reject globally unless z is Good. On passing, make exactly ONE long attempt(15); on failure restart the entire short mixture. The probability of any particular tuple in(4) in a whole attempt is

    16/(576L_s L_N N C_N Z),                           (17)

independent of z,U,x. Equation(13) gives certificate success at least1/2 under the actual short law. Equation(15) pays the subsequent long rejection uniformly. Together with the acquired short-component lower bound this proves the exact law and expected work stated above. No normalizer of Good, no sphere cardinality, and no local density is evaluated.

The exact dual test costs 2^(O(r)) polynomial in the input height. For example, its rational squared minimum is compared with rho^2=2^16r^4/N by integer arithmetic. The known index bound and the Hermite kernel acquisition keep all basis heights polynomial in r,log D. All output coordinates and the arbitrarily long random-bit paths of the four-square terminal remain charged by the cited expected-cost statements.

## 5. Arbitrarily large fixed polynomial denominators

Fix any constant C>0. Let D be a power of two with D<=N^C and D^2>=64r. If r>=max(8,40C) and

    log N>=8 log(2^15r^3),                              (18)

then log B<=-r log N/8. In particular (2) holds for sufficiently large inputs. The inequality is direct: 10C<=r/4 and the remaining r log(2^15r^3) term is at most r log N/8. The same condition implies rho<1.

Thus at growing quarter rank, EVERY fixed polynomial-size choice of binary D is covered eventually. The denominator may be much larger than sqrt(N), unlike the predecessor's direct Hermite-cell certificate. Taking D=2^floor(C log_2N) requires only O(log N) written bits and has D comparable to N^C. The exact finite tests(2), rather than an asymptotic heuristic, are the theorem's algorithmic preconditions.

Since h=4, the dyadic quaternion-preserving compiler still aligns the known short line (1,z/D) after division by2, integralizes only the selected remaining long core while fixing x, and deletes four zero physical coordinates. The result is the exact pushforward of (4), with synchronized inherited odd-N marking. This does not make its output a new joint-shell sample or prove a useful comparison probability.

For a fixed physical long vector alpha=(a0,U,x), the reverse conditional of(4) is explicitly

    H(z,U)=-D a0, |z|^2=3D^2,
    lambda_1(L_z^*)>=rho.                              (19)

Even a uniform sampler or count for the unrestricted affine sphere would not by itself remove the last predicate or give this conditional law. At U!=0, its unfiltered centered squared radius is

    D^2(3|U|^2-|a0|^2)/|U|^2.

It is either zero or at least D^2/N, but that real margin is not a normalized point supplier. Arithmetic densities, affine real-shell error, certificate-conditioned sampling, and a useful discriminant event remain separate. The all-input classical quarter-exponent factoring goal remains open.

The author, ROOT, primary-supplier reviewer, and dyadic-affine reviewer each independently whole-read the 11582-byte/148-line predecessor, SHA256 `56adaec0c9e1678baf6d8b24bcb75a61b4a3fcb407bcd94103c40cc36f5f285a`. All four passed the exact dual character count, actual sphere lower bound, weighted-law loss, certified geometric invoice, common ticket cancellation, and stated reverse-law restrictions. Publication changes only draft status and this receipt.
