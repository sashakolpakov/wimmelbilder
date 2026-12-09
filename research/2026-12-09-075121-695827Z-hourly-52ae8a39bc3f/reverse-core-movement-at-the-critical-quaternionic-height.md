# Reverse-core movement at the critical quaternionic height

9 December 2026. This is a one-step population bound under the directly acquired y=0 joint law. It does not give a running-time lower bound, a mixing estimate, or a statement about other initial distributions. No arithmetic experiment was used.

The source is the final section of [Shared quaternion four-frame shells](shared-quaternion-four-frame-shells.md), 15233 bytes, SHA256 `dcadccdf1e3cb83aacdfdd9375730526385081ed3f3f58dab145761626a7cdec`. Let k>=64 be a multiple of four, r=k-4, h=2^(2e), sqrt(h)>=64k^3, and let odd N>=4096k^6h. We additionally assume

    N>=16 r^2 h^3.                                      (1)

The exact acquired law J0 is uniform on

    c in Z^r, |c|^2=h-1,
    u in Z^r, x in Z^4, u^t G_c u+|x|^2=N,
    G_c=I_r+C(c)C(c)^t,

where C(c) stacks the matrices of left multiplication by the quaternion blocks of c. In particular, conditional on each c, (u,x) is uniform on its displayed shell. We prove, uniformly in c,

    Pr[there is c'!=c with |c'|^2=h-1 and
          C(c')^t u=C(c)^t u]
      <= exp(O(r log(r+2))) L (h^(r/2)+h^4)/N^2,         (2)

where L=ceil(log_2(N+1))+1. The same bound holds after averaging over the actual c-marginal of J0.

## 1. Conjugation, restricted determinant, and a covering bound

Let T denote coordinatewise quaternion conjugation, put U=Tu and gamma=Tc, and set

    H(z,U)=sum_j z_j conjugate(U_j).

For a potential change c' define w=T(c'-c). Then C(c')^t u=C(c)^t u is exactly H(w,U)=0. Also w!=0 and |w|^2<=4h. In the U coordinates the energy matrix is

    G=T G_c T=I_r+P P^t,       P=T C(c),
    P^tP=(h-1)I_4,            det G=h^4.

Here P sends a quaternion v to the blocks conjugate(v) gamma_j. Fix nonzero integral w, and let A_w be the real 4-by-r integer matrix of U -> H(w,U). Write

    m=|w|^2,
    q=H(w,gamma),
    xi=m-|q|^2/h,
    I(w)=[Z^4:A_w Z^r].

The matrix identities A_w A_w^t=mI_4 and (A_w P)(A_w P)^t=|q|^2 I_4 give

    A_w G^(-1) A_w^t=xi I_4,
    xi>=m/h>0.                                         (3)

The last inequality is quaternionic Cauchy--Schwarz, |q|^2<=(h-1)m. Let L_w=ker_Z A_w. Its Euclidean covolume is m^2/I(w). The usual determinant identity for a restricted quadratic form therefore gives its G-metric covolume

    covol_G(L_w)
       =sqrt(det G det(A_w G^(-1) A_w^t))/I(w)
       =h^2 xi^2/I(w).                                (4)

For completeness, this identity follows by extending an orthonormal basis of ker A_w and taking a Schur complement. The Euclidean kernel covolume squared is det(A_w A_w^t)/I(w)^2, by Smith form; these factors cancel from the restriction determinant.

There is also a uniform covering bound without a reduced basis or a divisor oracle. Choose a nonzero quaternion block w_l and put a=|w_l|^2. For each j!=l and each standard integer quaternion unit e, take U_j=a e, set all other blocks except l to zero, and set

    conjugate(U_l)=-conjugate(w_l) w_j conjugate(e).

This is an integral kernel vector. These r-4 vectors are linearly independent and each has squared Euclidean norm a^2+a|w_j|^2<=am<=m^2. They span a full-rank sublattice of L_w. Its centered basis cell, measured with G<=hI_r, has radius at most

    rho_w<=(r-4)m sqrt(h)/2<=2r h^(3/2).

Consequently L_w itself has covering radius at most rho_w. Assumption (1) makes rho_w<=sqrt(N)/2. Voronoi cells centered at lattice points in the G-ball of radius sqrt(N) are disjoint up to their boundaries and contained in the ball of radius sqrt(N)+rho_w. Hence

    # {U in L_w: U^t G U<=N}
       <= vol(B_(r-4))(3sqrt(N)/2)^(r-4)
          I(w)/(h^2 xi^2).                             (5)

The denominator of the conditional law has the uniform lower bound

    Z_c=sum_u r4(N-u^t G_c u)
       >=N^(r/2+1)/[h^2 exp(O(r log(r+2)))].             (6)

Indeed the basis [-C(c)^t;I_r] has covolume h^2 and cell radius at most 2k sqrt(h). Count its even-coordinate sublattice inside the ball of radius sqrt(N/2) by cell covering. The shared-source parameter hypotheses give at least N^(r/2)/[h^2 exp(O(r log(r+2)))] such prefixes. Every residual is odd and at least N/2, and Jacobi gives r4(residual)>=4N. For all residuals, including zero, r4(residual)<=24NL. Combining (5) and (6) proves

    Pr[H(w,U)=0 | c]
       <=exp(O(r log(r+2))) L I(w)/(N^2 xi^2).          (7)

## 2. An index-weighted census of quaternionic directions

Let O_L=Z+Zi+Zj+Zk and let O_H be the Hurwitz order. The image A_w Z^r is the additive lattice

    S_w=sum_j w_j O_L.

Its Hurwitz saturation J=S_w O_H is an integral right O_H-ideal. Since 2O_H is contained in O_L, we have 2J contained in S_w contained in J. Thus [J:S_w]<=16. If J has ideal norm a, its covolume is a^2/2, so

    I(w)=covol(S_w)<=8a^2.                             (8)

We use two elementary facts, with their counting justification. The Hurwitz order is norm-Euclidean: rounding to either its integer or half-integer translate gives squared error at most 1/2. A shortest nonzero element alpha in a right ideal therefore generates it, since division of any other element by alpha leaves a strictly shorter remainder unless the remainder is zero. Accordingly every norm-a ideal is alpha O_H with |alpha|^2=a, and its nonzero vectors have squared norm at least a. There are at most sigma_1(a) such ideals. To see the last assertion directly, each has exactly 24 norm-a generators. Jacobi and the parity split give 24 sigma_1(a) Hurwitz vectors of odd norm a, and 24 sigma_1(a_odd) for even a, which is at most 24 sigma_1(a). This argument is a count; it does not request a factorization of a or enumerate these ideals algorithmically.

If w has saturation J, all its quaternion blocks lie in J. The product lattice J^(r/4) has minimum spacing sqrt(a), and a<=4h for nonzero |w|^2<=4h. Packing gives at most

    (1+4sqrt(h/a))^r<=6^r(h/a)^(r/2)

such block vectors for each J. Summing (8), and allowing the overcount from vectors whose saturation is smaller, gives for r>=12

    sum_(0<|w|^2<=4h) I(w)
       <=8*6^r h^(r/2) sum_(a>=1) sigma_1(a) a^(2-r/2)
       <=C^r h^(r/2).                                 (9)

The final series converges uniformly for r>=12: at r=12 it is zeta(4)zeta(3). Therefore the total of I(w)/xi^2 over directions with xi>=1 is at most C^r h^(r/2).

## 3. Directions close to the quaternionic line

It remains to bound xi<1, where discarding xi^(-2) would be invalid. Let P_gamma be the real four-dimensional quaternionic line {v gamma:v in H}. Orthogonal decomposition w=w_parallel+w_perp gives the exact identity

    xi=|w_perp|^2+|w_parallel|^2/h.                      (10)

Thus xi<1 lies in a tube with transverse radius 1 and longitudinal radius sqrt(h). Integer points in that tube number at most C^r h^2: place disjoint balls of radius 1/2 at them, enlarge the tube to transverse radius 3/2 and longitudinal radius sqrt(h)+1/2, and compare volumes. The ratio vol(B_4)vol(B_(r-4))/vol(B_r) is polynomial in r, absorbed into C^r.

Also I(w)<=m^2. For example I(w), the gcd of the rank-four minors of A_w, divides the determinant |w_l|^4 of any nonzero quaternion block. Together with (3), this yields the uniform bound

    I(w)/xi^2<=h^2.                                   (11)

The sum of I(w)/xi^2 over xi<1 is consequently at most C^r h^4. Combining this with (9), then taking the union bound in (7) over every possible nonzero difference w, proves (2). The same event includes any second core satisfying the more restrictive fixed-norm condition; dropping that condition only enlarged the event we counted.

## 4. The critical radius and the scope of the conclusion

Write Q=(log N)^(1/4)(log log N)^(3/4), choose quarter rank r=O(Q/log(Q+2)) with r>=60, and choose h as the largest power of four satisfying h^(r+4)<=N^4. Thus N^(4/(r+4))/4<h<=N^(4/(r+4)). For sufficiently large N all the shared-source hypotheses and (1) hold. The exponential factors caused by this fixed rounding factor are exp(O(r)). Equation (2) gives

    Pr[the J0 reverse fiber contains c'!=c]
       <=exp(O(r log(r+2))) L N^(-8/(r+4))
       =N^(-8/(r+4)+o(1/r)).                           (12)

Here r^2 log(r+2)+r log L=o(log N), and the h^4 term is smaller because r>=60. Since rQ=o(log N), (12) is smaller than exp(-C Q) for every fixed C, eventually. This conclusion is uniform in the allowed starting c and then averaged over its actual J0 marginal. It only states that a freshly acquired long conditional almost never admits a different short core at this height. It does not infer a result for a nonstationary trajectory, a different law, or a different arithmetic transition, and does not assert an acquisition cost for the reverse conditional.

The initial restricted-volume/ideal-census proposal was supplied by ROOT. Structured-frame transport checked the quaternion conjugations and supplied the explicit kernel covering bound, near-line estimate, and complete count. ROOT independently whole-read the complete 8951-byte draft, SHA256 `428b05ebc7c931a0abd39b3737ece1a653fd5b8756cf791d060f94d4b0d376bd`. The author checked the final literal diff and read back the publication bytes. The actual critical-height choice, acquired-law scope, and dependency pin were verified.
