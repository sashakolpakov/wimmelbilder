# Spherical averaging for quaternionic reverse enumeration

9 December 2026. Averaging over the actual short core enlarges the acquired stationary reverse-update range. A separate fixed-norm count tests core movement at the new height. No mixed-sign, mixing, or factoring conclusion is asserted. No arithmetic experiment was used.

We use the direct y=0 law of [Shared quaternion four-frame shells](shared-quaternion-four-frame-shells.md), 15233 bytes, SHA256 `dcadccdf1e3cb83aacdfdd9375730526385081ed3f3f58dab145761626a7cdec`. Let k>=64 be a multiple of four, r=k-4, h a power of four, sqrt(h)>=64k^3, and N odd with N>=4096k^6h. Assume also

    N>=16r^2h^3.                                        (1)

The exact finite joint law J0 is uniform on |c|^2=h-1 and u^tG_cu+|x|^2=N, where G_c=I_r+C(c)C(c)^t and x in Z^4. The quaternionic matrix C(c) and the physical coordinates are those of the source. Put T=coordinatewise conjugation, gamma=Tc, U=Tu, H(z,U)=sum_j z_j conjugate(U_j), L=1+ceil(log_2(N+1)), and B_h=1+log h. We prove

    Pr_J0[U!=0 and lambda1(ker_Z H(.,U))^2<=M]
       <=exp(O(r log(r+2))) poly(L,B_h)
                         M^((r-4)/2)/N^2,  1<=M<=h,   (2)

and an exact stationary reverse update of expected cost

    r^(O(r)) poly(L,B_h)[1+h^((r-4)/2)/N^2].             (3)

Unlike the earlier worst-core theorem, these assertions average over the actual J0 short-core marginal. They are not asserted conditional on an arbitrary current c or an arbitrary history.

## 1. The actual short-core marginal and spherical tubes

For fixed c let Z_c be its number of long completions. Uniformly on |c|^2=h-1,

    N^(r/2+1)/[h^2 exp(O(r log(r+2)))] <=Z_c
       <=exp(O(r log(r+2))) L N^(r/2+1)/h^2.            (4)

For the upper bound the lattice [-C(c)^t;I_r] has covolume h^2 and a centered cell of radius at most 2k sqrt(h). Its points in the radius-sqrt(N) ball number at most the volume of the enlarged ball divided by h^2. Each residual has at most 24NL four-square completions, including residual zero. For the lower bound take even prefixes inside radius sqrt(N/2): their odd residuals are at least N/2 and have at least 4N completions. The parameter assumptions pay both cell estimates. Consequently the actual c-marginal of J0 has density at most exp(O(r log(r+2)))L relative to the UNIFORM integer sphere |c|^2=h-1.

Fix nonzero integral w and write m=|w|^2. For gamma on the short sphere put

    xi=m-|H(w,gamma)|^2/h,
    t=xi/m=(1+dist(gamma,Hw)^2)/h,
    Hw={q w:q in H}.

Thus Hw is a real four-plane and 1/h<=t<=1. Under the uniform short sphere, for 1/h<=s<=1,

    Pr[t<=s]<=exp(O(r log(r+2))) B_h s^((r-8)/2).        (5)

To prove this uniformly in w, delete any four coordinate positions and denote the remaining prefix by v in Z^(r-4). The projection E of Hw has dimension j<=4. The event implies |v|<=sqrt(h) and dist(v,E)<=sqrt(hs). Disjoint radius-1/2 balls around such integer prefixes lie in the enlarged product tube. Comparing volumes bounds their number by

    C^r h^(j/2)(hs)^((r-4-j)/2)
        <=C^r h^2(hs)^((r-8)/2).                       (6)

Here hs>=1 and s<=1; ratios of ball volumes with j<=4 are polynomial in r and are absorbed into C^r. For each prefix, Jacobi gives at most 24h B_h completions in the deleted coordinates, including residual zero.

The full short sphere has at least h^(r/2-1)exp(-O(r log(r+2))) points. Indeed choose an even prefix in Z^(r-4) with squared norm at most (h-1)/2. Its residual is odd and at least h/4 and has at least 2h four-square completions. Cell counting on this even grid supplies the factor h^((r-4)/2). Dividing the tube count and its four-square multiplier by this denominator proves (5); all powers of h cancel.

For either a=2 or a=4, since r>=60, integration gives

    E_uniform[t^(-a)]
       =1+a integral_(1/h)^1 Pr[t<=s]s^(-a-1)ds
       <=exp(O(r log(r+2))) B_h.                       (7)

In particular the actual marginal comparison following (4) yields

    E_J0,c[xi(w,Tc)^(-2)]
       <=exp(O(r log(r+2))) L B_h/m^2.                 (8)

## 2. Averaging the restricted-volume estimate

Write I(w)=[Z^4:H(w,Z^r)]. The restricted-volume proof in [Reverse-core movement at the critical quaternionic height](reverse-core-movement-at-the-critical-quaternionic-height.md), 9220 bytes, SHA256 `7bec1b0ce3c2a8bc7c4be98a6c4239011616bfe069746448e810a6cc3ef0626a`, gives, for m<=4h,

    Pr[H(w,U)=0 | c]
       <=exp(O(r log(r+2))) L I(w)/(N^2 xi(w,Tc)^2).    (9)

Its exact restricted covolume is h^2xi^2/I(w). The explicit integral kernel cell has radius at most r m sqrt(h)/2 in the conjugated energy metric G=T G_c T, so (1) supplies its required covering condition throughout m<=4h. Averaging (9) with (8) gives

    Pr_J0[H(w,U)=0]
       <=exp(O(r log(r+2))) L^2 B_h I(w)/(N^2m^2).      (10)

The Hurwitz-ideal count from the same source works at every M>=1:

    S(M)=sum_(0<|w|^2<=M) I(w)<=C^r M^(r/2).             (11)

Briefly, the saturation J=(sum_j w_j O_L)O_H has norm a<=M, I(w)<=8a^2, at most sigma_1(a) possible norm-a ideals, and minimum spacing sqrt(a). Packing in J^(r/4) gives at most 3^r(M/a)^(r/2) vectors. The a-sum converges for r>=12. Partial summation, including the possible m=1 atom, yields

    sum_(0<|w|^2<=M) I(w)/|w|^4
       <=C^r M^((r-4)/2).                             (12)

Union bounding (10) over m<=M proves (2). The fixed-w events include U=0; this only enlarges the upper bound for the stated event U!=0.

## 3. Exact reverse sampling at a larger acquired height

On a reached long state a=(a_0,u),x, the reverse operation samples uniformly all c' with C(c')^t u=-a_0 and |c'|^2=h-1. If U=0, the unrestricted short-sphere sampler applies. Otherwise put d=r-4 and m=lambda1(ker_Z H(.,U))^2. Exact radius-dependent enumeration costs

    r^(O(r))(1+sqrt(h/m))^d poly(L,B_h).                (13)

It lists the full affine fiber, not one subfamily. This is the rank-by-rank enumeration in [Saturated quaternion lines and moving four-square fibers](saturated-quaternion-lines-and-moving-four-square-fibers.md), 10959 bytes, SHA256 `2bd20b676a62f1e249f0177f0a0b0cc95ccbc1e84f187888af024d9186c468b9`: each homogeneous restriction is a sublattice of the original kernel and has minimum at least sqrt(m). At rank j, transference supplies a primitive dual normal of length at most j/sqrt(m), so a radius-sqrt(h) ball meets O(1+j sqrt(h/m)) levels. Reduction and integer linear algebra keep polynomial written heights. Filter the enumerated points by the exact norm and choose uniformly from the resulting nonempty list.

Let p=d/2 and A=exp(O(r log(r+2)))poly(L,B_h)/N^2. For 1<=t<=h, (2) gives F(t)=Pr[U!=0,m<=t]<=At^p. Therefore

    E[1_(U!=0,m<=h)(h/m)^p]
       <=F(h)+p h^p integral_1^h F(t)t^(-p-1)dt
       <=A h^p(1+p log h).                            (14)

The integral is logarithmic. For m>h the multiplier in (13) is at most 2^d; U=0 has its separately acquired polynomial branch. These facts prove (3).

Choose h as the largest power of four with h^(r-4)<=N^4. Then h^((r-4)/2)<=N^2. At quarter rank r=O(Q/log(Q+2)), Q=(log N)^(1/4)(log log N)^(3/4), the shared-source hypotheses and (1) hold for all sufficiently large N. Initialization and the forward conditional remain paid; the reverse expectation is exp(O(Q)) polynomial bit work. Exact updates preserve J0. A fixed state-independent finite schedule consequently has expected work bounded by its length times the stationary bound, without independence of successive costs. The previous uniform-in-c/history extension is not imported into this averaged theorem.

## 4. A separate fixed-norm movement test at the new height

We now use the condition omitted by a ball-only union bound. For fixed nonzero integer w, |w|^2=m<=4h, a second short core gamma+w must obey

    2<gamma,w>=-m,       |gamma|^2=h-1.                (15)

Under the uniform short sphere the probability of (15) is

    <=exp(O(r log(r+2))) h^(-1/2+o(1)),                (16)

uniformly in w. If m is odd there are no solutions. Otherwise choose three coordinate positions containing a nonzero w coefficient, write their coefficients a,b,c with a!=0, and freeze the other r-3 coordinates. The last three coordinates x,y,z must satisfy ax+by+cz=t and x^2+y^2+z^2=n, with integer t,n and 0<=n<=h. Put A=a^2+b^2>0 and D=A+c^2. The integer map

    Y=bx-ay,       Z=ct-Dz

injects these solutions into

    Z^2+D Y^2=A(Dn-t^2)=K.                            (17)

Indeed z=(ct-Z)/D and then x,y are uniquely determined by ax+by=t-cz and bx-ay=Y. If K<0 there are no solutions; if K=0 there is at most one. For K>0, K<=ADn<=16h^3. Each Z+Y sqrt(-D) is an algebraic integer of norm K in the maximal order of the imaginary quadratic field Q(sqrt(-D)), even when D is not squarefree. There are at most tau(K) integral ideals of norm K: at a split prime power the count is e+1, at an inert prime it is zero or one, and at a ramified prime it is one. Every principal ideal of norm K has at most six generators of norm K, the number of units in an imaginary quadratic field. Thus (17) has at most 6tau(K)=h^o(1) solutions, uniformly over these K. This is a counting proof, not an algorithm requiring the factorization of K.

The remaining r-3 coordinates have at most (1+2sqrt(h))^(r-3)<=C^r h^((r-3)/2) possibilities. Divide by the same short-sphere lower bound from Section1 to obtain (16).

Let E_w denote event (15). From Cauchy--Schwarz, (7) with a=4, and (16),

    E_uniform[1_(E_w) xi^(-2)]
       <=m^(-2) Pr(E_w)^(1/2) E[t^(-4)]^(1/2)
       <=m^(-2) exp(O(r log(r+2)))poly(B_h)
                                           h^(-1/4+o(1)). (18)

Use the actual-marginal comparison (4), then (9), and sum over w with (12) at M=4h. This proves under J0

    Pr[the reverse fiber contains c'!=c]
       <=exp(O(r log(r+2)))poly(L,B_h)
                         h^((r-4)/2-1/4+o(1))/N^2.    (19)

At the concrete larger height h from Section3, (19) is at most

    N^(-1/(r-4)+o(1/r)).                              (20)

The error terms are uniform here: tau(K)=exp(O(log h/log log h)) for K<=16h^3, and r^2 log(r+2)+r log L=o(log N) at quarter rank. Hence (20) is eventually below exp(-C Q) for every fixed C. This is a new stationary fixed-norm count, not a transfer of the previous smaller-height estimate. It neither contradicts the positive expected-work theorem nor supplies a mixing result for another initializer or transition.

The spherical-average refinement was derived by structured-frame transport after whole-reviewing the earlier worst-core expected-update proof. ROOT supplied the earlier restricted-volume/ideal census and the three-coordinate ellipse identity. ROOT and the primary supplier reviewer independently whole-read the 10834-byte draft, SHA256 `e51fe2c09f239adea1aa4ca7b9f44570601083f014f1c338009e5e10fba31c70`, including the tube and inverse-moment estimates, actual marginal comparison, expected-work integral, and fixed-norm count. Finalization only changes status, clarifies the conjugated energy metric, and records the reviews. The author checked the literal final diff, dependency pins, and publication readback. The all-input quarter-exponent factoring goal remains unproved.
