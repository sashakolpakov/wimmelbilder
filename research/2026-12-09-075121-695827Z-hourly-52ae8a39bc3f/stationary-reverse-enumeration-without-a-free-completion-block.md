# Stationary reverse enumeration without a free completion block

9 December 2026. This acquires an exact stationary update at an expected quarter-scale cost for a particular initialized joint law. It neither asserts a worst-case bound on arbitrary supplied long vectors nor proves core movement, mixing, useful discriminant action, or iterative dimension descent. No arithmetic experiment was used.

The initialization and forward conditional are the direct y=0 appendix of [shared-quaternion-four-frame-shells.md](shared-quaternion-four-frame-shells.md), 15233 bytes, SHA256 `dcadccdf1e3cb83aacdfdd9375730526385081ed3f3f58dab145761626a7cdec`. The exact radius-dependent enumeration is also derived in [saturated-quaternion-lines-and-moving-four-square-fibers.md](saturated-quaternion-lines-and-moving-four-square-fibers.md), 10959 bytes, SHA256 `2bd20b676a62f1e249f0177f0a0b0cc95ccbc1e84f187888af024d9186c468b9`. We give the direct enumeration and expectation argument below; no large-modulus four-square conditional is invoked.

## 1. The initialized law

Let k>=64 be a multiple of four, r=k-4, and h=4^e. Assume sqrt(h)>=64k^3 and odd N>=4096k^6h. For c in Z^r stack its quaternion left-multiplication matrices into C(c), and put

    A_c=[-C(c)^t;I_r],       G_c=I_r+C(c)C(c)^t.

Use exactly the finite uniform joint law

    J0={(c,u,x): |c|^2=h-1,
                     u in Z^r, x in Z^4,
                     u^t G_c u+|x|^2=N}.              (1)

The cited appendix samples (1) exactly: the short sphere has D=1+|c|^2=h, so the one long-attempt numerator D^2 is constant. A failed long attempt restarts the whole initialization. Given c, its uniform long conditional (u,x) is paid in polynomial expected bit work under the same geometric inequalities.

Retain the physical long vector a=(a_0,u), with a_0=-C(c)^t u, and x. The reverse conditional is uniform on ALL cores

    C(c')^t u=-a_0,       |c'|^2=h-1.                  (2)

There is no free completing y block in (2). The current c certifies nonemptiness on every reached state.

## 2. An exact radius-dependent reverse operation

Let T denote coordinatewise quaternion conjugation, U=Tu, z=Tc', and H(z,U)=sum_j z_j conjugate(U_j). Then (2) is H(z,U)=-a_0, |z|^2=h-1. If U=0, reached states have a_0=0 and the reverse conditional is the unrestricted integer sphere in r coordinates. Its existing uniform sampler is polynomial in the written size; no enumeration of that large sphere is used.

For U!=0, the kernel L_U=ker_Z H(.,U) has rank

    d=r-4.

Smith form gives the full affine integer lattice in (2). Acquire its exact shortest nonzero kernel vector and set m=lambda1(L_U)^2>=1. In expected (indeed the geometric enumeration part deterministic) work

    r^(O(r))(1+sqrt(h/m))^d poly(log N,log h),           (3)

list every affine lattice point in the radius-sqrt(h-1) ball, filter by the exact norm equation, and choose uniformly from the retained points. Conjugation recovers c'. This gives the actual normalized reverse conditional, not one witness or one quaternionic subfamily.

Here the exponent d is essential. At a rank-j affine restriction, its homogeneous lattice is a sublattice of L_U, so its minimum remains at least sqrt(m). Transference gives a primitive shortest dual direction of length at most j/sqrt(m). A ball of radius at most sqrt(h) meets at most O(1+j sqrt(h/m)) integer levels. Exact SVP and Smith form enumerate those hyperplanes, and the radius only shrinks on restriction. The product over j<=d is at most r^(O(r))(1+sqrt(h/m))^d. Each node costs 2^(O(r)) polynomial bit work, absorbable in r^(O(r)).

The rational centers, integer normals and affine representatives have polynomial written heights. In particular, a kernel restriction multiplies covolume by the length of its primitive dual normal, at most j/sqrt(m)<=r. Thus all recursive covolumes are at most r^r times the initial one. Lattice reduction after restriction, together with the inherited minimum at least1, bounds basis heights polynomially in r and the initial bits. Integer linear algebra and exact norm comparisons therefore have the charged per-node bit cost. Listing or reservoir sampling with exact integer counts implements the final uniform choice.

## 3. Averaging the actual cost

For fixed allowed c, the actual U-law has mass proportional to r4(N-u^t G_c u), where u=TU, r4(0)=1 and r4(n)=0 for n<0. Put L=ceil(log_2(N+1))+1. The uniform short-kernel bound for this law is

    Pr[U!=0 and m<=t]
      <= h^2 exp(C r log(r+2)) L
                         (1+2sqrt(t))^r/N^2, t>=1.    (4)

For completeness, det G_c=h^4, and the even-prefix sublattice has covolume 2^r h^2. Its inner radius-sqrt(N/2) ball contains at least N^(r/2)/[h^2 exp(O(r log(r+2)))] points by the certified basis-cell radius. Their odd residuals are at least N/2 and have r4>=4N. This lower-bounds the actual marginal denominator. For each fixed nonzero w, H(w,U)=0 is a rank-(r-4) integer lattice with minimum spacing at least1, so it contributes at most (1+2sqrt(N))^(r-4) prefixes, each of weight at most24NL. Finally union over at most (1+2sqrt(t))^r possible w. This proves (4), uniformly in c, and therefore also after averaging over its acquired marginal.

For t>=1 absorb 3^r into the constant and write (4) as Pr[U!=0,m<=t]<=A t^(r/2), where

    A=h^2 exp(O(r log(r+2)))L/N^2.

The part with m>h costs at most2^d in (3). On 1<=m<=h, integration of the distribution function gives

    E[1_(U!=0,m<=h)(h/m)^(d/2)]
       <=Pr[U!=0,m<=h]
          +(d/2)h^(d/2) integral_1^h
               Pr[U!=0,m<=t] t^(-d/2-1) dt
       <= O(r) A h^(r/2).                             (5)

The exponent in the integral is (r-d)/2-1=1, since d=r-4. This is the four-real-dimension slack that pays for rare expensive inputs. Equations (3)--(5), and the separately paid U=0 branch, yield

    E[cost of one exact reverse update]
       <= r^(O(r)) poly(log N,log h)
                         [1+h^(r/2+2)/N^2].           (6)

No numerical m-dependent residue rejection is hidden in this estimate.

## 4. Quarter-scale choice and stationary use

Choose h as the largest power of four with

    h^(r+4)<=N^4.                                      (7)

This choice uses exact integer comparisons, has h>N^(4/(r+4))/4, and makes h^(r/2+2)<=N^2. Subject to the initialization inequalities of Section1, the reverse expected cost is therefore r^(O(r)) poly(log N). Those inequalities hold for all sufficiently large N when r grows at quarter scale

    r=O(Q/log(Q+2)),
    Q=(log N)^(1/4)(log log N)^(3/4).

Taking k=r+4 a multiple of four as above, (6) is exp(O(Q)) polynomial bit work. Every norm, residue, output coordinate and random-bit choice remains at polynomial written height.

Start from the acquired exact law (1). Perform any prescribed finite number of its exact long and reverse Gibbs updates, with a fixed state-independent schedule. Each update preserves (1). Hence every reverse update has the same expectation bound (6); independence of successive costs is unnecessary. Linearity of expectation charges the whole run by its number of updates times the displayed cost, plus initialization.

There is also a uniform-in-current-core cost statement. Suppose each reverse update follows a fresh exact forward draw conditional on the current allowed c. Because (4) is uniform in c, the same expected forward-plus-reverse cost holds conditional on any prior history, even when that history chose c adaptively. This concerns the cost and exact conditional laws of the paired operation. A different initialization is not thereby made stationary, and an arbitrary already-supplied U still has only the radius-dependent guarantee (3).

This is an actual stationary update with no free completion block on the reverse side. It does not give a worst-case quarter-time solver for an arbitrary supplied long vector. Nor does it show that c changes often, that the chain mixes from another initializer, that a discriminant action is useful, or that applying a rank-reducing transport produces another instance of the same joint law. Those are separate requirements for any iterative factoring construction.

Review receipt: the 7539-byte proof at SHA256 `994ee734613a30032154221a5279c0d7d25995013081abd53eec1cf42c073252` received complete author, root, and independent-agent reads. The sole mathematical addition, the uniform-in-current-core paragraph, received literal-diff root and independent-agent approval. Finalization only updates status and dependency links and adds this receipt.
