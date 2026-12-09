# Uniform variable-line joint shells and three-block updates

9 December 2026. This extends the fixed-direction initializer to a direction sampled jointly with both shell states. All three Gibbs blocks are acquired at the stated expected cost. A separate estimate shows that these particular updates almost always retain their initial affine quaternion-line data at the critical height. No arithmetic experiment was used and no factoring readout is claimed.

The dependencies are [the fixed-direction initializer](uniform-joint-shells-with-a-fixed-quaternion-line.md), [the fixed-direction reverse source](planted-two-core-lines-and-independent-escape.md), and [uniform integer spheres](semiprime-recovery-2026-12-01/uniform-integer-sphere-sampling-in-variable-dimension.md). The initializer is frozen at 10735 bytes, SHA256 `0b60f8d257c00446a799c5226ab887d4a5e390ef7aeff11c5d297d791f2de595`.

Let r>=12 be a multiple of four, m>=1, h a power of four with sqrt(h)>=64r^3, and N odd with N>=2^18 r^4m^2h. Write H(z,U)=sum z_j conjugate(U_j). The finite joint set is

    |w|^2=m, |gamma|^2=h-1,
    H(w,U)=0, H(gamma,U)=-a0,
    |a0|^2+|U|^2+|x|^2=N,
    w,gamma,U in Z^r, a0,x in Z^4.                     (1)

The direction w is an actual output, not a latent unacquired choice.

## 1. The dual index identity

For fixed w put S_w=H(Z^r,w), and let I_w={q:q w in Z^r}. Under the real quaternion pairing,

    <q,H(z,w)>=<q w,z>.

Consequently I_w=S_w^*, the exact Euclidean dual lattice. If D_w=[Z^4:S_w] and kappa=[I_w:Z^4], dual covolumes give

    kappa=D_w.                                        (2)

The conjugate image H(w,Z^r) has the same index. Therefore the projected lattice P_w Z^r has covolume D_w/m^2.

The fixed-direction initializer gives each actual tuple (gamma,a0,U,x) one-attempt probability

    covol(P_w Z^r)m/
       [24^2 L_h L_N hN Z_rad A^4 C_N D_w].             (3)

Here all quantities apart from its displayed covolume and D_w depend only on r,m,h,N, as in that source. By (2), (3) is

    1/[24^2 L_h L_N m hN Z_rad A^4 C_N],               (4)

independent of the direction w of norm m.

Draw w uniformly on the full norm-m integer sphere using the acquired sphere sampler, then make ONE whole fixed-direction attempt. Every failure, at any short or long stage, restarts with a fresh w. Uniformity of the sphere draw and (4) give a common one-attempt probability for every tuple in (1). This acquires its exact uniform law in

    m^3 r^(O(r)) poly(log N,log h,log(m+1))             (5)

expected bit work. The fixed-direction whole-attempt lower bound is uniform in w. No count of (1), no per-direction normalizer, and no factorization is used. Drawing a uniform w and then internally normalizing its conditional would be a different law; it is not the construction here.

## 2. All three conditional updates

Given w and gamma, the long conditional (a0,U,x) is the acquired four-free shell on ker_Z H(w,.). It costs r^(O(r)) polynomial bit work under the stated geometric hypotheses.

Given w and the physical (a0,U,x), the gamma-conditional is the entire affine short sphere H(gamma,U)=-a0, |gamma|^2=h-1. The fixed-direction reverse proof applies to arbitrary current w,gamma in (1), without an extra gamma+w shortness condition. Its expected work, under a fresh forward draw or the initialized joint law, is

    m^C r^(O(r)) poly(bits)[1+(mh)^(r/2)/N^2].          (6)

The third block fixes gamma,a0,U,x and samples all w' satisfying

    H(w',U)=0,       |w'|^2=m.                         (7)

This is also acquired at the expected cost below. The current w is a witness and supplies the known quaternion line. If U=0, use the unrestricted norm-m sphere source. Otherwise L_U has rank r-4, its saturation along H w is I_w w, and Gamma_U=P_w L_U has rank s=r-8. Put mu=lambda1(Gamma_U)^2>=1/m. Enumerate all projected prefixes in the radius-sqrt(m) ball, using shortest-dual branching. Each moving completion has |X|^2<=m^2. Enumerate its four integer coordinates |X_i|<=m, test the exact norm and physical integrality, and retain the actual points. There are at most (2m+1)^4 candidates per prefix. Choosing uniformly from the complete retained list, or by reservoir sampling with exact integer counts, samples ALL of (7). The per-input cost is

    m^C r^(O(r))(1+sqrt(m/mu))^(r-8) poly(bits).        (8)

It does not simply sample within the current quaternion line.

For the actual long law conditional on current w,gamma, the earlier projected census gives for t>=1/m

    Pr[U!=0,mu<=t]
      <=exp(O(r log(r+2))) L h^2 m^(r/2)
                                  t^((r-4)/2)/N^2,   (9)

where L=ceil(log_2(N+1))+1. Integrating (9) against (8) on 1/m<=mu<=m leaves exponent slack two. The mu>m contribution is at most2^(r-8). Hence

    E[cost of the complete w-conditional]
      <=m^C r^(O(r)) poly(bits)[1+h^2m^(r-2)/N^2].      (10)

All empty-fiber decisions and final choices in this third block use literal finite lists or exact counts from that enumeration. No representation count oracle enters (8)--(10). The gamma-update retains the separate common-ticket implementation of its cited source.

## 3. The actual remaining affine-line data

Associate to a current short state the data

    F(w,gamma)=(H w, P_w gamma).                        (11)

A long refresh does not change these. A gamma-update changes them only if a compatible short core exists outside gamma+H w. The fixed-direction estimate bounds that event by

    B_gamma=exp(O(r log(r+2))) L (mh)^(r/2)/N^2.         (12)

A w-update changes the line only if its conditional contains w' outside H w. Then p=P_w w' is nonzero and has norm at most sqrt(m). The lattice P_w Z^r has minimum length at least1/sqrt(m), so at most (1+2m)^(r-4) distinct p need be counted. Each gives four independent additional real equations on U. The actual fixed-direction denominator and the rank-(r-8) numerator packing from the reverse source give

    B_w=exp(O(r log(r+2))) L h^2m^(r-2)/N^2            (13)

as an upper bound. A new w inside H w spans exactly the same real quaternion line because it is nonzero; its projector P_w is unchanged. Thus (12) and (13) account for every change of (11).

Start from the acquired uniform joint law (1), and perform a prescribed state-independent schedule of these three exact conditional updates. Each preserves that joint law. Every update therefore has its stated expectation; sum them by linearity, without requiring independent costs. Over T updates, a union bound gives probability at most T(B_gamma+B_w) that (11) ever changes. This is a statement about this initialized law and this schedule, not arbitrary state-dependent choices of kernels or other operators.

## 4. Quarter-scale consequence and limits

Let Q=(log N)^(1/4)(log log N)^(3/4), let r grow at quarter rank O(Q/log(Q+2)), take h within a fixed factor of N^(4/(r+4)), and suppose log m=O(Q). The initialization and each update have expected cost exp(O(Q)) polynomial in the written size. In particular, (6)'s extra term is bounded because r^2 log m=o(log N); (10)'s extra term is N^(-2+o(1)).

At these parameters

    B_gamma<=N^(-8/(r+4)+o(1/r)),
    B_w<=N^(-2+o(1)).                                  (14)

Both remain negligible after any prescribed exp(O(Q)) updates. Thus even a genuinely joint initializer and acquisition of all three conditional blocks do not, through these particular dynamics, supply an affordable change of the initial affine-line data with useful probability. This does not rule out a readout from the independently acquired joint states, another transition, a different height regime, or a useful marked-complement coupling. None is inferred here.

The 7500-byte predecessor, SHA256 `f0e79dfbc70102d12b98f0fb5c2dfaf734d400dcc6b1aba3e3a321310f21b8e2`, received complete author and ROOT reviews. The final review draft has 7723 bytes, SHA256 `8ec3617dc3b5458e65adea06e7c4e3a721dd7002674ab71ef29b6c848ba37e03`; it replaces the third-block completion by direct finite enumeration. The structured-frame reviewer whole-read the final draft and checked the literal diff. Publication changes only status, the frozen dependency link/pin, and this receipt.
