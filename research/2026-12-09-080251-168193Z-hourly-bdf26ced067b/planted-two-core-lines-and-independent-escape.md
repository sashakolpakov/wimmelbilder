# Planted two-core lines and independent escape

9 December 2026. This acquires a deliberately changed long-vector law with two supplied short cores, an exact heat bath on their known affine quaternion line, and a population bound for leaving that line. It does not substitute the earlier one-core distribution or infer a useful factor event. No arithmetic experiment was used.

Use the quaternion convention and direct no-y family of [the shared-frame source](shared-quaternion-four-frame-shells.md), and the residue terminal of [the constrained-shell source](small-modulus-four-square-completions-and-quaternionic-affine-shells.md). Exact linear algebra, SVP and the four-free-shell theorem are paid prerequisites. Let r>=12 be a multiple of four, let h>=2, and let N be odd. The applications take r at quarter rank and h a power of four, but neither is needed for the finite identities below.

## 1. The actual planted long law

Supply two distinct integer cores c1,c2 in Z^r of squared norm h-1. Let T denote blockwise quaternion conjugation, set gamma_i=T c_i, and put w=gamma_2-gamma_1, m=|w|^2>0. For U=T u write H(z,U)=sum z_j conjugate(U_j), and let A_w be the real matrix of U maps to H(w,U). Let C1 stack left multiplication by the original blocks of c1, and put G=T(I+C1 C1^t)T, so I<=G<=hI. The planted long conditional is the uniform finite law

    U in K_w=ker_Z A_w, x in Z^4,
    U^t G U+|x|^2=N.                                   (1)

Its physical long vector is a=(a0,u), where u=T U and a0=-C1^t u. Both supplied cores satisfy C(c_i)^t u=-a0. Smith form parameterizes the FULL K_w, and the general four-free-shell theorem samples (1), with exact emptiness, in r^(O(r)) polynomial bit work. This is a different law from the long conditional given only c1.

For repeated updates keep w fixed and use the finite joint set J_w of tuples (gamma,a0,U,x) satisfying |gamma|^2=h-1, H(w,U)=0, H(gamma,U)=-a0, and |a0|^2+|U|^2+|x|^2=N. The forward conditional given gamma is (1) with its corresponding G. The whole reverse fixes (a0,U,x) and ranges over all compatible gamma; it does NOT impose |gamma+w|^2=h-1. The supplied pair initializes a known line, not an extra pair constraint preserved by a whole reverse move. These conditionals preserve the uniform law on J_w if started there; the supplied-pair initializer is not asserted uniform on J_w.

Every short core whose conjugate lies in gamma_1+H w satisfies the same affine equations automatically. A genuinely independent core means

    gamma'-gamma_1 not in H w.                          (2)

## 2. A paid heat bath on the known line

Fix w and let gamma be any currently compatible integer core. Set sigma=H(gamma,w). For X in Z^4 of norm |sigma|^2 form

    gamma_X=gamma+[(X-sigma)/m]w.                        (3)

Draw X uniformly on its full four-square shell and accept precisely when gamma_X is integral. Every accepted vector has the same projection off H w as gamma, the same norm, and the same affine long-vector equations. Conversely every physical integer core in this projection fiber appears exactly once.

The accepted set contains X=sigma modm, whose shell is nonempty because X=sigma is a witness. The complete four-square residue theorem gives a uniform inverse-polynomial-in-m lower bound on this class's full-shell fraction, even with a large2-part or small norm. Thus (3), with rejection, acquires the entire line-fiber conditional in poly(m,r,log h,log N) expected bit work. At zero norm check the unique point. No saturation-coset enumeration or normalizer oracle is used.

This fixed-direction heat bath preserves the uniform law on the full reverse shell. It preserves the projection off H w, and samples the whole shell only when that shell has one projection fiber. Either planted endpoint has at least two points in its fiber, so its probability of moving is at least1/2. Repeated such moves remain within the known line.

A complete-condition certificate is available. Given U, form L_U=ker_Z H(.,U), compute Gamma=P_w(L_U) by rational linear algebra, and acquire its exact shortest vector. If Gamma has rank zero or

    lambda1(Gamma)>2sqrt(h-1),                          (4)

every compatible short core has the current projected prefix: the projected difference of two radius-sqrt(h-1) points has length at most2sqrt(h-1). On this certified branch (3) is the exact WHOLE reverse conditional, and no independent core is available.

## 3. A denominator for the changed long law

Put delta=hm-|H(w,gamma_1)|^2 and D_w=[Z^4:A_w Z^r]. Cauchy--Schwarz gives m<=delta<=hm. The Euclidean kernel covolume is m^2/D_w. The restricted-determinant identity gives

    covol_G(K_w)=delta^2/D_w,                           (5)

because det G=h^4 and A_w G^(-1)A_w^t=(m-|H(w,gamma_1)|^2/h)I4. This follows directly by a Schur complement and the saturated integer-kernel image-index formula.

There is an explicit covering bound. Choose a nonzero block w_l and put a=|w_l|^2. For every other block j and integer quaternion basis unit e take U_j=a e, all other free blocks zero, and conjugate(U_l)=-conjugate(w_l)w_j conjugate(e). These r-4 independent vectors lie in K_w and have Euclidean norm at most m. Their full-rank sublattice has a centered cell of G-radius rho=(r-4)m sqrt(h)/2. Hence K_w has covering radius at most rho. Assume

    N>=64 r^2 m^2 h.                                   (6)

Count 2K_w in the G-ball of radius sqrt(N/2) using cells covering the smaller ball of radius sqrt(N/2)-2rho. Its covolume is 2^(r-4)delta^2/D_w. There are at least N^((r-4)/2)D_w/[delta^2 exp(O(r log(r+2)))] such even prefixes. Their residuals are odd and at least N/2, so each has r4>=4N. The actual normalizing count in (1) satisfies

    Z_(c1,w)>=N^((r-4)/2+1)D_w
                    /[delta^2 exp(O(r log(r+2)))].       (7)

This also certifies nonemptiness under (6).

## 4. Count projected directions, not all raw differences

For an extra core put v=gamma'-gamma_1 and p=P_w v, where P_w projects off H w. Compatibility requires H(p,U)=0 because H(w,U)=0. An independent core has p!=0 and |p|<=2sqrt(h-1). Different raw v with the same p impose the same additional constraint.

The rational lattice P_w Z^r has rank r-4 and minimum squared length at least1/m. Indeed

    m|P_w z|^2=m|z|^2-|H(z,w)|^2 in Z

for integral z, and a positive value is at least1. Packing bounds the number of candidate projected vectors by

    (1+4sqrt(mh))^(r-4).                               (8)

For each nonzero p the real equations H(w,U)=H(p,U)=0 have rank eight, since p is quaternionically orthogonal to w. Their integer kernel has minimum spacing at least1, so at most (1+2sqrt(N))^(r-8) prefixes occur. Every residual, including zero, has r4<=24NL, L=ceil(log_2(N+1))+1. Dividing by (7) gives

    Pr[H(p,U)=0 under (1)]
       <=exp(O(r log(r+2))) L delta^2/(D_w N^2).         (9)

Union over (8), followed by delta<=hm and D_w>=1, proves

    Pr[an independent compatible short core exists]
      <=exp(O(r log(r+2))) L delta^2
              (1+4sqrt(mh))^(r-4)/(D_w N^2)
      <=exp(O(r log(r+2))) L (mh)^(r/2)/N^2.             (10)

This uses the normalizer of the actual planted law. It does not import a one-core probability estimate. No rank-two ideal census or unknown representation number is used.

## 5. The quarter-scale comparison

Let Q=(log N)^(1/4)(log log N)^(3/4), let r grow at quarter rank O(Q/log(Q+2)), take h within a fixed factor of N^(4/(r+4)), and suppose log m=O(Q). Then (6) holds for sufficiently large N. The line heat bath is paid at exp(O(Q)) expected cost and can move with probability at least1/2. Nevertheless (10) gives

    Pr[independent escape]<=N^(-8/(r+4)+o(1/r)).         (11)

The m contribution has not been dropped: its logarithm is (r/2)log m. The needed estimate is r^2(log(r+2)+log m)+r log L=o(log N), and in particular r^2Q=o(log N). Thus (11) is smaller than exp(-C Q) for every fixed C, eventually. A fresh forward draw from a new pair inside the same known line again obeys (10), provided its displayed m and cell hypotheses hold. Union bounds apply to a prescribed number of these trials without independence.

## 6. Expected acquisition of the whole reverse conditional

The fixed-w source also permits a whole reverse sampler at the same expected quarter scale, including rare fibers outside the known line. It uses a common point-ticket mixture, not separate normalized completions, and is the reverse for J_w defined in Section1.

Fix a reached U!=0. Its full kernel L_U has rank r-4. Put J=Z^r intersect H w=L_U intersect H w, and write J=I_w w. The direction w need not be shortest, so I_w need not be integral or Hurwitz. Nevertheless Z^4 subset I_w subset m^(-1)Z^4, because H(qw,w)=mq is integral whenever qw is integral. Smith form acquires J and extends its saturated basis in L_U, giving gamma=gamma_a+Bv+q w with v in Z^s, s=r-8, q in I_w. Put Gamma_U=P_w L_U and mu=lambda1(Gamma_U)^2>=1/m. Shortest-dual branching enumerates all projected prefixes in the radius-sqrt(h) ball in

    r^(O(r))(1+sqrt(h/mu))^s poly(bits).                 (12)

Each prefix has completion |X|^2=n, X in rho+mI_w, by [the moving-fiber identity](saturated-quaternion-lines-and-moving-four-square-fibers.md). There are at most m^4 classes modulo m, listed by Smith form in polynomial numerical m. The residue terminal decides whether their union is empty. Discard empty prefixes. Give each remaining prefix weight o(n), the odd core of positive n, with o(0)=1.

Let W be the sum of these weights, and choose a prefix proportionally to its weight. Make ONE raw Jacobi ticket with mean r4(n)/(24L' o(n)), using1/(24L') at zero; L' is a common residual bit-length bound. On success make ONE full uniform four-square draw and test X in rho+mI_w. Every failure restarts the whole prefix mixture. Every accepted physical core has probability exactly1/(24L'W) per attempt. Each retained nonempty fiber contains a nonempty residue class modulo m, occupying at least m^(-C)/C of its full shell. Also r4(n)>=8o(n) for positive n. Thus mixture acceptance is at least1/[C L' m^C]. Empty-fiber tests, retries and final selection cost polynomial numerical m; no fiber cardinality is evaluated. The exact full reverse has per-input expected work

    m^C r^(O(r))(1+sqrt(h/mu))^(r-8) poly(bits).         (13)

All completion norms are at most mh. The bit-height argument is the same shortest-dual covolume recursion as in [the radius-dependent reverse source](stationary-reverse-enumeration-without-a-free-completion-block.md). Every inherited projected sublattice has minimum at least1/sqrt(m), so a rank-j restriction multiplies covolume by at most j sqrt(m). Through at most r levels this contributes at most r^r m^(r/2), whose logarithm is polynomial in the input length. Reduction and Smith form therefore keep basis, affine-coordinate and comparison heights polynomial in the written input. At U=0 use the acquired unrestricted short-sphere sampler instead.

Under the actual forward law (1), projected packing at radius sqrt(t), with (9), gives for t>=1/m

    Pr[U!=0, mu<=t]
      <=exp(O(r log(r+2))) L h^2 m^(r/2)
                                     t^((r-4)/2)/N^2. (14)

There are at most (1+2sqrt(mt))^(r-4) possible projected directions, and each has probability bounded by (9). A projected vector need not lift to a small integral vector; the additional rank-four condition is valid for every lift. Integrate (14) against the decreasing cost factor on 1/m<=mu<=h. The distribution exponent (r-4)/2 exceeds the cost exponent (r-8)/2 by two. The resulting integral is bounded by a constant times h^2; mu>h contributes only2^(r-8). Consequently

    E[cost of full reverse under (1)]
      <=m^C r^(O(r)) poly(log N,log h,log m)
                           [1+(mh)^(r/2)/N^2].         (15)

At Section5's parameters the bracket is bounded: its nonconstant term is m^(r/2) times N^(-8/(r+4)) up to exp(O(r)), and r^2 log m=o(log N). Thus (15) is exp(O(Q)) polynomial bit work. Unlike the line heat bath this includes every projection fiber. Equation(11) still bounds its opportunity to leave the known affine line below every inverse quarter budget. The work bound is uniform in the current allowed gamma when a fresh forward draw at this fixed w precedes the reverse. It does not make an arbitrary supplied U a quarter-cost input or make a pair-restricted law stationary.

## 7. Known dyadic directions and remaining scope

If m=4^f, the four normalized quaternion companions of w are dyadic. The shared-frame denominator-reduction procedure aligns them with four coordinate axes by a known dyadic orthogonal map before drawing U. Every U in (1) already vanishes on these axes after that map. The physical first block a0 and free x block can remain untouched. After drawing a long vector, the same paid parity reduction integralizes its remaining dyadic U-coordinates, whose squared norm is the integer |u|^2, while preserving the four zeros. Thus deleting this particular known line reveals support already imposed by the planted construction. A line heat bath has not supplied an additional independent removable direction. For arbitrary m this dyadic normalization is unavailable as stated; odd-denominator and integrality repairs need their own acquisition proofs.

These are results for a particular changed source, not lower bounds for arbitrary multiple-core initializers, different radii, nonstationary reweighting, or an acquired transition that explicitly changes the known span. They supply actual reverse operations and an independent-escape test, while leaving such a support-changing operation unacquired.

The 13120-byte predecessor, SHA256 `007cc8206afa255dce15cd80f5c3d51961b016a52c8ba4538e602e6489034399`, received complete author, ROOT, primary-source and structured-frame reviews. The final review draft has 13597 bytes, SHA256 `11e44f451230fd489c46b57b1db1d4a9e30827ffa1b6ef32b5586d9d5054034d`; its only change makes the projected basis-height recursion explicit, and the independent reviewer checked that literal diff. Publication changes only status, a dependency link, and this receipt.
