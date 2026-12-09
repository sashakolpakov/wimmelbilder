# Uniform joint shells with a fixed quaternion line

9 December 2026. This supplies exact initialization of the fixed-direction joint law, using one internal four-square completion for the short core and the existing free four-square block for the long vector. No arithmetic experiment was used. No useful direction change or factoring readout is asserted.

The dependencies are [shared quaternion frames](shared-quaternion-four-frame-shells.md), [the moving-fiber normal form](saturated-quaternion-lines-and-moving-four-square-fibers.md), [the full four-square/Jacobi terminal](semiprime-recovery-2026-12-01/primitive-seeds-and-uniform-four-square-conditionals.md), [the general four-free source](semiprime-recovery-2026-12-01/flatness-and-uniform-shells-with-four-free-squares.md), and [the fixed-direction reverse theorem](planted-two-core-lines-and-independent-escape.md). The last defined J_w but did not acquire its uniform initializer. This construction is separate from its supplied-pair initialization. No per-residue representation lower bound is needed for the initializer.

## 1. The joint set and projected lattice

Let r>=12 be a multiple of four. Supply nonzero w in Z^r and put m=|w|^2. Let h be a power of four with sqrt(h)>=64r^3. Let N be odd and assume

    N>=2^18 r^4 m^2 h.                                 (1)

Write H(z,U)=sum z_j conjugate(U_j). The finite uniform joint law J_w is

    |gamma|^2=h-1, H(w,U)=0, H(gamma,U)=-a0,
    |a0|^2+|U|^2+|x|^2=N,
    gamma,U in Z^r, a0,x in Z^4.                       (2)

There is no additional condition |gamma+w|^2=h-1. A draw need not contain the particular planted pair of the earlier source.

Let P project off H w, Gamma=P Z^r, and s=r-4. The saturated line J=Z^r intersect H w equals I_w w, with Z^4 subset I_w subset m^(-1)Z^4. Smith form extends its basis to Z^r, giving a basis of Gamma and an integral lift z_p of every written p in Gamma, with polynomial bit height and no coset list. Put kappa=[I_w:Z^4]. Orthogonal volume decomposition gives

    v_Gamma=covol Gamma=kappa/m^2>=1/m^2.               (3)

Also m|Pz|^2=m|z|^2-|H(z,w)|^2 is integral, so lambda1(Gamma)>=1/sqrt(m). Its covering radius is at most rho=sqrt(r)/2: project a coordinatewise nearest integer vector to any point of the projected space. Exact CVP in Gamma gives Voronoi rounding in 2^(O(r)) polynomial bit work.

## 2. Radial prefixes and internal completions

Put R=sqrt(h-1), R_+=R+rho, A=1+rho. In the s-dimensional projected space draw Y with density

    1/(Z |Y|^4) on |Y|<=R_+,
    Z=[s/(s-4)] vol B_s(R_+)/R_+^4.                    (4)

Use a projected standard-normal direction and radius R_+ V^(1/(s-4)), with V uniform. Round Y to its nearest p in Gamma. Reject unless |p|^2<=h-1, and accept with probability

    |Y|^4/[A^4(1+|p|^2)^2].                            (5)

This is at most one since |Y|<=|p|+rho<=A sqrt(1+|p|^2). Every feasible Voronoi cell lies in B_s(R_+). Density and coin cancel on its entire volume, so each such p has probability

    v_Gamma/[Z A^4(1+|p|^2)^2]                         (6)

per attempt. No lattice-volume oracle is used by the sampler.

Take the lift z_p and rho_p=H(z_p,w). The INTERNAL completion is

    |X|^2=n=m(h-1-|p|^2),
    gamma=z_p+[(X-rho_p)/m]w in Z^r.                    (7)

Compute the integer n as m(h-1-|z_p|^2)+|rho_p|^2; it lies in [0,mh]. Make ONE raw Jacobi ticket with mean r4(n)/(24L_h m h), with r4(0)=1 and L_h=ceil(log_2(mh+1))+1. On success draw ONE unconditional full norm-n four-square point X and test integrality in (7). Every failure restarts the entire construction. There is no retry inside a prescribed residue conditional.

Every actual short core appears once, with p=P gamma and X=H(gamma,w). Its one-attempt probability after the short stage is

    v_Gamma/[24L_h m h Z A^4(1+|P gamma|^2)^2].          (8)

The four completing coordinates belong to the original short core; no new physical short block was added.

## 3. A global short-stage lower bound

There are at least h^(r/2-1)/exp(O(r log(r+2))) integer cores of norm h-1. Choose even values in any r-4 coordinates inside radius sqrt(h/2), then complete the last four. Cell counting gives h^((r-4)/2)/exp(O(r log(r+2))) prefixes; their residuals are odd, at least h/4, and have at least2h four-square representations. The stated height ensures the cell margin.

For all such cores 1+|P gamma|^2<=h. Sum (8), use (3), A^4=poly(r), and Z<=h^((r-4)/2-2)exp(O(r log(r+2))). This gives

    Pr[short stage succeeds]
       >=1/[m^3 L_h exp(O(r log(r+2)))].                (9)

This is an explicit global count, not a local-feasibility assumption for each prefix or a fixed-modulus asymptotic. No m^(O(r)) prefix freeze occurs.

## 4. One long attempt and exact cancellation

Let K_w=ker_Z H(w,.), let D_w=[Z^4:A_w Z^r] for its real constraint matrix, and let G_gamma be the long energy form for the short core gamma. The earlier fixed-direction determinant identity gives

    D_gamma=covol_(G_gamma)(K_w)=delta(gamma)^2/D_w,
    delta(gamma)=hm-|H(w,gamma)|^2
                =m(1+|P gamma|^2).                    (10)

A full-rank explicit kernel sublattice has basis vectors of Euclidean length at most m, hence its centered G_gamma-cell radius is at most s m sqrt(h)/2, uniformly in gamma. Condition(1) makes this at most sqrt(N)/(128s). Thus the certified basis-cell clause of the four-free theorem supplies ONE common expanded-ball/Voronoi/Jacobi attempt on K_w, with W=N. Set L_N=ceil(log_2(N+1))+1 and C_N=vol B_s(sqrt(N)(1+1/(128s))). This attempt gives each actual (U,x) conditional on gamma probability

    D_gamma/[24 L_N N C_N],                            (11)

and has success at least1/(96L_N s), uniformly in gamma. Exact CVP is allowed; a covering-radius certificate from a sublattice bounds the covering radius of the full K_w and does not replace it by that sublattice. This is the full long lattice, with no coset omission.

Multiply (8) and (11). Every actual tuple in (2) has exactly the same one-attempt probability

    [v_Gamma/(24L_h m h Z A^4(1+|P gamma|^2)^2)]
      [m^2(1+|P gamma|^2)^2/(24L_N N C_N D_w)]
    =v_Gamma m/[24^2 L_h L_N h N Z A^4 C_N D_w].       (12)

Every failure, including a long-stage failure, restarts the radial short proposal. There is no internal normalization at either completion. Equation(12) proves exact uniformity on the WHOLE J_w without evaluating its cardinality. By (9) and the uniform long acceptance, whole-attempt success is at least

    1/[m^3 L_h L_N exp(O(r log(r+2)))].                 (13)

All covariance matrices, lattice bases, projections, residue tests, and norms have polynomial bit height. The continuous normalizers Z and C_N cancel from the implemented proposal probabilities exactly as in the dependency; they are not supplied by a numerical oracle.

## 5. Finite bits for radial Voronoi rounding

The change from cubic rounding to Voronoi rounding must not hide a numerical facet inventory. It does not. Every Voronoi cell of Gamma has inradius at least1/(2sqrt(m)) and circumradius at most rho. For sufficiently small epsilon its epsilon-boundary layer has volume at most O(s sqrt(m) epsilon) times the cell volume: contract the cell toward its center by a factor1-2sqrt(m)epsilon and use convexity. Summing cells meeting B_s(R_+) enlarges the ball only to B_s(R_++2rho), whose volume ratio is bounded by exp(O(r)) under the height hypothesis.

To turn this volume estimate into a radial probability bound, split at eta=R_+ epsilon^(1/8), with 0<epsilon<1. The inner mass of (4) is exactly epsilon^((s-4)/8). On the outer region the density is at most1/(Z eta^4). The total boundary-layer volume bound then gives probability at most

    epsilon^((s-4)/8)
      +exp(O(r)) poly(r) sqrt(m) epsilon^(1/2).         (14)

Both powers are positive, and s>=8. Thus the unresolved probability decays geometrically after O(log m+r log(r+2)+log h) initial guard bits.

There is also an explicit decision procedure. Enclose Y in a rational coordinate cube in the ambient R^r, project its 2^r corners by the rational P, and call exact CVP at every corner. If all corners have one common nearest lattice point, convexity of that Voronoi cell certifies the whole projected cube. Otherwise refine. This avoids enumerating Voronoi facets. A cube diameter epsilon bounds the needed boundary distance, and 2^r CVP calls remain within r^(O(r)). Zero-probability ties do not affect the law. Guarded projected-Gaussian sampling and radius exponentiation use the dependency's exact real-bit construction; the near-zero Gaussian norm has its ordinary s-dimensional polynomial tail. Fresh uniforms decide (5) and the subsequent coins, whose ordinary derivative and denominator guards have polynomial written length. Equation(14) pays all refinements, and the long attempt has its already-proved exact-bit contract.

The resulting exact initializer has expected work

    m^3 r^(O(r)) poly(log N,log h,log(m+1)).             (15)

Enlarging the absolute power of m would not affect the quarter-scale consequence; no m^(O(r)) term has been used.

## 6. What this adds

At r=O(Q/log(Q+2)), log m=O(Q), and h within a fixed factor of N^(4/(r+4)), with Q=(log N)^(1/4)(log log N)^(3/4), all geometric hypotheses hold for large N and (15) is exp(O(Q)) polynomial bit work. The PROOF of the fixed-direction reverse theorem uses only the supplied w, a current core of norm h-1, and its actual forward conditional; a second planted short point is used only for its separate at-least1/2 line-motion observation. Therefore its full reverse cost and escape estimates extend to every current core in J_w, including this genuinely initialized stationary law. No gamma+w shortness is being imported.

The independent-escape estimate from that theorem is uniform in the current core, so averaging over this new exact marginal preserves it. The initializer is not a selector for an independent direction. Nor does it assert that gamma+w is another short core, or produce a new canonical smaller instance after deletion. It supplies the missing stationary normalization for this fixed-direction family while leaving the support-changing and readout questions separate.

The 9745-byte predecessor, SHA256 `1e265602902d5e895126d66965714b555659aec4d03793d88cf392603a81089a`, received complete author, ROOT and independent structured-frame reviews. The final review draft has 10221 bytes, SHA256 `ef0cbf6080856c67725fd3de597877c2d750214b68ea3e8ed5fae4298aa25adf`; the independent reviewer checked its two literal dependency/scope clarifications. Publication changes only status and this receipt. The corner-CVP finite-bit guard was supplied and independently checked by the structured-frame reviewer.
