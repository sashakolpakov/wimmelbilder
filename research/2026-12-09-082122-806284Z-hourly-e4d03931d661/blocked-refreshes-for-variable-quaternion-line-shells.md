# Blocked refreshes for variable quaternion-line shells

9 December 2026. This acquires two larger conditional updates of the initialized variable-line joint law. Holding the direction fixed refreshes the short core and long vector together; holding the short core fixed refreshes the direction and long vector together. The latter uses an explicitly sampled reciprocal-covolume tilt. No arithmetic experiment was used. No mixing estimate, next-instance reconditioning, or factoring readout is asserted.

The dependencies are [the fixed-direction initializer](uniform-joint-shells-with-a-fixed-quaternion-line.md), 10735 bytes, SHA256 `0b60f8d257c00446a799c5226ab887d4a5e390ef7aeff11c5d297d791f2de595`, and [the uniform variable-line joint source](uniform-variable-line-joint-shells-and-three-block-updates.md), 8187 bytes, SHA256 `04a75277fbce6975e62cb908adb53366bccec1b5f22f35c87cb54d64bd7184df`. Their full four-free shell attempt, exact-bit implementation, and determinant identities are used as proved. The finite direction sphere below is priced directly by numerical-m dynamic programming.

Let r>=12 be a multiple of four, m>=1, h a power of four with sqrt(h)>=64r^3, and N odd with N>=2^18 r^4m^2h. Write H(z,U)=sum z_j conjugate(U_j). The finite joint set Omega is

    |w|^2=m, |gamma|^2=h-1,
    H(w,U)=0, H(gamma,U)=-a0,
    |a0|^2+|U|^2+|x|^2=N,
    w,gamma,U in Z^r, a0,x in Z^4.                     (1)

Its exact uniform initializer is already acquired. All conditionals in this note refer to that same uniform law.

## 1. The fixed-direction block and the required tilt

For fixed w, the whole conditional (gamma,a0,U,x) is exactly the fixed-direction joint set J_w. The existing initializer samples it in expected m^3 r^(O(r)) poly(log N,log h,log(m+1)) bit work, uniformly in the supplied w. This is a larger block than refreshing gamma with U held fixed.

Now fix an arbitrary supplied gamma of norm h-1. For each direction w of norm m put

    D_w=[Z^4:H(w,Z^r)],
    delta_w=hm-|H(w,gamma)|^2,
    a(w)=D_w/delta_w^2.                               (2)

The image index D_w is computed by Smith form. It satisfies 1<=D_w<=m^2: one nonzero quaternion block of w gives a four-column image sublattice with determinant equal to the square of that block's squared norm, at most m^2. The covolume of K_w=ker_Z H(w,.) in the long energy metric G_gamma is delta_w^2/D_w=1/a(w).

Let s=r-4, L_N=ceil(log_2(N+1))+1, and C_N be the common expanded s-ball volume from the initializer. Its certified basis-cell clause gives ONE long attempt on the whole K_w, with each physical (a0,U,x) having probability

    1/[24 L_N N C_N a(w)]                             (3)

and success at least1/(96L_N s), uniformly in gamma,w. The geometric hypothesis on N is unchanged. There is no normalized conditional retry in (3). A proposal for w proportional to a(w), followed by one such attempt, would cancel the covolume. The next two sections acquire this proposal without summing over every direction or knowing its normalizer.

## 2. An explicitly listed narrow tube

Put S=h-1, and let P_gamma be orthogonal projection off the real quaternion line H gamma. The norm identity gives

    delta_w=m+S|P_gamma w|^2.                          (4)

Consequently

    1/(h^2m^2)<=a(w)<=m^2/delta_w^2,
    a(w)<=M:=m^2/S^2 if |P_gamma w|>1.                 (5)

The exceptional set is

    E={w in Z^r: |w|^2=m, |P_gamma w|<=1}.             (6)

It has a literal list computable in (m+1)^2 C^r poly(r,log h,log(m+1)) bit work for an absolute C. In particular, no numerical h inventory occurs. To see this, let K=ceil(sqrt S), and use the rational centers

    z_j=(j_0 gamma+j_1 i gamma+j_2 j gamma+j_3 k gamma)/(8K),
    |j_i|<=16ceil(sqrt m)+2.                          (7)

The four displayed directions are orthogonal and their divided lengths lie between1/16 and1/8. Every parallel component of length at most sqrt m has a nearest mesh point with error at most1/8; the index range in (7) contains such a point. Hence every w in E lies within9/8 of a listed center. There are O((m+1)^2) centers. For each center enumerate all coordinate integers at distance at most2 in every coordinate; at most5^r candidates result. Filter by the exact squared norm m and by

    S|w|^2-|H(w,gamma)|^2<=S.

Then remove duplicates. Every member of E appears, and every retained point belongs to E. Rational centers and all tests have polynomial written height. Evaluate D_w and a(w) for the finite retained list. Exact rational summation has bit cost polynomial in this list size and the displayed bit parameters; these arithmetic costs are included.

## 3. A whole-sphere envelope with a known normalizer

Let R_j(t) count integer j-vectors of squared norm t. The recurrence

    R_0(0)=1,
    R_j(t)=sum_(z in Z,z^2<=t) R_(j-1)(t-z^2)          (8)

for 0<=t<=m computes R=R_r(m) in O(r(m+1)^(3/2)) integer operations. Its counts have O(r log(2m+1)) bits. Backtracking (8) with exact integer choices draws a uniform full norm-m direction. The sphere is nonempty by the four-square theorem.

Define the positive envelope and its exactly known rational normalizer by

    b(w)=M+a(w) 1_E(w),
    B=M R+sum_(w in E) a(w).                           (9)

Sample b/B as a mixture: the first component is the uniform sphere with total weight MR; the second is the explicit list E with its rational weights a(w). Overlap is intentional and adds the two weights. Accept the resulting w with the rational probability a(w)/b(w). Off E this is at most one by (5); on E it is at most one by definition. Smith form computes a(w) for a direction from either component.

Write A=sum_(|w|^2=m) a(w) only for the proof; it is not evaluated. From (5), A>=R/(h^2m^2). Also sum_E a<=A. Therefore

    B/A<=1+M R/A
        <=1+m^4 h^2/(h-1)^2
        <=1+4m^4.                                    (10)

After this rejection, w has exactly the a(w)/A law, with expected at most1+4m^4 envelope proposals. This is an actual sampler for the reciprocal-covolume tilt at every supplied gamma. It does not infer a sampler from a representation count or from existence of a short vector.

For the joint block, do not stop with that normalized tilted direction. On a successful rational coin make ONE long attempt (3). Every failure, including a long failure, restarts the envelope proposal. For every actual tuple (w,a0,U,x) with the fixed gamma, its complete one-attempt probability is

    [b(w)/B][a(w)/b(w)]
       [1/(24L_N N C_N a(w))]
      =1/(24L_N N C_N B).                             (11)

Thus the whole accepted conditional is exactly uniform on Omega given gamma, retaining the actual physical vector as part of its output and satisfying all displayed constraints. No unknown shell cardinality or exact A is needed. Using (10) and the uniform success bound after (3), the whole acceptance is at least

    1/[(1+4m^4)96L_N(r-4)].                           (12)

All choices in (8)--(10) are finite integer or rational choices. They can be made by ordinary exact random-bit rejection with expected work polynomial in their bit lengths. The continuous long attempt has its already-acquired finite-bit contract. The list construction and exact weight arithmetic cost m^C r^(O(r)) poly(log h,log(m+1)); repeating its random stages according to (12) preserves this form. One may retain the list and dynamic-programming table throughout the conditional draw.

## 4. Acquired blocked dynamics and scope

Both of the following exact conditional kernels are now acquired, with per-input expected cost

    m^C r^(O(r)) poly(log N,log h,log(m+1)):            (13)

    (i)  fix w, refresh (gamma,a0,U,x);
    (ii) fix gamma, refresh (w,a0,U,x).

The estimate is uniform in every admissible fixed w or gamma. It requires no average over the preceding state. Starting from the acquired uniform Omega initializer, either kernel preserves that law, and any prescribed state-independent schedule of these two kernels does as well. Expected work over a fixed number of updates is bounded by the sum of (13). The same cost bound holds for a fresh conditional draw at an adaptively supplied fixed parameter, without making a stationarity claim about an arbitrary state-dependent schedule.

At r=O(Q/log(Q+2)), log m=O(Q), and Q=(log N)^(1/4)(log log N)^(3/4), (13) is exp(O(Q)) polynomial bit work under the written geometric hypotheses. The critical height h within a fixed factor of N^(4/(r+4)) is permitted for large N.

These kernels are different from the three separate updates previously analyzed. In (ii), w and U change together; an independent new direction need not lie in the old ker H(.,U). In (i), the short core and long vector change together. The earlier stationary bound for retaining (H w,P_w gamma) under separate one-block updates does not apply to these two larger blocks. Conversely, acquisition and exact stationarity do not prove rapid mixing, useful independent support change, a next canonical structured instance, or a factor readout. Those remain separate tasks.

The 9293-byte review draft, SHA256 `0bb66b0f494f1499f84eba82d3a44f0c2f39bcb5dd5959694cb3c547a1ec170b`, received complete author, ROOT and independent structured-frame reviews. The explicit rational tube cover was independently supplied by the structured-frame reviewer. Publication changes only status and this receipt.
