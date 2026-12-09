# Spinor fibers and weighted quinary-shell sampling

9 December 2026. Reviewed source. The actual quinary shell has an exact, full-support sampler with a divisor-sum bias, in expected polynomial bit work. Five disjoint parity charts lift every point to a physical quaternion spinor. Its fiber has exactly8 sigma(d) points, where d is a written gcd. A further exact inverse-fiber correction gives the uniform quinary law, but this particular correction requires N^(1-o(1)) trials. No all-input quarter-subexponential factorization is claimed, and no arithmetic experiment was used.

The actual shell and its graph are [Quinary sections and explicit Hopf completions](quinary-sections-and-explicit-hopf-completions.md),13111 bytes,SHA256 `48833e84d191e024b34b903813156cbf4ea930293a52563d4a70e02961d8de47`. The exact named-divisor lists are already acquired in [Denominator sectors of a quaternionic complement shell](denominator-sectors-of-quaternionic-complement-shells.md),10253 bytes,SHA256 `29548f47f5753152282089780ee5b1c63977a84ecb70dd77a2e6a264b81fa497`; the present note uses those lists and does not re-prove their census. Fixed-rank Hurwitz line operations are from [Three-block integralization](three-block-quaternionic-integralization-with-an-unfactored-denominator.md). The rare-gcd bound is from [Sampling product congruences by prime size](sampling-product-congruences-by-prime-size.md). The related full-frame Hopf conditional weights a sector by sigma(d)^2; our point and first-column laws differ.

## 1. Supplied shell and paid sector lists

Let N>1 be odd and O be the Hurwitz order, with O_L its integer-coordinate suborder. Supply physical quaternion columns v,w satisfying h(v,v)=h(w,w)=N, h(v,w)=0 and h(v,O^2)=O, where h(a,b)=sum conjugate(a_i)b_i. Put K=(v,vi,vj)^perp intersect Z^8. The frozen graph source computes a residue b in four integer coordinates modulo N, with Norm(b)=-1 modulo N, and gives the exact bijection

    S={x in K:|x|^2=N}
      <--> {(t,q) in Z times O_L:t^2+|q|^2=N^2,
                                      q=t b modulo N},
    x=(vk t+wq)/N.                                     (1)

For a point write r=(t,q), d=gcd(t,N), m=N/d. The graph implies d=gcd(N,all five coordinates of r). The cited denominator-sector source lists, for every SUPPLIED divisor m of N, the exact finite sector S_m with this value of m, in polynomial bit work. Write h_m=#S_m. It proves

    h_1=10, 0<=h_m<=10, #S=sum_(m|N) h_m<=10 tau(N).    (2)

No divisor list or sigma(N) evaluation is supplied by that theorem. Its construction uses an explicit integral unimodular rank-five neighbor J_m of Z^5. The sector consists of those signed norm-one axes y in J_m whose first-coordinate denominator is exactly m, under r=Ny. All five unit axes of J_m are acquired, with polynomial written height.

## 2. Five disjoint spinor charts cover every point

Every integer five-vector r of norm N^2 has exactly ONE odd coordinate. The number of odd coordinates is odd. Three odd squares plus two even squares give3 or7 modulo8; five odd squares give5; neither is N^2=1 modulo8. Thus only one is possible. Let P_j move that coordinate to the scalar position, preserving a fixed order of the remaining four coordinates. The five charts are disjoint.

In a sector write P_j r=d r_0, with r_0=(s,z). Then |r_0|^2=m^2, s is odd, z has four even coordinates, and

    gcd(m,all five coordinates of r_0)=1.               (3)

Indeed at every p with v_p(d)<v_p(N), at least one divided coordinate is a unit; the scalar coordinate is one of the coordinates used in defining the content. Form

    M_0=(m I_2+H(r_0))/2,
    H(s,z)=[[s,z],[conjugate(z),-s]].                    (4)

This is a positive semidefinite, rank-one Hurwitz Hermitian matrix with integral diagonal, physical off-diagonal, and trace m. Endpoints with a zero diagonal are allowed. Its rational image line meets O^2 in a saturated right O-line pO with an order-primitive generator p. This generator is acquired by integer normal forms and fixed-real-rank-four shortest-vector search, using the Hurwitz Euclidean property; its coordinates have polynomial bit height. There is a positive rational alpha with M_0=alpha p p*. Choose z_0 in O^2 with h(p,z_0)=1. Then

    alpha=z_0* M_0 z_0 is an INTEGER, alpha | m.          (5)

Hermitian integrality suffices: its value on O^2 is integral, because cross terms are reduced traces. If a prime divided alpha, then it would divide m and all five coordinates of H(r_0)=2alpha p p*-mI, contradicting(3), since m is odd. Hence alpha=1 and Norm(p)=m.

A quaternion column of odd total norm has exactly one coordinate quaternion of odd norm. An even-norm Hurwitz quaternion is physical and remains so under every unit phase. Exactly eight of the twenty-four right-unit phases make the odd-norm quaternion physical. Searching the twenty-four phases therefore makes p physical without changing p p*. We have acquired a physical, order-primitive p of norm m with Hopf image

    Hopf(p)=(2 Norm(p_1)-m,2p_1 conjugate(p_2))=r_0.     (6)

Thus every shell point has a physical norm-N spinor after its unique parity permutation. No norm2N lift is needed when all five charts are retained.

The parity charts also identify a small refinement of the already-paid sector lists. For the five orthogonal unit axes y_i of J_m, each m y_i is an integer vector of norm m^2 and has one odd coordinate. Orthogonality modulo2 forces their five odd positions to be distinct. Therefore each chart contributes either zero or one antipodal pair to S_m. If I_j(m) is its indicator, computed from the existing axis list, then h_m=2 sum_j I_j(m). This is a finite list test at a written divisor, not a multiplicative formula for eligibility or a uniform divisor supplier.

## 3. The exact Hopf fiber

For r=d P_j^{-1}r_0, equation(4) at trace N is

    (N I_2+H(P_j r))/2=d p p*.

All Hurwitz spinors c with this matrix are exactly c=pq with q in O and Norm(q)=d. The rational image line fixes pO; saturation forces q to belong to O. Conversely every such q gives the same matrix and hence the same point. There are24 sigma(d) Hurwitz norm-d quaternions for odd d. Right-unit orbits have size24, and precisely8 members of each resulting odd-norm column orbit are physical. Therefore

    #physical spinors over this point=8 sigma(d).        (7)

Both the point and its parity-chart label are fixed in(7). A spinor sampler below retains that chart label. Forgetting it can merge different presentations of different original points.

The fiber can be sampled exactly in expected polynomial bit work. Draw a uniform Hurwitz quaternion of norm d, multiply by p, and reject unless the column is physical; acceptance is exactly1/3. A uniform Hurwitz norm-d quaternion is itself acquired from a uniform physical norm-d quaternion and an independent uniform Hurwitz unit: every Hurwitz quaternion has eight such presentations. The physical four-square source is [Uniform four-square conditionals](semiprime-recovery-2026-12-01/primitive-seeds-and-uniform-four-square-conditionals.md). These operations use d as an ordinary written integer, without its factorization or an evaluation of sigma(d).

## 4. A factor-free divisor proposal with one gcd ticket

There is an exact sampler for the divisor m of N with weights sigma(N/m). Put

    W=sum_(m|N) sigma(N/m).

For analysis only, write p^a exactly dividing N. The desired local exponent j=v_p(m) has weights w_j=sigma(p^(a-j)), 0<=j<=a. Since

    w_j/w_0<p^(-j) for j>=1,
    theta_p=Pr[j>0]<=1/p,                              (8)

one uniform residue U modulo N supplies independent dominating prime-incidence events p|U. Factor gcd(U,N) by trial division, primality-testing the remaining cofactor before searching for its next divisor. This is expected-polynomial work: the number of tested candidates is at most1+sum_(p|gcd(U,N))p, whose expectation is1+omega(N); successful repeated divisions add at most bitlen(N). This includes the rare U=0 branch and all large factors, not just a typical small gcd.

For each proposed prime find its full exponent a in N. Retain it with exact rational probability p theta_p; if retained choose j>=1 with weights w_j. All unproposed or unretained primes have j=0. CRT independence proves the exact divisor law. The finite local sums and coins have polynomial bit length; no unknown-prime scan remains. This is the uniform-gcd-ticket construction in the cited prime-size source.

The proposal has

    Pr[m=1]>=product_(p|N)(1-1/p)
              =phi(N)/N >=1/(1+log_2 N).                (9)

Indeed the geometric majorant bounds each local total by w_0/(1-1/p). No value of W, phi(N), or sigma(N) is evaluated by the algorithm.

## 5. Actual weighted point and normalized spinor laws

Repeat the following fresh trial. Draw m by Section4. Acquire its exact sector list from Section1. Accept with rational probability h_m/10; on acceptance choose a uniform point from that list. Every nonempty list has at most ten entries and is completely priced. Since h_1=10, (9) bounds acceptance below by1/(1+log_2 N). The retained point law is exactly

    Pr[x]=sigma(d(x))/Z,
    Z=sum_(m|N) h_m sigma(N/m), d(x)=gcd((vk) dot x,N).  (10)

It has full support on the ACTUAL shell S. Neither the lattice nor the prescribed vector v is replaced. This is an expected-polynomial-bit sampler, including rare trial-factorization paths and rejected sector tests. The renewal cost is bounded by the unconditional expected trial cost divided by the lower bound(9); no conditional rare-branch cost is suppressed.

After drawing x, acquire its chart j and the uniform physical spinor in Section3. By(7), every accepted marked spinor (j,c) has probability1/(8Z). Thus the exact normalized law on ALL parity-corrected, line-conditioned physical norm-N spinors is also acquired. This removes one companion multiplicity from the related full-C law: full frames weight sectors by sigma(d)^2, whereas first-column spinors and their point pushforward have the sigma(d) weight in(10).

For a balanced semiprime N=pq, the output's proper-content probability is at most

    [10 sigma(p)+10 sigma(q)]/[10 sigma(N)]
       =1/(p+1)+1/(q+1).                              (11)

The exact probability uses h_p,h_q in the numerator. This bound concerns the output law, not factors incidentally revealed in the proposal gcds. The latter are genuine verified exits if desired. No all-input quarter bound follows from either observation.

## 6. A priced uniform-point correction, with its actual cost

Even the inverse factor1/sigma(d) has a paid exact coin. Acquire any physical quaternion q_0 of norm d and independently draw a uniform physical quaternion q of norm d. Accept exactly when

    q in {q_0 u:u in {+/-1,+/-i,+/-j,+/-k}}.

The eight displayed points are distinct. Since the physical shell has8 sigma(d) points, this coin has probability1/sigma(d). Its expected bit cost is polynomial in log N, without factoring d, learning sigma(d), or repeating until this rare event occurs inside the coin.

Apply one such coin to each fresh point draw from(10), returning the point on success. The point mass before renewal is exactly1/Z, so the final law is UNIFORM on S. Its per-trial acceptance and expected number of fresh weighted-point proposals are exactly

    #S/Z,                  Z/#S.                      (12)

This invoice is numerical. Since h_1=10 and h_m<=10,

    Z>=10 sigma(N)>=10N, #S<=10 tau(N),
    N/tau(N)<=Z/#S<=W<=N [N/phi(N)]^2
                        <=N(1+log_2 N)^2.             (13)

For the upper bound, use #S>=10 and Z<=10W; locally
sum_(k=0)^a sigma(p^k)<=p^a/(1-1/p)^2. The elementary divisor bound gives the lower estimate N^(1-o(1)) in(13). Thus the exact correction is acquired, but its expected trial count does not meet the target. The small shell cardinality and a cheap equality test do not change this acceptance calculation.

Equivalently, uniform points would follow by selecting the named divisor m with weight h_m, followed by its already-paid uniform sector draw. The new source supplies weights h_m sigma(N/m). Replacing the latter normalization by the former is precisely the remaining operation in this route. The known five-chart and sector algorithms do not silently acquire that divisor law.

Review receipt: author, ROOT and the independent dyadic-shell reviewer whole-read the12598-byte draft,SHA256 `4200b5ad60547cc3ce43525e842d4d0697d8ecd2f54a86951cea7e0d4cc39cf1`. Both reviewers checked the parity charts, saturated rank-one lift, physical8 sigma(d) fibers, rare-gcd proposal, exact normalized laws and inverse-fiber coin/invoice. The sole subsequent implementation clarification says to primality-test the remaining trial-division cofactor; ROOT checked that literal diff, yielding12678 bytes,SHA256 `47bd178efc06b7487a7563defae53ebd96d21f01c54ddabf4bd330471ef0ad52`. Final publication changes only status and this receipt. The named-sector census remains credited to its separate frozen source.

