# Primitive secant content and bounded-height conic laws

Research note, 11 December 2026. This note proves an elementary finite-height counting theorem and a sampling receiver. It supplies no all-input L[1/4,O(1)] point sampler. The secant construction and native-depth extension were developed in the project discussion; the explicit residue-class count below makes their quantitative scope precise.

## 1. Setup and exact secant content

Let N>1 be odd and nonsquare, let r,t be distinct odd primes coprime to N, and let e be either sign. Fix a primitive integer point P=(a,b,c) satisfying
\[
                   ta^2-rb^2=eNc^2,\qquad (bc,N)=1.            \tag{1}
\]
All coordinates are nonzero; a is also a native unit. Such a marked point comes from the signed-input construction on the branch where the gcd guards for b and c do not already split N; its short nonzero c has absolute value below N. Throughout, native means modulo N, not modulo an auxiliary prime.

For coprime integers m,n put
\[
 D=tm^2-rn^2,\quad E=tam-rbn,\quad J=bm-an,
\]
\[
 A=aD-2mE,\quad B=bD-2nE,\quad C=cD.                           \tag{2}
\]
Then tA²−rB²=eNC². The binary quadratics A,B,C have coefficient matrix
\[
 V=\begin{pmatrix}-at&2rb&-ar\\bt&-2ta&br\\ct&0&-cr\end{pmatrix},
 \qquad \det V=-4eNrt c^3.
\]
Set
\[
                         K=4rt|c|^3,\qquad (K,N)=1.           \tag{3}
\]
The content G=(A,B,C)>0 divides KN. Indeed adj(V)(A,B,C)^T=det(V)(m²,mn,n²)^T, and the three input monomials have gcd one.

The exact content is
\[
                  G=g(m,n)d(m,n),\quad
 g(m,n)=(A,B,C,K),\quad d(m,n)=(J,N).                          \tag{4}
\]
The auxiliary factor g depends only on (m,n) modulo K.

Here is the full-power native calculation. For p^h exactly dividing N, c and b are units at p. The gcd valuation of A,B,C is therefore min(v_p(D),v_p(E)), since at least one of m,n is a unit. If p does not divide J, simultaneous divisibility of D,E is impossible, by aD−mE=rnJ and bD−nE=tmJ. If j=v_p(J)>0, n is a unit and
\[
 b^2D=tJ^2+2taJn+eNc^2n^2,\qquad
 bE=taJ+eNc^2n.                                               \tag{5}
\]
For 0<j<h, both valuations equal j. For j≥h they are at least h, and
\[
                         b^2D-2bnE=tJ^2-eNc^2n^2
\]
has valuation exactly h. Thus their minimum is min(j,h), proving (4), including cancellation at the endpoint j=h.

The special congruence filter in the original question is exact as well. If
\[
                 m=1,\ n=0\pmod {F},\qquad F=2rt|c|,
\]
then g=t, so G=t(J,N). At t, D has valuation exactly one and B/t is a unit; primitivity of (1) makes b,c units at t. At r the coordinate C is a unit. At any other prime dividing c, reduction gives A=-ta and B=tb, with at least one a,b a unit. At 2 the output coordinates have the same parity as a,b,c. These exhaust auxiliary content by (3).

## 2. Native depth classes and their weights

Write p^h exactly dividing N. Primitive pairs modulo p^h are classified by j=min(v_p(J),h). Since b is a unit, the change of variables (m,n) to (J,n) is invertible. The number of classes is
\[
 \begin{cases}
 p^h\varphi(p^h),&j=0,\\
 \varphi(p^h)\varphi(p^{h-j}),&0<j<h,\\
 \varphi(p^h),&j=h.
 \end{cases}                                                  \tag{6}
\]
After multiplying by p^j, these counts relative to p^h φ(p^h) are
\[
 w_p(j)=1\quad(j=0,h),\qquad w_p(j)=1-1/p\quad(0<j<h).
\]
For d dividing N let w(d) be the product of these local weights, and let T_d be its primitive pair classes modulo N. Then
\[
                  d\,|T_d|=N\varphi(N)w(d),\qquad
 Z_N=\sum_{d\mid N}w(d)
     =\prod_{p^h\parallel N}\bigl[2+(h-1)(1-1/p)\bigr].        \tag{7}
\]
For squarefree N, every weight is one. Moreover the primitive point from (2) has native ratio +a/b where p divides d and −a/b elsewhere. For the first case, aB−bA=2EJ is divisible by p² while the content has valuation one; for the second, reduction gives B=tb(m−(a/b)n)² and A=−(a/b)B. Thus the divisor labels are exactly the full root sheets in the squarefree case.

## 3. Ordinary projective height and an explicit lattice estimate

Points mean primitive integer triples modulo their common global sign, with ordinary height max(|A|,|B|,|C|). Equivalently choose B>0. The usual secant map (2) is a bijection from rational directions (m:n) onto the rational conic. Choose m>0 for a direction, with the one extra direction (0:1). Its image at E=0 is the original point. For every other output, the primitive normalization of
\[
                         (Ac-aC,\ Bc-bC)                     \tag{8}
\]
recovers (m:n). Formula (8) also works when the output coordinates have been divided by their content; its common factor changes, not its direction. No inverse root extraction is involved.

Let W(m,n)=max(|A|,|B|,|C|) for the raw quadratics, and put
\[
 M=1+\max_{i,j}|V_{ij}|,\quad B_0=4M,\quad
 \Omega=\{(x,y):x>0,\ W(x,y)\le1\},\quad \mathcal A=\operatorname{area}(\Omega).
\]
The notation B_0 is a geometric radius and is unrelated to the output coordinate B. The coefficient bound and adjugate bound give
\[
 \frac{x^2+y^2}{12M^2}\le W(x,y)\le3M(x^2+y^2),\qquad
       \frac{\pi}{6M}\le\mathcal A\le\frac{\pi B_0^2}{2}.      \tag{9}
\]
The first inequality uses |det V|≥1 and row sums of adj(V) bounded by 6M². In particular Ω is bounded.

Here is an elementary estimate sufficient for the count. For any q≥1, any primitive residue pair u modulo q, and any R with B_0R≥2, the number of primitive integer pairs in RΩ congruent to u modulo q is
\[
 \frac{\mathcal A R^2}{q^2}\,
       \gamma_q+\mathcal E_u(R),\qquad
 \gamma_q=\frac1{\zeta(2)}\prod_{\ell\mid q}(1-\ell^{-2})^{-1},
\]
\[
             |\mathcal E_u(R)|
              \le1024 B_0R\log(3B_0R).                       \tag{10}
\]
“Primitive residue pair” means gcd(u_1,u_2,q)=1.

For completeness, count all lattice points first. The boundary is contained in the six conics given by a raw coordinate equal to ±1, together with the vertical line x=0. In its bounding square, each conic crosses a grid line at most twice unless it contains that line; line components and the bounded number of components are counted separately. The number of boundary cells of a translated q-grid is at most 256(B_0R/q+1). Fully contained cells contribute their exact area, giving the same bound for the discrepancy. Möbius inversion over common divisors k≤B_0R is legitimate; only k coprime to q occur, and inversion merely changes the residue pair. Sum the boundary errors using Σ_{k≤L}1/k≤1+log L. The omitted Euler tail is at most 2/(B_0R), and (9) bounds its area contribution. These estimates give the deliberately generous constant in (10). This proof involves no equidistribution assumption.

## 4. Finite ordinary-height law at all native powers

Let q=KN. For a primitive residue pair z modulo K, write g_z=g(z)>0. For a fixed native depth d, combine z with all |T_d| native classes by CRT. On this class the exact content is g_zd, so primitive output height at most H is precisely
\[
                         (m,n)\in\sqrt{Hg_zd}\,\Omega.
\]
Apply (10) and sum the classes. The number C_d(H) of points with label d satisfies
\[
                  C_d(H)=\mathcal C\,H\,w(d)+O_d(H),          \tag{11}
\]
\[
 \mathcal C=
   \mathcal A\gamma_{KN}\frac{\varphi(N)}{K^2N}
   \sum_{\substack{z\bmod K\\(z_1,z_2,K)=1}}g_z>0,
\]
\[
 |O_d(H)|\le
 1024 B_0K^2N^2\sqrt{HKN}\,
                \log(3B_0\sqrt{HKN})+1=:\mathcal R(H).        \tag{12}
\]
The final one accommodates (0:1). Tangency causes no additional multiplicity: it is one projective direction and one point. The cancellation of d in the main term is exact, by (7), independently for every auxiliary residue z. Thus summing auxiliary classes introduces no native bias.

This is a proof over complete residue classes; it is not an instruction to enumerate them. In particular, the proof can use the unknown prime-power factorization of N without acquiring it algorithmically. Elementary bounds γ_q≥1/2, φ(N)/N≥1/N, at least K²/2 primitive residue pairs modulo K, and (9) give
\[
                        \mathcal C\ge\frac1{8MN},\qquad
                        w(d)\ge1/N.                         \tag{13}
\]
Consequently every depth has relative error at most
\[
                            \eta_H=\frac{8MN^2\mathcal R(H)}H.
                                                               \tag{14}
\]
When η_H≤1/2, the total variation distance between the exact bounded-height depth law and w(d)/Z_N is at most 2η_H. This bound is uniform in the supplied point and in every choice of its native orientation.

Here is a fully numerical polynomial-height specialization. Suppose
\[
 r,t\le\sqrt N,\quad |a|,|b|\le N^{3/4},\quad |c|\le\sqrt N.
\]
Then K≤4N^(5/2), M≤3N^(5/4). For N≥2^20, choose the public integer
\[
                                  H=N^{64}.                 \tag{15}
\]
Substitution in (12)–(14) gives η_H≤N^(-10). For example, the leading bound is at most
32768 M²K^(5/2)N^(9/2)log(3B_0 sqrt(HKN))/sqrt(H);
the displayed size bounds and log(3B_0 sqrt(HKN))≤40log N give a constant below 2^29 times log N times N^(-75/4). The added 1 in (12) is smaller. The stated N cutoff absorbs these constants, using log N≤sqrt N. Smaller inputs may be treated by a finite direct search. This exponent is deliberately loose; it demonstrates O(log N)-bit heights, not a sharp discrepancy estimate.

## 5. A sampling receiver, not a supplied sampler

Given a point sampled uniformly from all primitive projective points of height at most H, recover its direction by (8) and compute (J,N). If the sampled point is P, declare this attempt unsuccessful; its tangent direction is explicitly (rb:ta), and has depth N. Every proper d gives a verified factor. Thus the ideal limiting failure probability is exactly
\[
                            \frac2{Z_N}.                    \tag{16}
\]
For at least two distinct native primes, Z_N≥4. At (15), the actual success probability is at least 1/2−2N^(-10). A sampler within total variation ε of that uniform law has success at least 1/2−2N^(-10)−ε. The sampler may receive P: the counting theorem is uniform in P and its mark, so independence from P is unnecessary for this particular uniform-output contract.

At full native powers, interior depths can also be detected in the point itself. If 0<j<h, the identities bB=tJ²−eNc²n² and aB−bA=2EJ give min(v_p(A),v_p(B))=min(2j,h), including possible cancellation when 2j=h. After content division the minimum is min(j,h−j), strictly between 0 and h; the primitive output C is a unit there. Thus one of the first two coordinate gcds is proper. The direction-gcd readout remains valid at every depth and avoids additional case choices. Prime and pure-prime-power inputs can be handled by the usual preliminary tests.

There is no acquired quarter-cost uniform sampler in this argument. Uniform directions in a single fixed region have local probabilities proportional to the unweighted counts (6); the compensating factor p^j comes from the larger region allowed after dividing by content. For balanced squarefree N, plain random primitive directions therefore have a proper native gcd only on the ordinary rare alignment event, of order 1/p+1/q.

A literal exact point sampler without native factorization calls is possible but expensive: take uniform integer directions with 1≤m≤ceil(B_0 sqrt(HKN)) and |n|≤ceil(B_0 sqrt(HKN)), together with (0:1) at the same per-direction mass, and reject nonprimitive directions and points above the height bound. Normalize signs and compute the output using exact integer arithmetic. Every point has one accepted direction. Both enumeration and this rejection scheme have polynomial-in-N bounds at (15), not polynomial-in-log-N or L[1/4] bounds. Computing a proper native gcd during the scheme is itself a factor event. The residue count does not compress this search or pay its rejection cost.

## 6. An exact finite-height complementary symmetry

The project discussion also produced a complementary symmetry that needs no asymptotic count. Physical reflection (A,B,C) to (−A,B,C) preserves ordinary height. On directions, it acts by
\[
                            (m:n)\longmapsto(rJ:E),           \tag{17}
\]
followed by primitive normalization. The transformation matrix has determinant reNc² and square equal to −reNc² times the identity, so it is an involution projectively. With s=eNc² its new unnormalized J is −sm.

At p^h exactly dividing N, put j=min(v_p(J),h). The common content of the two new direction coordinates has valuation j: for 0<j<h this follows from (5), for j=h from the two coordinates J,E themselves, and j=0 is immediate. When j>0, m is a unit, so the new depth is h−j; when j=0 its new depth is h. Therefore (17) sends d to N/d, including the tangent and vertical directions. In particular
\[
                              C_d(H)=C_{N/d}(H)              \tag{18}
\]
at every height and every native power, with no error term. This equalizes complementary pairs; it does not move a draw between different complementary pairs or supply the uniform law of Section 5.

## 7. Scope and provenance

The positive input point and its full-power marked source are treated in [“Short representations of a signed input from marked prime ratios”](https://github.com/sashakolpakov/wimmelbilder/blob/f0a0741379a3dacb3c23c7cec8c7d683b2bf5c73/research/2026-12-11-234423-044140Z-hourly-c323c68cdc6e/short-representations-of-a-signed-input-from-marked-prime-ratios.md). The present count uses ordinary primitive projective height, not uniform slope, a prescribed direction box, or a real-direction measure. Either convention B>0 or C>0 represents each global-sign pair once and gives the same counts and readout probabilities.

The general secant parametrization, CRT and primitive lattice-point inversion are elementary. The specific full-power content identity, depth weights, explicit large-height uniformity bound and complementary involution were checked in this discussion. No numerical experiment is needed for the proof. The independent source question is a uniform or sufficiently accurate normalized sampler for these ordinary bounded-height points with all runtime and conditioning costs paid at L[1/4,O(1)]. The finite count and the expensive rejection implementation do not provide that operation.
