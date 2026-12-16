# Propagating the divided elliptic jet on the selected curve

At 256 doublings from each of two public abscissas on every corrected RSA modulus, all 14,336 new divided jets were units. A positive control gave a proper factor on the second doubling while every point-operation denominator stayed a unit through all 256 doublings. Each transport step uses two tangent slopes. The same experiment on the 28 historical moduli also gave only units. [Solver](zeta-transport-panel.py) · [Receipts and independent checks](zeta-transport-grade.json)

## The transported quantity

Write \(E:y^2=x^3+Ax+B\), \(b_N=\psi'_N/N\), and \(Z_N=2y b_N/\psi_N\). On a nonsingular complex uniformization the last quantity is \(\zeta(Nz)-N\zeta(z)\). For the chord or tangent slope \(m(P,R)\), zeta addition gives
\[
 Z_{i+j}(P)=Z_i(P)+Z_j(P)+m([i]P,[j]P).
\]
Starting at \((P,0)\), an ordinary binary group ladder therefore produces \(([N]P,Z_N(P))\) from the modulus. Each step adds one chord or tangent slope to the corresponding sum of register values. These are identities of rational functions over the base, so the solver can reduce at a composite modulus while checking every slope denominator for a proper gcd. For a fixed index and two variable inputs the identity reads
\[
 Z_N(P+R)=Z_N(P)+Z_N(R)+m([N]P,[N]R)-N m(P,R).
\]
The final term disappears modulo \(N\) on every unit-denominator step. With \(Q=[N]P\), the next register is \(2Z_N(P)+(3x(Q)^2+A)/(2y(Q))\) and the new point pair is \(([2]P,[2]Q)\). The direct check uses the original extraction of the integer-index derivative in the ring modulo \(N^2\). [Division-polynomial formula](division_derivative.py) · [Weierstrass addition law](https://dlmf.nist.gov/23.10)

For any public abscissa \(x_0\), write \(d=x_0^3+Ax_0+B\). Work on \((A d^2,B d^3)\) with \(P=(d x_0,d^2)\). When \(d\) is a unit the twisted seed value is \(2d b_N(x_0)/\psi_N(x_0)\). All 108 available original abscissas on the hard and historical panels matched this identity. The corrected solver inverts each slope denominator explicitly. During development a direct library division simplified nonunit quotients on a small singular control. The corrected solver passed the small check and all four panels were rerun. [Frozen code digest](zeta-transport-freeze.sha256)

## Local fibers of the register

Suppose \(r>3\) divides \(N\), the curve has good reduction there, and \([N]\) is injective on a subgroup \(H\) of \(E(\mathbb F_r)\). Then every \(P\in H\setminus\{O\}\) is regular for \(Z_N\). For a fixed \(t\in\mathbb F_r\), put \(S=\{P\in H\setminus\{O\}: Z_N(P)=t\}\). For \(P,R\in S\) with sum \(W\ne O\), the chord through \([N]P,[N]R\) has slope \(Z_N(W)-2t\) by the addition law above. It passes through \(-[N]W\), which is finite. These requirements specify the line. Its two remaining intersections with the cubic determine at most two ordered pairs, by injectivity of \([N]\). This counts tangencies with their multiplicities. At most \(|S|\) ordered pairs sum to zero. Hence
\[
 |S|(|S|-1)\le 2(|H|-1).
\]
At a supersingular native prime the rational group on the curve and each quadratic twist has order \(r+1\). If the partner prime does not divide \(r+1\), the estimate applies throughout both groups. On the image of a random group start under \([2^j]\), use \(H_j=[2^j]H\). Conditional on sampling a nonidentity point from that image the probability of any one register value is \(O(|H_j|^{-1/2})\). A union bound sums these probabilities across a fixed menu. Small image subgroups and selected starts require their own analysis.

If different coordinates use independent Haar points on such groups, all nonzero polynomials of total degree \(d\) in their registers vanish with probability at most \(d\) times the largest of these atom bounds (conditional on nonidentity at each site). Induction on the variables conditions on the leading coefficient in the last variable, and on its complement uses the univariate root bound. Shared points, a polynomial reducing to zero identically, or nonuniform starting laws require separate treatment. The finite check graded every value fiber on 80 curve-prime choices, including ordinary curves, with composite index \(127r\) and invertible multiplication on the full group. Across 3,016 fibers every fixed nonzero sum had at most two ordered decompositions. [Finite grade](zeta-transport-grade.py)

## Benchmark and factor control

All 136 challenge and generated moduli received the Jacobi-selected CM model and the same two starts as the original derivative benchmark, namely 3 and its input-derived hashed companion. Each was allotted 256 doublings per start. The ordinary group-operation comparator includes every slope denominator on the seed ladder and on both subsequent point orbits. A blocked ladder stops at its first nonunit and tests whether the gcd is proper. CPU measures solver process time summed over starts and excludes grading.

| Cohort | Inputs | Transported jets | Proper jet splits | Proper group-only splits | CPU seconds |
|---|---:|---:|---:|---:|---:|
| Historical RSA | 28 | 14,336 | 0 | 0 | 0.840 |
| Corrected hard RSA | 28 | 14,336 | 0 | 0 | 3.134 |
| Independent 128–1024-bit generated holdout | 16 | 8,192 | 0 | 0 | 0.421 |
| Ordinary generated | 64 | 32,256 | 0 | 2 | 0.179 |

The two group-operation successes were \(60083\cdot39631\) and \(49477\cdot48017\), each found while creating its seed. The arithmetic positive control was selected in a small exploratory sweep. On \(2627=37\cdot71\), \(A=-1,B=0,x_0=2\), the seed jet was a unit and every ordinary operation completed, including the companion point updates. At the second doubling the jet's gcd was 71. Direct binary division-polynomial differentiation independently matched the signed value at the first 13 sites on this control. [Positive control](zeta-transport-positive.json) · [Historical rows](zeta-transport-historical.jsonl) · [Hard rows](zeta-transport-hard.jsonl) · [Holdout rows](zeta-transport-holdout.jsonl) · [Ordinary rows](zeta-transport-ordinary.jsonl)
