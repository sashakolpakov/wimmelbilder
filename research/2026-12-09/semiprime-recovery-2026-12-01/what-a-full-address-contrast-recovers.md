# What a detectable full-address difference would recover

Let \(N=pq\) be a product of distinct balanced odd primes and let \(d\) be the public Jacobi-negative naming unit of the registered sampler. Write \(p\) for the prime at which \(d\) is a square. An efficiently detectable difference between a certified address and its public control would let us evaluate \(\chi_p(a)=(a/p)\) at **any chosen unit \(a\bmod N\)**. The reduction accepts a bounded, publicly evaluable score of the whole numerical address. It does not require a known factor to choose the sign of the difference.

For a cell modulus \(B\le\exp(O(Q_N))\), a promised mean difference \(\delta>0\) costs \(O(B\delta^{-2}\log(1/\epsilon))\) draws and score evaluations for a chosen query with error probability at most \(\epsilon\). Here \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). The conclusion is a quadratic-residuosity decision procedure if such a score is acquired. The remaining factoring objective requires a divisor or a separately proved reduction to one.

## The two sample populations

Fix a cell \(v\bmod B\) and two public Jacobi signs. Let \(P\) be the set of representatives \(0\le t<N\) in that cell satisfying those signs at \(t/2,t-1\), with \(t,t-1,t-2\) all units modulo \(N\). Let \(C\subset P\) also require \(\chi_p(t/2)=\chi_p(t-1)=+1\). The real address is uniform on \(C\) in the continuing registered experiment, on either setup mode. The public control is uniform on \(P\), sampled by drawing uniformly on the progression and checking the two Jacobi symbols and regularity. The inverse pole \(R=2(1-t)/(t-2)\bmod N\) is computable from \(t\) in both laws. For a certified pole all entries in column \(j\) of its retained matrix equal \(J_N(R+j)\), since the three local \(p\)-signs at \(R,R+1,R+2\) are identical. One can therefore produce all those reported fields for a control address without a factorization. [Actual pole source and law](registering-a-third-anchor-on-a-small-grid.md)

Write \(\lambda=|P|/N,\ \kappa=|C|/N\). The cell estimates give \(\kappa\ge1/(64B)\) and \(\lambda\le 2/B\) for sufficiently large balanced inputs. In fact \(|C|/|P|=1/4+o(1)\) at quarter-scale \(B\), since each of the four possible hidden sign pairs compatible with the public pair has asymptotically the same count. The statistical distance between the two address laws is exactly \(1-|C|/|P|\), tending to \(3/4\). What costs work is recognizing that difference from the full address.

## Three changes of variable

Take a public real score \(w\in[-1,1]\), allowing fresh randomized evaluation. Use its mean when writing identities. Assume
\[
 \left|\mathbb E_C w-\mathbb E_P w\right|\ge\delta,\qquad
 \mu=\mathbb E_P w,\qquad W(t)=\mathbf1_P(t)\,(w(t)-\mu)/2.
\]
Extend \(W\) by zero to all residues. Its full-ring mean vanishes. On \(P\) the indicator of \(C\) is the product of \((1+\chi_p(t/2))/2\) and \((1+\chi_p(t-1))/2\). Thus for uniformly random \(t\bmod N\),
\[
 \sum_{i=1}^3\mathbb E\, W(t)\chi_p(L_i(t))
    = 2\kappa(\mathbb E_C w-\mathbb E_P w),
 \qquad
 (L_1,L_2,L_3)=\left(t/2,\ t-1,\ \frac{t}{2(t-1)}\right).
\]
Terms outside \(P\) are zero, including at any undefined argument. The third term works because dividing by \((t-1)^2\) preserves the local sign. Each \(L_i\) is injective on \(P\) with an explicit inverse: \(2y,\ y+1,\ 2y/(2y-1)\), respectively. Define \(g_i(y)=W(L_i^{-1}(y))\) on its image and zero elsewhere, dropping nonunit denominators. At least one of the three satisfies
\[
 \left|\rho_i\right|
    =\left|\mathbb E_{y\in U} g_i(y)\chi_p(y)\right|
    \ \ge\ \frac{N}{|U|}\frac{2\kappa\delta}{3},
    \qquad U=(\mathbb Z/N)^\times.
\]
These operations use the numerical address, the public class and modular inverses. They extend the earlier subgroup-difference identity and the ratio expansion for bounded three-anchor scores. [Subgroup sampler](a-labelled-sample-for-one-mixed-root.md#a-sample-from-one-local-square-subgroup) · [Earlier three-anchor score](three-anchor-labelled-fourier-readings.md)

## Calibration and cost

For \(H=\ker\chi_p\subset U\), an exactly uniform sample is \(d^b z^2\) with \(b\) a fair bit and \(z\) a uniform unit. Squaring is uniform on \(U^2\); \(d\) supplies the other coset in \(H\). For every unit \(a\),
\[
 D_i(a)=\mathbb E_{x\in H}g_i(ax)-\mathbb E_{x\in U}g_i(x)
       =\chi_p(a)\rho_i .
\]
First estimate \(\mu\) to error at most \(\delta/4096\) on fresh public controls, clipping the estimate to \([-1,1]\). Replacing \(\mu\) by this estimate changes each \(\rho_i\) by at most \((N/|U|)\lambda\delta/8192\). This leaves at least one \(|D_i(1)|>\delta/(100B)\). The calibration identity holds exactly for the modified \(g_i\) as well.

Each \(g_i\) has modulus at most one and has support of unit-group mass \((N/|U|)\lambda\le4/B\). The density of a uniform coset of \(H\) is at most twice that of \(U\), including after multiplication by \(a\). Thus an independent two-draw estimate of \(D_i(a)\) has variance \(O(1/B)\). This saves one factor of \(B\) over a worst-case bounded-score estimate. A median of means with \(O(B\delta^{-2}\log(1/\epsilon))\) draws estimates each required \(D_i\) within \(\delta/(1000B)\). Calibrate all three at \(a=1\), choose the largest absolute estimate, and compare its sign to the estimate at \(a\). On the simultaneous accuracy event this returns \(\chi_p(a)\). If no gap is promised, let each calibration and query estimate have certified error at most \(\tau\). Accept the feature only when the observed calibration magnitude exceeds \(2\tau\); this certifies the sign of a fresh query to the same precision. More candidate scores can be screened at their actual evaluation cost; training and calibration use separate randomness.

The same sampling construction can fix one evaluation circuit for **all unit queries at once**. Use independent blocks as above with failure budget \(\epsilon/(10N)\) per estimate. Store the sampled units, their coset branches and independent score tapes for each position in each block; freeze the centering estimate first. Reuse the stored lists and tapes when evaluating at a new \(a\). For each fixed \(a\) the calculation still has the requisite independent-block law. A union bound over at most \(N\) query values makes the circuit correct everywhere with probability at least \(1-\epsilon\), with \(O(B\delta^{-2}\log(N/\epsilon))\) positions. This claim assumes deterministic scores or finite independently reproducible tapes with their cost counted. A capped randomized score can include its timeout as a bounded output. This permits adaptively chosen queries to the resulting circuit. Listing every input is unnecessary. For one query, the expected number of expensive evaluations of \(w\) in the sparse estimates is only \(O(\delta^{-2}\log(N/\epsilon))\), since membership in the image of \(P\) is tested first.

For query \(a\) a proper gcd is already a divisor, and \(a=0\bmod N\) is recognized directly. A unit of positive Jacobi symbol is a square modulo \(N\) exactly when \(\chi_p(a)=1\). Conversely, a quadratic-residuosity test on positive-Jacobi units gives the named sign at any unit: test \(a\) if \(J_N(a)=1\), and test \(ad\) otherwise. Such a named-sign evaluator also distinguishes \(C\) from \(P\) with constant advantage by testing the two defining signs. This establishes the two directions for these experiments. The earlier dilation test related two particular correlations to residuosity. Here any public distinguishing statistic for the specified matched populations suffices. [Earlier dilation identity](dilated-conic-correlation-and-character-test.md#a-weight-can-be-tested-without-knowing-the-hidden-sign)

## A test of a whole table

An independent raw address stream gives a comparison that preserves the shared grid entries. Fix the actual public setup, including its retained transformations. A successful certified-positive regular pole, before sorting by cell or Jacobi pattern, gives \(t\) uniform on the regular addresses with the two \(p\)-signs positive. It has constant raw acceptance probability on balanced inputs for either setup mode. Use uniform regular addresses for the control stream, computing their pole records by the public formulas above. Apply exactly the same deterministic first-hit table construction to either stream for a prescribed maximum of \(m\) addresses. This preserves repeated uses of one address across different grid entries. Include a timeout as an outcome if coverage is incomplete.

Suppose a public bounded test \(A\) has signed mean gap \(\Delta\) between these two pipelines. Given one challenge address \(t\), choose \(i\) uniformly in \(\{1,\dots,m\}\), generate \(i-1\) fresh certified addresses and \(m-i\) fresh controls, insert \(t\) at \(i\), and evaluate \(A\). The mean differences telescope, giving a single-address score with gap exactly \(\Delta/m\). For this comparison take \(B=1\), \(P=\{\text{regular addresses}\}\), with no public Jacobi signs fixed. The same three-term proof applies, now with \(\kappa\) bounded below by a constant. Its resulting cost is \(O(m^2|\Delta|^{-2}\log(1/\epsilon))\) score calls, each paying for up to \(m\) context draws and the original table test. All costs remain within the quarter scale when \(m\), \(1/|\Delta|\) and the test cost are at most \(\exp(O(Q_N))\).

This version compares the numerical rows and a public postprocessing of them. If a test includes raw waiting counters, the control must additionally simulate the same success/failure process. For an independent sequence of native trials on a fixed setup, the preceding failures are independent of the certified mark at the next success. Generating that metadata separately from a native stream and replacing only the terminal mark implements the corresponding comparison. It does not give the control additional hidden root witnesses. The calculations are in the continuing laws: whenever any simulation discovers a proper divisor it may instead return it. The performance statement is for a fixed useful setup and input. A promise on only a fraction of setups or inputs must pay for finding that fraction. A score that uses a held-out factor sum in its evaluation is not a public distinguisher. Public scores indexed by guesses \(s\bmod B\) can, however, be tried at all \(B\) choices at their stated cost.

## Testing two compact powers

The [dense-polynomial control calculation](full-address-polynomial-jacobi-controls.md) rules out a detectable gap for packets of explicitly bounded-degree polynomial Jacobi scores unless its public coefficient tests find a divisor. Compactly specified powers can have much larger degree at small evaluation cost. The [benchmark](score_registered_address_contrasts.py) tests two such scores and one address comparison. It keeps each whole grid spectrum, then scores the held-out factor sum against public compatible frequencies; two independent pools separate repeatable mean power from single-realization noise. The quantity in the table is target cross-power minus mean compatible-bin cross-power, averaged over 12 semiprimes, with one standard error across inputs.

| Full-address feature | First seed | Fresh-seed replay on the same inputs |
|---|---:|---:|
| \(J_N(T^{N-1}-1)\) | \(-0.047\pm0.023\) | \(-0.056\pm0.045\) |
| \(J_N(T^N+T+1)\) | \(-0.002\pm0.043\) | \(-0.051\pm0.044\) |
| Sign of the difference between the representatives of \(R+2\) and \(2-T\) | \(+0.002\pm0.029\) | \(+0.074\pm0.036\) |

The two runs together used 48 certified pools, 96 public control pools and 203,671 native raw proposals. All completed. No feature produced a proper gcd. A public-control versus public-control comparison reached \(-0.103\pm0.029\) in the replay. These samples show no reproducible positive enrichment and do not resolve smaller or input-specific effects. The repetitions redraw the setup, so the cross-power test measures signal repeatable across those setups. For the third score a separate calculation bounds the population mean difference by \(O(\sqrt B(2+\log N)/\min(p,q)^{1/4})\). The same per-cell bound controls its normalized mean Fourier coefficient by the triangle inequality. [Registered address-order calculation](registered-pole-address-order.md)

As an exact finite check of the transfer itself, take \(N=14039\), its least positive Jacobi-negative unit \(d=7\), \(B=5,\ v=2\), and public Jacobi pattern \((+,-)\). Use the third score in the table. Enumerating the public set \(P\) and the uniform subgroup \(\{d^b z^2:\ b=0,1,\ z\in U\}\) gives the three calibrated correlations
\[
  (\rho_1,\rho_2,\rho_3)=(693/798100,\ 2/8675,\ 1753/2394300).
\]
The largest magnitude selects the first map. For chosen queries \(2,3,5,7,11,17,19\) the signs obtained by comparing its exact translated averages to \(\rho_1\) were respectively \(-,-,+,+,+,-,-\). Checking afterward with \(14039=101\cdot139\) gives the same signs at the named prime 139, \(|P|=694,\ |C|=189\), and mean difference \(4384/65583\). Enumeration uses \(O(N)\) addresses here. This example validates an actual nonzero contrast and its sign conversion on a small input; its size gives no asymptotic lower bound.
