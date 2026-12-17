# Four independently moved elliptic sections

On eight previously generated balanced semiprimes with 26-bit factors, the four-curve section found proper factors on three inputs. An expanded control using all six pairs of exactly the same marked curves and scalar found no pairwise split. A return within one curve split a different input. The four-curve protocol found zero factors on all 28 corrected RSA challenges and all 28 historical RSA controls, and all 28 freshly generated controls matched to the hard-panel bit sizes. The hard-panel qualification threshold was 12 verified divisors.

| Fresh controls, grouped by prime bits | Inputs | Full four-curve section | Any strict subset, pair, self or guard | Full section only |
|---|---:|---:|---:|---:|
| 12 | 8 | 8 | 8 | 0 |
| 18 | 8 | 8 | 8 | 0 |
| 26 | 8 | 3 | 0 | 3 |
| 40, 64, 128 or 256 | 32 | 0 | 0 | 0 |
| All fresh small and medium sizes | 56 | 19 | 16 | 3 |

The table records the union over all five frozen configurations. All three exclusive four-curve positives arose with the original points and 64 positions per curve. On the 56 controls, full-section positives at widths 8, 32, 64 were respectively 8, 16, 19 using the original points; the two \(N^2-1\) preparations at widths 8 and 32 gave 5 and 14. The 36 older small curve fixtures yielded 32 full-section positives and 36 through the controls. The four historical Mersenne inputs yielded one full-section factor. The small and intermediate panels provide finite controls, with eight inputs in each prime-bit cohort.

## Which tensor and which section

Each of four deterministically seeded points \(P_s=(x_s,y_s)\) gives \(E_s:y^2=x^3+B_s\), where \(B_s=y_s^2-x_s^3\pmod N\). On the four factors take the marked functions \(z_s(P_s)=-1728x_s^3/B_s=U_s/V_s\). These are four arithmetic twists of the \(j=0\) curve, with separate marked points. For each of the 180 input integers, the four selected integral representatives are pairwise nonisomorphic over the rationals: no reduced ratio of distinct positive representatives \(B_s/B_t\) is a rational sixth power. All have the same geometric j-invariant. [Exact sixth-power checks](elliptic-hessian-four-twist-check.json) On their product the section
\[
U_0U_1V_2V_3-V_0V_1U_2U_3
\]
has degree one in each of the four projective coordinates. It is the pullback of a section of \(\mathcal O(1,1,1,1)\) under the four marked maps. The tensor under test is the external tensor product of these line bundles. On the regular unit chart its zero equation is \(z_0z_1=z_2z_3\). All four indices move independently; this is a joint four-curve test on the original numerical operands.

Use \(H(z)=(6912-z)^3/(27z^2)\) to generate the successive positions. Each step is the degree-three Hessian quotient on the marked coordinate, and two steps are tripling. Starting \(z\)'s use either \(P_s\) or \([N^2-1]P_s\). Stop each regular prefix at a zero or nonunit in either homogeneous entry; record proper setup and Kummer denominator gcds separately. The matching two-curve protocol used the same first two seeds and the same Hessian map. [Hessian map background](https://arxiv.org/abs/2407.17042)

For a width \(w\) the complete rectangular search has \(w^4\) candidate index quadruples when every curve remains regular. Group lanes 0,1 as a set of product values \(A\) and lanes 2,3 as \(B\), retaining one index witness for each distinct residue. Evaluate \(F(T)=\prod_{a\in A}(T-a)\) at the elements of \(B\), over \(\mathbf Z/N\). At \(b\in A\cap B\), use \(F'(b)\); this discards the identical global value and retains every other comparison, including ones that agree at only one prime. A nonunit product is resolved to its actual \(a,b\), a proper gcd and cofactor. The same routine checks every section obtained by substituting 1 on a nonempty proper subset. Two further pair comparisons cover the same-side equalities; all four single-orbit returns are also checked. A 500-case exhaustive software check included duplicated values, planted whole-value collisions and composite moduli with three prime factors.

## Matched pair controls

Use 1,673 sites on each of the original four lanes and inspect all six pairwise equality sections. This gives 16,793,574 cross-pair comparisons per fully regular input, versus 16,777,216 four-index combinations at width 64. For a stricter control use 4,097 sites per lane, giving 100,712,454 cross-pair comparisons per regular input. The higher cap gives each pair on its own more comparisons than the four-way procedure. Within each pair, local equality persists along every forward diagonal; a unit check at the far boundary rules out that diagonal and a nonunit boundary allows a binary search for the first proper split. Both controls include all four self-return searches and the arithmetic guards.

| Eight 26-bit-prime inputs, identical four initial curves | Inputs split by the section(s) | Additional self-return or guard | CPU seconds over all eight | Summed wall seconds |
|---|---:|---:|---:|---:|
| Four curves, width 64, with lower-arity controls | 3 | 0 | 0.548 | 3.525 |
| All six pairs, width 1,673 | 0 | 0 | 0.251 | 1.279 |
| All six pairs, width 4,097 | 0 | 1 | 0.617 | 3.072 |

The additional self-return at width 4,097 found **37,344,997** on input 026-03. The four-way winners were 026-02, 026-06 and 026-08. None had any proper guard or self-return in either enlarged raw pair run. Inputs 026-02 and 026-06 also survived all four scalar choices in the previous two-lane search through depth 2048. The distinct numerical comparisons within a run are dependent. The timings include the full preparations and all listed controls and were measured under concurrent load.

| Input | Four indices at the split | Proper divisor | Cofactor |
|---|---|---:|---:|
| 3,375,030,445,044,317 | 39, 26, 21, 12 | 50,592,413 | 66,710,209 |
| 3,432,090,484,065,697 | 50, 52, 21, 47 | 51,603,113 | 66,509,369 |
| 2,022,470,225,686,243 | 31, 36, 32, 23 | 43,689,533 | 46,291,871 |

The first pair of product values was 2,962,490,883,892,517 and 2,765,100,132,440,673. Their difference has gcd 50,592,413 with the input. On \(2^{71}-1\), the raw width-32 section at indices 10,24,2,14 gave the proper divisor 228,479 and cofactor 10,334,355,636,337,793. Other configurations in the same suite also split that historical input.

## Scope of the measured gain

Under independent uniform marked origins on two independent balanced primes in \([P,2P]\), the usable four-curve equality has probability \(O(d^4\log^2 P/P)\) on the raw arm with at most \(d\) iterates per lane. For the \(N^2-1\) preparation the corresponding proved ceiling is \(d^2P^{-1/2+o(1)}\). The estimates allow arbitrarily deep prewritten iterates and count every tuple in the full four-way search. They do not cover another choice of input-dependent curves or all single-orbit return events. The benchmark seeds themselves are deterministic. [Proof and exact finite coverage check](elliptic-hessian-four-raw-incidence.md)

## Arithmetic coverage and verification

Every curve on both 28-input RSA panels reached every cutoff. On each panel the full section covered 528,711,680 candidate index quadruples across the five configurations. The multipoint batch certifies a whole negative Cartesian product without computing a separate gcd for every quadruple. The corrected challenge panel used 82.46 CPU seconds and 611.80 summed wall seconds. The historical panel used 29.50 CPU seconds and 176.57 summed wall seconds. All subset sections, self-returns, and guards on these two panels also returned no proper divisor.

The main 152-input receipt contains 2,196 verified factor-bearing section or self-return witnesses across configurations, including repeats. An independent grader recomputed 10,447 native coordinates by affine group-law arithmetic, reconstructing every reported product at each prime divisor after solving. The solo four-way replay recovered the exact same product pair and factor on input 026-02. The first 152 inputs, per-input outcomes at each cap and the native grade are supplied with the runnable programs. [Per-input outcomes](elliptic-hessian-four-by-input.tsv) · [Independent grade](elliptic-hessian-four-grade.json)

The independently generated 28-input high-bit holdout matched the challenge bit sizes and used the same five completed configurations. Every curve reached its cap. The four-way search covered the same 528,711,680 candidate tuples. No proper divisor occurred in the full section, any subset or pair, any single-curve return, or any guard. Charge 80.37 CPU seconds and 629.14 summed wall seconds, with the two disjoint shards running concurrently. The SHA-256 of the public 28-row modulus file is 14ae42ff70c73f979cc847d6df8072a31262162d3a5bfea70f34f133b366040f. [All generated large inputs](elliptic-large-balanced.tsv) · [Complete high-bit grade](elliptic-hessian-four-holdout-grade.json)
