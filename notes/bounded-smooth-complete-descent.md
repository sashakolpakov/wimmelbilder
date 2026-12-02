# Complete descent with bounded smoothness tests

Let $`n=\operatorname{bitlength}(N)`$ and
$`\Lambda=(\log N)^{1/3}(\log\log N)^{2/3}`$. Under the arithmetic inputs of the repository's joint descent and the small-prime recovery corollary of Zhou's hyperelliptic-curve manuscript, the following fixed classical algorithm gives

```math
 \mathbb E T(N)\ \le
 \exp\!\left[\left(\frac{62756}{1155}+o(1)\right)\Lambda\right].
```

The input is the integer $`N`$. This bound includes search failures, false rejections, construction of the public square root and factorization of the output pieces. It applies without a supplied conductor class-number residue. The numeral $`62756/1155=54.334199\ldots`$ is an upper bound for one choice of parameters. [Joint descent, including its analytic dependencies](joint-parameter-complete-descent.md) · [Zhou, smoothness corollary and proof](https://raw.githubusercontent.com/OctopusTide/hyperelliptic-curve-method/1bc6e25591a3465725a9bd8251af59bab1b9f73b/paper/tex/main.tex)

## Parameters and source probability

Use the November 26 multilevel source with SHA-256
$`\mathtt{2b534eaf77fb2b9712018879059d8d4667c40c0a4adf2fff90efc22fb356cfc9}`$,
with the corrections and the broad-band shape distribution in the joint descent. Retain its preprocessing, guards and public and private samplers in Appendices A–F. Put $`m_b=\operatorname{bitlength}(n)`$, $`T=h^3`$, and fix

```math
 (h,\kappa,b,\epsilon,a,q,R,v)=
 (385,4504,6969,3169,28550210,4098,2733,10931).
```

Here $`b`$ controls the bottom smoothness cutoff. Write $`d`$ for the least odd integer at least three with $`Td^3m_b\ge n`$, and put

```math
 \Lambda_b=(\log 2)dm_b,\quad
 B_0=2^{bdm_b},\quad k=\kappa d,\quad J=2^{m_b^2}.
```

Use $`e_0=\lfloor(n-5)/(2k)\rfloor-1`$ and
$`e_{i+1}=\max\{bdm_b,\lceil(e_i+adm_b)/q\rceil\}`$, with $`Y_i=2^{e_i}`$. Use $`E=2^{\epsilon d^2m_b}`$, the coefficient envelope $`6ad^2m_b`$ and the per-proposal density floor $`2^{-vdm_b}`$. The fixed-parameter proof in §§2–6 of the joint descent uses the following comparisons.

| Use | Strict margin or sufficient inequality |
|---|---|
| Value-law and coefficient errors | $`4\epsilon\kappa-T=26079,\quad 6a\kappa-8\epsilon\kappa-T(3\kappa+6)=52882`$ |
| Cutoff decreases to the floor | $`b(q-1)-a=1783`$ |
| Rational density, algebraic density and raw cap | $`3b\kappa R-T(\kappa+3)=154015949,\quad v-R-2q=2`$ |
| Rational environment and incoming reference means | $`8b>R,\quad 11b-R-2(a+b)/b=458075936/6969>1000`$ |
| Concentration and character comparison | $`q\ge4097,\quad 12/(\kappa-7/2)<1/375`$ |
| Size of all raw form values | $`3\cdot1471<\kappa`$ |

In particular $`e_0/(bdm_b)\to\infty`$, $`e_1/e_0\to1/q<1/4`$, and $`\Lambda_b/\Lambda\to1/h`$. The two coefficient-law errors are exponentially small on the $`d^2m_b`$ scale. The cutoff ratio gives the algebraic density loss $`2q+o(1)`$ in $`\Lambda_b`$ units. Combining it with the rational loss $`R`$ fits the cap $`v`$. The large-mean margin in the table is the single-density loss from the joint proof for both internal and top bands. The moment and pool estimates hold with the same proof-only moment and $`J`$. The raw-value cap $`1471(6ad^2m_b+6de_0)\le n-1`$ holds eventually. The private-shape separation $`16(2Y_0)^{2k}\le N`$ and the coefficient $`2\kappa/3`$ for the inverse broad-shape probability are unchanged. Thus the exact-predicate epoch has the joint proof's success probability at least $`1/128`$ for every sufficiently large input requiring a split. The proof keeps repeated completed rows and permits early proper gcds. [Broad-band schedule and paid attempts](broad-band-descent-ledger.md) · [Concentration range for q ≥ 4097](rational-character-range-retuning.md)

## Replacing the recursive calls

For $`x\ge1`$ and $`y\ge3`$, the small-prime recovery corollary gives the primes dividing $`x`$ up through $`y`$, with multiplicities, with probability at least $`1/2`$ and cost $`L_y[1/2,2+o(1)]\operatorname{poly}(\log(2x))`$, uniformly for the indicated cutoffs. The proof applies the hyperelliptic trial also to mixed inputs containing large primes. Use the bounded version with ceiling

```math
 n^{40}2^{4\lceil\sqrt{b_y\,\operatorname{bitlength}(b_y)}\rceil},
 \qquad b_y=\operatorname{bitlength}(y).
```

Take a timeout as an empty list. All operand bit lengths are $`O(n)`$ and all large-program cutoffs are at least $`B_0\to\infty`$. Verify primality and exact division, discard reported primes exceeding the tested cutoff, divide out full multiplicities, and combine the verified lists of independent attempts. Signed, zero, unit and small inputs are handled before invoking the test. The prefactor and root ceiling are fixed integer operations. [Zhou, Corollary on recovery of every prime up to the cutoff](https://raw.githubusercontent.com/OctopusTide/hyperelliptic-curve-method/1bc6e25591a3465725a9bd8251af59bab1b9f73b/paper/tex/main.tex) · [Small-prime list verification and coupling](implicit-base-recognition.md)

For an explicit schedule inside that ceiling, first trial-divide through the parent bit length $`n`$. At each dyadic $`w=2^j`$ through $`2^{\lceil\log_2 y\rceil+1}`$, set $`t_j=\lceil\sqrt{(j+1)\operatorname{bitlength}(j+1)}\rceil`$. Use smoothness scale $`2^{t_j}`$ and $`(n+1)^4 2^{2t_j}`$ independent raw trials of Zhou's prime-power scalar method. The curve count in the published LPP theorem has denominator proportional to $`(\log p)^2(\log\log p)^2`$. The manuscript's quoted formula omits the squares. In its small-prime success estimate this changes the exponent by $`o(\sqrt{\log p\log\log p})`$. In its second-prime separation estimate at a possibly much larger prime $`r\mid x`$, retain the full loss $`O((\log r)^2(\log\log r)^2)`$, bounded by $`O(n^4)`$. At the dyadic stage $`p\le w<2p`$, the success probability for the small-prime side is at least $`2^{-(1+o(1))t_j}`$. The CRT separation argument and the repetitions therefore give at least $`1/2`$ probability of splitting any composite non-prime-power part whose least prime is at most $`y`$, uniformly as the remaining $`p>n`$ tends to infinity. The constant loss for uniform modular sampling by rejecting an out-of-range raw bit block in each of a fixed number of coordinates is absorbed by the slack. Repeat the part-splitting sweep $`8\lceil\log_2(2x)\rceil`$ times, applying perfect-power and exact primality tests. While a bad part remains, its successful split decreases the total remaining multiplicity excess. Fewer than $`\log_2(2x)`$ such successes suffice, so the conditional Bernoulli lower bound gives failure probability below $`1/2`$. Each raw stage trial costs $`2^{(1+o(1))t_j}\operatorname{poly}(n)`$ by the fixed-genus scalar construction. The round costs $`2^{(3+o(1))t_j}\operatorname{poly}(n)`$, which lies inside the chosen exponent-four cap at all cutoffs of this descent. Here $`\log n=o(\sqrt{b_y\operatorname{bitlength}(b_y)})`$ even at the bottom $`y=B_0`$. This schedule avoids needing a numerical value for the fixed small-prime threshold in the external proof. [LPP II, Theorem 1.1](https://math.dartmouth.edu/~carlp/PDF/paper129.pdf) · [Zhou, short-interval smoothness input](https://arxiv.org/html/2611.22290v1#S3)

* On both normalized private coordinates, test with $`y=2Y_0`$. A nonunit residual rejects the shape. On a complete factor list apply the original sign, interval, squarefreeness, count and coprimality tests, including the allowance of at most $`2k`$ distinct primes per coordinate. Forward all top requests of an accepted shape.
* At a raw point retain the integer and divisibility tests of A.3. Test the positive rational cofactor for $`B_0`$-smoothness and the denominator for $`B_0`$-roughness. A successful rational smoothness test supplies its complete certificate. The roughness test passes if the verified small-prime list is empty.
* For the algebraic test remove the known incoming prime once where required by A.3, test the remaining absolute cofactor at $`Y_{i+1}`$ (at the top, $`Y_1`$), and require residual one. Restore the known factor and check the original valuation, root labels, content and local gates, including all checks involving bad primes. Store the actual signed numerical factor list on acceptance. A nonsmooth cofactor can be discarded before its large factors are known.

Where a full factorization of a failed positive operand $`x<N`$ could expose a factor of the current $`N`$, first take $`\gcd(x,N)`$. A nonunit result is already a proper factor. Keep the original once-per-epoch bottom trial sieve and all factor or unit checks on the accepted paths.

Use the original ceilings $`R_{\rm broad},T_{\rm Search},P_{\rm raw}`$. There are at most $`K=1+2R_{\rm broad}+3P_{\rm raw}`$ test invocations. Use $`n+\operatorname{bitlength}(512K)`$ independent repetitions at each invocation. Conditioning immediately before a call fixes its operand, so on the exact path the probability of any incomplete recovery is at most $`2^{-n}/512`$. Index all new random blocks separately. Until the first discrepancy the public predicates and saved numerical data equal those of the exact program, or an earlier verified gcd has finished the split. Character separation and the conditional private-root comparison use the same public data. Replacing Hensel reconstruction by exact square-root computation below also succeeds on the old success event. For sufficiently large $`N`$ the resulting epoch therefore succeeds with probability at least $`1/256`$. Geometric restarts charge all failed epochs.

## Per-epoch bit work

Use $`r=b+1,\ s=r+2\kappa/3+10`$. A coefficient $`c`$ in this section means bit work or a count at most $`\exp[(c+o(1))\Lambda_b]`$. By F.3 and the broad schedule, the column count $`\mathscr C`$, retained occurrences $`A_{\rm occ}`$, and necessary coefficient bit precision $`L`$ each have coefficient at most $`r`$. The bound $`4kR_{\rm broad}(q_sM_c+1)^{j+2}`$ on Search calls has coefficient $`s`$, as does $`R_{\rm broad}`$. The raw proposal count has coefficient $`s+v`$; this charges all proposals, even if every one leads to an expensive cofactor check.

At the maximum coordinate cutoff, $`\log_2(2Y_0)\sim T d^2m_b/(2\kappa)`$ and $`\operatorname{bitlength}(\operatorname{bitlength}(2Y_0))\sim(2/3)m_b`$. The exponent of the coordinate test in $`\Lambda_b`$ units is consequently $`4\sqrt{T/(3\kappa)}+o(1)<260`$. The largest algebraic cutoff $`Y_1`$ has the fraction $`1/q+o(1)`$ of this coordinate cutoff's **logarithm**, and the resulting exponent is $`4\sqrt{T/(3\kappa q)}+o(1)<5`$. Bottom tests cost $`\exp(o(\Lambda_b))`$ each. The verification and repetition overheads are polynomial in $`n`$.

The tape layout matters for this estimate. Keep short coefficient, field-map, discriminant and slot-acceptance records on tapes separate from the character data. Field selection, integer predicates and root/child construction can scan the $`J\operatorname{poly}(n)`$ short records per proposal. Each tested point has a polynomial-size list of primes and labels. One currently explored tree has at most $`4k(q_sM_c+1)^{j+2}=\exp(O((\log n)^2))`$ local records with polynomial bit lengths; even a polynomial number of scans in its size costs $`\exp(o(\Lambda_b))`$ per proposal. Store actual trials' rational corrections locally and check (5.3) when the row is complete. Append each retained record to a separate tape. No predicate of a new search uses its rank or touches the previously accumulated rows. Characters of the retained occurrences can be evaluated after collection. The once-per-epoch base sieve can also be laid aside after preprocessing. This layout uses a fixed number of tapes and the original sampling laws. [Pinned multilevel construction, §§5, E.6, F and H.6–H.8](https://raw.githubusercontent.com/ai4crypt/factoring/784d1a914539d4abb0645e9971f4a8d620c8d1b8/factoring.pdf)

Register the columns from the exact retained records using E.27 and populate the augmented binary matrix, retaining row provenance. Sequential scans of short labels, extending with zero columns, loading the matrix and elimination fit $`\operatorname{poly}(n)(A_{\rm occ}+\mathscr C+1)^3`$. For example, column lookup can scan the list of known short identifiers once per occurrence, and dense elimination can stream the matrix once per pivot, with the pivot row copied to a separate work tape. By E.25–E.26 and F.7, character initialization and the original capped direct arithmetic have coefficient at most $`28`$. Retained character evaluation takes $`J\operatorname{poly}(n)A_{\rm occ}t^*(S^*+1)^3`$, of coefficient at most $`r+2`$, since $`\log S^*/\Lambda_b\to2/3`$.

For the public root, use the original dependence and the integral target $`\Gamma`$ of E.16 separately in each participating field. Build signed-squarefree norm corrections from the saved exponents. The occurrence and Vandermonde estimates E.16–E.18 bound partial-product and final coefficient bit lengths by $`\operatorname{poly}(n)(A_{\rm occ}+1)`$, enlarging the original precision by a polynomial factor if necessary. Sequential multiplication by the linear atoms uses $`\operatorname{poly}(n)A_{\rm occ}L^2`$ per field. Apply Lemma H.7 to the expanded $`\Gamma`$. Its deterministic rational-polynomial factorization, field root recovery and exact squaring have cost $`\operatorname{poly}(n)(\mathscr C+A_{\rm occ}+L+2)^3`$. This lemma is algebraic and applies to each retained field of the broad pool. By E.17 the verified field root has integral power-basis coefficients. Evaluate those integers at the selected point and combine all field roots and the rational square root using E.19. Verify each unit denominator and the final square modulo $`N`$. Multiplying the per-field bounds by at most $`J`$ costs $`\exp(o(\Lambda_b))`$.

| Operation | Coefficient in $`\Lambda_b`$ |
|---|---:|
| Base sieve, dense linear algebra, expanded field square roots | $`3r`$ |
| Retained character values | $`r+2`$ |
| Original capped direct arithmetic | $`28`$ |
| All private coordinate tests | $`s+260`$ |
| All raw searches, including all three tests on each proposal | $`s+v+5`$ |

The maximum equals $`62756/3`$. Since $`\Lambda_b\sim\Lambda/385`$, geometric restarts prove the stated split bound. The deterministic primality, perfect-power and finite backup steps remain in the program. It only splits verified divisors in the final worklist. There are $`O(n)`$ such nodes, each with a fixed-input bound conditional on reaching it. Taking a monotone asymptotic envelope through the current input changes this leading coefficient by $`o(1)`$. No recursive full factorization of a search operand is charged to another invocation of the whole descent.

Lean checks the integer margins, the two squared recognition-cost inequalities, the maximum and the scaled rational constant. The density estimates, bit work, source coupling and resulting factorization theorem are ordinary proofs conditional on the cited arithmetic inputs. [Finite certificate](../formalization/complete-descent/BoundedSmoothCompleteDescent.lean) · [Reproduce the finite checks](../formalization/complete-descent/README.md)
