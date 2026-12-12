# Recycling split primes in Hensel-complement anchors

A paired pilot tested whether carrying a split prime from one norm factorization into the next anchor creates a relation with a mixed square root of one modulo a semiprime. The adaptive arm reused such a prime at 65 of 152 post-initial slots. Both arms acquired 20 signed relations on every input. All 16 integer row lattices were saturated, and every equality of squared ideal classes in the tested word families was already an ordinary equality forced by those rows. Neither arm split any input.

## Inputs and acquisition

These are the four 40-bit and four 48-bit moduli of the earlier paired study. Its outcomes were already known. We froze a new protocol before obtaining results for the recycling rule, and reused the public moduli in their original order. The acquisition executable receives only an integer \(N\) and an arm name. It never opens a factor key. The old study supplies the modulus list and the word arithmetic. [Earlier paired study and source](https://github.com/sashakolpakov/wimmelbilder/tree/1454730bba45a097b76b591940684e50777760ed/research/2026-12-12-045143-039719Z-hourly-36c118ca54d9).

Put \(M=N\) if \(N=2\bmod3\), and \(M=2N\) otherwise. Both arms work in \(\mathbb Z[\sqrt{-M}]\) and test \(t^2+M=uv\). The ordinary arm uses the largest power of three \(u\le\sqrt N\). The adaptive arm looks in the immediately preceding selected complement \(v\) for a prime \(3<\ell\le\sqrt N\) coprime to \(6M\). It prefers primes seen before that preceding row, breaking ties by taking the largest. It then sets \(u=\ell 3^k\) with \(k\) maximal under the same bound, and imposes \(t_{\rm new}\equiv -t_{\rm old}\pmod\ell\). This reverses the oriented branch at the recycled prime. The first slot, and any slot with no eligible predecessor prime, use the ordinary anchor.

Each arm has 20 slots of eight trials per input and a 180-second cap per arm/input. For a fixed root and anchor the successive trials advance by \(6u\), with offsets carried forward on revisits to the same root and anchor. The shared scoring rule prefers fewer previously unseen primes of odd exponent, then fewer unseen primes, then smaller \(v\) and smaller offset. Candidates must have \(1<v<N\), \(\gcd(v,6uM)=1\), and a fresh selected \(t\). We factor eligible complements, check their prime factors, and record \(\gcd(t,N)\) on every trial. The plain-text protocol specifies the root, offset, eligibility, and scoring rules. Its SHA-256 is `1f8ea74e81c07fad52a6fb0dbcfa1a1f42e26434464f946f5b5bf79becf4a8eb`. The file `freeze.json` binds that protocol, the inputs, the selection and launch programs, and the word implementation as they stood before the runs.

For example, at the third slot on fixture 0, the adaptive arm selected \(t=57524116\) and \(v=6227957755=5\cdot1245591551\). Its next anchor was \(5\cdot3^{10}=295245\). The selected \(t=2136154\) satisfies \(t\equiv-57524116\pmod 5\) and gives the new prime complement \(18057307\). This introduces another prime column even though it reuses the column for five.

## Signed rows and factor tests

For a prime \(p\mid uv\), orient its ideal \(P_p\) by the smaller positive root of \(-M\bmod p\). If that root is \(-t\bmod p\), enter the positive valuation \(e_p\) in the row \(R_t\), otherwise enter \(-e_p\). All labels are odd and coprime to \(M\). Since \(P_p\overline P_p=(p)\), the adjusted generator of the signed row is \((t+\sqrt{-M})/\prod_{R_{tp}<0}p^{e_p}\). Its scalar image \(a_t\) modulo \(N\) is obtained by setting \(\sqrt{-M}=0\), valid since \(N\mid M\).

Let \(L\) be the integer row lattice. We compute the nonzero Smith factors and the row rank modulo two. For a binary dependence lifted to \(c\) with \(cR=2w\), the word \(w\) has principal square. Its test root is
\[
 z=\frac{\prod_t a_t^{c_t}}{\prod_p p^{w_p}}\pmod N.
\]
We record both \(\gcd(z-1,N)\) and \(\gcd(z+1,N)\). Every recorded matrix has rational rank 20, rank 20 modulo two, and 20 Smith factors equal to one. Thus \((L\otimes\mathbb Q)\cap\mathbb Z^{\#\mathrm{columns}}=L\). The 320 selected rows yielded no independent first half and no further class through repeated row halving. None of the 2,560 direct gcd tests split its input. [Saturation and the quotient-ideal sign test](https://github.com/sashakolpakov/wimmelbilder/blob/97bbbbca5e4287a85ec52d5f49b186789af6ee75/research/2026-12-12-045323-041062Z-hourly-78baa01f2fde/which-class-collisions-follow-from-the-supplied-norm-relations.md).

The other factor test uses the identity together with the powers \(P_p^j\), \(1\le |j|\le16\), of the first 32 distinct discovered prime labels. The observed bank sizes, including anchors, were 24 through 31, so each included every selected prime column. We tested all pairs with equal squared proper ideal class. Exact principal generators of their squared quotient yielded roots and both gcds. All 23,438 pairs were ordinary class equalities, each with a synchronized root modulo \(N\). No nonprincipal involution was found in these banks. Native gcds refer to the original \(N\), including when the working radicand is \(2N\).

## Results by fixture

Paired entries give the ordinary arm first, the recycling arm second. The reuse count is out of 19 post-initial slots per fixture. Every arm completed all 160 trials and selected all 20 rows.

| Fixture | Bits | Modulus | Reuses | Eligible complements | Prime labels | Squared-class pairs |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 40 | 768175693499 | 10 | 160 / 149 | 25 / 25 | 1682 / 550 |
| 1 | 40 | 741554480509 | 5 | 160 / 160 | 25 / 25 | 2972 / 1460 |
| 2 | 40 | 745703540531 | 12 | 160 / 152 | 30 / 28 | 718 / 232 |
| 3 | 40 | 677932116061 | 3 | 160 / 160 | 24 / 24 | 4386 / 3390 |
| 4 | 48 | 179457157182253 | 14 | 160 / 148 | 28 / 31 | 264 / 34 |
| 5 | 48 | 186056208203917 | 6 | 160 / 151 | 24 / 24 | 2262 / 1232 |
| 6 | 48 | 182189961234493 | 7 | 160 / 156 | 27 / 28 | 1492 / 686 |
| 7 | 48 | 180801489210169 | 8 | 160 / 158 | 26 / 26 | 1458 / 620 |
| **Total** | | | **65** | **1280 / 1234** | | **15234 / 8204** |

After collecting the prespecified measurements, we asked which observed class equalities the acquired rows already explain. Compute a rational basis of the right kernel of each signed matrix and pair every word vector with that basis. Matching vectors of pairings mean that the word difference belongs to the rational row span, which equals the integer lattice on integral vectors here by the Smith computation. Grouping the words by these pairings regenerated exactly the observed equality pairs in each of the 16 arms. The retrospective test used the unchanged word banks and rows.

The recycling rule changed the observed dependencies between individual prime labels, and the number of collisions fell on each fixture. This pilot leaves open whether another acquisition rule exposes useful two-torsion or factors on this panel or elsewhere. The eight known moduli and their common per-arm budgets support an exact description of this run. They supply no distributional estimate for fresh inputs.

## Reproduction

The accompanying evidence includes the frozen files, every candidate and selected row, Smith factors, word keys, collision marks, and the public fixture list. From the evidence directory, run `python3 -B run.py NEW_DIRECTORY` with SymPy installed. The separate `independent.py NEW_DIRECTORY` replay uses PARI/GP on the path; invoke it with the same Python. It reconstructs selection, checks complement primality and products, rebuilds the signed matrices, computes their Smith forms with PARI, and checks the word powers and generators using independent quadratic-form routines, allowing the generator's global sign. Run `python3 -B structural.py NEW_DIRECTORY` for the subsequent row-span audit. Definitions for the eight ordinary and adaptive outputs are recorded in `primary/status.json`; elapsed times depend on the machine. The independent arithmetic and row-span outputs are in `verified.json` and `structural.json`.
