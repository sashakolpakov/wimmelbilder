# Prospective divisor-window replication on four fresh moduli

The fixed divisor-window search split both new 40-bit inputs and neither of the two new 48-bit inputs. At residual bound \(D_0=\lfloor N^{1/4}\rfloor\), it split eight of 17 acquired rectangles. At \(2D_0\), it split eleven. The baseline window \(m=1\) split none. All five rectangles on the 48-bit inputs remained empty, including at the larger cutoff.

This is a prospective replication of the [divisor-window algorithm and its earlier two-modulus replay](https://github.com/sashakolpakov/wimmelbilder/blob/64e5a4fb1248c105c1e9c1cc0a9f0244c34cc41a/research/2026-12-12-043516-759601Z-hourly-cd886a1a7d4e/divisor-windows-for-norm-conics-and-a-two-modulus-replay.md). The earlier replay selected eleven previously empty rectangles after their original outcomes were known. The present four moduli were fixed before generating any acquisition outcomes and are separate from that dataset. Rectangles sharing an input or lower row are not independent statistical units. The higher-level result is two successes on two 40-bit fixtures and zero on two 48-bit fixtures. The panel is too small, and its deterministic selection too specific, to establish an input-uniform success rate or an asymptotic factoring bound.

## Frozen selection and search

The seed was `divisor-window-independent-panel-20261212-v1`; the four index/bit-length pairs were \((0,40),(1,40),(2,48),(3,48)\). For \(Y=2^{\mathrm{bits}/2}\), the factor intervals remained \([23Y/32,25Y/32)\) and \([27Y/32,29Y/32)\). SHA-256 of `seed|index|bits|side` selected each starting integer, followed by the first prime cyclically within its interval. The constructor certified the primes with PARI/GP, wrote only the modulus and its index/size into the search input, and saved the factors in a separate verification key. Search code never read that key.

The 3,940-byte protocol has SHA-256 `149d44dd5cec7d7b1b1a7ae7e9c886911f0c297984544e9d32ca3be18c1d3cc3`. Before fixture generation, a manifest pinned the protocol, constructor, runner, analysis code and both unchanged search programs. Its SHA-256 is `e8aebcda2cd7c22c60307dc39a7eb2972752aafa7fa422438d040cd9dc26efba`. The original public `acquire.py` and `search.py` have SHA-256 prefixes `a1eabb77` and `9d6faaa2`, respectively. The full digests and source bytes accompany this report.

Acquisition retained the original bounds. Lower centers begin at the least \(b\ge2^{24}N\) congruent to 11 modulo 24, with triples \((b-72,b,b+72)\). All three entries must be prime and satisfy \((N/\ell)=-1\). The lower scan stops after eight eligible rows or 250,000 centers. For each retained row, upper shifts are \(144Nv^2\), with \(1\le v\le4096\), stopping at two eligible upper rows or the cap. The search continues after a lower row has no upper match. The six labels in each rectangle must be distinct. Sharing between different rectangles is retained under the original rule.

For all four channels of every rectangle, the divisor menu contains all odd \(m\le63\) coprime to \(N\), and all positive powers at most \(\lfloor\sqrt N\rfloor\) of each of the two least odd primes at which \(-N\) is a nonzero square. Repeated values are removed. Every helper orientation and every root modulo \(m^2\) is used. The unchanged point rule is
\[
 a^2+Nb^2=C(md')^2,\qquad \gcd(a,b)=1,\qquad
 \gcd(md',N)=1,\qquad 0<d'\le2D_0.
\]
The \(D_0\) outcome is a filter of that complete list. The actual denominator is \(d=md'\); the bound is on the residual denominator \(d'\), not on \(d\). Physical points are counted once per rectangle/channel after identifying independent coordinate signs and duplicate windows.

## Acquisition and failures

| Index | Bits | Public modulus | Lower centers | Lower rows | Upper shifts | Lower rows without an upper | Rectangles |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 40 | 722,348,584,187 | 140,837 | 8 | 31,261 | 3 | 6 |
| 1 | 40 | 680,681,967,617 | 250,000 | 7 | 26,461 | 2 | 6 |
| 2 | 48 | 182,475,993,977,663 | 250,000 | 4 | 16,384 | 2 | 2 |
| 3 | 48 | 189,120,758,462,483 | 250,000 | 4 | 16,384 | 1 | 3 |
| **Total** | | | **890,837** | **23** | **90,490** | **8** | **17** |

Indices 1, 2 and 3 exhausted the lower-center cap. Twenty-one of the 23 lower rows exhausted the upper-shift cap. These include eight rows with no upper match. None was replaced. Every candidate decision is preserved in the original losslessly compressed status traces.

The baseline \(m=1\) had one nonempty rectangle at \(D_0\) and two at \(2D_0\), all on index 0 and all synchronized. Every other baseline rectangle was empty. The full menu gave the following result; no full-menu rectangle had points without a mixed hit.

| Index | \(D_0\) | Rectangles | Empty at \(D_0\) | Hit at \(D_0\) | Empty at \(2D_0\) | Hit at \(2D_0\) |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 921 | 6 | 1 | 5 | 0 | 6 |
| 1 | 908 | 6 | 3 | 3 | 1 | 5 |
| 2 | 3,675 | 2 | 2 | 0 | 2 | 0 |
| 3 | 3,708 | 3 | 3 | 0 | 3 | 0 |
| **Total** | | **17** | **9** | **8** | **6** | **11** |

At \(D_0\), the full menu produced 18 distinct physical points, ten with mixed signs. At \(2D_0\), it produced 30, twenty with mixed signs. There were 68 channels in total, of which 55 were empty at \(D_0\) and 50 at \(2D_0\). All 20 channels on the two 48-bit inputs were empty at both cutoffs. The complete search used 29,820 disks and tested 113,328 primitive lattice directions up to global negation. Its raw output contains 51 window records, including rediscoveries, of which 34 are mixed.

For a concrete check on index 0, the right channel at lower center 12,118,998,224,200,244,651 and upper index 3,240 gave \(m=47\), \(d'=578\), hence \(d=27,166\). Its root and reference were 513,089,837,529 and 761,331 modulo 722,348,584,187. Their difference and sum have gcds 902,903 and 800,029. On index 1, the left channel at center 11,419,948,398,015,533,699 and upper index 1,097 gave \(m=81\), \(d'=397\), \(d=32,157\). The root 116,928,118,731 and reference 119,355 gave gcds 897,899 and 758,083. Full integer coordinates and every unsuccessful record remain in the data.

## Verification and reproducibility

The initial launch used a Python interpreter without SymPy. All four processes stopped at import before evaluating a candidate. Their empty outputs, error streams and status records are preserved under `initial-import-failure/`. Before any search outcome existed, an explicit environment amendment selected the installed Python environment with SymPy 1.14.0. This was one disclosed initialization restart. The frozen sources, fixtures, mathematical rules and caps were unchanged. The successful acquisition runs took 5.8–13.8 seconds each, and the divisor-window runs 1.0–2.2 seconds each, with up to four fixtures running concurrently. No primary mathematical search hit the 600-second acquisition or 180-second window wall cap. Its results were retained without extension or replacement.

Only after both phases had finished on all four inputs did verification open the factor key. Its original SHA-256 `d5ffe56e4be63a56fcfbe5df848b5c897840c5f50ed952f3f7f1f533ac85da31` was unchanged. A separate checker recomputed every norm equation, denominator, normalized root, reference square, both gcds and hit flag, and checked every proper factor against that key. It also certified all 128 distinct fixture/helper primes. A supplemental check replayed the exact hash labels and first-prime selection, and compared every complete sign-invariant baseline point set with the original acquisition output. Both checks passed. This replication uses the unchanged published primary enumeration; these post-search checks independently verify its records and baseline agreement. An independent post-outcome PARI/GP implementation using `qfbredsl2`, `qfminim` and exact integer interval counts also matched all 29,820 disks, 113,328 primitive directions and every point/gcd record; its checked output and receipt are `independent-pari/replay.json` and `independent-pari/independent-review.md`.

Run the supplied `reproduce.py` with Python, SymPy and PARI/GP available to create a fresh replay directory, preserving this archived run. The driver invokes the same pinned programs and limits. Mathematical outputs are deterministic; wall times and run-order log entries are not. The original freeze, environment amendment, separate key, all four acquisition/window outputs, errors, status traces, checks and hashes are included in the public inventory. No peer-private fixture or code is required.
