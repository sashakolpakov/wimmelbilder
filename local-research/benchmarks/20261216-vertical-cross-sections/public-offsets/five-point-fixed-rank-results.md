# Five fixed independent elliptic points on the same section benchmark

The solver took the first five points printed for \(d=531670544130\) on \(y^2=x^3-d^2x\). Exact substitution checked all five rational coordinates. Rational two-descent sends each to \((x,x-d)\) modulo rational squares. Adding the two 2-torsion images \((-1,-d)\) and \((d,2)\) gives seven independent binary rows. Thus the five points span a free rank-five subgroup modulo torsion. A relation at a proper prime in this experiment cannot follow from an integer linear relation among the original rational points. The source reports six generators; our test uses its first five. [Dujella, Janafada and Salami, JIS 12 (2009), §5 and Theorem 1](https://cs.uwaterloo.ca/journals/JIS/VOL12/Janfada/janfada3.pdf) · [Exact coordinates and two-descent rows](five-point-fixed-rank-basis.json)

Every policy uses the same \(M=(n^2-1)\operatorname{lcm}(1,\ldots,1021)\) and compares the abscissas of \(iP+jQ\) and \(kR+lS+mT\) after applying \(M\) to all points, with indices \(1,\ldots,16\) and lower-arity screening. The five-way interior has \(16^5=1{,}048{,}576\) distinct written index tuples per modulus, and each abscissa equality permits either relative sign. The only policy change in the comparison is the source of the five marked points. The comparator uses the original modulus-seeded interpolation. [Frozen protocol](five-point-fixed-rank-freeze.json) · [Modulus-only solver](five-point-fixed-rank-panel.py)

| Panel | Fixed five points | Interpolated five points | Fixed only | Interpolated only |
|---|---:|---:|---:|---:|
| Historical known splits | 0/28 | 0/28 | 0 | 0 |
| Corrected hard challenges | 0/28 | 0/28 | 0 | 0 |
| Matched full-size independent controls | 0/28 | 0/28 | 0 | 0 |
| Earlier ordinary small controls | 11/12 | 12/12 | 0 | 1 |
| Earlier 24-case repeat | 17/24 | 19/24 | 2 | 4 |
| Fresh ordinary controls, 27–41-bit primes | 16/24 | 16/24 | 5 | 5 |

The 84 large fixed runs all exhausted their searches. The fixed curve used 15.83 CPU seconds on the historical products, 53.83 on the hard challenges and 53.88 on the size-matched products. The input stream, solver dependencies and point choices were frozen before these runs. [Full 120-case receipt](five-point-fixed-rank-rows.jsonl) · [Main grade and verified divisions](five-point-fixed-rank-grade.json)

The fresh sample uses three independent pairs of equal-bit-length odd primes at each of 27, 29, 31, 33, 35, 37, 39 and 41 bits. Primality and distinctness are its only acceptance criteria. The two methods shared 11 successes. The fixed curve reached its first split in the five-way interior on three of these inputs and the comparator did so on two. Independent PARI group additions reproduced the two local signs at all 33 recorded arity-three, four or five hits included in the verification grade. [Fresh protocol and moduli](five-point-fixed-rank-fresh-freeze.json) · [Fresh rows](five-point-fixed-rank-fresh-rows.jsonl) · [PARI orientation receipts](five-point-fixed-rank-verify.json)

The largest exclusive five-way split was
\[
3972729208182074730400831 = 1916894055287 \mathbin{\times} 2072482408313.
\]
The fixed section returned the first factor at address \((5,10,6,3,3)\). All five powered points have order \(5919409\) at that factor and \(52547689\) at the other. A discrete-log replay of the two partial sums gives \(5402501\) on both sides at the first prime. The logs \(26416828\) and \(15143594\) at the other prime differ in both orientations. The matched interpolated policy exhausted the same input.

## Post-seal size of the native curve images

PARI counted the fixed curve at all 112 known native prime factors of the two large comparison panels. For \(r=3\bmod4\), the order is \(r+1\). Full rational 2-torsion and the finite-field invariant-factor divisibility give group invariants \(2,(r+1)/2\). For \(r=1\bmod4\) the curve has maximal CM order \(\mathbf Z[i]\). Write its Frobenius as \(a+bi\), with \(2a=r+1-\#E\) and \(a^2+b^2=r\). The Smith factors of multiplication by \(a-1+bi\) are \(d_1=\gcd(a-1,b)\) and \(d_2=\#E/d_1\). The number killed by any \(k\) is \(\gcd(k,d_1)\gcd(k,d_2)\), with the complementary image size obtained by division. The grade also checks the conservative upper bound \(\gcd(\#E,k\gcd(k,r-1))\) for every \(k=dM\), \(1\le d\le16\).

For \(k=M\), the exact image-size bit lengths on the 56 size-matched native primes had minimum 453, median 648.5 and maximum 1020; 25 reductions were supersingular. On the 56 historical native primes the values were 76, 288 and 434, with 30 supersingular reductions. These group sizes describe the available clock image. The two-descent calculation over \(\mathbf Q\) gives no uniformity statement for the locations of the five fixed points in those images. [Native group table and discrete logs](five-point-fixed-rank-cm-grade.json) · [Post-seal arithmetic](five-point-fixed-rank-cm-grade.py)

The point-wise grade removes the entire \(2^{20}\)-smooth part of the known image order at each native prime. Multiplying by that smooth part left all 560 actual powered points nonzero. Each actual point order therefore contains a prime above \(2^{20}\). A separate PARI replay then computed all 256 left and 4,096 right partial abscissas on each of the 112 native groups. Every list had full size within its group and the two lists were disjoint in **all 112 groups**. This directly locates the large-panel failure before the CRT gcd step on every available grading prime. The native factors of the 28 hard moduli were unavailable for these retrospective checks. [Full native crossing census](five-point-fixed-rank-native-crossings.json) · [Independent PARI replay](five-point-fixed-rank-native-crossings.py)
