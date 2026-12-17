# Five CM j-values and their pair differences

Every one of the 180 decimal inputs had an eligible discriminant. Each policy evaluated 16,386 written addresses per input. Across all three policies, 8,848,440 evaluations returned no proper divisor and no whole-modulus zero. The discriminant checks returned no proper divisor either. [Frozen protocol](cm-class-five-j-pair-section-protocol.md) · [Isolated receipt](cm-class-five-j-pair-section.json) · [Solver](cm-class-five-j-pair-section.py)

| Cohort | Unary H(t) | Pair Q(t) | Signed differences Q(t²) |
| --- | ---: | ---: | ---: |
| Ordinary small controls | 0/96 | 0/96 | 0/96 |
| Historical RSA controls | 0/28 | 0/28 | 0/28 |
| Independent size-matched controls | 0/28 | 0/28 | 0/28 |
| Corrected challenges | 0/28 | 0/28 | 0/28 |

The class group of order five acts on the five elliptic j-values by rotations of a pentagon. Complex conjugation acts by a reflection. At primes unramified in the splitting field where the polynomial roots remain distinct, a rational root corresponds to a fixed point of Frobenius on the marked values. [Sutherland, *The Hilbert class polynomial*](https://math.mit.edu/classes/18.783/2013/LectureNotes20.pdf)

The five sides form one Galois orbit and the five diagonals form a second. The subgroup fixing an edge is the same reflection subgroup that fixes its opposite vertex. An inert Frobenius fixes one original vertex and two unordered pairs. Both pairs are transposed by Frobenius, so their nonzero directed differences square to nonsquares in the residue field. A nonidentity rotation fixes zero vertices and zero unordered pairs. The identity fixes all five vertices, all ten pairs and all twenty directed differences. Factoring the archived integer polynomials over the rationals after the run gave degrees 5 and 5 for Q and degrees 10 and 10 for Q(t²) at each of the nine discriminants.

For a uniform independent scalar address at a good prime r, the unordered-pair section therefore gives exactly twice the unary hit probability whenever unary roots exist. A scalar from any tensor power in this same splitting field can have a rational orbit value at a nonidentity rotation only when its stabilizer contains the normal cyclic subgroup of order five. Such a scalar lies in its fixed quadratic field. This argument concerns scalar orbits in this specific five-j family. The experiment used a deterministic pair of windows, so their observed hit rate need not equal the uniform-address probability.
