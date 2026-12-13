# Translated quadratic divisor-lattice evidence

Run `/Users/sasha/.venvs/global/bin/python3 -B check.py` here. The only external dependency is python-flint. Two fresh runs produced byte-identical `results.json`, SHA-256 `212e911837f083e8589d7f511a18e5667d0fc310aacffaa5b3dc93716da82030`.

The six distinct-prime fixtures are 15,21,35,55,77,143. All 18 Smith checks, 72 projection cases and 346 exact Fourier-mode checks pass. The code enumerates 12,596 signed minimal rectangles and checks their count n*phi(n)/2. At 15 and21, 133,284 integer vectors of squared norm at most4 are exhausted; no other nonzero kernel vectors occur.

The row/column map has rank p+q-1 and all nonzero Smith factors1. The full two-fiber principal-divisor map has the same rank and nonzero Smith factors1 repeated p+q-2 followed by2. Its two infinity rows do not change these nonzero invariants. The anchored rectangle basis is primitive and has rank (p-1)(q-1). The integer anchor projection is distinct from the rational orthogonal projection; the latter has row-plus-column orthogonal complement and Fourier support on the two axes. The projector is computed only with reference factors.

`vector.py` is the public routine. It receives n and a sparse integer vector only. It first combines equal addresses modulo n. A nonzero total coefficient proves nonzero infinity divisor. Otherwise it selects a positive address a and computes gcd(n,a-b) for negative addresses b. Any proper gcd is verified. If all are units, the selected row has positive total at every native prime, proving the vector is not a divisor relation. This uses that the odd-cycle map r_i -> r_i+r_(i-1) is injective over the integers. A zero vector is reported separately. The work is linear in the supplied support count, apart from sorting and integer arithmetic.

The public routine made 13,016 calls: 12,956 verified factors, 48 valid no-relation certificates and 12 zero vectors. Every one of the 192 seeded longer nonzero relations yielded a factor. Arbitrary nonrelations can also reveal a factor; this is a valid successful exit, not a claim that every factor-producing vector is a relation. The +/-n coefficient control remains a nonrelation, explicitly guarding the distinction between integral divisors and coefficients reduced in the residue field.

The initial failed run was a reference-grader iterator-consumption bug, documented in `first-run-note.md`. It was corrected without changing the public algorithm, mathematical assertions, fixtures or seed.

Scope: the basis, CRT coordinates, projector, and supplied true relations are produced with known factors for grading. This suite does not construct the relation lattice or a shortest vector from an unfactored n. It verifies the arithmetic consequence of receiving a written vector and the claimed integer geometry at known fixtures.

Public-clear archive inventory: `protocol.md`, `vector.py`, `check.py`, `results.json`, `first-run-note.md`, `README.md`, and `manifest.json`. The duplicate local replay JSON is not needed.
