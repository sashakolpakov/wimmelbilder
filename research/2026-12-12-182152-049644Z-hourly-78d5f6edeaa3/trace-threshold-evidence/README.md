# Replaying the pooled threshold controls

Python 3.11 or later and python-flint 0.9 are sufficient on a POSIX host. Run from this directory.

    python3 -B check.py > first-replay.json
    cmp first-replay.json results.json
    python3 -B quadratic_check.py > second-replay.json
    cmp second-replay.json quadratic-results.json

The first registration is protocol.md. Its executable uses an integer polynomial in the symmetric trace and explicitly verifies the signed coordinates. The supplementary registration is quadratic-protocol.md. Its direct equation is a CRT monic quadratic with a separate linear native divisor ideal. Roots receive division, primality and signed-count checks. The BLAS-free searches and statistical fixtures use only integer arithmetic, exact fractions and a seeded Python pseudorandom generator. The standalone finite searches report failure when their registered caps are exhausted.

The independent pooled-OR fixture in quadratic_check.py supplies numerical coordinates and one OR bit to a separate decoder. The generator uses the known grading prime. The decoder has only n, the primes and the records. The suite does not create those low-threshold OR records from bare n. Native factors are absent from both lattice-search interfaces.
