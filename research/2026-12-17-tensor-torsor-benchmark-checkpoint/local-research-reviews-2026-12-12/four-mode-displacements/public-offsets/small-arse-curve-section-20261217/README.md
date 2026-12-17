# Generated Small ARSE curve and section fixtures

These are fresh synthetic inputs, not numbered historical ARSE instances. The solver input is [public-inputs.json](public-inputs.json). It contains two 16-digit calibration moduli, two 50-digit challenge moduli and one 100-digit challenge modulus. Each modulus is a product of distinct primes of equal decimal width, with the larger prime at most twice the smaller. The five moduli are pairwise coprime.

The separate `grading-private.json` contains the generation factors. Its exact bytes are committed by SHA-256 in the public manifest. Solvers read the public manifest only. The generation factors remain withheld from the solving agent until grading. Read-only file permissions protect against accidental overwrites; they do not provide access isolation between agents using the same macOS account.

[generate.py](generate.py) samples fresh uniform odd candidates of the required width using Python's `secrets.randbelow`, rejects composites, and rejects pairs that fail the recorded size and balance conditions. It uses python-flint 0.9.0 with FLINT 3.6.0. `flint.fmpz.is_prime` invokes a proved primality decision, as specified by [FLINT's documentation](https://flintlib.org/doc/fmpz/fmpz_is_prime.html). Standalone primality certificates are not retained. Each accepted prime was checked again after generation and again during independent verification of the serialized files.

The public manifest records the generation method, implementation versions, generator hash and an individual hash of each canonical decimal modulus. The input hash uses ASCII without a trailing newline. [generation-receipt.json](generation-receipt.json) commits both output files and records the completed size, primality, product and coprimality checks. The generator refuses to overwrite any existing generation artifact. Running it in a fresh output directory produces a new random set.

The initial public manifest SHA-256 is `86bcdd0f74f37241e988e3c41d470edd02fbab2bde1a2ad51c44e8c667ca94cf`. The grading-file SHA-256 is `33ee867bdef69fcd7f82fe3a3429366a0ad4390054193856eaa7f79b61864474`.

No remote campaign or worker was changed. Solver results are to be graded separately against the committed input and grading files, using exact division and multiplication for any reported divisor.
