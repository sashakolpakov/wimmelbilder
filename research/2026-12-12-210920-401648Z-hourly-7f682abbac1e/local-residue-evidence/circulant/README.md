# Native Fitting projectors in a public cyclic system

Use Python 3 and python-flint. Running `python3 -B check.py` reproduces `results.json` exactly.

The first operation accepts n alone. It forms the public cyclic operator modulo n², lifts the n by n coefficient matrix to ordinary integers, and uses a rational solve against n times the coordinate at the identity. Every denominator must be coprime to n. The program reduces the resulting projection coefficients modulo n before accessing the independent grading factorization. The inputs include six distinct-prime semiprimes and four inputs with repeated factors. In all six semiprimes the inverse constant coefficient yields the sum of the two primes. Separately, the program compares weighted coordinates at all eligible unit addresses and checks 78 direct integer resultant valuations, including a case of extra valuation at the threshold.

The matrix dimension equals n. This dense finite construction does not implement an algorithm at the input-bit target. The original preregistration was for discussion, preceding any subsequent archival decision.
