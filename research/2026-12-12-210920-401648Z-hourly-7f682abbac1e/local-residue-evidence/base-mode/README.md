# One base-ring coordinate and a native Laurent residue

Use Python 3 with python-flint. Running `python3 -B check.py` reproduces `results.json` exactly. The test has two separate inputs and roles.

The direct system solver takes only n. It builds n minus the Mth power of the cyclic difference modulo n² by binary powering, chooses integer representatives of the n cyclic coefficients, and solves a dense order-n rational system. The right-hand side for each address uses ordinary integer powers of a and an indicator of odd cyclic indices. The program provides several independent columns at once to share the same coefficient matrix. It checks that each rational zeroth coordinate has a unit denominator before reducing it modulo n. A separate delta column lets the program check the specialized differential at a=1 in the same batch.

The reference computation uses each supplied native prime. It forms both polynomials of the translated rational differential in full, cancels their gcd, and divides the power series to recover the coefficient of u to the power −1. At a=1 the second summand of the specialized differential vanishes, producing a different value from the sign formula. The code checks all 155 such native occurrences explicitly. It also checks 32 nonconfluent native addresses with a^n=1.

In total 372 unit addresses give 724 native full-polynomial comparisons and 224 proper gcd results, 85 total gcd results, and 63 unit gcd results for the sign coordinate. Both raw and corrected coordinates are 21 on input n=35, a=2, exposing 7 through an ordinary gcd. At a=6 the sign coordinate is 20; the specialized differential gives 13.

These are exact finite computations with dimension numerical in n. The controls establish neither a succinct system solver nor a running-time improvement for factoring. The work was registered for discussion before any subsequent archival decision.
