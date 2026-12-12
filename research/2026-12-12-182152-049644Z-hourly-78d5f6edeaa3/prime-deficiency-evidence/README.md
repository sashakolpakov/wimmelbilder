# Balanced-prime deficiency: exact evidence

Run with Python 3 (standard library only):

```sh
python3 -B check.py > replay.json
cmp results.json replay.json
```

The protocol distinguishes preceding exploratory checks from the new held-out census. All output is deterministic and exact. The local controls enumerate actual affine points on smooth cubic curves, rather than implementing Schoof's algorithm, and independently minimize coordinatewise absolute errors for the TV calculation. The conditional character controls include prime-power and multiple-conductor cases.

The 190,071 held-out prime pairs are the same native population in the two public-modulus tests, not twice as many independent pairs. They have 441 choices for the smaller prime and 431 for the larger prime. The earlier disclosed census has 53,799 pairs. For every product residue modulo 231 and 385 in the held-out census, the posterior trace maximum is below one half at both arms 7 and 11. Formula (1) consequently gives exactly zero improvement over fair-fill from those public residues. These are finite ensemble statements, not claims about every integer input.

The adversarial example uses genuine primes 1009 and 1013. The public cubic correction lowers average orientation-TV loss under a uniform trace prior but raises the loss on that particular input from 2/5 to 3/5. Known native primes are only used in the census and grading; the cubic correction takes public d, c, ell.

The checker does not prove the prime-distribution theorem and does not implement an arbitrary full-input factoring algorithm. The manuscript separately quotes the effective prime-AP theorem with its exceptional term, and derives the cancellation before transferring the average bounded loss. The registered artifacts and final review receipts are public-clear for the approved checkpoint.
