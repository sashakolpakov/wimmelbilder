# Hidden evaluations and transverse coefficient marks

The standalone Python 3 sampler takes an odd integer, a positive row count, and at most one predetermined mark per marked row. In the conditioned quadratic experiment every row has a monic polynomial X²+AX+B and the bank has one hidden unit parent U. The output contains representatives of all f(U) and the requested aA+bB marks. Each a−b must be a unit modulo n. Row indices start at zero. Default randomness comes from the OS.

```sh
python3 transverse_bank.py 221 32 --mark 0 1 0 --mark 3 0 1 --mark 8 2 1
python3 -B check.py
```

The output field `certified_fractional_bits` is a lower bound on b such that the joint total-variation distance from the requested marginal is at most 2⁻ᵇ. A value of zero gives the universal bound of one; the sharper estimates in the accompanying paper can still apply. The guarantee uses the numerical difference between the total number of rows and the number of marked rows. Keeping two independent marks on a single row changes the requested marginal.

The sampler uses exact integer arithmetic. It removes prime powers of base at most max(8,4h) by trial division and draws the real shared parent and coefficients there. On the remainder it uses the reference distribution of the proof. It draws each zero flag by trial-dividing a *random gcd*. For a prime p dividing this remainder, the gcd contains p with probability 1/p; testing bases through its largest prime divisor costs at most a constant times the sum of its distinct prime bases in trial steps, plus the time for their multiplicities. Thus the number of these steps is polynomial in the input length in expectation. A single draw can take longer. The numerical sampler and its probability bound require no factorization or radical as input.

The 256-bit example in `large-draw.json` uses n=2²⁵⁵+45, h=128 and 32 marks. `check.py` reconstructs the example and checks its byte digest. The finite checks and their declared comparisons are in `protocol.md`.
