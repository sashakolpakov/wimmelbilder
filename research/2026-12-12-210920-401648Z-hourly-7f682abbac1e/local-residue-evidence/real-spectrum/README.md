# Real cyclic resolvent controls

Run `python3 -B check.py > replay.json` using python-flint, then compare with `results.json`. The author used `/Users/sasha/.venvs/global/bin/python3`. Two fresh final executions matched byte for byte. Inventory: protocol.md, check.py, results.json, README.md and manifest.json; exclude scratch output.

All 48 Arb full-grid versus direct-band comparisons passed at requested errors 2^-16 and 2^-40. The band routine constructs just its boundary ranges, rather than scanning the grid. Five independent exact rational inversions at n=3,5,7,9,15 agreed with the full spectral balls. Their reduced denominator bit lengths were respectively 41,286,1095,3100,23736, and all denominators were coprime to n.

For odd n,k and M=2nk, `(zeta_j-1)^M=-(2 sin(pi j/n))^M`, so the spectral mean is the positive average of `n/(n+(2sin(pi j/n))^M)`. On the half interval, concavity gives `abs(log(2sin(pi x))) >= 2 abs(x-1/6)`: above 1/6 compare with the chord to 1/2, and below it use the tangent at 1/6. Reflection handles the other half. Consequently excluding a radius `ceil((b+2 bitlen(n)+8)/(4k))` around each sixth-point threshold bounds the omitted mean error by less than 2^-b. The retained number is O(1+(b+log n)/k). Certified evaluation requires polynomial work in b, log n and log k per retained term; this is a real, not an n-adic, contraction.

At k=n squared, oddness of n puts each nonzero grid point at distance at least 1/(6n) from a threshold. Therefore the error from the step mean `(1+2 floor(n/6))/n` is at most `n exp(-2n^2/3) <= exp(-n^2/2)` for n>=3.

The denominator assertion here is for M=2n cubed. At a native p^e exactly dividing n, separate the roots of unity of p-power order from all others. In the former set, `v_p(zeta-1)>=1/phi(p^e)`, so each spectral weight is 1 plus an error of valuation at least `M/phi(p^e)-e >= e`. In the latter set zeta-1 is a unit, and each weight has valuation e. The first set has p^e members. Both sets are Galois stable, and dividing their rational traces by n shows the constant coefficient is p-integral. Hence its reduced denominator is coprime to n.

The step mean is not an integer and its reduced denominator divides n, so it cannot equal that constant coefficient. Rational separation gives a reduced denominator at least `exp(n^2/2)/n`, hence a quadratic lower bound on its output bit length. The exact small branch pays the expanded integer polynomial and rational-inverse sizes and is not offered as a binary-size exact evaluator.

No native residue, native spacing, or factor is extracted by the real band routine. The reference exact branch only grades the real contraction and denominator statement on its registered small inputs.
