# Compact period and exact correlation

For odd distinct primes N=pq, define the compactly represented periodic signal u(x)=1 if gcd(x,N)=1 and 0 otherwise. One point is computed using only N and x and polynomial bit work, without constructing its N-entry period. Its minimum period is N: if a period d is not divisible by one prime factor r, the Chinese remainder theorem lets us choose x divisible by r while both residues of x+d are nonzero, contradicting periodicity. Thus both p and q divide any period. This compact evaluation is not an efficient representation of the complete spectrum.

Define the exact circular correlation C(t)=sum_{x=0}^{N-1} u(x)u(x+t). By CRT, modulo each factor r in {p,q}, the conditions exclude residue 0 and -t. There are r-1 allowed residues when r divides t, and r-2 otherwise. Therefore C(t) is the product of those two counts. This formula uses p and q and is an oracle comparison, not a way to compute the count from N alone.

At t=1, C(1)=(p-2)(q-2)=N-2(p+q)+4. Thus exact C(1) directly yields p+q=(N+4-C(1))/2, then the factors via the quadratic discriminant. Conversely, knowing the factors makes C(1) easy to compute. For odd semiprimes the exact-correlation task is therefore equivalent to factoring up to polynomial bit operations. This is a concrete information target, not a new factoring algorithm.

The executable computes C(1) directly by enumerating the full period with public N, then recovers factors; it compares against the formula using the known experimental factors. The direct computation takes N sample evaluations, exponential in input bit length. The other test computes gcd(t,N) for proposed shifts; it produces a factor when a chosen t is a nontrivial multiple of p or q, but does not explain how to choose such a t cheaply. Passing p or q as a candidate is an oracle demonstration, not factor discovery. No improvement in the exponent follows.

```sh
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python local-research/src/compact_period_experiment.py --p 101 --q 113
PYTHONPATH=local-research/src:local-research/benchmarks var/local-research/venv/bin/python -m unittest discover -s local-research/tests -p 'test_compact_period_experiment.py'
```

For this input N=11413, C(1)=10989, giving p+q=214 and factors 101,113. Direct counting performs 11413 samples. The script skips full counting above a fixed bound; p and q are known only to produce and validate test cases and the oracle formula.

A meaningful research question is whether C(1), or some other publicly computable statistic with a rigorously useful success rate, can be obtained much faster from N without smuggling in the factors. Any approximate or randomized method must account for the precision needed to recover an exact integer, sample cost, failed attempts, and end-to-end complexity. This equivalence alone supplies no reason to expect such a method exists.
