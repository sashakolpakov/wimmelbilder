# Two common-torsion offset controls

Run the two Python 3 standard-library programs from this directory.

```sh
python3 -B check.py
python3 -B quadratic_check.py
```

The first output is results.json. Its public search tries the four prescribed odd moduli, requires both offset denominators to be units and normalizes the dual derivative by integer division modulo n². The search uses the known native primes only to grade the first qualifying differential gcd and select a witness meeting the prescribed order condition.

The second output is quadratic-results.json. Its fixture constructor deliberately uses the known primes 101 and 109 to select a curve, an order-101 point and a public abscissa. The extraction function calc receives only n,A,B,t,T and works in the free algebra Y²=t³+At+B. Its result uses the gcd of n with both coordinates of the computed difference. This is a conditional example with supplied torsion data. The finite checks do not measure how often such torsion data occur on unknown inputs. Both suites use unoptimized elementary division-polynomial recurrences with exact integer arithmetic.
