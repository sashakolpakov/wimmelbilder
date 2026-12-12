# Hasse logarithmic-derivative acquisition check

Discussion-only, registered before code/run on 2026-12-12. No manuscript or
publication is requested. The archive already proves Lucas cancellation;
these controls grade its reduced denominator and evaluation hazards.

For n in 35,45,75,77,125,143,221,323,343,437,667,899,1517, construct exactly
D_m(z)=sum binom(m,k)^2 z^k for m=(n-1)/2. Reference trial factors are used
only to grade reductions. At every native prime p, polynomial gcd cancellation
of D_m'/D_m must leave exactly denominator D_{(p-1)/2} and its derivative.
Verify native squarefreeness and denominator degree (p-1)/2. Record orders
of zero of D_m and D_m' at -1 and the native finite value or pole.

For each n compare the first d+1 coefficients and the first d logarithmic
coefficients at zero with the universal rational series
sum (binom(2k,k)/4^k)^2 z^k, where d=min(16,leastprime(n)-1).
All rational denominators involved must be units. Record the first failed
integer denominator in the elementary binomial recurrence; its gcd may
already factor the input, but no fast algorithm for reaching it is inferred.
Use only exact standard-library integers and fractions. Save deterministic
JSON and a byte-identical replay. No runtime lower bound or quarter-time
Hasse evaluator is claimed.
