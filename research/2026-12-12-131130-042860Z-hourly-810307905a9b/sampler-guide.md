# Uniform factored intervals and positive quadratic readings

Use Python 3 and python-flint. The sampler uses FLINT only for certified primality. It implements the elementary trial-division fallback in the paper. By default the random choices come from the operating system. The checker passes fixed seeded generators for reproducibility.

From this directory:

~~~python
from sampler import factored_interval, positive_reading

x, prime_factors = factored_interval(2**36, 2**23)
w, j, complete_factors, smaller_operand = positive_reading(2**20, 1, 16)
~~~

The first interval is inclusive from A through A+H. The second call uses an integer dyadic-band lower bound X and numerator and denominator of the shell width. It returns a uniformly sampled eligible pair and the smaller operand of a uniformly chosen eligible factor pair. The generator also checks finite empty-shell exceptions. Both routines can have long individual branches. The cost proved in the manuscript is an expectation.

Run the complete finite replay and compare its output with the frozen JSON.

~~~sh
python3 -B check.py > new-results.json
cmp new-results.json results.json
~~~

The initial 100-offset cutoff in the reference small-case selection would have sent the X=2²⁰ executable check through exhaustive enumeration. Before completing that first run we set its cutoff to 40 and reran from the frozen protocol and seeds. The probability laws, rectangle, thinning probability and fixture choices are unchanged. At Pη≥40 and P≥100 the constructive legal subrectangle is nonempty. Neither finite run measures the asymptotic rare-branch probability.
