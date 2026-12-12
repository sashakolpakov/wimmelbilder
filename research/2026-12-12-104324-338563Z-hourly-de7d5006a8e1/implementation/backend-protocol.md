# Optional backend control, declared before execution

After the standard-library suite passed, compare the optional Arb backend
against the exact rational backend on identical seeded entropy. Use odd
n in {9,15,35,77}, all bandwidths in {2,min(3,n),n-1}, eight noise draws
per pair; then n=35,g=2,h in {1,3},D in {2,5}, sixteen joint draws each.
Require exact same returned values. Compare the scripted lazy accept and
reject decisions from check.py with the same two dyadic uniforms. Record
python-flint version. This checks installed API behavior and finite
agreement, not a new asymptotic claim for FLINT or a substitute for its
certified ball-arithmetic specification.

Also exercise unbalanced promised n=3*101,g with sign (+,-), and
n=101*3 with the opposite sign orientation, h in {1,3},D=q. Use 16 draws
per case under the rational backend. These are fixed small test inputs;
no factors are supplied to the sampler.
