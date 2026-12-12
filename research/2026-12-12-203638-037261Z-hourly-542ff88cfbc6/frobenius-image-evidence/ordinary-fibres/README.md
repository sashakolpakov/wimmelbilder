# Ordinary fibre controls

Use Python with python-flint and run `python3 -B check.py`. The script selects nine ordinary finite-field curves and grades 36 prescribed fibres, retaining all 620 positions. It enumerates the nullspace for each trial degree and explicitly checks that an interpolating denominator is nonzero at every retained position. The input is a known prime field for each test.

At the 28 regular fibres over characteristics 11 through 31, the least rational degree was \((p-1)/2\). At all four characteristic-five fibres, pointwise fitting required degree three. A rational expression over the global projected function field with numerator and denominator degree at most two can have simultaneous zeros after specialization. The protocol discards any specialized denominator that vanishes, so its finite fitting constraint is stronger at these exceptional fibres. At seven, one position in each of the four fibres encountered an undefined intermediate affine addition. All four were recorded without fitting. The first run completed the arithmetic but encountered a JSON serialization error on a FLINT integer. Converting the coordinate entries to Python integers resolved the output error.

The finite calculation checks the lower bound at each evaluable fibre. The manuscript proves the upper bound in the function field, including at supersingular native primes.
