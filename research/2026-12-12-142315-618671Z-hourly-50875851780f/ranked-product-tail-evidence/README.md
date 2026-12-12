# Weighted cutoff triangle and signed-level checks

The standard-library solver reads one JSON object. It returns every ordered positive integer pair with product equal to n, weighted sum b*u+a*v at most F, and membership in the specified lattice. The matrix maps integer column vectors to the physical pair, after adding the offset. Its default is the identity with zero offset. The output reports how many parallel line levels were examined.

    printf '%s\n' '{"n":35,"a":1,"b":1,"F":12}' | python3 -B triangle_fiber.py

Replay from this directory using Python 3.9 or later.

    python3 -B check.py native-reference.json | cmp - results.json
    python3 -B solver_check.py | cmp - solver-results.json

The public native-reference.json is a byte-identical copy of balanced-relaxed.json from the earlier cutoff-secants investigation. It supplies factors and planted reference inputs only for validating the size of the upper shell. The triangle solver uses integer and rational arithmetic and takes no factors. The tests cover the weighted triangle and both tiny and large skew lattices. The general convex integer-feasibility algorithm and the approximate Gaussian sums discussed in the manuscript are outside the implementation.
