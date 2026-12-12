# Independent exact controls for coherent binomial and ridge sampling

Run both commands from this directory using Python 3 with its standard library.

```sh
python3 -B check.py | cmp - results.json
python3 -B ridge_check.py | cmp - ridge-results.json
```

The protocols record the fixtures and tests. Both scripts use exact rational real and imaginary parts. The first reconstructs binomial suffix Gram matrices, the proposal CDF and the accepted law under two superlevel-interval policies. It grades 308 positive-law tensor sites across those policies, including sites with zero probability. Twelve additional geometric-sum checks use a 104-bit endpoint. The full non-torsion examples have short explicitly enumerable supports.

The second reconstructs the regularized independent-arm proposal and verifies the retained physical joint at all 29 cells of the four positive profiles. One additional profile has zero normalizer. The coefficient-uniform check tests all 34 subsets of the first arms. It certifies positive semidefiniteness by 162 exact principal minors, which tests the inequality simultaneously for every complex coefficient vector, including vectors with components in a singular Gram kernel. The tiny positive target in the near-singular profile is 1/3940649673949184. The programs exercise conditional laws and finite algebraic inequalities. The analytical bit-cost and arbitrary-degree statements are proved in the accompanying manuscript.
