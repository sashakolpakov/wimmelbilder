# Independent review of short elliptic relations

I read the final 11,791-byte manuscript `short-elliptic-relations-in-weighted-multinomial-tensor-powers.md`, SHA-256 `d365890b93d82b5d768129b5a5ae0a005e16ac2240d18277bc9c84ef25dca349`. Its proof, scope and registered finite claims pass.

A pair of unequal local orders with small minimum gives an immediate short witness. In the remaining case, reducing the integer flows on a spanning tree by their common local edge orders preserves both local sums and the zero coefficient total. Large component totals then force two opposite, large coordinates in different components. Conditioning on the other counts preserves two independent binomial laws; it does not condition on the large-coordinate event. Each prime's identity condition restricts one coordinate difference to a single residue. Unimodality, a mode within one of the mean and the disjoint blocks of preceding masses give the stated bound for the two tails. The union over prime sites and unordered pairs yields the stated short-vector radius and finite search size.

For a fixed nonzero count difference and independent Haar points in the prescribed local cosets, the image of the bank's product group is the subgroup of multiples of the gcd of the differences. A uniformly selected subset of coordinates gives a nonzero sum with conditional probability at least one half. The difference of identically distributed binomials on that subset has a symmetric unimodal mass function; its nonzero multiples of r carry mass at most 1/r. The group torsion bound and cyclic-factor projection then give the claimed reciprocal-order estimate, with no independence assumption between the two native banks. Postselection of weights based on their hidden positions would change the hypothesis.

I reviewed the three test programs, including the certified real-ball comparisons, weighted count generation, gcd-checked elliptic addition, and separate known-prime terminal grading. The short relation that returned 79 is a planted numerical example. The number of pairs that exposed an intermediate gcd must not be used as the number of asymmetric terminal identities. All three programs reproduced the registered outputs byte for byte with the shared python-flint environment.

* `check.py` gave `588ae943f932d836c29c7d033bdfe7828f3d5303272d3ff103cd7f920c93217b`.
* `binary_check.py` gave `af6c2a77c204d6ad2165da8634faf979b645df4c42daa1e7172821787c9662a9`.
* `elliptic_check.py` gave `0e2b8f8412fc6f6eb607ac3204abe226b7c90bc38d5c9df643a24a1e33c4bd40`.
