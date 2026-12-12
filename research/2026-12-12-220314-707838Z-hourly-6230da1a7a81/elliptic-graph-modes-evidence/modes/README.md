# Frobenius tensor tests over specified finite fields

Run the following from this directory with Python and python-flint. The output is deterministic.

    python3 -B check.py | cmp - results.json

The registration fixes the candidate curve menu and ordering. Each of its four small prime fields supplied one ordinary curve over the quadratic extension with nonbase \(j\), its actual conjugate curve, and one pair of ordinary base curves with distinct quadratic Frobenius fields. The JSON records the base prime \(r\), the nonsquare used in the extension, both Weierstrass models, their \(j\)-invariants, and the directly counted extension traces. A field element encoded by \(u+rv\) denotes \(u+v\sqrt{\nu}\) with \(0\le u,v<r\).

For \(Q=r^2\), the representative of the \(a\)-th constituent at tensor degree \(k\) is \(Q^{(k-a)/2}\operatorname{Sym}^a M\), where \(M\) is the integer companion with determinant \(Q\). The program compares characteristic polynomials of these actual matrices. It independently compares direct intertwiner nullities at the smaller degrees. The full-tensor branch forms its own Kronecker matrices and uses the gcd of squarefree layers of their characteristic polynomials, counting shared roots with the product of their multiplicities. These companions model the semisimple Frobenius eigenspaces in characteristic zero.

All eight pairs and all tested degrees one through seven are retained. The prime used for the finite-field arithmetic is supplied to this forward grader. The tests establish finite instances of the mode identities. Extracting such an invariant over an unfactored composite is a separate computational problem.
