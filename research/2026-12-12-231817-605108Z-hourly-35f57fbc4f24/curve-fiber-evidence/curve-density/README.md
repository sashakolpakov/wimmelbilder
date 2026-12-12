# Curve eliminants and diffuse fixed-level mass

These are registered exact discussion controls. Run `python3 -B check.py > replay.json` and compare to `results.json`; only the standard library is needed. The final run and a fresh replay are byte-identical. After the initial exploratory execution, the illustrative invalid-premise modulus was changed from 101 to 100 so it is literally r-1 for the prime r=101. No formula, registered family or successful population was changed; both final replays use 100.

The checker verifies six explicitly supplied resultants and integer Bezout identities, 726 integer-grid resultant evaluations, 991,392 literal (X,Y) tests, and 1,896 fixed-b populations over M=r-1 and r+1 for ten small primes. It also tests the degree-two root-class bound on fifteen prime powers. Zeros and 809 empty fixed-level events are retained. The resultants here have H linear in Y, so direct substitution independently verifies the Sylvester resultant; the suite is not an implementation of general multivariate elimination.

The proof check is as follows. Write R(X,Z)=Res_Y(F,H-Z)=sum R_i(Z)X^i, D=deg_X R>0, and suppose integer polynomials A_i satisfy sum A_i R_i=C!=0. Fix a prime power ell^e dividing M and a single integer b for the experiment. Let v=min_i v_ell(R_i(b)). It is finite because C is nonzero, and v<=v_ell(C).

If e>v, put k=ceil((e-v)/D). The roots of R(X,b)=0 modulo ell^e occupy at most D classes modulo ell^k. Otherwise choose D+1 roots in distinct such classes. Lagrange interpolation has denominator valuations at most D(k-1)<e-v. It would force every coefficient of ell^(-v)R(X,b) to be divisible by ell, contradicting the choice of v. This argument uses full coefficient content, including the constant coefficient.

If the original X marginal gives each class modulo ell^k mass at most ell^(-k)+eta/(2D), event mass at least eta implies ell^k<=2D/eta. Therefore

    M divides C * lcm(1,...,floor(2D/eta))^D.

Uniform integer intervals of cardinality at least 2D/eta satisfy this dispersion guard. A binomial of sufficiently large standard deviation also does: residue-class mass is at most 1/m+2 times its largest atom, by summation by parts and unimodality. Arbitrary dependence of Y on X is allowed. The unknown b must be fixed across the stated mass. No independence between the public polynomials and the input modulus is required for this pointwise implication.

The countercontrols record three indispensable hypotheses. A common polynomial factor of all R_i can support an entire diffuse branch: F=Y^2-X^2,H=Y-X,b=0 has resultant Z(Z+2X). Concentrating X at one root defeats dispersion. Allowing b to vary with X defeats the fixed-level premise. Finally F=Y-12X,H=Y at M=12 has full X mass and requires its integer Bezout constant 12; a rational Bezout identity cannot be treated as if its denominator were a unit.

The constructive invoice includes the resultant and integer Bezout certificate. Their usual polynomial-time computation is in expanded degree and coefficient height, not merely the bit length of an arbitrary compressed high-degree circuit. A supplied compact certificate must itself be verified at its stated cost. The elementary test families provide no all-input native reason for a fixed H-level to have high mass with diffuse X. They establish the conditional annihilator implication and exhibit its precise failure modes, not a quarter-time factoring algorithm.
