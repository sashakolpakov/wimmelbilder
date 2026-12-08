# One constant coefficient for all odd inputs

The idempotent coefficient interface can be used without a naming table or a squarefree-input promise. On every odd integer with at least two distinct prime factors, a uniform unit gives a proper factor with probability at least one half if one constant coefficient is supplied at \(O(\log N)\) dyadic precision. This is a complete reduction to an exact coefficient evaluator; it does not provide that evaluator at the required cost.

For odd \(N\), define the public polynomials and 2-adic quotient
\[
 P_u=\sum_{y\bmod N}X^{uy^2},\qquad
 R_u=P_uP_1^{-1},\qquad E_u=(1-R_u)/2
 \quad\text{in }\mathbb Z_2[X]/(X^N-1),
\]
where \(u\) is a unit modulo \(N\). The [quotient identities](dyadic-group-ring-involutions-and-coefficient-cost.md) give \(P_1\equiv1\bmod2\), \(R_u^2=1\), and \(E_u^2=E_u\). These identities hold for every odd \(N\), including repeated prime factors. The source requested here returns only \([X^0]E_u\bmod2^k\), exactly, for the supplied \(N,u,k\).

## The rational constant coefficient

Write \(N=\prod_{i=1}^r p_i^{e_i}\) for the proof. The complex Fourier calculation below concerns the same rational coefficient as the 2-adic quotient: every Fourier value of \(P_1\) is nonzero, so \(P_1\) is invertible in the rational group algebra. Its multiplication matrix is the identity modulo two, so its determinant is odd and the rational inverse is 2-adically integral. Uniqueness identifies that inverse with the one used above.

At a frequency with reduced denominator \(m\mid N\), the quotient has value \((u/m)\). Averaging over all frequencies extracts its constant coefficient. CRT separates this average into the independent prime-power coordinates. If \(\chi_p(u)=1\), the local average is one. If \(\chi_p(u)=-1\), it is
\[
 c_{p,e}=\frac{S_{p,e}}{p^e},\qquad
 S_{p,e}=\sum_{j=0}^{e}(-1)^j\varphi(p^j)
        =\frac{2+(p-1)(-p)^e}{p+1}.                         \tag{1}
\]
There are \(\varphi(p^j)\) characters of exact order \(p^j\), which proves the sum. The geometric-series identity proves its closed form. In particular
\[
 S_{p,e}\equiv2\pmod p,\qquad 0<|S_{p,e}|<p^e.
\]
The congruence proves nonvanishing. The strict size bound follows because the signed average contains both a positive weight at \(j=0\) and a negative weight at \(j=1\); the total of all weights is \(p^e\).

For the negative-sign set \(T=\{p:\chi_p(u)=-1\}\), it follows that
\[
 c=[X^0]R_u=\prod_{p\in T}c_{p,e_p},\qquad
                  [X^0]E_u=(1-c)/2.                     \tag{2}
\]
The empty product is one. All local numerators and denominators are odd, so the last expression is 2-adically integral. Let \(c=a/d\) in lowest terms with \(d>0\). Its denominator divides \(D_T=\prod_{p\in T}p^{e_p}\), and \(|a|\le N\), \(d\le N\). If \(T\) is nonempty and proper, then
\[
                         1<d\mid D_T<N.                 \tag{3}
\]
Cross-cancellation between different prime-power factors in (1) is allowed. Nevertheless \(c\ne0\) and \(|c|<1\), so its reduced denominator cannot be one. This size argument is needed for repeated prime factors; one must not assume that the reduced denominator equals \(D_T\).

## Exact reconstruction and success probability

Choose a power of two \(M=2^k>2N^2\), so \(k=O(\log N)\). The supplied coefficient gives
\[
                      c\equiv1-2[X^0]E_u\pmod M.
\]
Signed rational reconstruction recovers its unique reduced fraction with \(|a|\le N\), \(1\le d\le N\). Uniqueness follows because the nonzero cross-difference of two such fractions has absolute value at most \(2N^2<M\), while their equal residues would make it a multiple of \(M\). Denominators divide odd \(N\), so they are units modulo \(M\).

For completeness, if \(v\in[0,M)\) is the residue, the true fraction obeys \(vd-jM=a\). The integers \(j,d\) are coprime, and
\[
 \left|v/M-j/d\right|=|a|/(Md)<1/(2d^2).
\]
Thus \(j/d\) is a continued-fraction convergent of \(v/M\); the case \(a=0\), if included in a general reconstruction routine, is handled directly. Enumerating the convergents and checking the exact bounds and residue costs polynomial bit work. Compute \(g=\gcd(d,N)\) and accept only \(1<g<N\). Equation (3) guarantees this outcome for every nonempty proper \(T\).

For a uniform unit \(u\), the \(r\) local Legendre signs are independent uniform signs, even when the exponents \(e_i\) vary. Hence for \(r\ge2\),
\[
 \Pr(\varnothing\ne T\ne\{p_1,\ldots,p_r\})
                  =1-2^{1-r}\ge1/2.                     \tag{4}
\]
The all-negative event can also return a split after cancellation, but is not needed for the bound. No local signs are queried by the receiver.

Unit sampling is paid. Draw uniform residues and compute their gcd with \(N\); return a proper gcd immediately, reject zero, and use a unit otherwise. Conditional on reaching the coefficient call, the unit is uniform. Even if proper gcds were merely rejected, the expected number of draws is polynomial in \(\log N\): ordering the distinct primes gives \(\varphi(N)/N\ge1/(r+1)\). Each draw and gcd has polynomial bit cost. Independent trials need at most two coefficient calls in expectation by (4).

## The full conditional runtime statement

Suppose an exact evaluator of this single coefficient has uniform expected bit cost
\[
 \exp\!\left(O((\log N)^{1/4}(\log\log N)^{3/4})\right)
\]
for every odd \(N\), every unit \(u\), and the precision \(k=O(\log N)\) just specified, including unsuccessful trials. Then the trial procedure gives the same expected bound for a split whenever \(N\) has at least two distinct prime factors. Removing powers of two, exact perfect-power detection, primality testing, and recursion give a complete classical factoring algorithm on every integer input. These preprocessing steps have polynomial bit cost, and at most \(O(\log N)\) recursive factor tasks multiply the bound by only a polynomial in \(\log N\). Each reported split is verified by integer division.

The [fixed-fixture checker](check-odd-input-constant-coefficient.py) constructs the inverse of \(P_1\) by dense cyclic Newton iteration and obtains the actual quotient constant independently of (1). It compares that constant with the prime-power formula and signed rational reconstruction for all 282 units across seven small inputs, including repeated prime factors and cross-cancellation. The [saved results](odd-input-constant-coefficient-check-2026-12-07.json) also check the exact count of nonempty proper sign patterns. These are finite identity checks, not a fast source.

The available dense Newton recurrence still processes \(N\) coefficient positions. The source assumption is therefore unproved. This reduction removes the good-table, orientation and squarefree promises from the coefficient target; it does not establish the requested all-input \(L_N[1/4,O(1)]\) runtime.
