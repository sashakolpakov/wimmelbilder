# Which tensor slices can return a divisor?

The fixed pair of elliptic curves returned a proper divisor from the modulus alone on three constructed inputs of 446, 893 and 1,344 bits. Both individual curve projections and the three scalar comparators missed all three. A broader exponent on the very same tensor recovered all three. The cross-ratio returned no divisor on 28 historical RSA controls, 28 hard RSA challenges, or the 96 independent generated controls. An exhaustive prime-field check explains the historical result for the full coefficient test at every regular scalar center.

## The section and its native order

Work in the seventh cyclotomic algebra with generator t. The quadratic abscissas of the nonzero pair on the curve v²=x(x²+7) are ±X, where X=t+t²+t⁴−t³−t⁵−t⁶. The three abscissas on v²=y³+y²−2y−1 are the conjugates of Y=t+t⁶. The automorphisms b:t↦t⁻¹ and a:t↦t² have orders two and three. For z=C+X+Y on a regular slice put W=z·ba(z)/(b(z)·a(z)). The solver used C=1 and evaluated W^N−s(W) for all six automorphisms s. A gcd of the six coefficients tests equality across the entire reduced algebra at a prime. A resultant with the seventh cyclotomic polynomial tests equality on any component. All rational denominators, section units and ramified primes have separate gcd checks.

The identities b(W)=1/W and W·a(W)·a²(W)=1 follow by cancellation. At a prime r of order six modulo seven the tensor is a field. Cubing Frobenius then acts by b, and the even powers give the cubic norm. The common order divides gcd(r³+1,r⁴+r²+1)=r²−r+1. At N=rq the target s=Frobenius^j accepts exactly when the order divides gcd(r²−r+1,q−r^(j−1)), with exponent j−1 reduced modulo six. Over the 22 such native primes among the solved inputs, all 132 comparisons agreed with this independent grade. The largest of these integer gcds was 49.

On the three separate controls, the generator selected prime q in the progression q=t(r²−r+1)+[r^a], using exponents a=1,2,3 and a seeded multiplier with half the bit length of r. Acceptance used primality alone. The grade reapplied PARI isprime to both factors. In the timings below, each number is the median of seven calls in alternating order and includes the coefficient and sheet tests.

| Product bits | Conjugation t↦t^j giving the factor | W^N against all six, CPU seconds | W^(N⁶−1) against 1, CPU seconds |
|---:|---:|---:|---:|
| 446 | 2 | 0.00355 | 0.01962 |
| 893 | 6 | 0.01745 | 0.10030 |
| 1,344 | 4 | 0.03670 | 0.20954 |

The full-order test includes any equality that holds on the whole native algebra. It also found two factors on the 96-case ordinary panel, where the conjugate test found none. Registering the six specified targets reduced the time on the structured inputs and narrowed coverage. [Frozen protocol](elliptic-sixth-cross-protocol.md) · [Exact divisions and native grades](elliptic-sixth-cross-grade.json)

## Exhausting the scalar centers on the solved RSA controls

Let A(C)=(C+X+Y)(C−X+a(Y)) and B(C)=(C−X+Y)(C+X+a(Y)). For a native prime r, let d=1,2,3,6 be its multiplicative order modulo seven. The element W=A/B has order dividing r−1, r+1, r²+r+1 or r²−r+1 respectively. Call this bound M. For a whole-algebra hit, s is the identity, inversion, a nonidentity cubic action, or inversion composed with that cubic action. The corresponding annihilators are N−1, N+1, N²+N+1 and N²−N+1, by the two norm identities. Reduce each annihilator by gcd with M. For degree six the sharper six Frobenius tests above suffice.

For each resulting g, expand A(C)^g−B(C)^g in the six cyclotomic basis elements over F_r[C]. A numerical center working on all sheets must annihilate all six coefficient polynomials. Their gcd was the constant 1 in every case at all **56 native primes** of the 28 solved RSA moduli. This excludes every regular scalar center for full-coefficient agreement in this pair of curves on these inputs. At inert primes it also exhausts the single-sheet test. At the other primes a match on only some sheets remains possible. The calculation uses the disclosed factors for diagnosis. [Independent polynomial calculation](elliptic-sixth-cross-centers.py) · [Every native-prime result](elliptic-sixth-cross-centers.json)

The next experiment will vary the relative coefficient of X as well as the center. Before another challenge sweep, the known-prime grade should identify a regular admissible slice and test whether the modulus-only selection rule finds it. On balanced inputs, a fixed infinite-order word and a fixed conjugate have a separate incidence bound of order log(P)/√P for independent primes in [P,2P], including individual components. The proof bounds small orders by integer norms and large orders by one congruence class of the other prime. [Fixed-word incidence proof](fixed-sextic-conjugate-endpoint-incidence.md)
