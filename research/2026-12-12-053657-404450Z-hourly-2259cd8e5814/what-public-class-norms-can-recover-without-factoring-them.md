# What public class norms can recover without factoring them

Two ways to use a bank of smaller integers in the prime-twist reduction admit exact tests using the integers themselves. The first compares modular square roots for every product of public leading norms that is an ordinary square. The second tries every prime appearing in supplied integers as a possible divisor of the order of a public class. On the archived twelve-input panel the square-root test split two inputs in fields where the earlier exponent test had failed. A separate exponent test made from 64 leading norms split one additional draw. All three draws concerned inputs already split by a different helper. Neither method currently has an all-input success bound at the quarter scale.

## Comparing all ordinary square products

Let the odd factoring input be \(N\), and suppose the bank supplies positive integers \(a_i\) and roots \(r_i^2=a_i\bmod N\), known up to global sign. First test \(\gcd(a_i,N)\). A proper gcd gives a factor immediately. The following calculation uses the native units. In the prime-twist construction these are leading norms of public odd-order class words. The unique odd half of every such word supplies its root using a principal ideal generator. The canonical half can be published when generating the public key because it depends only on that key. [Public halves and oriented conic returns](https://github.com/sashakolpakov/wimmelbilder/blob/d66f2421345c1a73267136f7bb793b53ad563760/research/2026-12-12-053048-138728Z-hourly-162747d1310a/public-odd-halves-and-oriented-conic-returns.md).

For the bank, compute the binary space
\[
 V=\{v\in\mathbb F_2^k: \prod_i a_i^{v_i}\text{ is an integer square}\}.
\]
For each basis vector use the ordinary nonnegative integer square root \(s_v\) and compute
\[
 z_v=\frac{\prod_i r_i^{v_i}}{s_v}\pmod N.
\]
The denominator is a native unit. The map \(v\mapsto[z_v]\) is a homomorphism to the roots of one modulo \(N\), taken modulo global sign. On adding two vectors the positions where both bits are one divide the numerator by \(r_i^2\) and the denominator by \(a_i\). Thus there is a mixed root anywhere in this entire space exactly when a basis test returns one. Its gcd with \(N\) after subtracting one gives a proper divisor.

To compute \(V\), refine the distinct input integers greater than one into pairwise coprime bases. Whenever two distinct bases \(a,b\) share \(g>1\), replace them by the distinct elements greater than one of \(g,a/g,b/g\). The product of the bases decreases by at least a factor of two, and every original input remains a product of the current bases. Consequently the number of refinements is bounded by the total input bit length. Recover the exponents by division. A base which is an exact square imposes no parity constraint. A nonsquare base contains a prime of odd valuation which divides no other base, and therefore imposes precisely one constraint that its total exponent be even. Binary elimination now gives all of \(V\). Products used to read a basis vector have at most the sum of the original integer bit lengths. This algorithm can also accept dependencies with negative integer exponents, since clearing the even exponent parts has no effect on the sign. Only the supplied norm support and the supplied roots enter this statement.

There is an ideal that realizes the ordinary square root. Let \(H_i\) represent the public classes, and let \(I_i\) represent known halves inducing \(r_i\). In a product of the \(H_i\) at the selected positions remove its rational content \(g\) by dividing the integral basis coordinates by their gcd. The remaining primitive ideal \(H\) has norm \(t^2=(s_v/g)^2\). Then
\[
                     J=H+tO,\qquad J^2=H.
\]
In a maximal quadratic order a primitive ideal uses at most one branch at a split prime, contains no inert ideal factor and has exponent at most one at a ramified prime. The square norm excludes the last case. At a chosen split branch of valuation \(2j\), taking the sum with \(tO\) leaves valuation \(j\); the opposite branch still has valuation zero. The same argument holds in the nonmaximal written orders of the all-input reduction when the norms are native units. Their conductor divides \(N\), so every ideal used here is locally the unit ideal at its conductor. The identity follows at the remaining primes in the maximal order. For the original target product, \(J^2=(1/g)\prod H_i^{v_i}\) induces the native root \(g\operatorname{Nm}(J)=s_v\). Its comparison to the independently known half \(\prod I_i^{v_i}\) gives exactly the sign above. [All-input prime-twist reduction](https://github.com/sashakolpakov/wimmelbilder/blob/4e5ae50e7ef8fe2121e57fe816f3f8592134dfa3/research/2026-12-12-053137-882182Z-hourly-18070c81e885/one-public-odd-order-relation-for-arbitrary-odd-composites.md).

The collaborating research thread supplied a single productive example in discriminant \(-41123\). For \(N=2419\), helper \(17\), the class of \([7,3,1469]\) squares to the odd class \([49,-25,213]\) of order three. Its unique odd half and the ordinary square root seven give \([z]=[1887]\); the two gcds are 41 and 59. This example motivated the full bank test. A collision between two reoriented **classes** can also be witnessed by reduction when their underlying rational norms have different square classes. The binary space above covers the ordinary integer-square comparisons.

## Testing the full prime support of supplied integers

Let \(h\) be a public odd-order class, let \(2^B>|G|\), and fix an odd exponent \(E\). Choose any finite list of positive integers from permitted public data. Put \(S\) equal to the odd part of their product, including the empty product one. The single exponent
\[
                            E S^B
\]
annihilates \(h\) exactly when every prime divisor of \(\operatorname{ord}(h^E)\) divides \(S\). Indeed no prime valuation of this order reaches \(B\). The exponent has at most \(1+\log_2 E+B\sum_i\log_2 s_i\) bits for the supplied integers \(s_i\). It realizes the most permissive single-key test obtainable by augmenting \(E\) with arbitrary powers of these primes, and it can be constructed without finding any of those primes. As all added factors are odd, the terminal of the original private class is the same as it would be after raising to any odd multiple of the exact order of the residual odd component, once the base exponent has been applied.

For a fixed list independent of a fresh public bank, raising every residual key to \(S^B\) kills its primary components supported on \(S\) and is an automorphism on the remaining components. A collision between two resulting keys gives an actual two-key relation on the originals with coefficients \(\pm E S^B\). If their common image has size \(m\), independent uniform public samples yield a collision with probability at least \(1-\exp[-k(k-1)/(2m)]\) for \(k\le m\), and certainty when \(k>m\). Independence is needed for this collision probability. The single-key support equivalence holds even for a list selected from the very key being tested.

There is an elementary check on the idea of acquiring a large missing order prime through canonical norm divisibility. In a fixed maximal order let \(s=|G_{\rm odd}|\), \(Y=\lfloor\sqrt{|\Delta|/3}\rfloor\), and let \(r\mid s\) be a fixed prime absent from \(E\). A uniform odd key has probability at most \(1/r\) of having order prime to \(r\). For each uniform odd word used as a norm source, the chance its leading norm is divisible by \(r\) is at most
\[
 \frac{1}{s}\sum_{j\le Y/r}\tau(rj)
       \le \frac{2Y(1+\log Y)}{sr}.
\]
There are at most \(\tau(a)\) ideals of norm \(a\), and an odd class contributes only its chosen reduced representative. Every fixed square iterate of the key has the uniform odd marginal. Even when all iterates and the target are dependent, the probability the norm-supported test passes is at most \(1/r+2kY(1+\log Y)/(sr)\) for a menu of \(k\) such words. This bound can exceed one. For shifted norms \(a+j\), a nonzero residue class adds \(2\sqrt{Y}/s\) to the per-word bound: count divisor pairs of product at most \(Y\) by putting the smaller coordinate \(d\le\sqrt Y\); for \(r\nmid d\) its partner has at most \(Y/(dr)+1\) choices and otherwise none. Zero residues retain the first estimate. The argument supplies neither a large order prime for every field nor a bound against finding a relation by combining independently oriented classes.

## Retrospective test on the matched panel

Fix the same 144 fields and single public key per field as in the spread-helper study. The inputs and the outcomes of the prior exponent test were known. The first design was recorded before forming any new inventories. It fixes \(a_j\) as the canonical leading term of \(h^{2^j}\) for \(0\le j<64\). In each field let \(S_0\) be the odd part of their product, and \(S_1\) the odd part of the product of every positive \(a_j-1,a_j,a_j+1\). Each row in the table tests \(E S^B\). Here \(E\) is the odd part of \(\mathrm{lcm}(1,\ldots,1000)\). [Fixed panel, comparison arm and proved residual orders](https://github.com/sashakolpakov/wimmelbilder/blob/2681a1d9a75e56fb64ffd077a3da1e33d033308b/research/2026-12-12-052621-436806Z-hourly-ebf2e85fd73c/spreading-a-fixed-odd-order-test-across-twelve-prime-helpers.md).

| Inventory \(S\) | Relations among 144 | Splitting draws | Distinct inputs split out of 12 |
|---|---:|---:|---:|
| 1 | 17 | 14 | 9 |
| \(E\) | 18 | 14 | 9 |
| \(S_0\) | 18 | 15 | 9 |
| \(S_1\) | 19 | 15 | 9 |
| \(E S_1\) | 19 | 15 | 9 |

Only two earlier misses yield any new relation. At \(N=259857296668243\), helper 97, the residual order is 1187 and norm support supplies it, giving factors 15788023 and 16459141. At \(N=16811179393341315443\), helper 73, the residual order is 61; saturating \(E\) or using the neighboring integers passes, and the private terminal gives no proper gcd. Table entries use the same original draws and increasingly expensive exponent inventories. Integer ideal arithmetic and PARI independently check the public norm ladders and annihilation tests. For efficient retrospective scoring both may use the proved element orders; the bit-cost bound for the independent prospective test charges the written exponent. No class-number prediction enters either score.

A second design, fixed after those comparisons and before computing dependencies and tags, tested all square dependencies in these same 64 norms per field. Each first half was derived from the previously stored sampling preimage at the preceding power of two. Further halves were the public predecessors. All 9,216 leading norms were native units. Five fields had a nonzero square-dependency space, each of dimension one. Two yielded mixed signs:

| \(N\) | Helper | Position \(j\) | Square norm \(a_j\) | Native ratio \(z\) | Factors |
|---:|---:|---:|---:|---:|---|
| 209477389952009 | 79 | 5 | 19766916 | 183978437543455 | 13738297 and 15247697 |
| 194371673179553 | 163 | 40 | 92871769 | 119287805257087 | 13809937 and 14074769 |

The previously certified orders of \(h^E\) were 460709 and 1399 in these two fields. Thus the square-root comparison genuinely succeeded in fields where that exponent failed. Different helpers already recovered both inputs in the original spread study. Neither the number of recovered inputs nor this retrospective selection measures the probability of finding such signs on general inputs.

The package includes both designs, the 144 field records for each comparison and two replay programs. With Python, SymPy, and PARI/GP installed, run each program with the extracted spread-helper package directory as its sole argument. Compare standard output to the corresponding JSON file. The exponent inventory design has SHA-256 prefix 40b746147dfa62ef and the subsequent square-product design has prefix e3f79f3693b024b7. [Exponent replay](replay_norms.py) · [Square-root replay](replay_parity.py) · [Exponent records](scores.json) · [Square-product records](parity.json).
