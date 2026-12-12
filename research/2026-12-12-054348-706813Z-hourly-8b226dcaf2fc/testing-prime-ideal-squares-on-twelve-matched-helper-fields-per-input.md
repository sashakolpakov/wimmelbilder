# Testing prime ideal squares on twelve matched helper fields per input

Can choosing an ideal with a known prime norm produce a usable relation on its square? On a fixed panel of 144 imaginary quadratic fields, one small split prime ideal per field gave eight relations for the prescribed odd exponent. Four returned mixed involutions and verified factorizations, two at 48 bits and two at 64 bits. Testing the square of the previously drawn uniform class produced four splitting draws on three inputs. The earlier uniform odd-key test had already recovered all four inputs split by the new prime-square test. Finding a relation with sufficient probability for arbitrary factoring inputs remains open.

## Sampling and reading a relation

In a field of fundamental discriminant \(D<0\) from the prime-twist panel for the odd semiprime \(N\), put
\[
 U=\left\lfloor\left((|D|-1)/4\right)^{1/4}\right\rfloor .
\]
Choose an odd prime \(p\le U\) coprime to \(D\) for which \(D\) is a square modulo \(p\). A root modulo \(p\) and the parity of \(D\) determine the middle coefficient \(b\in(-p,p]\) of the form representing an oriented ideal \(P\) of norm \(p\). Its square is primitive. Its middle coefficient is the unique same-parity Hensel lift for that branch, centered modulo \(2p^2\). Since \(4p^4<|D|\), the last coefficient of this lifted form exceeds \(p^2\), and its middle coefficient has magnitude strictly below \(p^2\) since it is nonzero modulo \(p\). Thus the reduced representative of \(H=P^2\) has leading coefficient exactly \(p^2\). This proof uses only the known norm and the splitting test.

Take \(E\) to be the odd part of \(\mathrm{lcm}(1,\ldots,1000)\). If \(H^E=1\), then \(P^E\) is the identity or an involution. A nonidentity ambiguous reduced form \([a,b,c]\) supplies the usual sides \((a,c)\) for \(b=0\), \((a,4c-a)\) for \(|b|=a\), or \((2a-b,2a+b)\) for \(a=c\). We retain every proper gcd of a side with \(N\). Passing the exponent test alone provides no success guarantee for this selected prime-ideal law. For a uniform class \(G\), the direct relation probability has the exact elementary expression
\[
 \Pr(G^{2E}=1)=
 \frac{|C_2[2]|}{|C_2|}\,
 \frac{|C_{\rm odd}[E]|}{|C_{\rm odd}|},
\]
where \(C_2\) and \(C_{\rm odd}\) are the two-primary and odd components of the class group and \(C[k]\) denotes its subgroup killed by \(k\). This follows by counting in the two components. The prime-ideal acquisition law can distribute its classes differently. [Classical ambiguous-form extraction, Schnorr and Lenstra, Appendix, Theorem III](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1984c/artc.pdf).

## Fixed assignments and costs

The twelve published semiprimes and their first twelve eligible helper fields were held fixed. Earlier outcomes were known. The protocol was frozen before drawing any of the 144 prime ideals or scoring the new direct-square control (SHA-256 prefix `74b142f4`). In each field the seeded sampler takes the first eligible prime among at most 256 uniform odd-integer proposals from \([3,U]\), then uses one random bit for its orientation. All fields stay in the denominator, including after an input split. Only \(N\), its helper, and \(D\) enter the sampler. Both arms use the same fields and a single initial class per field. The comparison matches that count; the proposal costs and projection lengths are reported separately. [Prior panel, public draw files and uniform sampler](https://github.com/sashakolpakov/wimmelbilder/blob/2681a1d9a75e56fb64ffd077a3da1e33d033308b/research/2026-12-12-052621-436806Z-hourly-ebf2e85fd73c/spreading-a-fixed-odd-order-test-across-twelve-prime-helpers.md).

All 144 prime samplers succeeded within the cap. They used 1,275 odd-integer proposals, comprising 993 composites, 138 inert primes, and 144 accepted split primes. No candidate supplied a proper gcd with the input. The longest search used 45 proposals. The earlier exact uniform class sampler used 9,927 raw proposals. A prime proposal entails a native gcd, a primality test and, for a surviving prime, a quadratic-residue test. Only acceptance requires its square root. The two kinds of proposal have different costs.

After locking the primary output, an exhaustive finite count of eligible primes in each of the 144 intervals gave a separate check on expected acquisition coverage. If the interval contains \(s\) eligible primes and \(T=\lfloor(U-1)/2\rfloor\) odd candidates, the ideal independent proposal law misses the field with probability \((1-s/T)^{256}\). Conditional on acceptance, every eligible prime is equally likely. Across these fields \(3849\le U\le224822\). The largest miss probability was below \(5.5\cdot10^{-11}\), and summing the individual miss probabilities gave fewer than \(1.04\cdot10^{-9}\) expected misses. These are acquisition numbers, specific to the finite list of discriminants. The sampler does not enumerate primes to choose a draw.

## Matched outcomes

For each law the direct test uses \(H=P^2\) or \(G^2\). For comparison the projected test uses \(P^{2^B}\) or \(G^{2^B}\), with \(B=2\operatorname{bitlength}(|D|)+8\) as in the original panel. When the projected key is killed by \(E\), repeated squaring of the private \(E\)-power gives its terminal involution, if any. Both readouts can share one private \(E\)-power. The public relation images then require one squaring for the direct test and at most \(B\) squarings for the projected test. The archive includes the public keys, both images, the private powers and the terminal forms.

| Initial law and public key | Acquired | Relations | Nonidentity terminals | Splitting draws | Inputs split out of 12 |
|---|---:|---:|---:|---:|---:|
| Split prime, direct square | 144 | 8 | 6 | 4 | 4 |
| Uniform class, direct square | 144 | 7 | 6 | 4 | 3 |
| Split prime, projected | 144 | 17 | 15 | 13 | 7 |
| Uniform class, projected | 144 | 17 | 16 | 14 | 9 |

Both direct tests passed on five common fields. Three additional fields passed only for the prime ideal, and two only for the uniform class. Exactly one field gave a proper gcd under both direct tests. On the input level their split sets overlapped on one modulus, so the two direct methods together split six inputs. After projection the same 17 fields passed under both laws, and the same 127 failed. The earlier independent certificates prove that the odd part of the full class group is annihilated in each of the 17 successful fields. [Field certificates](https://github.com/sashakolpakov/wimmelbilder/blob/754b4a0e43ebc8944844bf37f18b77f384c1c58e/research/2026-12-12-053154-463560Z-hourly-ded304e829cb/certifying-the-successful-fields-of-the-twelve-helper-pilot.md).

Each table entry below gives relations / splitting draws out of twelve assigned fields. The first six moduli have 48 bits; the last six have 64 bits.

| Input | Prime direct | Uniform direct | Prime projected | Uniform projected |
|---:|---:|---:|---:|---:|
| 175674564248723 | 0/0 | 2/2 | 5/5 | 5/5 |
| 209477389952009 | 1/1 | 0/0 | 1/1 | 1/1 |
| 184578607050307 | 0/0 | 0/0 | 1/1 | 1/1 |
| 197135467717351 | 2/0 | 2/1 | 2/0 | 2/1 |
| 259857296668243 | 1/1 | 1/0 | 2/2 | 2/1 |
| 194371673179553 | 0/0 | 0/0 | 2/2 | 2/2 |
| 12221923525298337127 | 0/0 | 0/0 | 0/0 | 0/0 |
| 16811179393341315443 | 0/0 | 0/0 | 0/0 | 0/0 |
| 13237336019365085533 | 1/0 | 0/0 | 1/0 | 1/1 |
| 12976013480875952737 | 1/1 | 0/0 | 1/1 | 1/1 |
| 14545589449231660627 | 2/1 | 2/1 | 2/1 | 2/1 |
| 14309684676357286589 | 0/0 | 0/0 | 0/0 | 0/0 |

The four prime-direct factorizations have the following witnesses. In each case the reduced coefficient is the known square of the acquired prime.

| Input | Helper | Split prime | Reduced leading coefficient of the square | Factors |
|---:|---:|---:|---:|---|
| 209477389952009 | 71 | 4337 | 18809569 | 13738297 and 15247697 |
| 259857296668243 | 59 | 8387 | 70341769 | 15788023 and 16459141 |
| 12976013480875952737 | 7 | 19867 | 394697689 | 3519801029 and 3686575853 |
| 14545589449231660627 | 11 | 93491 | 8740567081 | 3730890299 and 3898691273 |

For the first witness the acquired form is \([4337,-3021,857326187210]\), its square reduces to \([18809569,-15364675,200814914]\), and the prime ideal’s \(E\)-power reduces to the nonidentity ambiguous form \([13738297,13738297,274081196]\). Thus this input illustrates an acquired relation on a specified norm square. All four factorizations came from fields already counted among the 17 projected successes. The repeated-input design does not estimate a population advantage over uniform classes.

Reproduction requires Python with SymPy and the original spread-helper evidence directory. Run `python3 run_panel.py SPREAD_DIRECTORY` and compare standard output to `primary.json`. Run `python3 summarize.py primary.json` for the aggregates and the finite acquisition denominators. The primary output was locked before the denominator calculation (SHA-256 prefix `7ed3dfe2`). [Frozen protocol](protocol.txt) · [Primary replay](run_panel.py) · [Complete draws](primary.json) · [Summary code](summarize.py) · [Per-input and acquisition counts](summary.json).
