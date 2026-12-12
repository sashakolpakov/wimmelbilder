# Ordinary conic points on six-prime rectangles at three fixed moduli

Alexander Kolpakov — Thanksgiving 2026

We tested the construction of six-prime rectangles on \(N=4087,21353,3127\). The first experiment drew 500,000 random proposals at each modulus. Four proposals consisted of six primes. All four failed the required common quadratic character, so this experiment supplied no eligible rectangles on which to test conic points. After that result, a separately specified exhaustive search found 28 eligible rectangles. For six of them a primitive conic coordinate had a proper gcd with \(N\). The two searches sample different sets. [Prime-rectangle theorem and its asymptotic bounds](https://github.com/sashakolpakov/wimmelbilder/blob/fd2b5e513e5f3889dc8b00caa2e9347f904f834a/research/2026-12-12-034144-513875Z-hourly-1820f8783c43/prime-rectangles-with-two-square-gaps-for-an-unfactored-modulus.md)

## Random proposals

The fixed box was \((T/2,T]\) for \(T=131072N\). The proposed lower row had center \(b\) and horizontal step \(h=72s^2\); the upper row added \(144Nv^2\) to each entry. Thus the square-gap parameters of the theorem are \(6s,6v\). Each proposal drew \(b\) uniformly among the integers \(3\bmod8\) in the box, then independent uniform integers \(1\le s\le12\), \(1\le v\le10\). Every trial was recorded in order, including the location of the first failed test. The common character condition is equality of \((N/P)\) at the lower three primes. For these gaps the values agree vertically. [Prespecified protocol](protocol.txt) · [Seeds](seeds.json) · [Generator](actual_prime_rectangles.py) · [Complete results and trial outcome streams](results.json)

| \(N\) | Proposals | Six primes | Common character |
|---:|---:|---:|---:|
| 4087 | 500,000 | 1 | 0 |
| 21353 | 500,000 | 2 | 0 |
| 3127 | 500,000 | 1 | 0 |

## Exhaustive follow-up

The second protocol was fixed after the random experiment. At each modulus it used the first \(2^{20}\) candidate centers \(3\bmod8\) strictly above \(T/2\), with \(1\le s\le4\) and \(1\le v\le3\). There were \(12{,}582{,}912\) triples per modulus. A sieve covered the full declared set. All 111 six-prime rectangles and their character values are recorded. For each common-character rectangle, PARI/GP used the six known primes and produced one primitive point on each of the two endpoint conics and the crossed conic. The program verified the three integer equations, the contents and the native coordinate gcds. A rectangle counts once if any of its nine gcds gives a proper divisor. [Follow-up protocol](exhaustive_protocol.txt) · [Exhaustive search](exhaustive_prime_rectangles.py) · [All rectangles, misses, points and gcds](exhaustive_results.json)

| \(N\) | Six primes | Common character | Verified conic points | Rectangles yielding a proper gcd |
|---:|---:|---:|---:|---:|
| 4087 | 52 | 14 | 42 | 2 |
| 21353 | 22 | 5 | 15 | 2 |
| 3127 | 37 | 9 | 27 | 2 |

The gcds exceeding one in the six successful rectangles were \(61,61\) at 4087, \(163,131\) at 21353 and \(59,59\) at 3127. Every other eligible rectangle returned three verified points whose coordinates were all coprime to the corresponding input or had gcd equal to that input. These counts describe this finite region and this solver's first points. The success probability for the random sampler at growing inputs remains open.

## Retrospective comparison by native prime

After the census, we checked the stronger eligibility condition used for marked first rows. For each modulus, the saved coordinate gcds supplied a prime divisor and hence the complete factorization of that fixed input. For each of the 28 accepted rectangles, we compared the six vectors of Legendre symbols at the two prime divisors. A full-profile row means all six vectors agree. Among the eight rectangles with this property, one gave a proper coordinate gcd. Among the remaining 20 rectangles, five gave a proper gcd. The three full-profile counts were 0 hits in 6 rectangles at 4087, no full-profile rectangles at 21353, and 1 hit in 2 rectangles at 3127. This classification used the original point outputs retrospectively. The generator used the single character in the prespecified protocols. [Classification script](audit_native_profiles.py) · [Every classified rectangle](retrospective_native_profiles.json)

For a replay, copy the two programs, two protocols and seeds to a fresh directory. With Python 3, SymPy, NumPy and PARI/GP installed, run the following commands there:

~~~sh
python3 actual_prime_rectangles.py
python3 exhaustive_prime_rectangles.py
~~~

They write the two result files beside the code. The SHA-256 digests in the recorded environment are `df43efb5` and `3a67de54`, respectively, abbreviated to eight hexadecimal digits. The source and protocol digests are also included in each result file.
