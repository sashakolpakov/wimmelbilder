# Where the relative Miller signed products missed

The curve-derived lanes and the finite torus comparator each scored 0/28 on the hard challenges, 0/28 on previously solved moduli, and 0/28 on generated balanced controls. The modulus-only scanner exhausted 8,388,608 signed sections per modulus and source. The post-run grading of the two known-factor cohorts found **zero signed-product identities at either prime on every input**. Conditional agreements in smaller quotient groups occurred for both sources. [Frozen protocol](miller-relative-protocol.md) · [Run seal and receipt hashes](miller-relative-run-seal.json)

## Exact grading

After the input-only producer sealed every lane and result file, the grader opened the solved and generated keys. For each prime divisor $r$, it computed the quadratic character of $D$. The norm-one group has order $r-1$ at a split prime and $r+1$ at an inert one. The image under the public power $E=(n+1)\operatorname{lcm}(1,\ldots,64)$ has order $\tau=(r-\chi_r(D))/\gcd(E,r-\chi_r(D))$. Every powered lane was checked to have norm one and to be killed by this order.

The grader fixes the first sign in each half of 12 lanes, enumerates the other 11 signs, then compares the scalar coordinates of the 2,048 products in each half. Equal scalar coordinates in these norm-one groups give equality up to inversion. The two orientations give distinct masks and both count at a self-inverse value. The code independently counts full-element equality and inverse equality, then compares the result with the mask count from the scalar coordinates.

| Cohort | Local prime axes | Image-order bits | Local comparisons across both sources | Distinct traces per half | Local identities |
|---|---:|---:|---:|---:|---:|
| Solved RSA | 56 | 90–446 | 112 | 2,048 in every half | 0 |
| Generated balanced | 56 | 454–1,021 | 112 | 2,048 in every half | 0 |

All 24 lanes had distinct values on each prime for each source. Only the split prime of RSA-768 had even image order. There each source's full product lies in the nonsquare class of the image group, which excludes the identity for all sign choices. Every other image order was odd. For comparison, granting independent uniform group elements gives expected total native identities $\sum_r 2^{23}/\tau_r$ of approximately $1.235\times10^{-20}$ on the solved panel and $2.498\times10^{-130}$ on the generated panel. For independent finite Cayley draws omitting the identity in the original group of order $G$, the exact per-mask probability is $1/\tau+(1-1/\tau)/(G-1)^{24}$. Those random-input calculations apply to the stated comparators.

## What the smaller quotient groups show

For two prespecified challenges the grader tested all prime powers $t\le100{,}000$ dividing the native image order $\tau$. It raised the powered lanes to the **factor-derived** exponent $\tau/t$ and repeated the same mask count. The table gives actual signed words whose product became the identity in the order-$t$ subgroup.

| Input | Local reduction | $t$ | Curve lanes | Torus comparator |
|---|---|---:|---:|---:|
| RSA-250 | inert, 408-bit image | 223 | 37,621 | 37,630 |
| RSA-896 | inert, 438-bit image | 71 | 118,208 | 118,124 |
| RSA-896 | inert, 438-bit image | 21,157 | 408 | 432 |
| RSA-896 | inert, 438-bit image | 93,911 | 87 | 77 |
| RSA-896 | split, 444-bit image | 409 | 20,651 | 20,582 |
| RSA-896 | split, 444-bit image | 1,451 | 5,747 | 5,779 |

For each of the twelve source/quotient cells the grader replayed a matching mask on the original modulus with the same factor-derived exponent. Its coefficient gcd returned a proper divisor in all twelve cases. RSA-250's split prime has a 407-bit image and supplied no qualifying prime power. The known exponents used here put the resulting divisors outside the input-only benchmark score.

The retrospective run used 6.54 CPU seconds and 36.90 wall seconds. Run `python3 miller-relative-native-grade.py` alongside the input manifests, sealed lane and result files, and the two grading-key files. Timing fields vary between replays. The original JSON records every local result, source hash, and tested quotient. [Grader](miller-relative-native-grade.py) · [Original grading receipt](miller-relative-native-grade.json)
