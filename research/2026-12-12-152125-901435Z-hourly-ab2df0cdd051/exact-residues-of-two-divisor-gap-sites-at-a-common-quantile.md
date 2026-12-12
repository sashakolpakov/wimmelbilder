# Exact residues of two divisor-gap sites sampled at a common quantile

Alexander Kolpakov — Thanksgiving 2026

Fix \(n\ge2\), \(m\ge1\), and the address \(n-1\) on each of the moduli \(n\) and \(3n\). If their respective consecutive-divisor intervals are \([d_1,n)\) and \([d_3,n)\), take a single \(U\) uniform on \([0,1)\) and put \(X_a=d_a+\lfloor(n-d_a)U\rfloor\) for \(a=1,3\). There is an unconditional exact sampler of
\[
                              (X_1\bmod m,\ X_3\bmod m)
\]
using \(O((1+m)\operatorname{poly}(\log(2nm)))\) expected bit operations and no given factors. Every modulus \(m\), including a power of two, is allowed. With a public lower bound on the least prime factor of \(n\), the numerical dependence on \(m\) can be much smaller.

This is the physical common-quantile law. The full integers in this coupling recover a proper factor of every composite coprime to 6 with probability at least \(1/2\). Each request here returns two residues of one common rank. Across fresh requests the ranks are independent. [The two-gap receiver and the scaled-endpoint control](https://github.com/sashakolpakov/wimmelbilder/blob/1e9a660d3790c52592aafe6f54ad977f93a55777/research/2026-12-12-150916-980226Z-hourly-9e6ead95d6a5/two-integer-divisor-gaps-sampled-at-the-same-quantile.md).

## The residue table

First suppose \(n\) is composite and coprime to 6. Let \(p\ge5\) be its least prime, \(q=n/p\ge p\), and \(P=p-1\). The gap endpoints are \(d_1=q,\ d_3=3q\), since the smallest divisor of \(3n\) greater than 3 is \(p\). Write
\[
      U=(J+Z)/q,\qquad PZ=k+v,
\]
where \(J\) and \(k\) are independent uniform integers in \([0,q)\) and \([0,P)\), and \(v\) is independently uniform in \([0,1)\). Direct substitution gives
\[
 X_1=q+PJ+k,\qquad X_3=3q+(P-2)J+k+d,\qquad
 d=\left\lfloor\frac{(P-2)v-2k}{P}\right\rfloor .                      \tag{1}
\]
For each fixed \(v\) the possible values \(d=-2,-1,0\) partition the integer \(k\)-interval into at most three subintervals. On each, (1) has determinant 2 in \((J,k)\).

Let \(\pi(c_1,c_3)\) denote a cell probability modulo \(m\). For a given \(d\), solve
\[
   2J\equiv 2q+d-(c_3-c_1)\pmod m,\qquad k\equiv c_1-q-PJ\pmod m.    \tag{2}
\]
For odd \(m\) there is one residue pair on each subinterval. For even \(m\) there are two or zero according as \(d\equiv c_3-c_1\bmod 2\) or not. At fixed \(v\), replacing \(k\) by \(k+P/2\bmod P\) changes \(d\) by exactly \(1\) or \(-1\). Hence exactly half the \(k\)'s lie in compatible subintervals, for either parity of the output difference. The main term summed over all subintervals is therefore \(qP/m^2\) for every positive \(m\).

For a compatible subinterval of length \(s\), each residue pair in (2) occurs \((q/m+\epsilon_1)(s/m+\epsilon_2)\) times, with \(|\epsilon_i|<1\). Summing the errors over at most three intervals with at most two residue pairs each, dividing by \(qP\), and averaging in \(v\) proves the uniform bound
\[
   \left|m^2\pi(c_1,c_3)-1\right|
       \le \frac{2m}{q}+\frac{6m}{P}+\frac{6m^2}{qP}
       \le \frac{20m}{p}\qquad(m\le p).                                \tag{3}
\]
Consequently the total variation distance from an independent uniform residue pair is at most \(10m/p\) when \(m\le p\), even though the full integer sites use exactly the same rank.

## One exact cell from the least prime

Given \(p\), computing one probability \(\pi\) requires only a constant number of arithmetic progression sums. Define \(L(z)=\max(0,z)-\max(0,z-(P-2))\). For fixed \(k\), the length of the part of the \(v\)-interval giving \(d\) is
\[
                \frac{L((d+1)P+2k)-L(dP+2k)}{P-2}.                    \tag{4}
\]
For each solution of (2), multiply the number of \(J\)'s in its residue class by the sum of (4) over \(0\le k<P\) in the corresponding class. Add these numbers over \(d\) and divide by \(qP\). Each positive part in the numerator of (4) vanishes on a prefix of the progression. Its remaining sum is an elementary arithmetic series. There are at most six residue solutions across the three values of \(d\), so this gives a rational answer in polynomial bit work even for binary \(m\). At known endpoints one can instead draw the two whole sites directly by taking a uniform integer rank modulo \(\operatorname{lcm}(n-d_1,n-d_3)\).

## Sampling on the unfactored input

Handle a prime \(n\) by polynomial-time primality testing and the known endpoints \(d_1=1\) and \(d_3=3n/u\), where \(u\) is the smallest divisor of \(3n\) strictly above 3. For a prime \(n\ge5\), \(u=n\). If \(2\mid n\) or \(3\mid n\), its least prime is known and this smallest \(u\) is found by scanning 4 through 9, since 6 or 9 divides \(3n\). These cases already permit the direct whole-site draw. [Agrawal–Kayal–Saxena primality theorem](https://annals.math.princeton.edu/2004/160-2/p12).

On the remaining composites test for divisors in increasing order through \(40m\), stopping at \(\lfloor\sqrt n\rfloor\) if reached. The first one supplies \(p\) and hence a direct answer. If no factor was found, \(p>40m\). Choose a uniform candidate \((c_1,c_3)\bmod m\) and accept with probability \(m^2\pi(c_1,c_3)/2\). By (3) this is a valid coin and is within \(10m/p\) of \(1/2\). Overall acceptance is exactly \(1/2\), so the accepted residue pair has the required law.

To make the coin, draw a uniform threshold with binary digits. Use its distance \(\delta\) from \(1/2\) to request a trial division search through \(10m/\delta\), with conservative rounding. If the least prime is found, compute the true coin by (4) and use the original threshold. Otherwise its comparison against \(1/2\) is exact. A finite implementation first takes \(s=2\operatorname{bitlength}(n)+4\) digits. Use the distance from the resulting dyadic interval to \(1/2\); the at most two touching intervals trigger the full search to \(\sqrt n\). If the true rational threshold lies inside the prefix, an exact rational coin conditional on that prefix completes the decision. The mean of the reciprocal of the positive prefix distance is \(O(s)\), by a harmonic sum. This bounds the expected trial divisions per attempt by \(O(1+m\log(2n))\), including the full-search branches. Fresh candidate and ticket draws on rejection yield the claimed expected cost.

For a supplied guarantee \(p\ge P_0\ge40m\) on these composites, skip the preliminary trial divisions. Compare the same ticket with \(1/2\), opening a verified complete factorization of \(n\) only if its prefix meets the interval \(1/2\pm10m/P_0\). On an opened ticket, (4) gives the exact decision as before. The opening probability is \(O(m/P_0)\), including prefix rounding. If \(F(n)\) bounds the expected bit cost of a fresh complete factorization, the expected cost is
\[
       O\!\left((1+(m/P_0)F(n))\operatorname{poly}(\log(2nm))\right).   \tag{5}
\]
In particular, for a promised balanced semiprime \(p\le q\le2p\), take \(P_0=\lfloor\sqrt{n/2}\rfloor\) when this is at least \(40m\). The rigorous Lenstra–Pomerance bound \(F(n)=\exp((1+o(1))\sqrt{\log n\,\log\log n})\) gives polynomial expected bit work for \(m\le P_0/F(n)\) and in particular for all \(m\le n^{1/2-\varepsilon}\) at any fixed \(\varepsilon>0\), at sufficiently large \(n\). The algorithm does not need the numerical value of \(F(n)\); the expensive factorization occurs only on the opened branch. [Lenstra and Pomerance, Theorem 10.5 and the complete-factorization bound](https://doi.org/10.1090/S0894-0347-1992-1137100-0).

## Reproducible controls

The executable implements both the bare and the promised rejection sampler and the clipped progression count. Its default primality test is FLINT's proven predicate. For the promised branch it permits an injected least-prime routine; the finite test uses trial factorization. Equation (5) uses the cost of whichever verified backend is actually supplied.

An independent direct enumeration subdivided the common rank at every rounding boundary of either native site for every \(2\le n\le249\). It checked 2,480 complete residue tables, including 20,119 individual probability comparisons to (4) and 128 involution checks. There were 960 common-prefix coin comparisons, and 1,504 seeded complete draws. A separate LattE check counted the integer rank itself at six specified cells, including three on a 239-bit semiprime at \(m=2^{40}\) or \(2^{40}-1\). Those large counts used the grading factors to supply native endpoints. They verify the cell formula independently of the slab parameterization; they do not constitute unfactored sampler runs on that fixture.

On the same 239-bit semiprime, a second control ran the promised public sampler at \(m=2^{100}\) with \(P_0=\lfloor\sqrt{n/2}\rfloor\). Its 32 full calls returned 32 pairs of residues. All 69 proposal tickets were decided by the public half-probability reference, so the production sampler made no factorization call. An independent replay used the known endpoints for 69 exact LattE counts and obtained the same outputs on the same tickets. The small-input suite above separately exercises the opened-factorization branch.
