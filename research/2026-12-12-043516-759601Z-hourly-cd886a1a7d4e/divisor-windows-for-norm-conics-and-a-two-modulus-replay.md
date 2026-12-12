# Divisor windows for norm conics and a two-modulus replay

An auxiliary divisor can move a large denominator into the range of a planar lattice search. The multiplier is useful even when the original conic has no point in that range. On two previously empty inputs from a four-modulus experiment, the divisor choices below recovered a factor on four rectangles of the 40-bit input. They gave one synchronized point on the 48-bit input. The choices and scoring rule were fixed before this follow-up computation. The earlier negative outcomes were known.

## Coverage by a divisor of the denominator

Let \(N>3\) be odd and nonsquare, \(O=\mathbb Z[\theta]\), \(\theta^2=-N\), and \(s(a+b\theta)=a\pmod N\). Let \(I\) be an invertible integral ideal, supplied by a basis or a multiplication circuit. Its norm is its additive index. An element \(\alpha\) is primitive in \(I\) if its two coordinates in an integral basis of \(I\) have gcd one. Consider
\[
   \alpha\in I,\qquad \mathrm{Nm}(\alpha)=\mathrm{Nm}(I)d^2,
   \qquad d\ge1,\quad (d,N)=1 .
\]
The root to compare with a supplied reference is \(s(\alpha)/d\bmod N\).

**Divisor criterion.** For every odd \(m\mid d\), a primitive \(\alpha\) lies in \(IK^2\) for a unique primitive integral ideal \(K\) of norm \(m\). In this assertion primitive for \(K\) means it is contained in no rational-prime multiple of \(O\). All prime factors of \(m\) split in \(O\).

Indeed \(J=(\alpha)I^{-1}\) is integral and invertible of norm \(d^2\). The condition \(J\subseteq \ell O\) is equivalent to \(\alpha\in\ell I\). At every prime \(\ell\mid m\) the discriminant \(-4N\) is a unit, so the local order is unramified. An inert prime dividing the norm would put \(J\) inside \(\ell O\). At a split prime precisely one branch is occupied, with valuation \(2v_\ell(d)\). Taking that branch with exponent \(v_\ell(m)\) at each prime gives \(K\); locally the same computation gives \(K=J+mO\) and \(K^2=J+m^2O\). In particular \(J\subseteq K^2\). Invertibility of \(I\) makes this argument valid also when \(m\) shares primes with \(\mathrm{Nm}(I)\).

Conversely, the norm of \(IK^2\) is \(m^2\mathrm{Nm}(I)\). A point in that ideal with relative denominator \(e\) is a point in \(I\) with denominator \(me\). Divide its root in the shifted ideal by \(m\) modulo \(N\) to recover the original root. With a total denominator cap \(D\), search with \(e\le\lfloor D/m\rfloor\). One can instead specify only a residual cap \(E\); then each \(m\) has its own total cap \(mE\). Both conventions are explicit in their costs. For a complete list restricted to primitive points in \(I\), test primitivity in that basis at output. An \(I\)-primitive witness is also primitive in \(IK^2\).

Every admissible \(K\) has the form \((m,\theta-t)\), where \(t^2=-N\bmod m\). Each root chooses one branch for every prime power. With \(m\) factored, primality checks, prime square roots, Hensel lifting and CRT enumerate these choices with expected polynomial bit cost per root, including a polynomial cost to establish there are no roots. For all odd \(m\in[Y/2,Y]\) with \(Y\ge2\), sieve the factorizations once, testing gcd with \(N\) first. A proper gcd gives a factor, and moduli not coprime to \(N\) may be discarded. The number of orientations is at most \(\sum_{m\le Y}2^{\omega(m)}\le\sum_{m\le Y}\tau(m)\le Y(1+\log Y)\).

The compact ideal reader first writes \(I=\lambda H\) with \(H\) reduced, retaining \(s(\lambda)\) modulo \(N\), or gives a proper factor. Form \(HK^2\) explicitly. All its entries have polynomial bit length in the data, including \(\log m\). Enumerate the primitive directions \(\eta\in HK^2\) with relative form value at most \((D/m)^2\). The planar metric has covolume \(\sqrt N\) in relative norm units. The published disk bound gives \(O(1+D^2/(m^2\sqrt N))\) integer tests; only the two primitive generators of the central line are needed. Check exact square value \(e^2\), native-unit denominator, and the coordinates in \(H\) for the original primitivity requirement. Multiplication by \(\lambda\) identifies the integral coordinates of \(H\) with those of \(I\). Return \(s(\lambda)s(\eta)/(me)\). Thus even with a compact input no expanded witness is needed. [Compact ideal reader and disk proof](https://github.com/sashakolpakov/wimmelbilder/blob/a595993f65b8b589818717a9b0fc3d9c2043f357/research/2026-12-12-041914-684710Z-hourly-f4681882054a/small-denominator-native-roots-for-compact-imaginary-ideal-products.md)

The expected work for the entire dyadic range is
\[
       \left(Y+\frac{D^2}{Y\sqrt N}\right)\operatorname{poly}(S),
\]
where \(S\) includes the input circuit and bit lengths of \(N,D,Y\). This covers exactly the primitive roots having at least one witness with an admissible divisor in the specified range, up to the alternative proper-factor return. For example \(Y\asymp D/N^{1/4}\ge2\) gives linear dependence on \(D/N^{1/4}\) for this subset. For a written list of prime powers, each odd split power has only two orientations. At a residual cap \(E=O(N^{1/4})\), all powers below a written bound \(U\) of any fixed number of supplied odd primes can therefore be tried separately in polynomial expected work in the bit lengths, for a fixed input ideal. This latter assertion concerns individual prime powers. Products must charge their divisor list and orientations.

## Follow-up on the two previously empty moduli

The original prospective panel emitted no points at either denominator cutoff on its ten 40-bit rectangles and one 48-bit rectangle. We exported only their moduli, helper prime triples, and the upper row indices. Each rectangle supplied three pairs of primes and the four-prime crossed channel. We kept all choices of signs at the helper primes. The protocol included every odd \(m\le63\) coprime to \(N\), and all powers up to \(\lfloor\sqrt N\rfloor\) of each of the two smallest odd split primes. These primes were \(7,11\) and \(5,7\), respectively. The control was \(m=1\). Here all helper primes are coprime to the multiplier. Joining the two roots by CRT modulo \(Cm^2\) realizes the product ideal. We required primitive *ambient* coordinates \(\gcd(a,b)=1\), as in the original conics, where \(C\) is squarefree. Results count \((|a|,|b|,d)\) once per channel and rectangle even if several divisors found it. [Original panel and data](https://github.com/sashakolpakov/wimmelbilder/tree/a595993f65b8b589818717a9b0fc3d9c2043f357/research/2026-12-12-041736-969885Z-hourly-e9a839331e39)

| Modulus | Residual cutoff | Rectangles with points | Distinct points | Rectangles with a split | Distinct mixed points |
|---|---:|---:|---:|---:|---:|
| 730838514073 | 924 | 8/10 | 17 | 4/10 | 4 |
| 730838514073 | 1848 | 9/10 | 23 | 4/10 | 6 |
| 187594291747441 | 3700 | 1/1 | 1 | 0/1 | 0 |
| 187594291747441 | 7400 | 1/1 | 1 | 0/1 | 0 |

The control produced zero points in all four rows. At 40 bits every mixed point required a listed multiplier exceeding 63 in this search. For example at lower center 12261435611723055299 and upper index 3770, the crossed channel has a primitive point at full denominator \(521017=7^5\cdot31\). With \(m=7^5\) its residual denominator is 31. The root 74066697888 against the supplied reference 214133476631 gives gcds 770669 and 948317. At 48 bits the only point had \(d=113219=43\cdot2633\) and gave just the reference up to sign. The enlarged effective denominator range is part of the algorithm. No point in this table contradicts the earlier search within its smaller total cap.

At the larger residual cutoffs the computations visited 8120 and 1764 orientation disks, using 30696 and 6838 primitive-direction tests up to negation in the respective reduced lattices. All ten rectangles on the first input share a single modulus, so four successful rectangles represent one recovered factorization. The study measures coverage on these eleven previously empty rectangles. To obtain a general factoring algorithm one still needs to produce, on arbitrary inputs, an affordable list of multipliers capturing a primitive mixed witness at the required residual height. The divisor criterion itself gives no bound on how often that occurs.
