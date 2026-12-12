# Paired native-sign collisions from shear complements and small split primes

On eight fresh balanced semiprimes, primes extracted from 3-adic shear complements produced 548 collisions between squared ideal classes. In every case the two original ideal classes were already equal, and the native sign yielded no factor. The comparison arm used the smallest eligible split primes on the same inputs. Its 14 collisions included six mixed signs and split two of the eight moduli. Both successes occurred at 40 bits. Neither arm split a 48-bit fixture.

Each arm received 32 distinct prime labels and the same 1,025 exponent words per input. The two arms differed in prime sizes and acquisition work. Collisions within an input share classes, primes and powers. The input-level paired results are two baseline-only successes and six joint misses. These eight deterministic fixtures do not establish a population success rate.

## Frozen inputs and acquisition

The protocol was frozen before generating the fixtures or observing any search output. Its SHA-256 is `a072434c50a7eaa40224467fe01d481c3fc60a66da098467c65aaed31ff58f9d`. The source manifest `freeze.json` pins the protocol, fixture constructor, primary search and capped runner. Indices 0–3 have 40 bits and indices 4–7 have 48 bits. For nominal bit size \(b\), the hidden primes came from two separated intervals within \([23Y/32,29Y/32)\), where \(Y=2^{b/2}\). SHA-256 of a new fixed seed, the index, size and side chose the start in each interval. The constructor took the first prime cyclically. The primary programs received only the index, size and product \(N\). The factor key stayed separate until all eight output files were locked. No fixture was replaced.

Set \(M=sN\), where \(s=1\) for \(N\equiv2\pmod3\) and \(s=2\) otherwise. Both arms work in the written order \(O=\mathbb Z[\theta]\) with \(\theta^2=-M\). Let \(u\) be the largest power of three at most \(\sqrt N\). Start from the least positive root of \(-M\) modulo \(u\) and add the least nonnegative multiple of \(u\) for which \(v_0=(t_0^2+M)/u\) is coprime to six. The shear arm took successive factorizations of
\[
 t_j=t_0+6uj,\qquad v_j=(t_j^2+M)/u,\qquad 0\le j\le255,\quad v_j<N.
\]
Within each factorization it inspected primes in increasing order. The baseline inspected odd primes in increasing order. Both arms retained distinct primes \(\ell\nmid2M\) with \(-M\) a square modulo \(\ell\). The baseline includes 3, which always splits and never divides a shear complement here. The protocol capped the baseline at 100,000 odd candidates and both arms together at 180 wall seconds per fixture. Each fixture reached its 32-label quota and completed within two seconds on the original machine. The eight runs factored 126 complements and inspected 1,295 odd baseline candidates. No complement factorization exposed a proper native gcd. The underlying prime labels, numerical ranges, partial last-row selections, and all acquisition counters are in the evidence.

## Class comparisons and exact signs

For each retained label take the prime ideal \(P_\ell=(\ell,\theta-r)\) for the smaller positive root \(r\) of \(-M\bmod\ell\). A word is the identity or a single \(P_\ell^k\), with \(1\le|k|\le16\). For negative exponents the integral representative is \(\overline P_\ell^{|k|}\). Compare every unordered pair of distinct words \(J_1,J_2\) that satisfies \([J_1]^2=[J_2]^2\) by proper class reduction at discriminant \(-4M\).

The product \(J=J_1\overline J_2\) then has principal square. Removing an explicitly known rational factor from \(J\) multiplies a principal generator of its square and its norm by the same scalar after normalization. More explicitly, replacing \(J\) by \(cJ\) multiplies the generator by \(c^2\) and the ideal norm by \(c^2\). The computation uses the remaining oriented local factors, writes \(J^2=(\gamma)\) with \(\gamma=x+y\theta\), and checks \(x^2+My^2=\operatorname{Nm}(J)^2\) and graph-ideal membership. The native comparison is
\[
 z=x/\operatorname{Nm}(J)\pmod N,\qquad z^2=1\pmod N.
\]
Changing the generator's global sign interchanges the two gcds \(\gcd(z-1,N)\) and \(\gcd(z+1,N)\). A mixed pair has a proper native gcd. The records distinguish an already equal ordinary class from a distinct two-torsion quotient with synchronized sign. They also record gcds at \(sN\). A proper factor of the twist modulus that is coprime to \(N\) has no value as a native split. This definition and the square-class comparison specialize the [compact-height sign test](https://github.com/sashakolpakov/wimmelbilder/blob/1481b7f258d0b42d38f767f5d81c4401cf2a4a58/research/2026-12-09-060137-167927Z-hourly-ff69d210c677/compact-height-signs-in-quadratic-orders.md).

| Index | Bits | Native modulus | Twist \(s\) | Complements factored | Odd baseline candidates | Shear equal / mixed | Baseline equal / mixed |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 40 | 768175693499 | 1 | 17 | 155 | 192 / 0 | 0 / 0 |
| 1 | 40 | 741554480509 | 2 | 17 | 189 | 96 / 0 | 2 / 2 |
| 2 | 40 | 745703540531 | 1 | 17 | 173 | 32 / 0 | 0 / 0 |
| 3 | 40 | 677932116061 | 2 | 15 | 176 | 36 / 0 | 6 / 4 |
| 4 | 48 | 179457157182253 | 2 | 15 | 135 | 0 / 0 | 0 / 0 |
| 5 | 48 | 186056208203917 | 2 | 17 | 174 | 192 / 0 | 0 / 0 |
| 6 | 48 | 182189961234493 | 2 | 14 | 135 | 0 / 0 | 0 / 0 |
| 7 | 48 | 180801489210169 | 2 | 14 | 158 | 0 / 0 | 0 / 0 |

All 562 collisions involved different prime labels. Neither arm produced a synchronized nonidentity two-torsion quotient. At the enlarged modulus \(sN\), the shear arm recorded 324 collisions with a proper twist-only gcd, and the baseline eight. Each of those native comparisons was synchronized. For example, on index 1 the baseline words \((31,-13)\) and \((191,11)\) gave \(z=53688422436\); its native gcds were 926701 and 800209. On index 3 the words \((3,-9)\) and \((307,-12)\) gave \(z=126456360527\), with gcds 764521 and 886741.

The prespecified secondary check opened the key and sorted the labels by the two Legendre symbols at the hidden primes. For each of the four possible sign profiles on each input it retained an equal number of labels in both arms in acquisition order. This used 214 labels per arm across the eight inputs. It retained 228 equal-class shear pairs and zero mixed pairs, compared with four equal and six mixed baseline pairs. Both baseline input-level successes survived. Of the 214 matched labels in each arm, 143 had a minus symbol at one or both native primes, with at least nine in every arm on every fixture. Each such label has even ideal-class order. Indeed, at a native prime every principal norm coprime to that prime is a nonzero square, by reduction of \(x^2+My^2\). An odd power of an ideal whose norm is a nonsquare there therefore cannot be principal. Both arms consequently generated subgroups of even order on every input. This check uses the factors for stratification. The four symbol profiles do not determine the full two-primary component or equalize label sizes.

## Why many shear collisions have synchronized signs

The following diagnostic was selected after the outcomes. It checks the original records without adding inputs, words or exponents. Since \(u=3^a\), \((v_j,6)=1\) and all retained complements here are coprime to \(M\), the principal ideal \((t_j+\theta)\) factors as a fixed oriented prime ideal above 3 raised to \(a\), times the oriented prime factors of \(v_j\). The orientation at 3 is fixed by \(t_j\equiv t_0\pmod u\). Away from 3 each factor occupies a single branch because the coefficient of \(\theta\) is one.

Suppose two rows have \(v_i=cp\) and \(v_j=cq\), with \(p,q\) distinct labels, each of exponent one on its row, and \(t_i\equiv t_j\pmod c\). Their oriented cofactor ideals agree by evaluation at \(-t_i\) and \(-t_j\) modulo \(c\). Cancelling that common ideal and the common prime power above 3 shows that the remaining oriented \(p\)- and \(q\)-ideals have equal ordinary classes. After adjusting for the search orientation, their equal-exponent collisions must be synchronized.

Prime complements (\(c=1\)) explain 512 of the 548 observed shear collisions directly. On index 3 the complements at \(j=1,14\) are \(13\cdot2206759\) and \(13\cdot295644367\). The difference of indices is 13, so the oriented 13 factors agree. Cancelling them explains another 32 collisions. The four remaining shear records also have equal ordinary classes. The elementary cofactor test explains 544 of 548 and makes no assertion about other explanations of the remaining four.

## Verification and reproduction

The primary search reduces primitive binary forms and computes generators in the original graph lattice. A separately written PARI/GP verifier recomputes every word and squared class using `qfbpow` and `qfbred`. On each matching key it uses `qfbredsl2` to express a native-unit common reduced-basis vector in every member's original lattice. Each real coordinate divided by the corresponding half-word norm gives a unit, and their ratio yields the quotient mark up to global sign. Identical normalized Gram matrices and positive basis orientation identify the two bases by a complex scaling, which proves this ratio formula. The verifier compares the entire unordered collision inventory, including empty arms and every primary native mark. It also verifies the acquisition factorizations, selected labels, prime certificates, two gcds and held-key factor identifications.

Run `python3 reproduce.py /path/to/new-directory` with SymPy and PARI/GP on PATH. The driver reconstructs the fixtures, reruns the factor-blind primary programs, and checks each full mathematical output byte for byte before reproducing both diagnostics. Wall times can vary. The experiment measures the two fixed finite label laws and exponent set. It supplies no general success or failure probability for class relations on other inputs.
