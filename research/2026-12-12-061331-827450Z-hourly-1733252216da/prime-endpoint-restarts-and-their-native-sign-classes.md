# Prime endpoint restarts and their native sign classes

Alexander Kolpakov — Thanksgiving 2026

For two returns to the same rational prime, the ratio of the native square roots is the sign of an explicit public class of order dividing two. The formula covers opposite orientations of the prime as well as equal orientations. It explains why reversing a path or conjugating an endpoint can give a different ideal and exactly the same root modulo global sign. Seven finite inputs check this statement and the exact probability laws for the underlying prime endpoint construction.

## An exact test for a root change

Let \(N\) be odd and prime to six, \(s=2\) or \(6\), \(O=\mathbb Z[\theta]\) with \(\theta^2=-sN\), and \(G=\operatorname{Pic}(O)\). Work in the proper invertible ideal class group. Let \(B\) be a chosen oriented prime ideal of norm \(b\) prime to \(6N\). A public square class \(h=g^2\) may have a private half \(g\). For a public translator \(C\), reduction of \(h[B]^{-1}C^2\) can give a prime ideal \(T\) of norm \(t\). In that event \((gC)^2=[BT]\). The native tag is a root of \(bt\bmod N\) defined up to global sign. Square brackets on individual ideals in the rest of this section denote classes, and a sign class is a root of unity modulo \(N\) up to global sign.

For completeness, choose a representative \(K\) of \(gC\) whose norm is a unit modulo \(N\), and a generator \(\gamma\) of \(K^2\overline{BT}\). Write \(\sigma\) for the reduction map sending \(\theta\) to zero modulo \(N\). Then the tag is \(r=\sigma(\gamma)/\operatorname{Nm}K\). The ideal norm gives \(r^2=bt\bmod N\). Fractional ideals with denominators prime to \(N\) give the same calculation. Replacing \(K\) by a principal multiple leaves the tag unchanged up to sign, since \(\sigma(\lambda)^2=\operatorname{Nm}\lambda\bmod N\). For a class \(S\in G[2]\) represented by a native-unit ideal \(U\) with \(U^2=(\eta)\), its native sign is \(\rho(S)=\sigma(\eta)/\operatorname{Nm}U\) modulo global sign. [Native sign map, prime powers and principalization](https://github.com/sashakolpakov/wimmelbilder/blob/4e5ae50e7ef8fe2121e57fe816f3f8592134dfa3/research/2026-12-12-053137-882182Z-hourly-18070c81e885/one-public-odd-order-relation-for-arbitrary-odd-composites.md).

**Proposition.** Hold \(h,g,B\) fixed. Suppose \(C,C'\) return ideals with the same rational norm \(t\), with the first returning \(T\). Define
\[
 S=
 \begin{cases}
  C'C^{-1},&\text{if the second returns }T,\\
  C'C^{-1}[T],&\text{if the second returns }\bar T.
 \end{cases}
\]
Then \(S\in G[2]\), and the two tags satisfy \([r'/r]=\rho(S)\) modulo global sign. A proper gcd from the pair occurs exactly when \(\rho(S)\) is nontrivial. The class \(S\) and its native sign can be computed from the two public translators and the oriented endpoint. The private seed is unnecessary for this comparison once the two translators have been obtained.

*Proof.* With identical orientations, \(C'^2=C^2\) and replacing the half ideal by \(KU\) multiplies its tag by \(\rho(S)\). With opposite orientations, \(C'^2/C^2=[T]^{-2}\). Use the reference translator \(C_0=C[T]^{-1}\). Its half ideal can be chosen as \(K/T\). The new principal ideal divided by the old is
\[
 \frac{(K/T)^2\overline{B\bar T}}{K^2\overline{BT}}
       =(T\bar T)^{-1}=(1/t).
\]
The generator and half norm both divide by \(t\), preserving the tag. The second translator differs from \(C_0\) by \(S\), which has square one, and the first case applies. A nontrivial native sign takes different signs on two of the odd prime-power blocks of \(N\), so taking gcds with the sum and difference gives a proper factor. This proof includes \(b=t\). ∎

The proposition gives the answer for any dependence between the two translators when their values are supplied. Acquiring a second translator with nontrivial native sign is the remaining arithmetic step. Three simple ways of forming a related edge admit exact predictions. Exchanging \(B,T\) retains the same product and half. Conjugating both ideals and using \(h^{-1}C^{-1}\) gives the inverse half class, represented by \(\bar K\), and conjugates its generator without changing its reduction under \(\sigma\). Multiplication by the class of \((2,\theta)\) gives a different half but its square has rational generator 2 and its norm is 2. Each operation preserves the native tag modulo global sign. The opposite-terminal reference \(C[T]^{-1}\) supplies a fourth such operation.

## Exact probabilities for the experiment

We use the fixed-prime construction of *Translating a held square class to prime endpoints in two quadratic orders*. Set \(T_0=\lceil\sqrt N/8\rceil\) and take all primes \(b\in[T_0,2T_0]\) with \((b,6N)=1\) and \((3/b)=-1\). Each prime splits in exactly one of the two written orders. A cell consists of the primes in that order whose oriented ideals have the same class modulo \(G^2\). Both orientations of each prime represent the same cell. Write \(n\) for its number of rational primes and \(f=|G[2]|\). Both orientations are distinct reduced prime ideals in this range on the tested inputs.

Put \(A=\lfloor\sqrt{|{-4sN}|/3}\rfloor\), \(J=1+\lfloor\log_2\lfloor\sqrt A\rfloor\rfloor\), and \(D_s=8J(2A)\lceil\log_2(2A)\rceil\). An ordinary raw ticket yields each reduced class with probability \(1/D_s\). Each oriented return at a nominated prime in the anchor's cell has \(f\) translating preimages. A specified orientation, either orientation of one prime, and any prime in the cell therefore have raw masses \(f/D_s,2f/D_s,2nf/D_s\), respectively. All other tickets, including the ordinary sampler's rejections, stay in the raw denominator. The accepted rational transition is uniform on the cell. If the original prime is uniform on a nonempty pool of size \(P\), the mean raw wait for any accepted partner is \(\sum_s D_s o_s/(2f_s P)\), where \(o_s\) counts occupied cells in order \(s\). These are ticket counts after choosing the original prime and square class. [Exact raw class ticket](https://github.com/sashakolpakov/wimmelbilder/blob/44aea42625accc73463ed25e3abe98aa9775ee4d/research/2026-12-10-105511-750594Z-hourly-66a6950c7c0f/visible-split-primes-and-smooth-class-orders-in-imaginary-quadratic-twists.md#exact-uniform-sampling-in-a-held-order).

At a fixed oriented return and fixed private \(g\), uniform \(C\) ranges over one full translate of \(G[2]\). The native sign map is onto the \(2^{\omega(N)-1}\) sign classes. Interchanging the roles of \(C\) and the conditional hidden half \(g\) gives the same statement. Two independent translators conditional on the **same oriented return** thus give a mixed root with probability \(1-2^{1-\omega(N)}\), including the possibility of drawing the same translator twice. A fresh raw ticket matches that designated orientation with probability \(f/D_s\). Frequent repeats of rational vertices alone do not guarantee independently sampled translators.

## Seven fixed inputs

For \(j=0,\ldots,4\), the input is the product of the first primes strictly above \(96\cdot 2^j\) and \(96\cdot 2^j+16\). Inputs 5 and 6 are \(17\cdot31\cdot47\) and \(17^2\cdot31\). The development group was specified as 0, 1, 5 and the held-out group as 2, 3, 4, 6. The written protocol fixed both groups, the enumeration and the three primary restart rules before computing results. The primary script ran unchanged on the held-out group. Its public key in each order was the lexicographically first nonidentity square of a reduced class, or the identity if the square subgroup was trivial. All halves of that key were retained. This is a controlled test conditional on one public square per order.

The table gives the total number of primitive reduced classes in both orders, pool size, occupied cell sizes, mean raw tickets until any partner, and ordered same-orientation translator comparisons. The mixed column counts proper gcds from those comparisons. Each input row includes all private seeds and uses the smallest starting prime and first orientation per cell for tag arithmetic.

| Group | \(N\) | Classes | Primes | Cell sizes | Mean raw tickets | Mixed / pairs |
|---|---:|---:|---:|---|---:|---:|
| Development | 10,961 | 272 | 2 | 2 | 6,120 | 128 / 256 |
| Development | 40,723 | 640 | 4 | 1,1,1,1 | 63,475/2 | 1,600 / 3,200 |
| Development | 24,769 | 416 | 1 | 1 | 12,850 | 768 / 1,024 |
| Held out | 155,989 | 1,516 | 4 | 1,1,1,1 | 78,028 | 1,600 / 3,200 |
| Held out | 605,203 | 2,288 | 10 | 2,4,1,2,1 | 89,184 | 1,984 / 3,968 |
| Held out | 2,396,279 | 5,088 | 17 | 4,3,1,2,1,1,2,2,1 | 3,722,068/17 | 4,224 / 8,448 |
| Held out | 8,959 | 336 | 1 | 1 | 13,350 | 512 / 1,024 |

Across 10,556 classes, 39 primes and 25 occupied cells, all starting primes and orientations had the predicted raw transition counts. Each of the three specified controlled rules preserved the tag in all 2,976 comparisons, including all 2,368 held-out comparisons. The independent-translator reference gave 10,816 mixed cases in 21,120 ordered comparisons, including 8,320 in 16,640 on held-out inputs. These counts exhaust finite sets of overlapping pairs. They are not independent statistical replicates.

For \(N=10,961\), the two primes are 17 and 19 in the \(s=2\) order with \(f=4,D_s=97,920\). A raw ticket returns either prime with probability \(1/6,120\); one designated oriented prime has probability \(1/24,480\). For \(B=(17,-10,1291)\), \(T=(19,-4,1154)\) and private \(g=(119,-78,197)\), translators \((47,-22,469)\) and \((79,70,293)\) produce respective representatives 1,981 and 2,772 of the roots of 323. The gcds of the difference and sum with 10,961 are 113 and 97. Exhaustive search produced the two translators for this illustration.

After each accepted transition, a fresh raw gate re-rooted at the new prime again has uniform rational destination in the cell. With \(k\) steps, a designated starting vertex and self-loops allowed, there are \(n^k\) equiprobable rational routes. Of these \(n^{k-1}\) end at the start, and \(n^k-\prod_{i=1}^k\max(0,n-i)\) repeat a vertex somewhere. The enumerator checked both counts at \(k=2,3\) in every cell. In the four-prime cell \(199,257,271,367\) at \(N=2,396,279\), 10 of 16 two-step routes and 58 of 64 three-step routes repeat a vertex. Four and 16 respectively end at the start.

## Supplementary comparison across orientations

After recording the primary counts, we specified an additional check for all pairs of translators at the same numerical endpoint in those data. Both orientations of both returns were allowed. For each pair the program formed the public \(S\), verified \(S^2=1\), computed its sign by principalizing its square, and compared it with the tag quotient. All 42,240 ordered pairs agreed; exactly 21,632 were mixed. Flipping the terminal with \(C'=C[T]^{-1}\) preserved the root in all 2,976 instances. The seven inputs were reused for this supplementary test. The zero counts for the four controlled rules follow from the ideal identities above. The conditional mixed counts require access to the full matching fiber, whose raw probability is given explicitly.

The evidence directory contains the original design, separate development and held-out tables, the subsequent classifier design, and the complete enumerators. All native tags are computed by integer principalization without prime-factor information. Fixture factorizations enter only the audit of the predicted number of sign bins. [Arithmetic modules used for principalization and proper form composition](https://github.com/sashakolpakov/wimmelbilder/tree/56a2cd6de731a372820dedc2503bb8e1b7527a94/research/2026-12-12-055512-741295Z-hourly-cc1d163ad954).
