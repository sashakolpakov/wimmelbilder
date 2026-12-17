# Single-point order searches on the conic-selected torsor and twist

On the 96 ordinary balanced controls, the linked two-point section produced 46 direct proper divisors. On exactly the same four seeds and two points, single-point baby-step/giant-step searches produced 74 direct divisors using the original point and 75 using the twist point. All searches missed every input on the historical, hard-challenge and size-matched 28-input panels. [Original benchmark](torsor-linked-twist.md) · [Matched control and receipts](torsor-linked-twist-self-bsgs.jsonl)

| Cohort | Linked direct | Original direct | Twist direct | Linked with guards | Original with guards | Twist with guards |
|---|---:|---:|---:|---:|---:|---:|
| 24-bit prime pairs, 32 | 25 | 31 | 31 | 26 | 32 | 32 |
| 29-bit prime pairs, 32 | 15 | 23 | 25 | 17 | 24 | 25 |
| 32-bit prime pairs, 32 | 6 | 20 | 19 | 9 | 24 | 20 |
| Historical ARSE, 28 | 0 | 0 | 0 | 0 | 0 | 0 |
| Unsplit ARSE challenges, 28 | 0 | 0 | 0 | 0 | 0 | 0 |
| Matched ARSE-size controls, 28 | 0 | 0 | 0 | 0 | 0 | 0 |

The comparison was added after the 46/96 linked result. Each of the two individual control searches uses 128 baby and 128 giant entries on one point, with the same 16,384 candidate abscissa equalities per seed as the linked rectangle. For each start $P$, set $R=[2m]P$ with the previously fixed odd exponent $m$. Compare $x([i]R)$ and $x([256j]R)$ for $1\le i,j\le128$. Both controls regenerate the original conic marks from each decimal. Matching the saved $\lambda,z$ is verified separately for every seed. Zero abscissas or points at infinity yield separately counted guards. Full equal abscissas can be checked using their two ordinate differences. Each returned proper divisor was verified by division. [Replay implementation](torsor-linked-twist-self-bsgs.py)

Of the 46 direct linked successes, 40 also split directly on the original-point control and 41 on the twist-point control. Including setup and chart guards, each single-point control missed four of the linked successes. Running both controls costs twice the table budget, splits 91/96 and still misses two linked witnesses.

| Modulus | Verified factorization | Seed | Linked odd multipliers | Orders of the two $[2m]$ points at the splitting prime |
|---|---|---:|---|---:|
| 146002075246671173 | 352957669 × 413653217 | 0 | 171, 215 | 65998, 65998 |
| 228688310477488207 | 440412179 × 519259733 | 2 | 107, 1 | 53786, 53786 |

The largest integer tested for annihilation by either control is $256\cdot128+128=32896$. The two points on each active curve admit a short mutual relation even though their individual orders exceed this range. The two lane orders at the opposite primes were respectively 294212 and 1555054, and 113081 and 234743. These finite exceptions establish complementarity on small inputs.

Across the 96 inputs the two individual BSGS controls cost 4.41 CPU seconds each. The combined run took 8.89 CPU seconds there including shared origin preparation. The earlier 8.29 CPU seconds on the same inputs include the linked section and its displaced and independent-square comparison rules. A complete run of both controls on all 180 decimals took 46.01 seconds elapsed with four workers.

Independent post-seal native field arithmetic checked the complete first-hit and miss decisions for every one of the 768 small seed/lane combinations. On the original and twist controls the totals were 5,793,942 and 5,862,202 live comparisons, respectively. The full input-only receipt SHA-256 is `9f12ba5e0caadda22ed719ba79681dd19c259d5d2a848bbe1ab7e34490414104`. The native grade SHA-256 is `54cc5c29ef800286f35a083a64d7883a7c18a1e228a71a7a161264f90256e46d`. [Independent grade](torsor-linked-twist-self-bsgs-grade.json) · [Grading program](torsor-linked-twist-self-bsgs-grade.py)

## Multiplicity of a linked equality after the self comparisons

Work at one good native prime on the active curve, with both contracted points \(R,V\) in the same group after identifying the square twist. At width \(W\) the linked indices are odd integers from 1 to \(A=2W-1\). A signed cell witnesses \(aR=\sigma bV\). Count distinct signed rational numbers \(\sigma a/b\), grouping all actual cells giving the same signed rational number. This grouping allows nonunit indices and does not cancel a common factor in a group equation.

Write \(B=2W^2+W\). The single-point comparisons on \(2R\) and \(2V\) test the positive integers \(2Wj\pm i\), \(1\le i,j\le W\). The giant and baby infinity checks supply the centers \(2Wj\) and the initial interval \(1,\dots,W\). Together these cover every integer from 1 through \(B\). Suppose both orders \(m_R=\operatorname{ord}(2R)\) and \(m_V=\operatorname{ord}(2V)\) exceed \(B\), as they must when all these tests are clear **at this prime**.

Take any two actual linked witnesses. Eliminating either mark gives a determinant that kills both marks. Since all four indices are odd, the determinant is even, so half its magnitude is divisible by both \(m_R\) and \(m_V\).

* For equal signs and distinct rational numbers the half-determinant is positive and at most \((A^2-1)/2=2W^2-2W<B\). Thus at most one rational number occurs per sign.
* For opposite signs the half-determinant is \(m=(ab'+a'b)/2\le A^2<2B\). Since both doubled orders exceed \(B\), each equals \(m\). In particular a given witness \((a,b)\) can have an opposite-sign companion only if \(m_R\le A(a+b)/2\).
* In that double case \(\langle R,V\rangle\) is cyclic and both points generate it. The two integral relations have determinant of magnitude \(2m\), so the generated group has order dividing \(2m\). Each point has order \(m\) or \(2m\). Odd multipliers preserve the two-primary order of a point, so the two orders agree. If either has order \(2m\), it generates the group. Otherwise \(m\) is odd and the group generated by the two points has odd order dividing \(2m\), hence order \(m\).

For the two graded witnesses above the thresholds \(255(a+b)/2\) are 49,215 and 13,770. Their actual doubled orders are 65,998 and 53,786. Each displayed pair is primitive and its next odd rescaling already exceeds 255. This predicts exactly one active cell in each whole rectangle. A [full affine replay](linked-torsor-slope-multiplicity-check.py) enumerated all 16,384 cells at each of the four native primes and found just the two predicted cells, one per input. The supplied factors were used for this post-grade. The bound of two distinct signed slopes is sharp in an abstract cyclic group. In \(\mathbb Z/33125\), take \(R=1\), \(V=32943\). Only the cells \(183R=181V\) and \(181R=-183V\) hit, and both doubled orders exceed 32,896.

For any distribution supported on the stated local order range, let \(N\) count distinct signed rational numbers witnessed. Then \(\Pr(N>0)=\mathbb E N-\Pr(N=2)\). The correction is supported on the equal-order cyclic case above. This accounts for multiplicity conditional on a local return; estimating the incidence of a first return requires the law of the points.


## Conditioning the existing incidence law on cleared self windows

The [existing target-count theory](linked-torsor-prime-menu-theory.md) already derives the finite conic weights, distinct signed ratios, and residual-torsion fibers. The following corollary makes the additional self-window conditioning explicit; it is not a new factoring construction.

Let $G$ be a finite abelian group, $C=P+H$ with $H\le G$ and $2P\in H$, and let $Q$ be uniform on $C\setminus\mathcal D$ for a specified $\mathcal D\subset C$. For the fixed odd multiplier $m$, put $R=[m]P$, $L=[m]H$, $S=R+L$, $\kappa=|H[m]|$, and $e(v)=\#\{Q\in\mathcal D:[m]Q=v\}$. Each image $v\in S$ has surviving weight $\kappa-e(v)$.

For integer $W\ge1$, set $A=2W-1$, $B=2W^2+W$, assume $\operatorname{ord}(2R)>B$, and let $S_>=\{v\in S:\operatorname{ord}(2v)>B\}$. Let $U$ be the union of all fibers $[b]v=\pm[a]R$ for odd $1\le a,b\le A$. The exact return probability conditional on the second order window clearing is
\[
\frac{\kappa|U\cap S_>|-\sum_{v\in U\cap S_>}e(v)}
     {\kappa|S_>|-\sum_{v\in S_>}e(v)},
\]
when the denominator is positive. This sums the surviving preimage weights without canceling an index. These are native order conditions; absence of a proper gcd in a composite run alone does not establish them. A different source law requires its actual fiber weights. For the conic's fair-sign convention, use the existing two half-weight corrections at $\pm P$, not an unqualified uniform law.

If every odd index through $A$ acts invertibly on $G^*=\langle R,L\rangle$ and $\operatorname{ord}(2R)>\max(A^2,B)$, the same half-determinant argument above gives $|U\cap S_>|=2F_A$, where $F_A$ counts coprime positive odd pairs at most $A$. The odd-index automorphisms preserve $S$ and the doubled order. Equal signed rational ratios repeat; different ones cannot collide under that bound. For nonunit indices use the residual-torsion formula in the existing theory: canceling $3$ in $3v=3$ on $\mathbb Z/15$ loses the solutions $6$ and $11$.

An independent supplied-group census used $G=\mathbb Z/6054$, its odd coset, $m=3$, and excluded residues $1,3,5,7,11,17,25,101$. Widths $1,2,3,4,8$ gave $2,6,14,26,98$ distinct signed targets. At width $8$ the exact conditional count was $289/3016$: three preimages occur per image, five omitted preimages lie over targets, and all eight omissions pass the order cutoff. This checks the counting and conditioning without claiming a sampling law for a semiprime run. [Census source](linked-conditional-incidence-cyclic-check.py) · [Recorded counts](linked-conditional-incidence-cyclic-check.json)
