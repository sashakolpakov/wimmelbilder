# Subset sections on horizontal CM cycles

A decimal modulus sufficed to compile cycles of 11 and 17 distinct CM positions on each of three inputs. At the unique Frobenius-fixed CM vertex of the inert prime, the 11-cycle section supplies **10 distinct rational targets** and the 17-cycle section supplies **70**. Both counts survived replacing the \(j\)-invariants by actual doubled elliptic-curve abscissas. The prewritten hashed scalar missed on all three inputs at both arities, and all unary comparisons gave gcd one. [Frozen modulus-only protocol](cm-horizontal-orbit-section-protocol.md) · [Primary receipts](cm-horizontal-orbit-section.jsonl) · [Doubled-section protocol](cm-horizontal-kummer-extension-protocol.md) · [Extension and separation receipts](cm-horizontal-kummer-extension.jsonl)

| Decimal input label | Bits | \(D\) at \(h=11\) | \(D\) at \(h=17\) | Original tensor / unary | Doubled tensor / unary |
|---|---:|---:|---:|---|---|
| fresh-24-00 | 48 | −967 | −383 | all gcds 1 | all gcds 1 |
| matched-hard-0 | 928 | −1303 | −383 | all gcds 1 | all gcds 1 |
| hard-0 | 928 | −167 | −1663 | all gcds 1 | all gcds 1 |

**Compiling the section.** Take a negative fundamental \(D\equiv1\bmod8\) with prime class number \(h\) and \((D/n)=-1\). For these \(D<-8\), a norm-two element would require \(a^2+|D|b^2=8\), which has no integer solution. The two primes over 2 therefore generate the class group in opposite directions. Over characteristic zero, their actions give the two horizontal neighbours of each \(j\)-invariant. At a good inert prime Frobenius acts on the \(h\)-cycle by reflection and fixes exactly one vertex. Discriminant and leading-norm checks in the computation ensure separable roots and a monic quadratic common factor upon reduction. [Sutherland, *Isogeny volcanoes*, §2.9](https://msp.org/obs/2013/1-1/obs-v1-n1-p25-p.pdf#page=10) · [Cremona and Sutherland, §2.3](https://lucant.org/papers/2023/230123-Cremona.pdf#page=4)

In \(A=(\mathbf Z/n)[X]/H_D\), reduce \(H_D(Y)\) modulo the monic cubic \(\Phi_2(X,Y)\). In each of the six cases its leading coefficient had unit norm. Normalization produced \(Y^2-S(X)Y+P(X)\). The program checks the quadratic divides both polynomials. In the resulting quadratic algebra set \(j_0=X,\ j_1=Y\) and \(j_{a+1}=S(j_a)-j_{a-1}\). The independent identities \(j_h=X,\ j_{h+1}=Y\), quadratic conjugation \(j_a\mapsto j_{h-a}\), and \(\sum_{a=1}^{(h-1)/2}(j_a+j_{h-a})=-[X^{h-1}]H_D-X\) held in every case.

For \(m=(h-1)/2,\ s=\lfloor m/2\rfloor\), choose all \(s\) of the \(m\) paired traces \(T_a=j_a+j_{h-a}\). The test multiplies \(t-\sum_{a\in I}T_a\) for those subsets and takes the norm gcd with \(n\). Each section involves \(2s\) distinct curve positions, four at \(h=11\) or eight at \(h=17\). The code checks \(H_D(t)\) and the norm of \(\prod_a(t-T_a)\) on the same scalar. The primary run took at most 1.09 seconds per case on this machine, excluding interpreter startup. [Compiler](cm-horizontal-orbit-section.py)

**Doubled points and separation.** For \(k=j/(j-1728)\) use the twist \(y^2=x^3-3k f^2x-2kf^3\) with \(f=8-8k\). The point \((2f,f^2)\) has doubled abscissa \(4+14k+9k^2/4\). The calculation verified the curve equation and the tangent formula over the compiled algebra after checking denominators. Evaluating this rational coordinate at each \(j_a\) gives the transformed trace pairs. The original and transformed coordinates thus use the same cycle and the same hashed scalar. The duplication is an explicit rational function of \(j\), which gives a direct arithmetic comparator.

The separate grade takes all equal-size subset differences after canceling common indices. Positive and negative supports are disjoint and have the same size; only one of the two signs is needed. Their counts are 25 and 553. In all six cases, on each of the original and doubled coordinates, the product of the differences had a unit resultant norm modulo \(n\). Thus at **each individual base vertex** the 10 or 70 subset values are pairwise distinct after reduction at either hidden prime. At the inert fixed vertex each \(+a,-a\) pair is conjugate and its trace belongs to the native prime field. A fresh uniform scalar modulo that prime has probability exactly \(10/r\) or \(70/r\) of hitting this particular vertex on the respective section. Other vertices can change the total native rate. The one prewritten scalar produced zero factors in the tested panel. [Independent resultant grade](cm-horizontal-kummer-extension.py)

The reusable arithmetic routine takes the numerical modulus and the three public coefficient arrays (H,S,P), returns both sets of registered traces and opens no data files. Its output matched both sealed trace digests on every case. [Registered trace helper](cm_horizontal_registered_traces.py)

Run the following commands from this directory with python-flint installed. The first command accepts a decimal integer and class number. The second replays the separate check from the frozen public primary receipt.

~~~sh
python3 cm-horizontal-orbit-section.py 164099891589967 11
python3 cm-horizontal-kummer-extension.py fresh-24-00 11
~~~
