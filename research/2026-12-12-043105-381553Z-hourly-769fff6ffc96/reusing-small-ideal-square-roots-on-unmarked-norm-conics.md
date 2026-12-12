# Reusing small ideal square roots on unmarked norm conics

A primitive representation of \(Cd^2\) by \(a^2+Nb^2\) supplies an ideal whose square gives an explicit relation in an imaginary quadratic order. Extracting it requires no factorization of \(d\). It can be reused on helper coefficients that have a reference root modulo \(N\) but no supplied point. If any pair in a written bank gives a mixed native sign by this test, sorting quadratic ideal classes and computing a linear number of generators finds a factor.

## Extracting the ideal from a point

Let \(N>3\) be odd and nonsquare. Let \(C\) be positive, odd, squarefree and coprime to \(N\). Supply a primitive integer solution
\[
      a^2+Nb^2=Cd^2,\qquad d>0,\quad (d,N)=1.                 \tag{1}
\]
The integers \(a,b\) are coprime: a common prime would have its square dividing \(Cd^2\) and would therefore also divide \(d\). In particular \((b,Cd)=1\), by reduction at each prime of \(Cd\). Use the order \(A=\mathbb Z[\omega]\) with \(\theta=\sqrt{-N}\) and
\[
 \omega=\begin{cases}\theta,&N\equiv1\pmod4,\\(1+\theta)/2,&N\equiv3\pmod4.\end{cases}
\]
This written order suffices even if \(N\) has square factors. Its discriminant is \(-4N\) or \(-N\). Every unit is \(\pm1\): a nonzero coefficient of \(\omega\) contributes at least \(N\) or \(N/4>1\) to the norm. The ring map \(s:A\to\mathbb Z/N\) sends \(\theta\) to zero, hence \(s(\omega)=0\) or \(1/2\).

If \(d\) is odd, set \(\epsilon=1\). If \(d\) is even, reduction modulo four forces \(a,b\) odd and \(N\equiv3\pmod4\); set \(\epsilon=2\). Then
\[
 \beta=(a+b\theta)/\epsilon=x+y\omega\in A,\qquad e=d/\epsilon,\qquad
 \mathrm{Nm}(\beta)=Ce^2,\qquad s(\beta)/e=a/d\pmod N.           \tag{2}
\]
Here \((y,Ce)=1\). At odd primes this follows from \((b,Cd)=1\), and in the only case where \(e\) can be even we have \(y=b\) odd. For \(N\equiv3\pmod8\) and even \(d\), reduction modulo eight gives \(v_2(d)=1\). The prime 2 is inert in \(A\) since the polynomial of \(\omega\) reduces to \(X^2+X+1\); there is no integral ideal of norm \(d\) in this case. For \(N\equiv7\pmod8\), an even \(d\) must be divisible by four. The polynomial has two simple roots at 2, and (2) retains the remaining 2-part in \(e\).

Write \(f(X)=X^2-gX+j\) for the polynomial of \(\omega\). Compute \(t=-x/y\bmod Ce^2\), which satisfies \(f(t)=0\bmod Ce^2\). For each \(m\mid Ce^2\) put \(B_m=(m,\omega-t)\). Evaluation at \(t\) gives \(A/B_m=\mathbb Z/m\), so \(B_m\) has norm \(m\). The derivative \(2t-g\) is a unit at every prime of \(Ce\). Its square at an odd such prime is the order discriminant modulo that prime. If 2 divides \(e\), then \(g=1\).

For \(mn\mid Ce^2\) we have \(B_m B_n=B_{mn}\), even when \(m,n\) share prime factors. The product generators are \(mn,m(\omega-t),n(\omega-t)\) and
\[
            (\omega-t)^2=(g-2t)(\omega-t)-f(t).
\]
Since \(mn\mid f(t)\) and \((m,n,g-2t)=1\), they generate \(\omega-t\) as well as \(mn\). Each \(B_m\) is invertible. The two evaluation ideals at \(t\) and \(g-t\) modulo \(m\) are comaximal by the unit derivative. Subtracting the two evaluations of a linear polynomial shows their intersection is \(mA\). Thus \(B_m\overline B_m=mA\), including on the retained split branch at 2.

The principal ideal \((\beta)\) lies in \(B_{Ce^2}\) and has the same norm. With \(I=B_C\) and \(K=B_e\) this proves
\[
                       (\beta)=I K^2,\qquad \mathrm{Nm}(K)=e.           \tag{3}
\]
The same lifted root is used on any common prime powers of \(C\) and \(e\). In the even-denominator case the original principal ideal is \((a+b\theta)=(2)IK^2\), with the scalar accounted for by (2). Extraction costs polynomially many bit operations in the written inputs. At modulus one the evaluation condition is empty.

## Testing the target ideals

Supply invertible integral target ideals \(I_i\) of the same order with norms \(C_i\) coprime to \(N\) and reference roots \(h_i^2=C_i\pmod N\). Supply written invertible integral donor ideals \(K_j\) of native-unit norms \(e_j\). They may come from (3), including from a point whose native root agrees with its reference. Each target orientation counts as a separate input. Seek a principal product and evaluate its normalized mark
\[
             I_iK_j^2=(\gamma_{ij}),\qquad
             z_{ij}=s(\gamma_{ij})/(h_i e_j)\pmod N.                   \tag{4}
\]
The norm gives \(z_{ij}^2=1\pmod N\); its class up to global sign is independent of the generator. Any value outside \(\{1,-1\}\) splits the odd modulus by the two gcds.

Compute the class keys \([I_i]\) and \([K_j]^{-2}\) by reduction of primitive positive binary quadratic forms of the order's discriminant. On a positively oriented ideal basis, the norm form divided by the ideal index gives its key after proper reduction. Use the unique reduced representative \([A_0,B_0,C_0]\) with \(|B_0|\le A_0\le C_0\) and \(B_0\ge0\) if \(|B_0|=A_0\) or \(A_0=C_0\). Conjugation gives the inverse class. Ideal multiplication, integral basis reduction and form reduction have polynomial written bit cost. Comparing classes this way requires no class number. [Sutherland, *Order computations in generic groups*, section 10.2](https://math.mit.edu/~drew/sutherland-phd.pdf#page=154) · [Magma handbook, binary quadratic forms and invertible ideals](https://docs.magma-maths.org/LatticesQuadraticForms/BinaryQuadraticForms/introduction.html)

Sort the two lists by key. All products in (4) for a matching key are principal. A shortest element of the product ideal, computed by Gauss reduction in its complex embedding, generates it: the minimum norm of an element equals the ideal norm precisely when the ideal is principal, by containment and equality of index. Choose a row \(i_0\) and a column \(j_0\) for that key. Every product of generators satisfies
\[
            \gamma_{ij}\gamma_{i_0j_0}=\pm\gamma_{ij_0}\gamma_{i_0j}   \tag{5}
\]
because the two sides generate the same ideal. All four real-coordinate residues are native units. The denominators of (4) satisfy the same identity without a sign. Thus if each entry on the chosen row and column is \(\pm1\), then every entry for that key is \(\pm1\). For \(T\) targets and \(S\) donors the existence test needs at most \(T+S\) generators across all groups and \(O((T+S)\log(2+T+S))\) key comparisons. Its per-operation bit cost is polynomial in the largest written input. Listing all successful pairs would also charge their output count.

A fixed donor can also test previously unwritten pair products. Give two disjoint lists of oriented prime ideals above split primes of the same native unit residue \(h\). Every cross-pair then has reference \(h\). For each left class \(X\) look up the right class \([K]^{-2}X^{-1}\); (5) applies within each match with the two prime lists as its axes. Sorting plus a linear number of generators detects any informative pair in the complete Cartesian product. An additional condition such as a specified numerical gap between the two primes requires its own eligibility argument. The two lists of primes are supplied.

## Retrospective check with target points withheld

The source was a published prospective four-modulus search. The transfer was selected after its full data were available. A separate comparison plan records that the 24-bit worked result was already known before the 32-bit comparison ran. The fixture projection exported the modulus, one synchronized point from a donor rectangle, and only the public primes and row labels of every other retained rectangle at that modulus. The transfer program had no native factor, target point or target gcd. A separate scoring program compared its results with the earlier point lists. [Original search and outcomes](https://github.com/sashakolpakov/wimmelbilder/blob/a595993f65b8b589818717a9b0fc3d9c2043f357/research/2026-12-12-041736-969885Z-hourly-e9a839331e39/all-sheet-norm-conics-on-a-prospective-four-modulus-panel.md)

| Modulus | Donor denominator | Other rectangles | Oriented targets | Donor choices | Principal pairs | Rectangles split | Earlier successes among these rectangles |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10,805,027 | 9 | 12 | 336 | 2 | 4 | 2 | 6 |
| 2,775,475,883 | 111 | 2 | 56 | 2 | 0 | 0 | 1 |

At 24 bits the donor was the crossed channel at lower center 181278274357139 and upper index 602, with \(a/d=h=255305\pmod N\). Its norm-nine ideal and its conjugate supplied the two values 4 and 78 for \(\omega\) modulo 81 in their squares. The matched forms were \([81,\pm7,33349]\), each with two targets and one donor. At center 181278273844331, upper index 205, the crossed channel gave the root 2650241 against reference 5659348. The two gcds were 2953 and 3659. At center 181278274112459, upper index 1178, the left channel gave root 6927416 against reference 2247555 and the same factors. Each generator was read at denominator nine in \(A\). Clearing the factor of two gave denominator 18 on the earlier integral conic. Both rectangles had also succeeded in the original search.

At 32 bits the only nonempty donor rectangle with no earlier hit was at lower center 46564758397525691, upper index 332. Its synchronized crossed-channel point had denominator 111 and root 181630994. Neither donor choice matched any target, including the rectangle that the original search had split at denominator 359. The two larger moduli had no points in the original data to donate. On the two tested inputs, direct principality checks of all 672 and 112 products, respectively, agreed with the class-key computation. No additional prime rows were generated.

The evidence includes the comparison plan, fixture constructor, redacted inputs, class-key and direct implementations, and separate comparison with the original outcomes. The finite gain is reconstruction of informative target marks from one synchronized donor and unmarked target coefficients. Neither comparison increased the number of rectangles split in the original study. The theorem provides no general density for the class matches or their mixed signs.
