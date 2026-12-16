# Powered Cayley graphs on two elliptic two-torsion fibres

The registered two-fibre graph split **41 of 210** exhaustive small prime pairs. Rotating its second torsion sheet split 14, and substituting the second origin split 10. The four-fibre determinant increased the registered count to **51/210**. On ordinary fresh products whose two primes each exceed 4,096, both sections split **0/384**. Historical, size-matched and hard panels each gave **0/28** for both sections, with both origins valid throughout. The hard challenge contribution is zero.

## The written sections

Take the elliptic curves with cubic right sides
$$f(X)=X^3-tX^2-(t+3)X-1,\qquad
g(Y)=Y^3-(t^2+2t+6)Y^2+(t^2+4t+9)Y-1.$$
The nonzero two-torsion matches by $(a,0)\mapsto(a^2,0)$. Indeed the three squares of roots of $f$ give the coefficients of $g$ by the elementary symmetric functions. The roots of $f$ have product one and its discriminant is $(t^2+3t+9)^2$. The additional discriminant factor for the squared roots is $(t^2+3t+1)^2$. Away from these discriminants, the three sheets are permuted cyclically by $\sigma(a)=-(1+a)/a=t+2+ta-a^2$. Any permutation of the nonzero points of a group of type $(2,2)$ is a group isomorphism.

Sample $t,c_0,c_1$ in the frozen, modulus-derived SHAKE schedule. At each origin take the two rational evaluations
$$U=\frac{c+a}{c-a},\qquad V=\frac{c^2+a^2}{c^2-a^2}.$$
The numerical relation $2UV=U^2+1$ holds identically on corresponding sheets. For $e=n,n^2$ let $A_e=2U^eV^e$, $B_e=U^{2e}+1$. The **two-fibre section** uses $A_e-B_e$; the **four-fibre section** uses $A_e\sigma(B_e)-B_e\sigma(A_e)$, after testing that $B_e$ is a unit on every sheet. The second determinant checks equality of two transported ratios on adjacent matched sheet pairs. One partial common sheet already kills the norm modulo its native prime. Check both the norm and coefficient gcds over the original composite. Every reported proper divisor passed exact division.

The wrong-sheet control replaces $V$ by $\sigma(V)$, and the wrong-seed control uses the other written $c$ only for $V$. All variants share the same powered values. The first pass also used the adjacent exponents $n+2,n^2+2$ and checked $U^e=1,V^e=1$ directly. On the 210 cases those adjacent clocks gave 26 registered exact splits, and the two individual identity checks gave zero and one at the main clocks. The original 48 generated, larger small controls gave zero main-section splits and one setup split. All eight prime sanity inputs satisfied each regular exact-graph check at their own Frobenius clocks. The first pass took 55.37 wall seconds overall, including 5.49 process seconds on the 28 hard inputs. [Initial freeze](shanks-paired-torsion-freeze.json) · [Original outcomes](shanks-paired-torsion-rows.jsonl) · [Score by cohort](shanks-paired-torsion-seal.json)

## Size repeat and a stronger one-fibre control

The independent holdout drew 96 fresh products at each indicated prime scale with primality-only acceptance and removed duplicate products before the solver ran. The power propagation stayed fixed. The projective run took 35.61 wall seconds, including 5.02 process seconds on the hard panel. After seeing the paired graphs, a separately frozen, stronger single-fibre comparator checked each powered $W\in\{U,V\}$ against all $\pm\sigma^k(W)^{\pm1}$, $0\le k<3$, at both clocks. That retrospective comparator used 77,904 inexpensive norm/content checks over 870 inputs and took 27.47 wall seconds. The primary experiments read $n$ alone. [Projective freeze](shanks-paired-projective-freeze.json) · [Projective records](shanks-paired-projective-rows.jsonl) · [Fixed-point control freeze](shanks-paired-fixedpoints-freeze.json) · [Fixed-point outcomes](shanks-paired-fixedpoints-rows.jsonl)

| Input panel | Inputs | Setup | Exact (linked / rotated / swapped) | Four-fibre (linked / rotated / swapped) | Strong one-fibre |
| --- | ---: | ---: | ---: | ---: | ---: |
| All distinct primes 11 through 97 | 210 | 69 | 41 / 14 / 10 | 51 / 20 / 18 | 79 |
| Primes in [128,256) | 96 | 12 | 10 / 8 / 3 | 10 / 4 / 3 | 41 |
| Primes in [512,1024) | 96 | 2 | 4 / 2 / 0 | 3 / 2 / 0 | 25 |
| Primes in [4096,8192) | 96 | 0 | 0 / 0 / 0 | 0 / 0 / 0 | 6 |
| Three further dyads starting at $2^{16},2^{24},2^{32}$ | 288 | 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 |
| Historical split RSA | 28 | 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 |
| Generated size-matched | 28 | 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 |
| Hard RSA | 28 | 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 |

On the first 210 products, 19 exact hits missed all the originally frozen comparison arms and setup at the main clock. Adding the stronger one-fibre comparator and the four-fibre denominator guard left zero of those inputs exclusive against the complete comparison union. At the two fresh smallest dyads, three exact hits and four four-fibre hits remained on inputs where the setup, same-section rotated and swapped controls, denominator, and strong one-fibre union all missed. These are counts of distinct inputs within each method and may overlap across methods.

## Two verified holdout examples

* **Exact section.** $n=449623=521\cdot863$, $t=120507$, $c=246912$, $e=n$. The defect polynomial is $96170+330493X+80191X^2$ and its norm modulo $n$ is $352104$, giving gcd 863. The roots at 863 are $56,600,757$ and the defects there are $0,210,448$. On the successful sheet $(U,V)=(549,56)$ propagates to $(433,73)$. At 521 the cubic is irreducible. Every setup, rotated, swapped and stronger single-fibre test missed.
* **Four-fibre section.** $n=712729=809\cdot881$, $t=77331$, $c=420721$, $e=n$. The three ratios $A_e/B_e$ are $155,12,96$ at 809 and $811,114,811$ at 881. The repeated nonidentity field element 811 gives a genuine section hit; the determinant norm is $199987$ and its gcd is 881. The exact-section norm is $136956$, coprime to $n$. Every setup, rotated, swapped and stronger single-fibre test missed.

## Which successes disappear with increasing size?

For native primes $r,q$, powering a regular coordinate by $n^j$, $j=1,2$, is powering by $q^j$ followed by the $j$th power of the Frobenius at $r$. All graph, content and norm-zero tests are preserved by that common field automorphism. The independent grader used the homogeneous forms $c+a$, $c-a$, $c^2+a^2$ and local polynomial gcd degrees, accounting for partial and full sheets separately. It checked 18,584 native records, and the projective repeat reproduced all 2,836 overlapping original graph/control checks exactly. The hard inputs were graded only by integer division. [Executable grade](shanks-paired-native-grade.py) · [Independent native results](shanks-paired-native-grade.json)

When $f$ splits at $r$, $q^j\equiv1\pmod{r-1}$ is sufficient for a graph identity throughout the field. In a common dyad $r,q\in[Y,2Y)$, the classes for either $j$ lie among the roots of $X^2=1\bmod(r-1)$. There are at most $2^{1+\omega(r-1)}$ roots by CRT, and each class contains $O(1)$ integers in this dyad. The fraction of primes $q$ satisfying this sufficient condition is $Y^{-1+o(1)}$ by the prime number theorem. In the inert cubic, the sufficient whole-field Frobenius condition is $q^j\equiv r^k\pmod{r^3-1}$ for $k=0,1,2$. Both sides as written are below the modulus for large $Y$, precluding equality for distinct primes. The field-wide sufficient criterion occurred on 23 of the 41 initial exact successes and on 3 of the 10 and 1 of the 4 fresh exact hits. Other successes arose from individual elements. This distinction also occurs on the four-fibre section.

A separate uniform one-clock bound applies on close dyads. Fix regular $t$ at $r>3$, let $\Delta=q-r$ with $0<|\Delta|<r-1$, and vary a uniform written origin $c$ in $\mathbb F_r$. At a chosen sheet $a$, write $b=a^r$. On this grid $U(c;a)^q=U(c;a)^\Delta U(c;b)$ and likewise for $V$. Put $D=1+|\Delta|$. Clearing denominators in $(U^q+U^{-q})/2=V^q$ gives a polynomial in $c$ of degree at most $4D$. It is nonzero. The coefficients of $c^{-2}$ at infinity would otherwise require
$$ (\Delta a+b)^2=\Delta a^2+b^2. $$
For a split root this reduces to $\Delta(\Delta+1)a^2=0$, impossible here as $\Delta$ is nonzero and even and $|\Delta|<r-1$. For an inert root it would put $a^r/a$ in $\mathbb F_r$. This would imply $a^r=ha$ for a nontrivial cubic root of unity $h\in\mathbb F_r$, making both the trace and the second elementary symmetric function of $a$ vanish. They equal $t$ and $-(t+3)$, which cannot both vanish for $r>3$. Thus the regular exact hit probability at this clock is at most $4D/r$ at an inert prime and $12D/r$ on the union of three split sheets, capped at one. This is an upper bound for a uniform physical origin. It does not assert that deterministic SHAKE centers are random, or bound arbitrary higher clocks.

