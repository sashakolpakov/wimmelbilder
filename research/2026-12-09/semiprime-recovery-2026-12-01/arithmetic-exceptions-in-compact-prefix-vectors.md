# Arithmetic exceptions in compact operand-prefix vectors

The [compact-prefix source](compact-vectors-of-operand-prefix-masses.md) acquires all operand-prefix masses for a supplied low-frequency window as a common background plus an explicit correction. Here the possible correction labels are identified exactly. One deterministic pretest covers a whole family of windows and ternary moduli. A census on actual balanced semiprimes then tests whether that family can force a true exceptional label on every input. Choices inside the declared family may depend arbitrarily on the input and previous readings.

## Exact exceptional labels

Let \(N>1\), \(3\nmid N\), and \(M=3^m\) for an integer \(m\ge1\). Write \(e_D(t)=\exp(2\pi it/D)\), and put
\[
 J=3^{\lceil m/2\rceil},\qquad R=M/J=3^{\lfloor m/2\rfloor}.
\]
Assume \(R\ge3\) and an integer cutoff \(1\le F<R\). For a mode \((u,v)\ne(0,0)\) with \(|u|,|v|\le F\), define
\[
 C_a(u,v)=\sum_{\substack{x\bmod M\\3\nmid x\\x\equiv a\ (J)}}
                    e_M(ux+Nv x^{-1}).
\]
Nonunit prefixes have coefficient zero. The universal exceptional set consists of unit prefixes for which some such coefficient is nonzero; formulas involving inverses below use unit prefixes. A window can give a smaller correction by cancellation or vanishing Fourier coefficients, but cannot add prefixes outside this set.

Put \(g=3^t\), where \(t=\min(v_3(u),v_3(v))\) and \(v_3(0)=+\infty\). Since \(g\le F<R\), \(M/g>J\). Expanding the inverse on \(x=a+Jw\) is exactly affine modulo \(M/g\), because \(J^2\) is divisible by \(M/g\). The geometric sum therefore gives
\[
 C_a(u,v)=
 \begin{cases}
 (M/J)e_{M/g}\big((u/g)a+N(v/g)a^{-1}\big),
       &(u/g)a^2\equiv N(v/g)\pmod{R/g},\\
 0,&\text{otherwise}.
 \end{cases}                                                        \tag{1}
\]
The congruence makes the phase independent of the representative of \(a\bmod J\). For an actual ordered pair \(pq=N\), both operands are units at three, and (1) is precisely
\[
 \boxed{\quad C_{p\bmod J}(u,v)\ne0
                  \quad\Longleftrightarrow\quad R\mid up-vq.\quad}   \tag{2}
\]
Common valuations matter: after division by \(g\), the condition is modulo \(R/g\). Unequal valuations of \(u,v\) cannot satisfy it. An axis mode also has no support, since its nonzero coordinate has magnitude below \(R\). The excluded mode \((0,0)\) is the common background.

For a surviving mode, \(u/g,v/g\) are units. Its quadratic congruence has zero or two roots modulo \(R/g\), found by elementary lifting at three. Each root has \(gJ/R\) lifts modulo \(J\). Thus the support has at most \(2g\) prefixes for even \(m\), and \(6g\) for odd \(m\). In the latter case \(J=3R\), and all three lifts of each qualifying class modulo \(R\) occur. Modes of common valuation \(t\) number at most \(8F^2/9^t\), including possible zero-coordinate modes in this upper bound. Hence at most
\[
                         48F^2\sum_{t\ge0}3^{-t}=72F^2             \tag{3}
\]
mode-prefix incidences are generated. This recovers the source's actual sparse inventory.

## One pretest for nested moduli

Suppose all allowed effective conductors \(R_i=3^{r_i}\) are divisible by a supplied \(R_0=3^{r_0}\), and every allowed mode lies in the common origin-centered square \(|u|,|v|\le F<R_0\). Any true exceptional pair for any choice satisfies
\[
                              R_0\mid up-vq.                       \tag{4}
\]
For each mode solve the unit quadratic modulo \(R_0/g\) and list its at most \(2g\) lifts modulo \(R_0\). Merging all lists costs \(O(F^2)\) incidences. Test those residues by the [unfactored-period progression receiver](../divisor-search-in-an-affine-lattice-with-unfactored-period.md), on \(x=a+R_0z,\ y=w\). Its complete work is
\[
           O(F^2)\left(1+\frac{N^{1/4}}{R_0}\right)
                         \operatorname{poly}(\text{written lengths}). \tag{5}
\]
Every returned divisor is verified. Failure excludes a proper divisor from the exceptional set of every later allowed choice, even if those choices depend on \(N\), readings or failed tests. This is an acquired pretest, not an assertion that it succeeds. Varying smooth-window coefficients within the common frequency budget supplies no additional candidate classes.

Alternatively complete the two roots modulo \(R_0/g\) directly. Each mode then costs \((1+N^{1/4}g/R_0)\) times polynomial bit work; summing the valuation counts gives (5) again. The smaller effective period caused by a common power of three therefore retains its actual completion price. A bounded conductor, including \(R_0=1\), is handled by the ordinary unconditioned receiver.

## A guaranteed geometric baseline

For units \(p,q\bmod R\), the lattice \(\{(u,v):up-vq\equiv0\pmod R\}\) has determinant \(R\). For \(1\le V<R\), place the \(V+1\) residues \(vqp^{-1}\bmod R\), \(0\le v\le V\), into \(V\) intervals partitioning \([0,R)\), each of length \(R/V\). Two lie in one interval. Their difference gives
\[
 0<|v|\le V,\qquad 0<|u|\le\lceil R/V\rceil,\qquad up-vq\equiv0\pmod R.
                                                                    \tag{6}
\]
The first coordinate cannot vanish because \(qp^{-1}\) is a unit and \(0<|v|<R\). Thus the complete origin-centered rectangle with \(U=\lceil R/V\rceil\) forces a useful relation. Taking \(U,V\asymp\sqrt R\) keeps both below \(R\) for \(R\ge9\); bounded cases are direct.

For such a rectangle the valuation counts give \(O(UV)\) root incidences: at valuation \(t\) there are at most \(4UV/9^t\) modes and \(O(3^t)\) lifted roots per mode. Enumerating and completing the guaranteed list therefore costs
\[
 O(UV)\left(1+\frac{N^{1/4}}R\right)\operatorname{poly}(\log N+\log R)
       =O(R+N^{1/4})\operatorname{poly}(\log N+\log R),\qquad UV=O(R).        \tag{7}
\]
At \(R\asymp N^{1/4}\) this uses a numerical \(N^{1/4}\) inventory. It is an unconditional construction with that price, not a lower bound on every possible construction.

## A common-band census on actual semiprimes

Fix a sufficiently large integer \(U\) and the common band \(U<N\le2U\). Declare integer envelopes \(B,F\ge1\), and allow arbitrary powers of three satisfying
\[
 \frac{\sqrt N}{B^2}\le M\le B^2\sqrt N,\qquad
 J=3^{\lceil(\log_3M)/2\rceil},\qquad |u|,|v|\le F.                  \tag{8}
\]
The frequency boxes are origin-centered. Let \(R_0\) be the largest power of three not exceeding \(U^{1/4}/(3B)\), and assume \(R_0\ge3\), \(F<R_0\). Then
\[
 \frac{U^{1/4}}{9B}<R_0\le\frac{U^{1/4}}{3B},\qquad
 \frac MJ\ge\sqrt{M/3}\ge\frac{U^{1/4}}{\sqrt3 B}>R_0.               \tag{9}
\]
All effective conductors are powers of three, so each is divisible by this common \(R_0\). This choice precedes any particular input-dependent or adaptive choice.

Take primes in the disjoint fixed-ratio intervals
\[
 \sqrt U\le p\le\frac{21}{20}\sqrt U,\qquad
 \frac{13}{10}\sqrt U\le q\le\frac75\sqrt U.                         \tag{10}
\]
Their products lie in \((U,2U]\). They are distinct primes different from three, and unique factorization makes \((p,q)\mapsto pq\) injective on this population. Its only divisors strictly between one and the input are \(p,q\).

Fix \(p\). First count ordinary integers \(q\) coprime to three, without using any theorem about primes in progressions. A mode with equal valuations \(t\) imposes the single class
\[
       q\equiv (u/3^t)p\,(v/3^t)^{-1}\pmod{R_0/3^t}.
\]
The interval in (10) contains at most \(\sqrt U\,3^t/R_0+1\) integers in that class. Unequal valuations and axis modes impose no unit class. Summing over at most \(4F^2/9^t\) equal-valuation modes proves
\[
 \#\{q\text{ in the interval}:3\nmid q,\ q\text{ satisfies some allowed relation}\}
                  \le C F^2\left(\frac{\sqrt U}{R_0}+1\right).       \tag{11}
\]
This is a union upper bound, so repeated residues cause no problem. If \(q\) rather than \(p\) is the exceptional operand, interchange \(u,v\). The symmetric frequency square already includes that relation, so (11) covers both ordered orientations.

Only now apply the ordinary prime number theorem to (10). Each interval contains \(\asymp\sqrt U/\log U\) primes; hence there are \(\gg U/\log^2U\) semiprimes in this population. Divide (11) by the number of primes in the second interval, then sum over the primes \(p\). The fraction admitting any exceptional proper-divisor label is at most
\[
 C F^2\log U\left(\frac1{R_0}+\frac1{\sqrt U}\right)
                    \le \frac{C'F^2B\log U}{U^{1/4}}.               \tag{12}
\]
No prime number theorem in arithmetic progressions is used. [Ordinary prime number theorem, DLMF 27.12.5](https://dlmf.nist.gov/27.12.E5)

Set \(Q_U=(\log U)^{1/4}(\log\log U)^{3/4}\). If \(B,F\le\exp(C_0Q_U)\) for a fixed \(C_0\), the finite-regime conditions hold for sufficiently large \(U\), and (12) is \(U^{-1/4+o(1)}\). Most of these actual balanced semiprimes have no exceptional proper-divisor label for any allowed mode or modulus. Arbitrary input-dependent or adaptive selection within the envelopes is covered because the count unions over the entire arithmetic family.

This rules out an all-input forcing guarantee within (8), not efficient factoring of the uncovered inputs. Incidental arithmetic exits, information extracted without a true exceptional label, translated high-frequency carriers and modes outside the declared budgets are outside the statement. The uniform background remains part of the acquired vector. The source's conditional completion guarantee is unchanged; no all-input useful selector is supplied here.
