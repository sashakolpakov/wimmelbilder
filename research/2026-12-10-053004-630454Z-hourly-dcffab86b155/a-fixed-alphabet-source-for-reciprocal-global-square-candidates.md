# A fixed-radix source for reciprocal global-square candidates

Let \(n\) be an odd composite integer coprime to 3. Set \(a=\lceil\log_3 n\rceil\), \(N=3^a n\), and \(k=\lceil(\log_2 N)/4\rceil\), using integer power comparisons. Thus \(n^2\le N<3n^2\) and \(\sqrt N\le 2^{2k}<4\sqrt N\). Fix a monic irreducible reciprocal binary polynomial \(h\) of degree \(2k\). Its coefficient of \(Z^i\) is \(h_i\in\{0,1\}\).

**Theorem.** From \(n,h\) one can compute a positive \(\kappa\le8400\), count the following entire family, and sample a uniform member with all coefficients returned:
\[
 \mathcal F=\{F\in\mathbb Z[Y]\ \text{monic reciprocal of degree }2k:
      F\bmod2=h,\ \|F\|_\infty\le(2k+1)H^2,\ F(4)=\kappa N\},
 \qquad H=100000.                                               \tag{1}
\]
The count is deterministic, and the sampler has expected bit cost polynomial in \(\log n\). For sufficiently large \(n\) every choice of \(h\) gives a member of (1) for which a root is a square in its number field and the resulting polynomial factors exhibit a proper divisor of the **original** \(n\). A supplied \(h\) may also be replaced by a uniform independently sampled irreducible reciprocal \(h\), with expected polynomial work. Inputs divisible by 2 or 3 and the finitely many bounded small inputs can be handled directly. The theorem gives nonempty useful support. The probability of drawing such a member uniformly from (1) is a separate quantity.

## A deterministic multiplier and a bounded square root

Put \(\kappa=175z\), where \(1\le z\le48\) is the unique representative satisfying
\[
       175zN\equiv1+4(2h_2-h_1)\pmod{16},\qquad z\equiv1\pmod3.
\]
Choose an unknown split \(n=pq,\ 1<p\le q\) only for the existence argument. Some \(0\le j\le a\) makes \(P=3^jp,\ Q=3^{a-j}q\) have ratio in \([1/3,3]\), by rounding \((a+\log_3(q/p))/2\). The divisors \(1,7\) of 7 represent both units modulo 4. Choose \(D\) among them to make \(5DP\equiv1+2h_1\bmod4\). Let \(d=5D,\ e=5(7/D)z\), and \(x=dP,\ y=eQ\). Then \(xy=\kappa N\), both values are divisible by 5, and
\[
              x+y\equiv2+8h_2\pmod{16},\qquad
              x-y\equiv4h_1\pmod8.
\]
Indeed \((x-1)^2\equiv4h_1\bmod16\). Add \(xy-1-8xh_2\) to this square and divide by the odd unit \(x\) modulo 16 to get the sum congruence. Subtract it from \(2x\) modulo 8 to get the difference. This specializes the multiplier construction to a deterministic, two-residue cover. [Divisors of one sampled multiplier](multiscale-divisor-coverage-for-a-single-reciprocal-multiplier.md#one-multiplier-in-the-reciprocal-coefficient-family).

Write \(G_0\) for the zero-one lift of \(h\). Allow its \(k\) free reciprocal coefficients \(b_i\) to vary in their prescribed parities. At the positive radix the weights are \(V_i=2^i+2^{2k-i}\) for \(1\le i<k\), and \(V_k=2^k\). The negative radix multiplies each by \((-1)^i\). The gcd in either parity, starting at \(r=1\) or \(2\), is \(2^r\) times 5 if \(k-r\) is odd and \(2^r\) otherwise. This follows by taking the outermost and innermost weights. Subtract the corresponding evaluations of \(G_0\) from \(x,y\), and take their sum and difference divided by four. The displayed congruences give the required powers of two for the even and odd targets, respectively. In the parity requiring 5 the variable weights are multiples of 5, as are the target evaluations. For the even sum in odd degree parameter \(k\), the outer contribution \(1+4^k\) is also a multiple of 5. Bézout’s identity in each parity now gives an integral solution \(G(2)=x,\ G(-2)=y\) with the prescribed reduction. [Evaluation lattice](global-square-members-in-bounded-reciprocal-fibers.md#2-the-exact-two-evaluation-lattice).

To bound its coefficients, first use a real solution obtained by changing just \(b_1,b_2\) in \(G_0\). Each changes by at most \(8(1+\kappa)\), since \(P,Q\le\sqrt{3N}\), \(|G_0(\pm2)|\le 2\cdot2^{2k}\), and both weights are at least \(2^{2k-2}\). For each parity the real kernel has a basis of integer relations with at most three entries per column, each entry of absolute value at most 17. The interior relation is \(4V_{i-2}-17V_i+4V_{i+2}=0\), doubling the last coefficient at the middle \(i+2=k\). The terminal relation is \(4V_{k-2}-17V_k=0\) or \(4V_{k-3}-13V_{k-1}=0\). Use the rows indexed by the second through last positions in that parity. Their distinct leading positions give the required rank. From the integral solution subtract integer combinations of twice these relations, rounding the coordinates of its difference from the real solution to the nearest integers in that doubled basis. The resulting integral solution retains every parity and differs from the real solution by at most \(3\cdot17\) per coefficient. Thus \(1+8(1+\kappa)+51<H\) suffices.

Define \(F\) by \(F(Z^2)=G(Z)G(-Z)\). Its height is at most \((2k+1)H^2\) by convolution. Reciprocity and \(h(Z)^2=h(Z^2)\) show that \(F\) is reciprocal and reduces to \(h\). Both \(G,F\) are irreducible by reduction. For a root \(\beta\) of \(G\), the root \(\beta^2\) of \(F\) generates the same degree-\(2k\) field. This constructs a square member of (1). At its positive evaluation, \(\gcd(x,n)=p\gcd(d,q)\) is proper because \(3\nmid n\) and \(d\le35<\sqrt n\le q\).

For every field polynomial in (1), the public bound \(3^{2k}\sqrt{\|F\|_2}\le9 N^{(\log_2 3)/2}(2k+1)^{3/4}H<N\) holds for all sufficiently large \(n\). At a square member factor \(F(Z^2)\) over the rationals, evaluate its monic factors at 2 and test their gcds against \(n\). The height check controls their values against the padded \(N\). The construction above proves proper original gcd at its particular member. [Global square test and height bound](reciprocal-radix-fields-and-global-square-factor-tests.md#5-a-global-square-gives-a-factor-at-a-square-evaluation-point), [Lenstra, Lenstra and Lovász, polynomial factorization](https://doi.org/10.1007/BF01457454).

## Exact counting from the two ends

More generally, let a monic reciprocal polynomial of degree \(2k\) have prescribed finite integer coefficient intervals and parities of numerical height at most \(B\ge1\). At a fixed positive integer radix \(s\ge2\) its value can be counted at an exact target in \(\operatorname{poly}(k,B,s)\) bit work apart from reading the written target. The same holds for a fixed number of simultaneous signed evaluations at \(\pm s\). At the negative radix the coefficient in column \(i\) is multiplied by \((-1)^i\), the same sign as in its reflected column \(2k-i\).

For each requested value, add \(B\sum_{i=0}^{2k}s^i\) to the value and target, so every uncarried column \(v_i\) lies in \([0,2B]\). Write the target in base \(s\) after checking the shifted range. For the canonical digits \(d_i\), carries obey
\[
                v_i+c_i=d_i+s c_{i+1},\qquad c_0=0,\qquad
                0\le c_i\le C:=\lceil2B/(s-1)\rceil.           \tag{2}
\]
The target fixes \(c_{2k+1}\) as its quotient by \(s^{2k+1}\). Choose the shared coefficient in columns \(i,2k-i\) once. From the low carry \(c_i\) impose (2) and compute \(c_{i+1}\). From the high carry \(c_{2k-i+1}\) and high target digit compute \(c_{2k-i}=d_{2k-i}+s c_{2k-i+1}-v_{2k-i}\). Discard invalid carries. At \(i=k\) choose the middle coefficient once and check (2) across the gap. The two outer coefficients are fixed to one.

For \(r\) evaluations there are at most \((C+1)^{2r}\) carry states at each layer. Count completions by dynamic programming and take a uniform integer rank among them to recover the entire coefficient word. Each word has unique carries, each count has \(O(k\log(2B+1))\) bits, and no inverse event probability enters the cost. In (1), \(s=4\), \(r=1\), \(B=(2k+1)H^2\), and a single target is written.

The same table can accept variable digit words satisfying a written deterministic finite automaton, read from least to most significant over simultaneous digit tuples. Use a fixed padded word length, including enough high positions to express \(C\). Enumerate each overflow carry and process its known digits as the high tail. Keep the automaton state entering the low end and the required state leaving the high end. The low digit is determined by (2). Enumerate the high digit and a predecessor state mapping to the held high state, and join at the middle. Initialize the low state to the automaton start and allow precisely high states from which the overflow tail accepts. For a complete coefficient word the automaton path from the start is unique, so this still counts each word once. At fixed \(r\) the cost is polynomial also in the number of written states. Fixed intervals use comparison states, overwriting the sign of the comparison whenever a more significant digit differs. This counts or samples the restricted original law, including its emptiness test.

## The binary polynomial and the frequency of a root-box hit

One can choose \(h\) uniformly by proposing its \(k\) free binary coefficients and testing irreducibility. In \(\mathbb F_{2^{2k}}^\times\) the subgroup of order \(2^k+1\) consists of elements whose inverses are their \(2^k\)-th powers. Every full-degree element in that subgroup gives a reciprocal irreducible polynomial and at most \(2k\) elements give the same polynomial. Its intersection with \(\mathbb F_{2^k}^\times\) has size one. All other proper subfields have degree at most \(2k/3\), so at most \(1+2k2^{2k/3}\) group elements have smaller degree. For sufficiently large \(k\), at least \(2^k/(4k)\) of the \(2^k\) proposals are therefore irreducible. Binary irreducibility can be tested with polynomially many squarings and polynomial gcds, giving expected \(O(k)\) proposals. The small degrees admit direct enumeration. Choosing \(h\) first gives the stated uniform conditional law on (1) at the selected \(h\).

For comparison, choose the \(b_i\) of \(G\) independently from parity intervals, writing \(b_i=l_i+2u_i\) with each \(u_i\) uniform on an integer interval of length divisible by four. For instance, both parity classes in \([-H,H-1]\) have that property at the displayed \(H\). In one parity, write \(i=r+2j\) and let \(t_r\) be its number of free indices. Each \(2^{-r}V_{r+2j}\) equals \(4^j\) times an odd integer, including the middle. Thus \(\sum_{i\equiv r\bmod 2}2^{-r}V_i u_i\) is uniform modulo \(4^{t_r}\). At step \(j\) the next base-four digit is uniform conditional on all earlier coefficients, and later unknown terms are multiples of \(4^{j+1}\). The two parity sums are independent. Specifying an ordered pair \(G(2),G(-2)\) fixes both sums and therefore has probability at most \(4^{-k}\).

At nonzero prescribed product \(T\), at most \(2\tau(|T|)\) signed ordered integer pairs are possible. Consequently the independent root-box draw hits product \(T=\kappa N\) with probability at most \(2\tau(\kappa N)4^{-k}=N^{-1/2+o(1)}\), using the elementary divisor bound and bounded \(\kappa\). This estimate applies to the independent root coefficients. The field sampler conditions exactly on \(F(4)=\kappa N\), and estimating its fraction of useful squares remains open here. [Elementary divisor bound](coefficient-height-census-for-reciprocal-global-squares.md#3-height-and-the-total-number-of-candidates).

## Sampling a field and a bounded square witness in a quotient

Keep \(h,H,\kappa,N\) and the field family (1). Let \(\mathcal G\) be the full box of monic reciprocal \(G\) of degree \(2k\), with \(G\bmod 2=h\) and \(\|G\|_\infty\le H\). For a written integer \(d\ge1\), impose on the **same returned polynomials**
\[
       F(Z^2)=G(Z)G(-Z)\quad\text{in }\mathbb Z[Z]/(Z^{2d}-1).       \tag{3}
\]
There are exact counts and uniform samplers for the set of pairs satisfying (3) and for the set of distinct \(F\in\mathcal F\) admitting at least one \(G\in\mathcal G\) in (3). Under the latter law one may return a uniform compatible full \(G\) after choosing \(F\). Both operations cost \(\exp(O(d\log(k+2)))\operatorname{poly}(k)\) bit work, in expectation for sampling, at the fixed \(H\) above.

For \(F=\sum f_iY^i\) let \(A_r=\sum_{i\equiv r\bmod d} f_i\), and for \(G=\sum g_iZ^i\) let \(B_j=\sum_{i\equiv j\bmod 2d}g_i\). Use actual signed integer sums. The classes of \(1,Z,\ldots,Z^{2d-1}\) are an integral basis of the quotient as an abelian group. On the left of (3) the even coordinates are \(A_r\) at positions \(2r\) and the odd coordinates vanish. On the right \(Z\mapsto-Z\) acts on coordinate \(j\) by \((-1)^j\), since \(2d\) is even. Thus the product coordinate at \(t\) is
\[
                      C_t(B)=\sum_{i+j\equiv t\bmod 2d}(-1)^jB_i B_j
\]
over \(0\le i,j<2d\). For odd \(t\), swapping \(i,j\) cancels the terms in pairs. It follows that (3) holds precisely when \(A=\pi(B):=(C_{2r}(B))_{0\le r<d}\).

In the \(F(4)=\kappa N\) table, retain the \(d\) partial sums for \(A\) alongside the two carries. Each chosen reciprocal coefficient contributes at both positions, twice if their residues coincide, and the middle contributes once. This includes the two fixed ends. The additions use \(f_i\) itself even when the carry calculation has shifted it by the positive offset in (2). The terminal table gives \(D_F(A)\), the number of field words in each class vector. Run a second table on the \(G\) box, accumulating \(2d\) partial sums by the same reciprocal-position rule, to obtain \(D_G(B)\). For either table, successive choices can be unranked at a specified terminal vector by completion counts.

There are at most \((2(2k+1)^2H^2+1)^d\) partial field vectors and \((2(2k+1)H+1)^{2d}\) partial root vectors. Signed sums stay within these ranges at intermediate layers. Calculate each \(\pi(B)\) by \(O(d^2)\) integer operations and group the positive counts to obtain \(J(A)=\sum_{\pi(B)=A}D_G(B)\). All counts, including products of the counts of complete words, have \(O(k\log(k+2))\) bits at fixed \(H\). These bounds pay for all layers, lookups and unranking. Integer ranks selected by binary rejection suffice for the exact random draws.

For uniform pairs use class weight \(D_F(A)J(A)\). For uniform eligible field polynomials use \(D_F(A)\mathbf1_{\{J(A)>0\}}\). In each case unrank a uniform field word in its chosen class. To return a root word, choose \(B\) above \(A\) with weight \(D_G(B)\), then unrank within its root class. These weights also give the normalization of each law by summation. The global pair constructed above survives (3) for every \(d\). Each returned pair satisfies \(G(2)G(-2)\equiv\kappa N\bmod(4^d-1)\) by substitution. Whether a returned pair satisfies the original polynomial identity can be tested by direct multiplication.

Several prescribed periods on the same \(F,G\) can be handled by concatenating the partial-sum vectors and grouping by their entire tuple of images, with \(\sum_i d_i\) in place of \(d\). In particular, with \(L=\log(2n)\) and \(Q=L^{1/4}(\log(L+2))^{3/4}\), a total \(\sum_i d_i=O(Q/\log(k+2))\) costs \(\exp(O(Q))\). The retained global witness gives positive support under each of these laws. Its probability under either normalization requires an additional estimate.
