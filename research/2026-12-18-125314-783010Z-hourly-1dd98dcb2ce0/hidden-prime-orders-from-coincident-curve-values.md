# Hidden prime orders from coincident curve values

Alexander Kolpakov — Thanksgiving 2026

Consider a tensor whose two exponents record powers of a quadratic unit and its conjugate. In a local field of order \(p^2\), conjugation is Frobenius. The identity holds at every unit precisely when \(s+pt=0\bmod(p^2-1)\). It implies \(s+t=0\bmod(p-1)\) and \(s-t=0\bmod(p+1)\). At a split prime the universal relations have \(s,t\in(p-1)\mathbb Z\). An affine translation of the exponents changes the zeros in these necessary conditions to fixed residues. This suggests looking for a public algebraic family whose values agree modulo one of the unknown orders. We construct an integral coefficient lattice for testing a common value on several copies of a curve. For a fixed-degree polynomial and additive shifts, this lattice can be computed even when the number of copies is specified in binary. A separate test uses only samples of the integer parameter on a concentrated fiber. We also bound the coverage of one simple way of trying to force agreement on balanced semiprimes. A direct test on two elliptic twists uses rational points on each curve and an explicit degree-eight coincidence function. A conic-selected twist gives an exact local return probability after the two individual order windows clear. We also test tensors built from three or four elliptic curves. A four-by-four coefficient matrix has ranks three and four at the two primes of constructed balanced products of 940 and 2,170 bits. The complete determinant menu was coprime to every historical ARSE control, hard challenge and independent size-matched control in three panels of 28. A separate high-coefficient test on a genus-two quotient of three elliptic curves split 46 of 55 small controls. In 31 of these inputs all three individual elliptic tests missed. Including the first-row gcd, the genus-two tests split 52/55 and 32/40 on two differently stratified panels. A matched pair of scalar elliptic curves split 43/55 and 35/40. A public quadratic character selects a prime-degree section whose Cartier ranks differ on every hard challenge tested. On 16 new small inputs it split 16, compared with 12 for the fixed degree-five section. Repeated projections of the fixed matrix recovered the four differences within the adaptive time allowances. A two-source construction also certifies a difference in a specified Cartier column on the hard challenges. Computing its high coefficient at challenge scale remains open. Two additional all-input runs tested an invariant Miller product and a section linking 24 slots through one elliptic point. Both split all 24 small controls and none of the 28 open challenges. An aligned six-curve isogeny section split all 18 of its small controls, as did a matched quadratic comparison.

## A divisor on a pair of curves

Let \(n\) be odd and composite, and let \(M=p-1\) or \(p+1\) at a prime \(p\mid n\). All polynomials below have integer coefficients. Let \(F(X,Y)\) be monic of positive degree \(e\) in \(Y\), and let \(H(X,Y)\) be a chosen exponent projection. Define
\[
 \begin{aligned}R(X,Z)&=\operatorname{Res}_Y(F(X,Y),Z-H(X,Y))
       =\sum_{i=0}^{d}R_i(Z)X^i,\\
 \Delta(X,X')&=\operatorname{Res}_Z(R(X,Z),R(X',Z)).\end{aligned}
\]
Here \(d=\deg_X R\), and \(R\) is monic of degree \(e\) in \(Z\) by the product formula for the resultant. On a geometrically irreducible curve \(C:F=0\) over characteristic zero with \(H\) nonconstant over the algebraic closure, the equation \(H(P)=H(P')\) cuts out a divisor on \(C\times C\). It contains the diagonal. The polynomial \(\Delta\) records its projection to the two parameter axes. In particular ordinary equality over the complex numbers can produce zero values of \(\Delta\).

Suppose two integer parameters \(x,x'\) admit witnesses \(y,y'\) modulo \(M\) satisfying the curve equations and \(H(x,y)=H(x',y')\bmod M\). Then \(M\mid\Delta(x,x')\). Each Sylvester determinant has a polynomial Bézout identity, obtained by applying the adjugate of its matrix to the constant monomial. The first pair of identities makes the shared residue a root of \(R(x,Z)\) and \(R(x',Z)\) modulo \(M\). The last identity gives the divisibility, including every prime power in \(M\). Every nonzero integer value so obtained is an order multiple. Given two short lists of parameters one may test the product of all their nonzero pair values. If at least one agreeing pair has nonzero resultant, \(M\) divides this product. The witnesses, their common value and the identities of the successful pairs may all be hidden. The bit cost is polynomial in the list lengths, expanded polynomial degrees, coefficient heights in bits, parameter bit lengths and \(\log n\). [D. Ierardi and D. Kozen, *Parallel Resultant Computation*, §20.2](https://www.cs.cornell.edu/kozen/Papers/resultant.pdf)

For instance take \(F=Y^2-X,\ H=Y+X\). Here \(R=(Z-X)^2-X\) and
\[
  \Delta=(X-X')^2\big((X'-X-1)^2-4X\big).
\]
The second factor comes from \(Y'=-1-Y\). For \(n=1219\), the positive points with \(Y=2,8\) have \(X=4,64\) and \(H=6,72\). Feeding only \(4,64\) to the pair calculation gives \(\Delta=12\,474\,000\) and \(\gcd(2^\Delta-1,1219)=23\), using modular powering. The two inputs were chosen to illustrate agreement modulo \(22\). Giving the second parameter as \(9\) also makes the two fibers meet, now over the integers with \(Y'=-3\), and \(\Delta(4,9)=0\). These examples illustrate the distinction between an order multiple and an identically vanishing pair test.

For completeness, an order multiple \(K\ne0\) suffices even if powering kills every site on a particular trial. Use the scalar unit group for \(p-1\). For \(p+1\), choose a random quadratic unit discriminant, which is inert at the specified \(p\) with probability \(1/2\), and use \(z/\bar z\) for a uniform unit \(z\) in the quadratic algebra. At each prime this samples a cyclic norm-one group of order \(r-1\) or \(r+1\) and the choices are independent across primes. Test the gcd of \(n\) with all coordinates of each difference from the identity while doubling from the odd part of \(|K|\) to \(|K|\). At the specified site the final power is one. At a second distinct prime either the final power is different, or, conditional on being one, the sample is uniform on the subgroup killed by \(K\). In the latter case the two independent orders have different 2-adic valuations with probability at least \(1/2\), since in the first even-order group no such valuation has probability exceeding \(1/2\). A difference produces a proper gcd. Prime powers can be recognized in preprocessing, and every proposed divisor is verified by integer division. Unit rejection costs polynomial work in \(\log n\), as \(\prod_{r\mid n}(1-1/r)\ge(1+\log_2 n)^{-1}\). Both types of powering may be tried when the sign of the shift is unknown. [E. Bach and J. Shallit, *Factoring with Cyclotomic Polynomials*, §1](https://www.ams.org/journals/mcom/1989-52-185/S0025-5718-1989-0947467-1/S0025-5718-1989-0947467-1.pdf)

## Coincidences on two elliptic twists

Let \(n=pq\) be a product of distinct odd primes. The product construction tests a common elliptic value directly modulo a divisor of \(n\). On \(E_d:y^2=x^3-d^2x\), write \(z(P)=x(P)/d\). For squarefree positive \(d\), primitive coprime integers \(1\le v<u\) of opposite parity with \(uv(u-v)(u+v)=dk^2\) give the rational point
\[
 P_{u,v}=(du/v,\ d^2k/v^2).
\]
To construct two lists, enumerate \(u\le900\) and then \(v\) in increasing order. On each curve retain up to four points whose squareclass pairs \((x,x-d)\) are independent modulo the images of the rational two-torsion. Complete two-descent makes this pair a homomorphism modulo squares. At a root of the cubic the vanishing coordinate is evaluated by the derivative there. Thus \((0,0)\) and \((d,0)\) have images \((-1,-d)\) and \((d,2)\). No nonzero rational two-torsion point is divisible by two, and odd-order torsion has trivial squareclass image. Any rational dependence modulo torsion, divided first by the gcd of its coefficients, would therefore contradict the tested independence modulo two. [Silverman, *The Arithmetic of Elliptic Curves*, §X.1, complete two-descent](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=328)

The catalogue contains four curves with four certified generators and 95 with three. Sort by decreasing number of generators and then increasing \(d\). Select the first eligible curve and its first successor with opposite Jacobi symbol \((d/n)\). Check denominators, curve parameters and ordinates by gcd, retaining proper divisors immediately. For generators \(P_j\) on the first twist and \(Q_j\) on the second, form \(P=\sum a_jP_j\) and \(Q=\sum b_jQ_j\) with coefficients from \([-3,3]\). Keep one vector from each nonzero pair \(\{\mathbf a,-\mathbf a\}\), giving \((7^4-1)/2=1200\) slots on a four-generator side. A regular point has \(z\notin\{0,1,-1\}\) and is finite. For equal regular abscissas at a prime \(r\mid n\), the ratio of the squared ordinates is \((d_2/d_1)^3\). The Jacobi selection therefore confines a straight equality \(z(P)=z(Q)\) to the unique prime at which \(d_2/d_1\) is a square.

A second invariant compares the same sums using the degree-eight function
\[
 H(z)=z(2P)^2=\frac{(z^2+1)^4}{16z^2(z^2-1)^2}.
\]
The tangent formula gives \(z(2P)=(z^2+1)^2/(4z(z^2-1))\). Over the algebraic closure identify the two twists with \(E_1\). Equality of the squared abscissas of the doubles says \(2P=u(2Q)\) for some \(u\in\{1,-1,i,-i\}\), where \(i\) acts by \((x,y)\mapsto(-x,iy)\). Hence \(P=uQ+T\) with \(2T=O\), and conversely every such point has the same invariant. Addition of the four two-torsion points gives the normalized abscissas
\[
 w,\qquad -1/w,\qquad (w+1)/(w-1),\qquad (1-w)/(w+1).
\]
These four values and their negatives give the full fiber, allowing repetitions. A quotient equality can occur at either prime. For example, when \(r\equiv3\bmod4\), multiplication by \(i\) exchanges the two Frobenius eigenspaces of opposite twist signs.

For either invariant, form the monic polynomial with the first list as roots and evaluate it at the second list. A proper gcd of the product of values with \(n\) gives a factor. If the gcd is \(n\), inspect individual differences. If an individual quotient difference vanishes modulo \(n\), test the eight branch differences with denominators cleared. Different local branches can then reveal proper factors. A branch shared by both primes can also give a whole-modulus gcd, which counts as a split only after verifying a proper divisor.

For an explicit eight-coefficient witness take \(n=135904706341163\). On \(d_1=29274\), the generating pairs \((u,v)\) are \((24,17),(34,7),(41,34),(121,2)\). On \(d_2=23393370\) they are \((133,10),(224,205),(286,1),(533,512)\). The coefficient vectors \((1,2,-1,-2)\) and \((3,2,3,3)\) give respectively \(z=92742937910035\) and \(w=37595817857752\) modulo \(n\). Direct calculation gives
\[
 \gcd(n,z-w)=1,\qquad
 \gcd\!\left(n,z(w-1)-(w+1)\right)=11270803,\qquad
 n=11270803\cdot12058121 .
\]
The quotient matches on the positive third branch. Other successful pairs on this input used as few as six nonzero coefficients.

As a control, give the first point on each curve the same list capacities \(K_1,K_2\), using scalar intervals \(K_1K_2+1,\ldots,K_1K_2+K_1\) and \(1,\ldots,K_2\). On 64 semiprimes with 16-, 20-, 24- or 28-bit primes, straight comparison split 36 inputs with the mixed sums and 40 with the scalar lists, with a union of 42. Squared doubling split 44 and 47 respectively, with a union of 49. The mixed sums alone recovered two beyond both straight comparisons and the quotient scalar control. On a separate 24-input sample with 21-, 22- or 23-bit primes, the corresponding unions were 20 and 24. The quotient scalar control alone recovered all 24. The first cohort used 16 products per bit length and the second used eight. For each factor, hash the UTF-8 string consisting of a prefix and the slash-separated decimal bit length, zero-based row, axis and trial, starting each trial at zero. Use the prefixes \(\texttt{CM-ring-products-v1/}\) and \(\texttt{rational-twist-tensor-v1/}\) respectively. Read SHAKE256 output as a big-endian integer, using \(\lceil b/8\rceil\) bytes for the first cohort and four for the second. Reduce modulo \(2^{b-1}\), set the low and top bits, and retain the first prime distinct from the other factor. Factorization used only the moduli. Subsequent prime-field recomputation checked 11,834 positive quotient coefficient pairs across these controls.

Every comparison returned zero verified divisors on the 26 previously factored ARSE challenges from ARSE-100 through ARSE-896 and on the 28 hard ARSE moduli from ARSE-280 through ARSE-2048. On 27 of the latter inputs both twists supplied four independent rational points, and the remaining pair supplied four and three. The hard run tested 39,085,200 regular pairs per arm. The proof characterizes a fiber and enables exact testing on a supplied finite family. An \(L_n[1/4,O(1)]\) application still requires a lower bound for obtaining a factor within its work budget.

### A cross-ratio on the quadratic and cubic two-torsion sheets

Let \(t\) be a primitive seventh root of unity and work in \(K=\mathbb Q(t)\). The nonzero two-torsion abscissas of \(v^2=x(x^2+7)\) and the two-torsion abscissas of \(v^2=y^3+y^2-2y-1\) occur on the same six sheets. Take
\[
 X=t+t^2+t^4-t^3-t^5-t^6,\qquad Y=t+t^6,\qquad z=1+X+Y .
\]
Reduction modulo \(\Phi_7\) gives \(X^2=-7\) and \(Y^3+Y^2-2Y-1=0\). Write \(\alpha(t)=t^{-1}\), \(\beta(t)=t^2\). These commuting automorphisms have orders two and three. The mixed section is
\[
 W=\frac{z\,\alpha\beta(z)}{\alpha(z)\,\beta(z)}.
\]
For \(n=pq\), compute \(W^n-\tau(W)\) modulo \((n,\Phi_7)\) for all six \(\tau(t)=t^j\), \(1\le j\le6\). Take the gcd of \(n\) with the coefficient content and with the resultant against \(\Phi_7\) of each difference. These detect respectively vanishing on every sheet or on at least one sheet at a prime. First test \(2,7\), the rational coefficient denominators, and the norms of the numerators and denominators used in the section and its controls against \(n\), taking any proper gcd.

The norms along both axes telescope, giving \(W\alpha(W)=1\) and \(W\beta(W)\beta^2(W)=1\). At an unramified prime \(r\equiv3,5\bmod7\) outside the guards there is a single residue field of degree six. There \(\alpha\) is the third Frobenius power and \(\beta\) generates the even Frobenius powers. The local order of \(W\) therefore divides both \(r^3+1\) and \(1+r^2+r^4\). Their gcd is \(M_r=r^2-r+1\), since the complementary factors \(r+1\) and \(r^2+r+1\) are coprime. Writing \(q'=n/r\), the comparison against the \(j\)th Frobenius power succeeds exactly when the order divides \(\gcd(M_r,q'-r^{j-1})\), interpreting \(r^{-1}\) modulo \(M_r\). Across the known ARSE controls 22 prime factors had degree six. Independent tests of all 132 such gcds gave maximum 49 and no accepting comparison.

For three controls take primes \(p\equiv3,5\bmod7\) of 128, 256 and 384 bits and respectively \(a=1,2,3\). Choose \(q\) prime in the progression \(q=uM_p+[p^a]_{M_p}\). The \(p\)-sheet then satisfies the comparison at Frobenius power \(a+1\). To reproduce the inputs at bit size \(b\), read \(b/4\) bytes of SHAKE256 on the ASCII string \(\texttt{sextic-cross-v1/}\) followed by the decimal \(b\). Interpret its two \(b/8\)-byte halves as big-endian integers. In the first set the top and low bits, and take the first eligible prime at or above that integer. Reduce the second integer modulo \(2^{b/2-1}\), set bit \(b/2-1\), and take the first multiplier \(u\) at or above it giving a prime \(q\). The solver received only the modulus. It split all three inputs of 446, 893 and 1,344 bits, with exact division and independent primality checks on both factors. The same conjugate comparisons for \((1+X)/(1-X)\) and \((1+Y)/(1+\beta Y)\), and base-two scalar tests at \(n-1,n+1,n^6-1\), gave no split on these inputs. Powering the mixed section to \(n^6-1\) and comparing with one also split all three. On 96 independently selected balanced controls, the six conjugate comparisons split none, the broad mixed power split two, and the scalar tests split one. All five methods gave zero verified splits on the 28 known ARSE controls and on the 28 hard challenges.

A fixed section also has a balanced-input incidence bound. For independent primes \(p,q\) uniformly drawn from \([P,2P]\), the chance of any of the six conjugate comparisons succeeding on any sheet at either prime is \(O_W(\log P/\sqrt P)\). Here \(W=A/B\) is fixed, with \(A,B\) integral and \(W\) of infinite order. For this section, \(t=4\bmod43\) gives \(W=14\) and \(W^{14}=6\). Every root of unity of order \(m\) in \(K\) has \(m\mid14\), since \(\varphi(\operatorname{lcm}(7,m))=6\). For a good prime ideal above \(p\), let \(k\) be the order of \(W\) in its residue field. For each target the acceptable \(q\)'s lie in at most one class modulo \(k\), because \(p\) is coprime to \(k\). If \(k>\sqrt P\) this gives \(O(\sqrt P)\) choices for each \(p\), including composite candidates. For \(k\le\sqrt P\), each such \(p\) divides the nonzero integer \(\operatorname{Norm}_{K/\mathbb Q}(A^k-B^k)\), whose absolute logarithmic size is at most \(C_W k\) by the product over embeddings. Thus there are \(O_W(k/\log P)\) eligible primes \(p\) for this \(k\), each with \(O(1+P/k)\) possible \(q\)'s per ideal and target. The six ideals and six targets cost bounded factors. Summing over \(k\le\sqrt P\), then dividing by the square of the prime count in the interval and interchanging the two prime roles, gives the stated bound. The finitely many guarded primes may be excluded. The constant depends on the fixed section, so an input-dependent family of sections requires its own incidence estimate.

The known factors also permit an exhaustive grade of every regular scalar center \(C\). Replace 1 in \(z\) by \(C\) and write \(W_C=A/B\), where
\[
 A=(C+X+Y)(C-X+\beta Y),\qquad B=(C-X+Y)(C+X+\beta Y).
\]
At a prime \(r\) of residue degree \(d=1,2,3,6\), the two norm identities give the respective order bounds \(M=r-1,r+1,r^2+r+1,r^2-r+1\) on all sheets where \(A,B\) are units. For degrees two and three the corresponding norm runs over the Frobenius subgroup, and degree one uses the scalar unit group. A full comparison \(W_C^n=\alpha^i\beta^j(W_C)\) implies \(W_C^{n-1}=1\) or \(W_C^{n+1}=1\) if \(j=0\). Otherwise put \(s=(-1)^i\); then \(\beta^j(W_C)=W_C^{sn}\) and the cubic norm gives \(W_C^{1+sn+n^2}=1\). For each applicable exponent take its gcd \(g\) with \(M\), using the six sharper local gcds above in degree six. Compute \(A^g-B^g\) modulo \(\Phi_7(t)\) over \(\mathbb F_r[C]\), and take the polynomial gcd of its six coefficients in the basis \(1,t,\ldots,t^5\). On all 56 known native primes every resulting gcd was the constant one. Thus no regular choice of the scalar center passes a full comparison on any of those primes. A resultant may still detect one sheet at a prime of smaller degree. This exhaustive grade uses the known factorizations.

### Three elliptic torsion orbits of lengths two, three and five

Adjoin the curve \(E:v^2+v=u^3-u^2-7u+10\) and a primitive eleventh root \(\xi\). For \(s_j=\xi^j+\xi^{-j}\), set \(V=2+s_1+s_2-s_4\). Its five conjugates are the abscissas of a rational cyclic 11-isogeny kernel. Indeed the following monic polynomial is irreducible modulo 2, vanishes at \(V\) by reduction modulo \(\Phi_{11}\), and has remainder zero on dividing the 11-division polynomial of \(E\) by it:
\[
 F(u)=u^5-9u^4+17u^3+20u^2-73u+43 .
\]
The doubling formula on \(E\) is \(D(u)=(u^4+14u^2-82u+90)/(4u^3-4u^2-28u+41)\). Substitution gives \(D(V)=2+s_4+s_8-s_{16}\). Doubling has order five on the nonzero elements of a cyclic group of order eleven modulo sign. Thus all ten nonzero points above the five abscissas belong to one Galois-stable kernel. In particular this factor supplies a five-point orbit from an elliptic curve.

Use the preceding two-torsion abscissas \(X,Y\) and this kernel abscissa \(V\). With \(\eta\) a primitive 77th root, take \(t=\eta^{11}\) and \(\xi=\eta^7\). In \(K'=\mathbb Q(t,\xi+\xi^{-1})\), the maps raising \(\eta\) to \(34,23,15\) induce commuting generators \(\alpha,\beta,\gamma\) on the three coordinates separately, of orders \(2,3,5\). Thus their tensor has thirty geometric points. For \(z=C+aX+bY+cV\), form \(W\) by multiplying the translates of \(z\) by even subsets of these generators and dividing by the product over odd subsets. The translate belonging to a subset uses each of its generators once. The norm along any one included axis is one, by cancellation in its full cycle. The same construction on each nonempty proper subset drops the coordinates and generators on omitted axes.

At a prime \(r\) of residue degree thirty the reductions lie in \(\mathbb F_{r^{30}}\). Equivalently, \(r\) has order six modulo seven and \(r\not\equiv\pm1\bmod11\), away from the ramified primes. Assume every term inverted is a unit. The order of the intersection of the three norm kernels in the cyclic multiplicative group is
\[
 M=\frac{r^{30}-1}{\operatorname{lcm}(r^{15}-1,r^{10}-1,r^6-1)}
   =\Phi_{30}(r).
\]
For the equality expand the lcm of three integers using their pairwise and triple gcds, and use \(\gcd(r^i-1,r^j-1)=r^{\gcd(i,j)}-1\). For \(n=rq'\), comparison of \(W^n\) with the \(j\)th Frobenius power is equivalent to the local order dividing \(\gcd(M,q'-r^{j-1})\), with the power of \(r\) read modulo \(M\). Of the 56 known ARSE prime factors, 15 have degree thirty. At nine of those, all thirty gcds equal one. At the other six, the largest gcd was 991.

In fact the order-one case is excluded on each of these nine primes for every scalar \(C\) and all \(a,b,c\) nonzero in \(\mathbb F_r\). Put \(s=z\), and let \(u,v,w\) be its three increments under the generators. Each increment is nonzero. The numerator of \(W\) minus its denominator expands to
\[
 s(s+u+v)(s+u+w)(s+v+w)
 -(s+u)(s+v)(s+w)(s+u+v+w)
 =-uvw(2s+u+v+w).
\]
Here \(2s+u+v+w=2C+b(Y+\beta Y)+c(V+\gamma V)\). The cubic and quintic subfields meet in \(\mathbb F_r\), while \(Y+\beta Y=-1-\beta^2Y\) is outside \(\mathbb F_r\). The last factor therefore cannot vanish. These nine native primes exclude every regular full-field hit for this entire family of centers and relative scales. The grade uses the known factors; it does not test a hidden factor of a hard challenge.

The full-sheet obstruction extends to primes of smaller residue degree. Let \(g\) act on \((t,\xi)\) by \((t^3,\xi^4)\), so that it generates the degree-thirty Galois group. The three coordinate generators are \(g^{15},g^{20},g^6\). Write Frobenius as \(g^k\) of order \(d\), and the target as \(g^j\) of order \(e\). On each sheet the order of \(W\) divides \(\Phi_d(r)\). In fact for every prime \(s\mid d\) its coordinate axis of order \(s\) lies in the Frobenius subgroup, so its norm is one in the residue field of degree \(d\). The lcm calculation there uses the subfields of degrees \(d/s\), and gives \(\Phi_d(r)\), including \(r-1\) at \(d=1\).

In multiplicative group-ring notation one has \(W=z^{(1-g^{15})(1-g^{20})(1-g^6)}\). The corresponding polynomial is divisible by \((T^{30}-1)/\Phi_{30}(T)\), since all proper-order thirtieth roots annihilate it. It follows that \(W^{\Phi_{30}(g)}=1\) throughout the product algebra. Moreover \(\Phi_e(T^j)\) vanishes at primitive thirtieth roots. If \(W^n=g^j(W)\) on all sheets, this yields \(W^{\Phi_e(n)}=1\). Let \(h=e/\gcd(d,e)\) and choose \(0\le t_0<d\) with \(kt_0\equiv jh\bmod30\). Applying the target \(h\) times is the same as applying Frobenius \(t_0\) times, hence the order on each sheet divides
\[
 \gcd\bigl(\Phi_d(r),\,\Phi_e(n),\, n^h-r^{t_0}\bigr).
\]
If all thirty bounds are one, any full comparison requires \(W=1\) everywhere. On the thirty geometric points the increments in the displayed product identity are nonzero away from \(2,7,11\); the discriminants of the cubic and quintic abscissa polynomials are \(7^2\) and \(11^8\). Fixing \(V\) and varying \(Y\) through its three roots makes \(Y+\beta Y=-1-\beta^2Y\) take distinct values, so the last factor cannot vanish everywhere. This excludes all regular full comparisons for all scalar centers and nonzero relative scales at 23 of the 56 known primes: nine of degree thirty, twelve of degree fifteen and two of degree five. For verification, compute each bound also by imposing the local norm exponents, the target norm exponents \((n^e-1)/(n^{e/s}-1)\) for \(s\mid e\) prime, and every identity \(n^b\equiv r^a\) of exponents from \(g^{jb}=g^{ka}\); for the identity target impose \(n-1\). These computations agreed for all 1,680 targets. Both primes are excluded on ARSE-120, ARSE-160, ARSE-210, ARSE-704 and ARSE-232. Partial-sheet coincidences at the smaller degrees and proper intermediate gcds are separate tests.

The solver used centers \(C=1,2\) and unit scales on the full tensor and all six proper nonempty subsets, computing powers in their respective coordinate algebras of dimensions \(2,3,5,6,10,15,30\). After guarding norms, discriminants and denominators, it compared \(W^n\) with every conjugate by coefficient gcd and by polynomial Euclid, testing each leading coefficient before inversion. On two skew controls take primes \(p\) of 64 or 112 bits of local degree thirty and the first prime \(q=u\Phi_{30}(p)+p\) from a predetermined multiplier of half the bit length of \(p\). The full test split the resulting 599- and 1,060-bit products on a whole sheet at the selected prime; every proper subset and base-two scalar comparison at \(n-1,n+1,n^{30}-1\) missed both. The broader comparison \(W^{n^{30}-1}=1\) also split both.

On the 96 independent inputs with 12- through 512-bit prime factors, Euclid in the full algebra returned 13 proper divisors. The proper-subset union split seven inputs and seven of the full-tensor splits were additional. Direct recomputation at the disclosed primes in the original conductor-77 algebra found zero common roots on both sides at every full-tensor hit: every such factor occurred in an intermediate nonunit pivot. The full and proper-subset tests gave no factor on any of the 28 known ARSE controls, 28 hard challenges or 28 independently generated balanced products matching the latter bit lengths. Each of these panels used 3,976 conjugate comparisons. The three runs cost respectively 25.2, 116.7 and 114.9 CPU seconds.

### A balanced rank drop across four elliptic curves

For four elliptic curves of \(j\)-invariant 1728 take \(y_i^2=x_i(x_i^2-d_i)\) with \((d_1,d_2,d_3,d_4)=(2,3,5,7)\). Use the two nonzero two-torsion abscissas on each curve. In the algebra \(x_i^2=d_i\) expand \((C+x_1+x_2+x_3+x_4)^m\) in the sixteen squarefree monomials. Make a four-by-four matrix by indexing its rows by subsets of \(\{1,2\}\) and its columns by subsets of \(\{3,4\}\); the entry is the coefficient for their union. Denote its integer determinant by \(\Delta_m(C)\). On every unramified odd prime the coefficient matrix and the array of values over the algebraic closure have the same rank, since evaluation on each pair of axes gives an invertible change of basis. A proper gcd of \(\Delta_m(C)\) with \(n\) certifies a drop on one side.

Predeclare \(7\le m\le150\) and \(1\le C\le12\), in increasing lexicographic order. To construct two controls, remove prime powers through 200,000 from the absolute nonzero determinants. Take the first prime residual or prime-power base of at least 470 bits, then the next of at least 850 bits. In each case generate a separate prime \(q\) between \(1.2p\) and \(1.8p\) by drawing a starting offset there and advancing to the next prime. The interval and primality were the only criteria for \(q\). Both factorizations were subsequently checked by integer division and PARI primality tests. A solver given only the modulus and the predeclared settings recovered a 470-bit prime on a 940-bit product at \((m,C)=(50,6)\), and a 1,085-bit prime on a 2,170-bit product at \((79,12)\). In each case the ranks were three at the selected prime and four at the independently drawn prime. For every \(1\le b\le65536\) and integer \(a\), the difference \(|bq-ap|\) was at least \(2^{451}\) and \(2^{1064}\), respectively.

The two other partitions into two pairs gave no factor at any setting on either product. On each of the fourteen proper nonempty subsets the solver checked every individual coefficient and, for two or three axes, every maximal minor of every singleton-row flattening. All these checks gave no factor. Base-two powering at \(n-1,n+1,n^6-1\), Pollard's \(p-1\) test at 4,096, and four elliptic-curve trials with bounds 2,000 and 50,000 also missed both. Scanning all centers and powers with the coefficient and minor controls cost 1.25 and 2.12 CPU seconds respectively.

These integer determinants have a direct comparator. Their full product has 1,493,434 bits; one gcd with it recovered each of the two selected primes. On all 28 hard challenges, all 28 known ARSE controls, and all 28 independently generated balanced controls at the hard bit lengths, that gcd was one. In particular no prime divisor of those 84 inputs makes \(\Delta_m\) identically zero at any tested \(m\). On such a prime \(r\) a fresh uniformly chosen center has hit probability at most \((4m-8)/r\). Indeed the coefficient of a subset \(S\) has degree at most \(m-|S|\) in \(C\), and each determinant term uses every row and every column once, subtracting eight in total. The engineered positives certify a split from a particular four-axis rank difference. The ordinary panels measure the incidence of the same prescribed tests.

### Four projected two-torsion tensors at a common exponent

A separate comparison uses four different CM \(j\)-invariants. Use the five discriminants \(-11,-19,-43,-67,-163\), with \(j\) equal respectively to the negative cubes of \(32,96,960,5280,640320\). For \(k=j/(1728-j)\) take the model \(y^2=x^3+3kx+2k\). Select the first discriminant with negative Jacobi symbol and the first with positive symbol, then append the first two unused discriminants. When both signs are not present, start with the first two entries. Test all denominators and small primes through the tensor dimension by gcd. On each of the fifteen nonempty subsets form the coefficient tensor of \(S^m\) for \(S=1+\sum_i x_i\) in the indicated two-torsion cubic algebras. Use the identical eight exponents \(m=n,\ldots,n+7\) on every subset. Projecting each cubic algebra modulo its scalar subspace leaves exponents one and two on that axis.

For one curve test each of the three unprojected coefficients. For a pair test both the unprojected determinant and the projected two-by-two determinant. For three curves form the two matrix slices \(A,B\) of the projection. The discriminant of the binary quadratic \(\det(sA+tB)\) is Cayley's invariant \(H\). For four curves test all three four-by-four projected flattening determinants. Also take the discriminant of the binary quartic \(H(sT_0+tT_1)\), where \(T_0,T_1\) are the two three-axis slices. These formulas define the tests using only modular arithmetic. At exponent five every coefficient of the four-way projection equals 120 if all four exponents are one, 60 if exactly one exponent is two, and zero otherwise. Each two-pair flattening then has rank two at every prime above five: its support consists of the row and column belonging to two first powers, with each contributing a nonzero entry off their intersection. The resulting pencil of three-axis tensors has identically zero Cayley discriminant since its coefficients with two or three second powers vanish. The four-way discriminant therefore also vanishes.

This small-power collapse has an arithmetic realization. At primes \(p\equiv23\bmod(101^6-1)\), all four-way invariants of \(S^p\) over the rationals are nonzero: on every quartet their values at exponent 23 are nonzero modulo 101 by direct polynomial reduction, and all roots of the cubics modulo 101 are in \(\mathbb F_{101^6}\). Choose a prime \(q>p\) with \(q\equiv5p^{-1}\bmod(p^6-1)\). The progressions for \(p\) and \(q\) are primitive since \(p\equiv3\bmod5\). Dirichlet's theorem supplies infinitely many choices; for each \(p\) exclude the finitely many \(q\) dividing any numerator, denominator or discriminant in the preceding nonvanishing certificate. At \(p\) all sheet values now satisfy \(S^{pq}=S^5\), including zero values. At \(q\), taking the \(q\)th power acts by invertible linear changes on each reduced cubic algebra, preserving the scalar line and the ranks and discriminant vanishing of the projected tensor. It follows that at \(m=n\) each four-way test gives a proper gcd on this family. The scalar comparator \(\gcd(2^{n-5}-1,n)\) also recovers \(p\) for each sufficiently large \(q\) in that progression, since \(p-1\mid n-5\) and \(q\mid 2^{n-5}-1\) would imply \(q\mid2^{p-5}-1\).

On a fixed 128-input small-prime panel the four-way projection split 27 products. On five of those all fourteen proper subsets missed. Independent native-field multiplication of the complete coefficient tensor and a separate computation of the quartic discriminant verified all five. The four-way tests split none of the 96 independent products with 12- through 512-bit primes. On the latter panel a lower test split one input. All tested invariants gave unit gcds on the 28 known ARSE controls, the 28 hard challenges and the 28 balanced products matched to their bit lengths. In particular, all three projected four-by-four flattenings had full rank at every native prime at all eight exponents on those panels. Three skew controls of 474, 958 and 1,438 bits made the exponent-five section separate across the primes. The four-way tests recovered all three with no proper-subset split at any of the eight exponents, and the shifted scalar comparator recovered all three.

For a balanced comparison take \(y^2=x^3-i^2x\), \(i=1,2,3,4\). The two-torsion abscissas are \(-i,0,i\); the section values on the full grid are integers from \(-9\) through 11. For \(p\equiv1849\bmod9240\), quadratic reciprocity makes every nonzero value on this list a quadratic residue modulo \(p\). If \(Bq\equiv5\bmod((p-1)/2)\), then \(S^{Bn}=S^5\) on every sheet at \(p\). This holds for \(B=1,\ q=(3p+7)/2\), and supplies a second prospective construction by taking \(B=2^{2\lfloor\operatorname{bitlength}(n)/8\rfloor}+1\) and seeking a prime \(q\) in the required progression and size interval. Both constructions have the scalar comparator \(\gcd(2^{Bn-5}-1,n)\). For a fixed \(p,B\) at most five classes modulo \((p-1)/2\) satisfy the congruence, so at most a bounded number of integers \(q\in[p,2p]\) qualify. The first construction split each of three balanced products of 466, 1,042 and 2,045 bits; the size-dependent multiplier did so on three separate products of 465, 1,041 and 2,045 bits. Each of the four invariants gave the selected prime, every proper subset missed, and the scalar comparator split all six. At both written multipliers all checks gave unit gcds on the 28 known ARSE moduli, the 28 hard challenges and their 28 size-matched balanced controls.

### A product comparison at four independently moved points

A moving section uses four independently marked curves \(E_i:y^2=x^3+B_i\). For \(i=0,1,2,3\) draw \(x_i,y_i\) modulo \(n\) and set \(B_i=y_i^2-x_i^3\). In the finite protocol take the SHAKE256 digest of the four fields \(\texttt{n-only Hessian orbit/2026-12-16/v1}\), decimal \(n\), decimal \(i\), and the character \(\texttt{x}\) or \(\texttt{y}\), separated by vertical bars. Read \(\lceil\operatorname{bitlength}(n)/8\rceil+16\) bytes as an unsigned big-endian integer and reduce modulo \(n\). At the marked point use \(z=-1728x^3/B_i\). The three-isogeny abscissa \((x^3+4B_i)/x^2\) on \(E_{-27B_i}\) induces the rational map
\[
 H(z)=\frac{(6912-z)^3}{27z^2}.
\]
Iterate \(H\) separately on each curve, keeping any proper denominator or coordinate gcd. At every regular index quadruple take the gcd of \(z_0z_1-z_2z_3\) with \(n\). Form the two distinct-value lists of pair products and evaluate the monic product polynomial for the first list on the second. If a value belongs to both lists, the derivative at that value tests its differences from all the other distinct entries. Inspect proper gcds to recover an index tuple. All comparisons can thus be verified on their actual four coordinates.

Use the original points at widths 8, 32 and 64 per axis, and the points multiplied by \(n^2-1\) at widths 8 and 32. Check every proper subset by replacing omitted coordinates by one, every pairwise equality, and every return within a curve. On 56 balanced small and intermediate inputs the full section split 19, including three inputs with 26-bit prime factors that all these controls missed. For example, on \(3\,375\,030\,445\,044\,317\) the original points at zero-based indices \((39,26,21,12)\) give pair products \(2\,962\,490\,883\,892\,517\) and \(2\,765\,100\,132\,440\,673\). Their difference has proper gcd \(50\,592\,413\). On the eight inputs of that size, enlarging all six original pair comparisons from 64 to 4,097 positions per curve gave no pairwise split; a single-curve return split a different input. At the five prescribed configurations the full four-coordinate section gave no factor on the 28 known ARSE controls, the 28 hard ARSE challenges, or the 28 independent size-matched balanced controls.

### Choosing six curves with the same local splitting behavior

Put \(R=\mathbb Z/n\mathbb Z\). The classical cubic \(\Phi_2(j_i,X_i)\) records the three quotient \(j\)-invariants of cyclic 2-isogenies from a curve of invariant \(j_i\), with multiplicity. Take the tensor product over \(R\) of six of these cubic algebras. For each of the matchings \((12)(34)(56)\) and \((14)(25)(36)\), let \(S\) be the sum of the three products \(X_i X_j\). Compute the monic polynomial \(f(T)=\operatorname{Norm}(T-S)\), of degree \(729\). At a written \(T\), a proper gcd of \(f(T)\) with \(n\) verifies that this particular section has a zero at one native prime. Taking one or two of the matched products gives comparison polynomials of degrees 9 and 81. The classical coefficients are available in [A. Sutherland's database of modular polynomials](https://www-math.mit.edu/~drew/ClassicalModPolys.html).

The first chart used \(j_i=2,3,5,7,11,13\). A second chart chose the first rational CM invariant with Jacobi-negative discriminant in \(-7,-8,-11,-19,-43,-67,-163\), using the first if none qualified, and five further \(j_i\) from SHAKE256 seeded by \(n\). We evaluated every polynomial at the sum of the corresponding products of starting invariants plus each of the 129 integer offsets from \(-64\) to \(64\) and 128 full-width pseudorandom offsets. This gives 1,028 six-curve tests per input. For the original and aligned charts, a hash draw reads the unsigned big-endian SHAKE256 output at \(\operatorname{bitlength}(n)+128\) bits, masking unused high bits and reducing modulo \(n\). The ASCII seed prefix is \(\mathtt{six\text{-}isogeny\text{-}neighbor\text{-}v1/}\) followed by decimal \(n\). Append \(\mathtt{/j/}i\) for the five original coordinates \(i=1,\ldots,5\), or \(\mathtt{/aligned/u/}i,\mathtt{/aligned/v/}i\) for the aligned data below. For full-width offsets append the chart name \(\mathtt{/fixed}\) or \(\mathtt{/selected}\), then \(\mathtt{/offset/}i\) for \(0\le i<128\). To compute the first polynomials without extracting local roots, multiply power sums pointwise for a product of two independent fibers and use the exponential generating series of those power sums for the sum of independent products. Newton's identities recover the monic polynomial after checking that \(729!\) is a unit.

This section can miss because it has no rational values at a native prime. If all 729 values are distinct, Frobenius fixes the value precisely when it fixes the entire ordered tuple. On 18 small balanced controls, each with two 11-, 14- or 17-bit prime factors, 136 of the 144 prime/chart/matching combinations had no rational value. The six-curve section split two of the 18 inputs.

For a second test let \(D\) be the least integer from 2 through 256 with \((D/n)=-1\), and choose six curves
\[
 E_i:\quad y^2=x(x^2+2u_i x+u_i^2-Dv_i^2).
\]
In one chart \((u_i,v_i)=(5+i,13+2i)\) for \(0\le i<6\). In the other, SHAKE256 supplies six pairs from \(n\). At the prime where \(D\) is square, all three kernel abscissas \(r=0,-u_i\pm v_i\sqrt D\) are rational. At the other prime the latter two are conjugate on regular charts. With \(a=2u_i,\ b=u_i^2-Dv_i^2,\ A=3r+a,\ B=3r^2+2ar+b\), translating the chosen kernel to zero gives a quotient with invariant
\[
 \frac{16(A^2+12B)^3}{B(A^2-4B)^2}.
\]
The computation checked each denominator and recovered the full classical cubic by multiplying the resulting linear and conjugate factors. It recorded construction gcds separately. The six-curve section has one conjugation-fixed tuple and 364 conjugate pairs. Consequently \(f(T)\) is exactly a linear factor times 364 factors of the form \((T-h)^2-Dk^2\); repeated factors are retained. This formula evaluates the same tensor section using ordinary quadratic arithmetic.

Across the 72 small combinations at the split prime the number of distinct rational values ranged from 425 to 729, with median 709.5. Across the 72 opposite combinations it ranged from one to three, with median one. The one-, two-, four- and six-curve sections split 12, 13, 17 and 18 of the 18 inputs respectively. The single tuple using kernel zero on every curve split four at the six-curve targets. For \(n=8\,925\,662\,573=122\,921\cdot72\,613\), every tested single-, two- and four-slot section and this rational tuple missed. In the fixed chart \(D=2\); at the first matching the offset \(3\,319\,532\,898\) gives target \(47\,675\bmod122\,921\). With \(\sqrt2=16\,302\bmod122\,921\), the zero-based kernel choices \((2,1,2,0,1,1)\) attain that target. Independent evaluation over the other prime found no matching value. A separate comparison preserved the two conjugate branches and the rational branch in every slot but substituted independently generated \(h_i,c_i\pm d_i\sqrt D\) for the neighbors. The generic comparison also split 18/18 on exactly the same targets.

All three six-curve-width runs gave 0/28 proper divisors on the historical solved ARSE controls (196--896 bits), 0/28 on the open challenge panel (indices 0--27, 928--2,048 bits), and 0/28 on new balanced products matching each challenge's bit length. The solver received \(n\); separate PARI/GP primality checks certified all 92 generated prime factors across the two generated cohorts. In the order historical, open, generated size-matched, the original elliptic run charged \(12.40,32.41,32.55\) process seconds, the aligned elliptic run \(9.22,23.59,24.31\), and the generic quadratic run \(3.62,9.60,9.59\). The elliptic totals include the lower-rank controls; the generic totals cover the degree-729 comparator. Each of the three runs verified all proper gcds by division. For a uniformly sampled target at each prime, a degree-729 polynomial has at most 729 roots there, giving a union bound \(729(1/p+1/q)\). The deterministic small-offset part of this experiment needs separate analysis. The open-panel qualification rule requires 12 verified splits among 28 inputs. These runs reached zero. The full input integers, verified divisors and charged times are recorded in the [per-input benchmark](https://github.com/sashakolpakov/wimmelbilder/blob/main/local-research/benchmarks/six-isogeny-neighbor-20261216.tsv).

### Counting and reaching the rational targets

The number of rational targets on the aligned section can be certified from \(n\) alone. Let \(f\) be the linear factor times the 364 monic quadratic factors above. Reduce \(f'\) down their product tree. At a quadratic \(X^2+bX+c\) with remainder \(a_0+a_1X\), the norm of that remainder is \(a_0^2-ba_0a_1+ca_1^2\). Multiply these norms and \(f'\) evaluated at the linear root. The product is \(\operatorname{Res}(f,f')\), hence has unit gcd with \(n\) precisely when both reductions of \(f\) have 729 distinct geometric roots. On the Jacobi-split side those roots are all rational. On the other side Frobenius conjugates the 364 pairs; distinctness leaves exactly the fixed tuple rational. If the respective primes are \(r,s\), a fresh uniform target modulo \(n\) therefore has exact probability
\[
 \frac{729}{r}\left(1-\frac1s\right)+\frac1s\left(1-\frac{729}{r}\right)
 =\frac{729}{r}+\frac1s-\frac{1458}{n}
\]
of returning a proper gcd. This calculation applies to each of the four aligned chart/matching combinations. All 112 resultants were units on the 28 open challenges, all 112 were units on the 28 known controls, and all 112 were units on the 28 generated size-matched controls. The three respective process times for these certificates were 16.82, 6.20 and 16.16 seconds. On the 18 small inputs an independent calculation over each prime field verified every discriminant; the same resultant test, including subdivision of a full-modulus gcd, split 18/18.

A second execution read 47 shuffled decimal moduli from standard input. A macOS sandbox denied the solver network access, workspace reads and file writes. The solver checked that it could not read a known workspace file. The parent attached the input labels after the child exited. The aligned six-curve section and the linked 24-slot section each split 0/28 known controls. On 19 small controls mixed into the same stream, the respective counts were 18/19 and 19/19. With published factors available for grading, independent enumeration of all 729 sheets found zero overlaps between any of the \(4\cdot257\) written targets and the two native supports on every one of the 28 known controls. For each input the grader then chose one target \(t\) on a nonfixed sheet at the split prime. It required both \(t\) and \(t-C\) to be units modulo \(n\), where \(C\) is the original chart center. Direct multiplication on the same 729 sheets recovered a proper divisor on 28/28 at these supplied targets. For ARSE-250 the uniform-target probability above is about \(2.19\cdot10^{-122}\); for ARSE-896 it is about \(1.15\cdot10^{-132}\). The [28-row replay and grading table](https://github.com/sashakolpakov/wimmelbilder/blob/main/local-research/benchmarks/known-rsa-six-neighbor-hinted-20261216.tsv) records each original result and the exact supplied offset, target and verified gcd.

A wider translated search used the first matching on each of the two charts. In a conjugate pair write \(F(Z)=(C+Z-h)^2-Dk^2\). At the fixed tuple use \(F(Z)=C+Z-h_0\). Take \(H=\left\lfloor n^{1/16}/8\right\rfloor\). For a quadratic, apply LLL to the coefficient rows of \(n,nZ,F,ZF,Z^2F,Z^3F\), scaling column \(j\) by \(H^j\). For a linear use \(n,F,ZF\). Let \(g\) be a recovered nonzero polynomial with \(g\bmod F\) coefficientwise zero modulo \(n\), and \(B=\sum_j |g_j|H^j\). For \(|z|\le H\), a root of \(F\) modulo any native prime greater than \(B\) must be an integer root of \(g\). On each of the three large 28-input cohorts all 20,440 orbit visits verified \(2B<\lfloor\sqrt n\rfloor\), and none of the resulting integer polynomials had an integral root in the interval. Thus the interval is excluded at every native prime greater than \(\sqrt n/2\) on those rows. The three cohorts together took 135.60 process seconds. Separate factor-assisted grading on the known and size-matched cohorts gave dyadic radii \(2^{269}\) and \(2^{604}\), respectively, to admit 12 of 28 on these same two charts. With six deliberately changed centers the lattice solver recovered all six intended factors. These measured distances explain why increasing the interval modestly failed on both public known controls and freshly generated balanced products.

#### Eight curves on a horizontal two-isogeny cycle

For each decimal modulus \(n\) we chose the least \(|D|\le8191\) with \(D<-8\) fundamental, \(D\equiv1\pmod8\), class number 17 and Jacobi symbol \((D/n)=-1\). The two controls selected \(D=-383\) and the challenge selected \(D=-1663\). The two prime ideals above 2 are nonprincipal and generate the class group in opposite directions. In \(A=(\mathbb Z/n)[X]/H_D(X)\), where \(H_D\) is the Hilbert class polynomial, the monic common quadratic of \(H_D(Y)\) and \(\Phi_2(X,Y)\) has the two horizontal neighbours as roots. We checked its divisibility into both polynomials after unit normalization. Write \(S(X)\) for their sum. From \(j_0=X\) and one formal neighbour \(j_1\), the recurrence \(j_{a+1}=S(j_a)-j_{a-1}\) goes around the cycle. We checked \(j_{17}=X\) and \(j_{18}=j_1\). At an unramified inert prime with separable reduction, Frobenius reflects this cycle about one vertex. At a split prime it rotates the cycle. [Sutherland, *Isogeny volcanoes*, §2.9](https://msp.org/obs/2013/1-1/obs-v1-n1-p25-p.pdf#page=10) · [Cremona and Sutherland, *Computing the endomorphism ring of an elliptic curve over a number field*, §2.3](https://lucant.org/papers/2023/230123-Cremona.pdf#page=4)

For \(g(j)=j\) or the doubled abscissa \(g(j)=4+14k+9k^2/4\), \(k=j/(j-1728)\), put \(T_a=g(j_a)+g(j_{-a})\). The second coordinate comes from doubling \((2f,f^2)\) on \(y^2=x^3-3kf^2x-2kf^3\), with \(f=8(1-k)\); we required nonsingular models and unit denominators. At a written scalar \(t\) we took the gcd with \(n\) of
\[
 F_g(t)=\prod_{\substack{I\subset\{1,\ldots,8\}\\ |I|=4}}
     \operatorname{Nm}_{A/(\mathbb Z/n)}\!\left(t-\sum_{a\in I}T_a\right).
\]
Both degree-1190 polynomials had unit discriminants on a 48-bit control, a 928-bit size-matched control and one 928-bit challenge. Frobenius carries each subset sum to the same subset sum at the conjugate vertex, since the paired traces are polynomials in that vertex. Distinctness makes the target rational exactly when its vertex is fixed. Each coordinate thus has 70 rational targets at the inert prime \(r\) and either zero or 1190 at the split prime \(s\), according as the rotation is nonidentity or identity. On the two known controls we took each degree-17 norm polynomial's gcd with \(t^r-t\) at each prime \(r\). The split prime had zero targets. At the inert prime the two sets of 70 were disjoint.

Translate the two radius-4096 windows centered at 0 and \(\lfloor\sqrt n\rfloor\) by one offset. On the known controls, the successful translations modulo \(r\) form the union of radius-4096 intervals about each target minus each center. For a uniform offset modulo \(n\) the resulting either-coordinate probabilities were \(2\,104\,496/10\,171\,901\) and about \(2^{-442.4}\), respectively. To generate the frozen offsets, hash the ASCII fields \(\texttt{cm-eight-curve-shift-repeat-v1}\), decimal \(n\), trial, attempt and block index, separated by vertical bars, with SHA-256. All indices start at zero. Concatenate successive blocks, read the first \(\lceil\operatorname{bitlength}(n)/8\rceil\) bytes big-endian, keep the low \(\operatorname{bitlength}(n)\) bits and retry at the next attempt if the result exceeds \(n-1\). Of 64 small-control shifts, four hit on the original coordinate, six on the doubled coordinate and nine on either. All four single-vertex and single-pair comparators missed those nine. On zero-based trial 6 the offset \(85\,099\,912\,170\,036\), the square-root window and displacement 675 gave \(t=85\,099\,924\,980\,858\). The doubled term \(I=\{2,3,6,7\}\) returned the first factor in
\[
 164\,099\,891\,589\,967=10\,171\,901\cdot16\,132\,667 .
\]
The unshifted windows cleared on all three inputs, as did two fresh shifts on each 928-bit input. On the challenge, a uniform common translation gives success probability at most \(16{,}386(70/r+1190/s)\) per coordinate by the union bound. If \(r,s\ge\sqrt n/2\), then \(70s+1190r\le2415\sqrt n\) because the convex function \(70/x+1190x\) attains its maximum on \([1/2,2]\) at 2, with \(x=r/\sqrt n\). The resulting bound is below \(2^{-438.5}\). On ARSE-100, ARSE-250 and ARSE-896, all six policies cleared both windows at zero translation and at the first frozen offset.

We also replaced the scalar target by \(\sum_{i=0}^{7} g(c+6000+17i)\), using the two original windows for \(c\). All 16,386 addresses per input cleared the guards and gave unit gcds. The linear sum has slope eight. The doubled sum is a rational map \(U/V\) of degree 16. For each of the 70 targets \(z\), we counted distinct regular preimages by \(\gcd(U-zV,c^r-c)\), excluding invariants 0 and 1728. The linear sum had 70 preimages on each control. The doubled sum had 63 on the small control and 77 on the matched control. On the matched control the active-field union covers \(1{,}261{,}722\) translations. Dividing by \(r\) bounds the regular-hit probability above. Multiplying that fraction by \(1-16/s\) bounds it below, because the first active hit is regular at the independent split prime with this probability. The base-two logarithms of both bounds round to \(-443.3\). More generally a uniform additive shift of the map's output gives an average of \(70(1-16/r)\) regular preimages here, since each of the \(r-16\) regular inputs lands among the 70 targets with probability \(70/r\).

### Contractions on 20, 22 and 24 elliptic slots

For 20 independently chosen curves fit the short Weierstrass model through two written points \(P,Q\), checking its discriminant and every denominator. Starting with \(f=1\) at \(P\), iterate \(f\leftarrow f^2g\), where \(g\) is the tangent at the current multiple of \(P\) evaluated at \(Q\), divided by the vertical at its double evaluated at \(Q\). At depth five use the 20 resulting values. At depth eleven use 24 curves and raise every value to \(E=(n-1)\operatorname{lcm}(1,\ldots,64)\). Test the section equating the product of positively signed values to that of negatively signed values for every mask with first sign positive. Meet-in-the-middle products and monic multipoint evaluation cover \(2^{19}\) and \(2^{23}\) nominal masks respectively. Verify a split on an individual mask, accounting for setup and single-slot gcds separately. The multiplicative control uses the same exponents and masks on SHAKE256-derived units.

An independent rescaling \((x,y)\mapsto(u^2x,u^3y)\) gives every \(g\) weight one. At depth eleven divide \(f\) by the first \(g\) raised to \(2^{11}-1\) before exponentiation to obtain an invariant section. A further test draws a single point \(P\) on \(y^2=x(x-a)(x-b)\) and transports it and its multiples to the three quotient curves from its rational two-torsion kernels. Use the six pairs \(([i]P,[69+2i]P)\), \(1\le i\le6\), on each of the four models, yielding 24 linked slots. Both 24-slot elliptic variants and the powered independent section split 24/24 small balanced controls, eight each at 17, 22 and 27 bits per prime. The ordinary-unit comparison also split 24/24. Both the invariant independent and the linked 24-slot searches completed all 28 historical controls and all 28 open challenges with zero splits. Each tested \(234\,881\,024\) nominal masks on the open panel. Their respective process times on that panel were 44.28 and 46.70 seconds including setup.

Another 22-slot test has an exact scalar reduction. For \(H=2^t\), take the \(t+1\) two-torsion coordinates \(U_j^2=4^j\) for \(0\le j\le t\), together with \(V_*^2=d\) and \(V_j^2=d4^j\) for \(0\le j<t\). At \(H=1024\) this gives 22 slots. The norm of
\[
 \sum_{j=0}^t U_j-1-c\left((H+1)V_*+\sum_{j=0}^{t-1}V_j\right)
\]
is \(4^{2H^2}\prod_{A=-H}^{H-1}\prod_{B=1}^H(A^2-dc^2B^2)\): enumerate the binary signs of the roots and combine each pair with opposite sign in the quadratic coordinate. Four contractions per input, including a full-width SHAKE256 move \(c\), gave unit gcds throughout the same three 28-input panels. The four arms together consumed 46.09 process seconds across all 84 products. With the factors subsequently available for grading, the full-width moved section on the 28 generated size-matched products first admits a native root at powers of two ranging from \(2^{231}\) to \(2^{511}\), with median \(2^{327}\). That calculation locates a section reaching a prime given the local roots. The modulus-only computation actually searched to \(2^{10}\).

### Scalar normalization of a contracted trace

Write \(R=\mathbb Z/n\mathbb Z\), and choose a unit \(D\) with opposite
quadratic characters at the primes dividing \(n=pq\). In
\(B=R[I]/(I^2-D)\), put \(\mathcal N(a+bI)=a^2-Db^2\). An elliptic
slot consists of the homogeneous abscissa \((X:Z)\) of a marked point
on a short Weierstrass curve, and contributes \(X+IZ\) to the product.
Use the specified homogeneous lifts in each slot, since their scales
affect sums of products.
For \(h\ge3\), take half the trace of the product of \(h\) slots and
evaluate the first \(h-2\) in each of two lists. Call the two products
\(w=w_0+w_1I\) and \(v=v_0+v_1I\). A linear combination of the two
evaluations with coefficients \(1,t\) leaves a bilinear form on the
last two slots. Putting \(u=w+tv=u_0+u_1I\), its matrix is
\(\left(\begin{smallmatrix}u_0&Du_1\\Du_1&Du_0\end{smallmatrix}\right)\),
by taking the constant coefficient of the product. Its determinant is
\(D\mathcal N(u)\).

Test both individual product norms by gcd with \(n\), saving any proper
divisor. When both norms are units, put
\[
 V=\mathcal N(v),\quad C=w_0v_0-Dw_1v_1,\quad
 J=w_0v_1-w_1v_0,\quad A=C+tV .
\]
Multiplying \(u\) by the conjugate of \(v\) gives \(A-JI\), hence
\[
 V\mathcal N(w+tv)=A^2-DJ^2.
\]
A proper \(\gcd(J,n)\) already splits \(n\). If \(J=0\) in \(R\),
squarefreeness gives \(\gcd(\mathcal N(u),n)=\gcd(A,n)\).
Otherwise, after the determinant guard clears, \(x=A/J\) satisfies
\(\gcd(\mathcal N(u),n)=\gcd(x^2-D,n)\). For these fixed products
\(t\mapsto x\) is an affine bijection of \(R\). A fresh uniform
\(t\in R\) therefore returns the prime \(r\mid n\) at which \(D\)
is a square with probability exactly \(2/r\). There are two roots
modulo \(r\) and none modulo the other prime.

For example, on \(n=19781\), \(D=-3\), the two 30-slot products had
coordinates \((11157,15859)\) and \((5941,4932)\), respectively.
Their norms reduce to \(13776,7940\), both units. At the written
coefficient \(t=1\), their sum has norm \(12231\) and
\(\gcd(12231,19781)=151\), with cofactor \(131\). The scalar
calculation gives \(C=5148,\ J=13947,\ x=5199\) in \(R\) and the
same divisor. To reproduce the products, cycle through curve coefficients
\((a,b)=(0,1),(312,208),(14731,3227)\) in slot order \(i=0,\ldots,29\).
In list \(l\in\{0,1\}\) set \(k=10320+32l+i\). Read two SHAKE256
output bytes in big-endian order from the ASCII string
`cm-control-v1/19781/`\(k\)`/`\(c\), with both integers
in decimal. Starting at \(c=0\), take the first value below \(3n\)
and reduce it modulo \(n\) to obtain the origin. Double twice by the
formula below and multiply the 30 resulting elements of \(B\).

There is also a bound with \(t\) fixed. Fix all but one abscissa in
the first list, and draw the remaining affine origin \(z\) independently
and uniformly in \(R\). For a nonsingular model \(y^2=x^3+ax+b\), start
at \((P,Q)=(z,1)\) on its Kummer line and iterate the doubling formula
\[
 (P,Q)\longmapsto
 \big((P^2-aQ^2)^2-8bPQ^3,\;4Q(P^3+aPQ^2+bQ^3)\big).
\]
After \(j\) steps the degrees in \(z\) modulo the odd prime \(r\) are
\(4^j,4^j-1\), with leading coefficients \(1,4^j\), by induction.
At either choice \(I=\pm\sqrt D\) modulo \(r\), the remaining
condition \(w+tv=0\) is a polynomial equation of degree \(4^j\)
if the product of the fixed first-list factors is a unit. If that
product is a nonunit at \(r\), the first norm guard cannot clear.
Thus the chance of returning \(r\) with both product norms units is
at most \(\min(1,2\cdot4^j/r)\). This estimate assumes a genuinely
uniform origin. The numerical example used deterministic elliptic marks
and the written coefficient \(t=1\).

To compare successive evaluations, let \(a_k,b_k\in B\) be the two
marked elements at slot \(k\), now numbering positions from one. While their
norms are units, put \(H_0=1\),
\(H_j=\prod_{k=1}^j a_k\overline{b_k}\), and
\(M_{ij}=\prod_{i<k\le j}a_k\overline{b_k}\). The direction of \(H_j\)
is that of the first product divided by the second. Writing \([I]M\)
for the coefficient of \(I\), multiplication by \(H_i\) has determinant
\(\mathcal N(H_i)\) in the basis \((1,I)\). Hence
\[
 \det(H_i,H_j)=\mathcal N(H_i)\,[I]M_{ij}.
\]
For \(j=i+1\), the coefficient equals \(-\det(a_j,b_j)\), so this
comparison repeats an individual mark gcd. On a longer interval the
steps can cancel at just one prime even when every individual determinant
is a unit.

For \(n=2627069369\) take \(D=-3\). The alternating curve coefficients are
\[
 (a,b)_{\mathrm{odd}}=(0,1),\qquad
 (a,b)_{\mathrm{even}}=(1266469909,2595692852).
\]
 In slot \(k\ge1\) use address \(10320+32l+(k-1)\)
in list \(l\), replacing 19781 in the SHAKE256 string with the new
modulus and reading four bytes. Accept the first integer below \(n\) and double
once. The two relative products were
\[
 H_{16}=(1507417617,1356629226),\qquad
 H_{18}=(2194006075,1674170885).
\]
The individual determinants at slots 17 and 18 were \(494184263\) and
\(917349269\) modulo \(n\), both units. The interval determinant gives
\(\gcd(\det(H_{16},H_{18}),n)=42641\) and has residue \(30536\)
modulo the cofactor \(61609\).

On each of the 26 previously factored ARSE controls, eight seeds and
eight doubling levels gave \(64\binom{31}{2}=29760\) eligible
pairwise direction comparisons per modulus.
Separate grading at each known prime found all 31 directions distinct
in each trajectory.

### Moving slices on two distinct curves

For a short Weierstrass curve of good reduction over \(R=\mathbb Z/n\mathbb Z\), form its nonzero two-torsion algebra \(A=R[\tau]/(\tau^3+a\tau+b)\). A marked Kummer abscissa \((X:Z)\) gives the quadratic section \((X-\tau Z)^2\). For a second curve use \(A'\) and \(\sigma\). On the product of the marked slots take the trace on \(A\otimes_R A'\) with weight \(\tau\otimes1-1\otimes\sigma\). In a fixed bank, the neutral abscissa \((1:0)\) contributes one at every unused slot. A move can therefore replace one neutral slot by the next abscissa on a held doubling sequence.

Write \(M_i=\prod_{k=1}^i(X_k-\tau Z_k)^2\) and \(u_i=\operatorname{Tr}(\tau M_i)/\operatorname{Tr}(M_i)\), and define \(M'_j,v_j\) on the second curve. Rescaling a marked abscissa by a unit preserves the ratio. On the unit denominator charts the weighted trace is \(\operatorname{Tr}(M_i)\operatorname{Tr}(M'_j)(u_i-v_j)\). This gives a gcd test for agreement at unequal depths. Consecutive moves also supply the public test \(\gcd(n,(u_i-u_{i-1})-(v_i-v_{i-1}))\) for agreement of the two changes.

For \(n=2283366821\) take curve coefficients \((a,b)=(576137080,1906335934)\) and \((854614352,1330865175)\). Start both sequences at \((X_1:Z_1)=(452400427:1)\) and use the doubling recurrence above. Reduction modulo each monic cubic gives
\[
\begin{aligned}
(u_{21},u_{22})&=(743596040,1740431125),\\
(v_{21},v_{22})&=(1792977077,366847748).
\end{aligned}
\]
Neither pair of ratios agrees across the two curves at depth 21 or 22 modulo either prime. Their changes both equal 15122 modulo 41959 and equal 42262 and 29404 respectively modulo 54419. The modulus-only calculation gives \(\gcd(2422964414,n)=41959\).

### Repeated copies of a quadratic prefix state

Return to the quadratic algebra \(B=R[I]/(I^2-D)\) and its unit
prefix states \(H_j\). Apply the multiplication map
\(B^{\otimes_R E}\to B\) to \(E\) copies of the same state. The
result \(H_j^E\) takes \(O(\log(2E))\) algebra multiplications by
binary powering. At a prime \(r\mid n=pq\), put
\(\chi_r=(D/r)\) and \(B_r=B\otimes_R\mathbb F_r\).
Assume \(p,q\) are distinct odd primes and \(D\) is a unit.
The group \(B_r^\times/\mathbb F_r^\times\) is cyclic. In the split
algebra the ratio of the two coordinates identifies it with
\(\mathbb F_r^\times\). In the quadratic field it is the quotient of
the cyclic group \(\mathbb F_{r^2}^\times\) by its scalar subgroup.
Its order and the order of its image under powering are therefore
\[
 M_r=r-\chi_r,\qquad m_r=\frac{M_r}{\gcd(M_r,E)}.
\]
Consequently \(\gcd(n,\det(H_i^E,H_j^E))\) is a proper divisor
exactly when the powered projective directions agree at one prime.

For an incidence bound, draw \(t\) independent uniform units of \(B\)
and include the identity. The powered classes are uniform on their
local images, independently at the two primes by CRT. Put
\(C=\binom{t+1}{2}\). The probability of a proper determinant is at least
\[
 1-\exp(-C/m_p)-C/m_q .
\]
Indeed, conditional on no earlier collision at \(p\), draw \(j\)
avoids the \(j\) previous classes, including the identity, with
probability \(1-j/m_p\). Their product is at most \(\exp(-C/m_p)\)
for \(t<m_p\), and a collision is certain for \(t\ge m_p\).
A union bound charges at most \(C/m_q\) for any collision at \(q\).
For deterministic elliptic marks, incidence was measured as follows.

At prime widths \(128,256,384,512\) bits, generate one balanced
product per width with \(p-1=s\,2^a3^b5^c7^d\), using respectively
\(s=179,307,463,839\). All four exponents were bounded by
\(k=\lceil\operatorname{bitlen}(n)/12\rceil+4\).
The generator accepted by primality within this family, with
\(p\equiv1\bmod4\) and an independently generated
\(q\equiv3\bmod4\). Thus \(D=-4\), and the modulus-only rule
\(E=210^k\) gives \(m_p=s\). Cycle through up to three good
CM models, taking the first discriminants of Jacobi symbol \(-1\)
in the order \(-4,-3,-7,-8,-11,-19,-43,-67,-163\).
Use three seeds \(u=0,1,2\), one Kummer doubling and thirty ordered
slots per seed. At zero-based slot \(j\) in list \(l=0,1\), use address
\(10000+64u+32l+j\) in the SHAKE256 origin rule above, reading
\(\lceil\operatorname{bitlen}(n)/8\rceil\) bytes and rejecting the
upper incomplete block of residues modulo \(n\). Compare the identity
and all ninety prefixes in \(4095\) pairs.

All four products split using powered nonterminal prefixes. Three split
using nonadjacent prefixes within one seed. The fourth required a
comparison across seeds at this cap. Neither the unpowered elliptic
prefixes nor the three powered terminal prefixes with the identity
gave a split. For example, take
\(p=1+179\cdot2^{21}3^{16}5^{16}7^{13}\) and
\(q=313721896502980666473156293995262172979\).
On input \(pq\), cycle through the models with
\(j\)-invariants \(1728,-884736000,-147197952000\), using
\((a,b)=(-1,0)\) for the first and
\((3v,2v)\), \(v=j/(1728-j)\bmod n\), for the others.
Seed zero returns \(p\) at prefix depths \(5,29\).

The matched powered uniform-unit control also split all four.
Its unpowered version split none. The scalar test
\(\gcd(2^E-1,n)\) gave no split, while replacing \(E\) there by
\(E\operatorname{lcm}(1,\ldots,1000)\) split all four.
Every arm returned zero factors on four ordinary products matched by
width and residue classes, on ARSE-100, ARSE-250 and ARSE-896, and on
all 28 hard ARSE inputs. The construction supplies a small image at
one prime and a large image at the other. Obtaining this separation
on ordinary inputs remains open.

### Spectra of three successive elliptic slices

Let \(n=pq\) for distinct odd primes. Two elliptic evaluations at each slot define bilinear forms over \(R=\mathbb Z/n\mathbb Z\). Transfers between the forms give a pair of eigenvalues with a computable sum and product. In \(B=R[I]/(I^2-D)\), take the first \(D\) of Jacobi symbol \(-1\) in the order \(-4,-3,-7,-8,-11,-19,-43,-67,-163\). On the curves \(y^2=x^3+ax+1\) for \(a=1,2\), double six abscissas once using the recurrence above. For seed \(h\), slot \(k=0,\ldots,5\) and axis \(e=0,1\), use the SHAKE256 origin at address \(800000+12h+2k+e\) on curve \(a=1+e\), with the rejection rule above. If the two doubled abscissas at slot \(k\) are \((X_e:Z_e)\), write \(w_k=(X_0+IZ_0)\otimes(X_1+IZ_1)\) in \(C=B\otimes_R B\). Set \(c_0=1,\ c_1=w_4,\ c_2=w_4w_5\). The three matrices and their transfers are
\[
 B_i[u,v]=\operatorname{Tr}_{C/R}(c_i w_u w_{2+v}),\qquad
 P_{ij}=B_i^{-1}B_j,\qquad u,v\in\{0,1\},\quad 0\le i<j\le2 .
\]
Check individual mark norms, the determinants of the trace matrices on each axis and of the three \(B_i\), and the rank of the three flattened matrices. Retain the triples with unit determinants and rank three at both primes. Each entry of \(B_i\) is a product of two quadratic traces.

For a retained transfer \(P\) write \(T=\operatorname{tr}P,\ N=\det P,\ \Delta=T^2-4N\) and \(J(P)=T^2/N\). If \(z\) is the ratio of its two eigenvalues over the algebraic closure at a prime, then \(J=2+z+z^{-1}\). Equality of \(J\) means equality of the eigenvalue ratios up to inversion. The quantity survives conjugation and unit rescaling. On each triple we tested the gcd with \(n\) of the three traces, the three discriminants and the three pairwise differences of \(J\). One further test compared \(J(P_{01}^2)=(J(P_{01})-2)^2\) with \(J(P_{02}^3)=J(P_{02})(J(P_{02})-3)^2\).

For \(n=35621=179\cdot199\), seed 3 gave \(J(P_{02})=J(P_{12})=188\bmod199\), with residues 8 and 56 modulo 179. At seed 39 the powered values both equaled 125 modulo 179 and were 132 and 38 modulo 199. On the 28 ARSE moduli from ARSE-280 through ARSE-2048, all ten gcds were units at every seed \(0,\ldots,255\), a total of 71,680 tests. Among the 21,504 transfers, 10,785 had \((\Delta/n)=-1\). This certifies distinct rational eigenvalues at one prime and a conjugate pair outside the ground field at the other.

For integer ranks \(0<i<p,\ 0<j<q\), the cofactor operands \(qi,pj\) have product \(nij\) and distinct rational residues, one zero, at each prime. Their product vanishes modulo \(n\), whereas the transfer determinant is a unit. On the Jacobi-negative branch a common rational function regular at the two eigenvalues also commutes with Frobenius. At the nonsplit prime it gives either two nonrational conjugates or a repeated rational value. This rules out these positive cofactor operands as its two outputs there.

We tested a specified integral lift at separate moduli. Lift the four entries of \(P\) in the given bases to \([0,n)\), obtaining \(\widetilde P\). Set \(E=2^{\lfloor\log_2 n\rfloor-5}\). For the largest \(12\le t\le18\) such that the \(t\) consecutive primes strictly below \(\lfloor n^{1/(2t)}\rfloor\) are all at least 257, let \(L\) be their product. All test inputs had \(\gcd(n,LE)=1\). Read \(s=\operatorname{tr}(\widetilde P)\bmod L\) and \(r=n^{-1}\det(\widetilde P)\bmod E\). For each \(0<k<n\) congruent to \(r\bmod E\), allow at most two prime factors of \(L\) dividing \(k\), require \(\gcd(s,k,L)=1\), and test that \(s^2-4nk\) is square or zero modulo every prime of \(L\). The square condition holds for a true \(k=ij,\ s=qi+pj\bmod L\) because the discriminant is \((qi-pj)^2\).

For all three transfers at seeds \(0,\ldots,15\), the test accepted zero of 66,806 candidates on the 28 ARSE moduli and zero of 5,918 on ARSE-100, ARSE-250 and one generated 207-bit balanced semiprime combined. Cycling the product column one seed at each transfer pair left two candidates on the generated input alone. Exhausting the admissible rank pairs there excluded both. For an arbitrary lift of the same \(P\bmod n\), entrywise CRT can prescribe the matrix \(\left(\begin{smallmatrix}s&-nr\\1&0\end{smallmatrix}\right)\bmod\operatorname{lcm}(L,E)\). Thus any external readings \(s,r\) are possible when the integer representative is free. The measured counts concern the specified least nonnegative entries.

The 207-bit input, in decimal, was
\[
129948355855859480675724489671213508268872019495186619052129341 .
\]

For twelve independent uniform abscissas, the chance at a good prime \(r_0\mid n\) that any of the ten gcd arguments vanishes on a retained triple is at most \(1312/r_0\). After one doubling each entry of \(B_i\) has degree at most \(d_i=16+8i\) in the origins. Put \(H_{ij}=\operatorname{tr}(\operatorname{adj}(B_i)B_j)\) and \(D_i=\det B_i\). The trace and discriminant numerators have degrees at most \(d_i+d_j\) and \(2(d_i+d_j)\). Comparing \(H_{ij}^2/(D_iD_j)\) at two pairs cancels the shared determinant, leaving degree at most \(2\sum_i d_i=144\). The powered comparison has degree at most \(2\cdot80+3\cdot96=448\). Each numerator is a nonzero polynomial. Over the algebraic closure, split both quadratic factors and choose \(w_0,w_2\) supported at one diagonal cell and \(w_1,w_3\) at the other. The prefix marks can then give \(B_0,B_1,B_2\) diagonal with respective diagonals \((1,1),(1,a),(1,b)\) for generic \(a,b\). Their eigenvalue ratios \(a,b,b/a\) avoid every tested equality, including \(a^2=b^{\pm3}\). Dominance of Kummer doubling realizes these projective marks on each independent axis. Summing the ten polynomial root bounds gives the asserted estimate. [J. T. Schwartz, *Fast Probabilistic Algorithms for Verification of Polynomial Identities* (1980)](https://doi.org/10.1145/322217.322225)

### Integer eigenvalues of a rank-one section

A column of \(B_i\) and a row of \(B_j\) from the same elliptic evaluations give a section whose determinant vanishes modulo \(n\). For \(i<j\) and indices \(a,b\in\{0,1\}\), take their outer product and lift each entry to its least nonnegative residue as follows.
\[
 W_{uv}=[B_i[u,a]B_j[b,v]]_n,\qquad
 W=\begin{pmatrix}A&B\\ C&D\end{pmatrix},\quad
 AD-BC=nK,\quad T=A+D .
\]
Here \(K\) is an ordinary signed integer. If \(\Delta=T^2-4nK=(A-D)^2+4BC\) is a square, the eigenvalues \(X=(T-\sqrt\Delta)/2,\ Y=(T+\sqrt\Delta)/2\) are integers. When \(0<X\le Y<n\), their product \(nK\) forces \(p\) to divide one root and \(q\) the other. Both gcds are proper. Thus the test uses the actual integer scale of the determinant.

At \(n=41567\), seed \(h=15\), \((i,j,a,b)=(0,2,1,0)\), the section gave
\[
 W=\begin{pmatrix}2613&626\\35672&10614\end{pmatrix},\qquad
 K=130,\quad T=13227,\quad \sqrt\Delta=12383.
\]
All four entries, \(K\) and \(T\) were units modulo \(n\). The roots \(422,12805\) returned \(211,197\) by gcd. This was one of two positive spectra in 3,612 section matrices from twelve products of eight-bit primes. The matched controls gave none on those inputs. On the 28 ARSE challenge moduli all twelve choices at seeds \(0,\ldots,31\) passed the section guards. None of the 10,752 lifted matrices had two positive integer eigenvalues below \(n\). For each matrix a control used the same lift on the outer product of two independent uniform primitive vectors modulo \(n\), where \((u,v)\) is primitive if \(\gcd(u,v,n)=1\). None of the 10,752 controls met the criterion. The finite control used Python's Mersenne Twister with the big-endian SHA-256 digest of the ASCII string \(\texttt{canonical-rank-one-null:v1:}\) followed by decimal \(n\) as its integer seed. Each proposed vector used two successive uniform residues, with rejection until primitive.

As \(n=pq\) grows with \(p<q\) odd primes, the probability in the uniform primitive-vector model is \(\Theta(\log n/n)\), even when every entry is required to be a unit. The outer product is uniform on matrices of rank one over each prime field. Over \(\mathbb F_r\) each such matrix has \(r-1\) vector decompositions, giving \((r-1)(r+1)^2\) matrices. Their CRT product has size \(\asymp n^3\).

To count successful matrices, write \(s=Y-X>0\). For each \(s\) there are at most two admissible pairs of roots, since specifying which root is divisible by \(p\) determines \(X\bmod n\) by CRT. The trace fixes \(D=X+Y-A\), and the determinant identity gives
\[
                 BC=(A-X)(Y-A).
\]
For \(BC>0\), both factors on the right are positive and sum to \(s\). Summing over \(s\) bounds the count by twice the number of equal products of four integers in \([1,n]\). Each equality has the form \((ga)(hb)=(gb)(ha)\) with \(\gcd(a,b)=1\). Grouping by \(m=\max(a,b)\) gives at most \(2m\) pairs and at most \((n/m)^2\) choices of \(g,h\), for a total \(O(n^2\log n)\). When \(BC=0\), \(A\) is one of the roots and at most one off-diagonal entry is free. These cases add \(O(n^2)\).

For the lower bound take \(X\in[n/4,n/2]\) a multiple of \(q\) and \(Y\in[5n/8,3n/4]\) a multiple of \(p\). There are \(\gg n\) such pairs uniformly, including \(X=q\) when \(p=3\). For each dyadic \(m\le n^{1/8}\) take coprime \(a,b\in[m,2m)\) with \(\gcd(ab,n)=1\). Their number is
\[
 m^2\left(\frac{\varphi(n)}n\right)^2
 \prod_{\ell\nmid n}(1-\ell^{-2})+O(m\log(2m)),
\]
where the product is over primes. Indeed, sum the coprimality indicator over common divisors \(d\le2m\) prime to \(n\) with weight \(\mu(d)\). In this interval the count of multiples of \(d\) prime to \(n\) is \((m/d)\varphi(n)/n+O(4)\) by inclusion-exclusion at \(p,q\). Squaring and summing gives the formula, with a uniform positive main coefficient. Choose \(g\in[s/4,s/2]\) with \(a\mid g,\ b\mid s-g\). The matrix
\[
 \begin{pmatrix}X+g& bg/a\\ a(s-g)/b&Y-g\end{pmatrix}
\]
has the required trace and determinant with all entries in \((0,n)\). Among the \(\gg n/m^2\) choices of \(g\) in its progression, exclude \(g=0,s\) modulo \(p\) or \(q\). Since \(\gcd(ab,n)=\gcd(s,n)=1\), inclusion-exclusion leaves a fraction \((1-2/p)(1-2/q)\ge1/5\) up to an absolute counting error \(O(1)\), and every entry is then a unit. The roots recover \(X,Y\), and \(A-X\) and \(B/(A-X)\) recover \(g\) and the reduced \(b/a\). Hence the blocks give \(\gg n^2\log n\) distinct matrices.

For the elliptic section there is an upper bound of the same order for the joint event of success and unit entries, at any fixed \(i,j,a,b\), if the twelve initial abscissas are independent and uniform and the curves have good reduction. At a native prime \(r\), condition on all origins except those on the first elliptic axis of the retained marks \(w_b,w_{1-b},w_{2+(1-a)}\). In the outer product the specified nonzero corner \(W_{ba}\) is the product of two linear evaluations on the doubled \(w_b\) coordinate. Each nonzero evaluation has degree three or four in the affine origin since the doubled homogeneous coordinates have degrees four and three. An identically zero evaluation cannot attain the prescribed nonzero corner. Thus there are at most eight choices for the first origin. With it fixed, \(W_{1-b,a}\) and \(W_{b,1-a}\) each require a nonzero value of one linear evaluation on a different remaining origin, giving at most four choices each. A prescribed unit-entry matrix therefore has mass at most \(128/r^3\) locally and \(128^2/n^3\) over both primes. Multiplying by the successful-matrix count proves \(O(\log n/n)\) for this joint event. If entry gcds have cleared, the only additional case is an entry zero modulo \(n\). Each entry polynomial in the twelve origins has total degree at most \(8(4+i+j)\le56\), with leading monomial coefficient 16 from the four trace factors. At a good odd prime it is nonzero as a polynomial. The polynomial root bound and CRT give at most \(56^2/n\) for a specified zero entry. Thus the same upper bound applies to success jointly with clearance of the entry gcds. The lower bound above concerns uniform primitive vectors. The finite elliptic counts used the specified SHAKE256 starts.

Fix a unit trace \(t\bmod n\) and let \(e=1\bmod p,\ e=0\bmod q\). Every successful chart has the same unordered integer roots \(\{[te]_n,[t(1-e)]_n\}\). Indeed at either prime the roots reduce to \(0,t\), and their positivity and size force opposite assignments. Although the canonical diagonal sum can change by \(n\), success requires it to equal the ordinary sum of this pair.

A fresh uniform conjugation by \({\rm GL}_2(\mathbb Z/n)\) succeeds with probability \(O(\log^3(2n)/n)\), uniformly in \(t\). Distinct local eigenvalues give a single conjugacy orbit of size \(r(r+1)\) at each prime \(r\), by dividing \(|{\rm GL}_2(\mathbb F_r)|\) by the order of the diagonal centralizer. Thus even the public diagonal matrix with entries \(t,0\) gives the same uniform orbit of size \(n(p+1)(q+1)\). For its sole possible mixed pair write \(s=Y-X>0\). With \(BC>0\) the number of successful matrices is at most
\[
 \sum_{h=1}^{s-1}\tau(h)\tau(s-h)
 \ \ll\ s+s\log^2(2s)\sum_{v\mid s}v^{-1}.
\]
Here \(\tau\) counts positive divisors. Pair each divisor with its complement to reduce to divisors \(a,b\le\sqrt s\) at a cost of four. The congruences \(a\mid h,\ b\mid s-h\) require \(v=\gcd(a,b)\mid s\) and give at most \(1+sv/(ab)\) choices. Summing the second term over \(a/v,b/v\) gives the displayed bound. The two endpoint diagonals with \(BC=0\) contribute at most \(4n\). Since \(s<n\), division by the orbit size proves the estimate. It applies conditionally at each step if past observations select the next unit trace and the subsequent basis is freshly uniform. A chosen nonuniform basis has a different law.

A deterministic diagonal conjugation can set either unit off-diagonal entry to \(1\). The new off-diagonal entries are \(1,[AD]_n\) in either order, with the same integer discriminant. Write \(L=\min(A,D)\) and \(U=\max(A,D)\). The normalized matrix succeeds exactly when an integer \(0\le j\le\min(L-1,n-1-U)\) satisfies \(j(j+U-L)<n\) and \(n\mid(L-j)(U+j)\). Indeed the congruence forces \(j(j+U-L)=[AD]_n\) in this range, giving roots \(L-j,U+j\). Conversely the positive integral eigenvalues bracket both diagonal entries because the off-diagonal product is nonnegative, so they have this form.

For \(n=15,35,77,143\), exhaustive enumeration over all 212 unit traces found exactly one successful unordered pair in every trace fiber. For each \(A,B\) the enumeration solved \(BC=A(t-A)\bmod n\) for \(C\) and tested the integral roots. The respective counts of successful matrices, summed over traces, were \(536,4348,26938,108600\).

### Wrapped row addition on a held elliptic section

Let the held rank-one section have unit lower-left entry \(c\) and unit lower-right entry \(D\). Conjugate by \(\operatorname{diag}(c,1)\), add an integer multiple of the lower row to the upper row, and reduce every entry to \([0,n)\). From top-left entry \(A_0\), the shear parameter \(A-A_0\bmod n\) produces
\[
 M(A)=\begin{pmatrix}A&[AD]_n\\1&D\end{pmatrix},\qquad 0\le A<n.
\]
Every address \(A\) occurs once. The ordinary integer trace and determinant can both change.

If \(p<q\le\min(D,n-1-D)\), this orbit has at least two distinct factor-bearing addresses. Set \(u_l=[D]_l,\ v_l=l-u_l\) for \(l=p,q\). In either ordering \((l,r)=(p,q),(q,p)\) take
\[
 A=D-u_l+v_r,\qquad X=D-u_l,\qquad Y=D+v_r .
\]
We have \(0<X<A<Y<n\), with \(l\mid X,\ r\mid Y\). Since \(AD-u_lv_r=XY\equiv0\bmod n\) and \(0<u_lv_r<n\), the printed upper-right entry is \(u_lv_r\) and the integer roots are \(X,Y\). The first address minus the second equals \(q-p\). The existence condition can be checked from \(n\) alone. For odd \(n=pq\) use \(q\le n/3\), or, after excluding all primes through \(P\), use \(q<n/P\). Computing the displayed addresses from these formulas uses the factors.

For the 28 ARSE challenge inputs the middle third \(\lceil n/3\rceil\le D\le n-1-\lceil n/3\rceil\) certified both addresses on 3,556 of the 10,752 genuine holdings and 3,554 of the 10,752 matched holdings. After trial division through 65,536, the corresponding band with \(\lceil n/65536\rceil\) at each end certified all 384 genuine and all 384 matched holdings on every input. In a separate grade using the known factorizations of ARSE-100, ARSE-250 and one generated product of two 512-bit primes, both numerical shears were evaluated at every holding. All 2,304 resulting genuine matrices returned proper divisors, as did the 2,304 matched matrices. On the challenge inputs the test certified existence without identifying either address.

The successful locations have an explicit description for every unit \(D\). Any successful integer roots bracket \(D\) strictly, since \([AD]_n\ge0\) and \(D\) is a unit. Write \(X=D-h,\ Y=D+k\). Then \(A=D-h+k\) and \([AD]_n=hk<n\). In the orientation \(p\mid X,\ q\mid Y\) one must have \(h=u_p+ip,\ k=v_q+jq\) for \(i,j\ge0\). The bound \(hk<n=pq\) forces \(ij=0\). Conversely each such pair satisfying \(hk<n,\ h<D,\ k<n-D\) gives a successful address. The other orientation interchanges the two primes. At the public midpoint \(D=(n-1)/2\), write \(z=A-D\) for \(0<A<n\). Then \(2[AD]_n=mn-A\) with \(m=1\) for odd \(A\) and \(m=2\) for even \(A\). The discriminant test is exactly \(w^2-(z-1)^2=(2m-1)n\). The two guaranteed addresses lie on the odd branch, where \(z-1=\pm(q-p)/2\). They give the usual difference-of-squares search for \(n\), and the even branch tests \(3n\).

At this midpoint there are exactly six successful addresses whenever \(3<p<q\). The positive integers \(u=n-2X=2h+1\) and \(v=2Y-n=2k-1\) satisfy \(uv=(2m-1)n\), since \(hk=[AD]_n\) and \(k-h=A-D\). Thus in either ordering \((l,r)=(p,q),(q,p)\) they have the form \((u,v)=(al,br)\) with \((a,b)\in\{(1,1),(3,1),(1,3)\}\). Conversely each choice gives interior roots \(X=(n-al)/2,\ Y=(n+br)/2\) and an interior address \(A=X+Y-D\). Indeed \(0<hk=(abn+al-br-1)/4<n\), and \(AD-hk=XY\) is divisible by \(n\). Each address determines its ordered roots and hence its choice. For uniform \(A\) the success probability is \(6/n\), and conditioning on success gives each address probability \(1/6\).

The integer winding \(K=XY/n=\lfloor AD/n\rfloor\) at such an address satisfies \(4K=n-ab+br-al\). At any prime \(\ell>3\) coprime to \(n\), one genuine residue \(c=K\bmod\ell\) therefore puts the smaller prime \(p\) in at most twelve classes, given by
\[
 ax^2\pm(4c-n+ab)x-bn=0\pmod\ell .
\]
The two signs and the three ordered pairs cover either assignment of the primes. For \(p\) in a dyadic size interval with lower endpoint \(n^\beta\), the linear small-root theorem on the unknown divisor \(p\) checks each progression in windows of length comparable to \(n^{\beta^2}\) in its progression index. The number of windows is \(O(1+n^{\beta-\beta^2}/\ell)\). Thus a proposed residue can be tested for membership in a fresh success-conditioned draw in \((1+n^{1/4}/\ell)\operatorname{polylog}n\) expected bit operations. Upon a verified divisor, draw uniformly from the six addresses and test its residue. Clearing all classes gives a false membership bit. [A. May, *Using LLL-Reduction for Solving RSA and Factorization Problems*](https://doi.org/10.1007/978-3-642-02295-1_10)

Independent choices of the successful address at each prime give a common cubic root \(g=(q-p)^2\). Put \(u=4c-n+1\), \(v=u+2\). For \(ab=1\) one has \(g=u^2\). For \(ab=3\), the two possibilities for \(v^2\) are \((3q-p)^2\) and \((q-3p)^2\), whose sum is \(10g+8n\) and whose product is \((3g-4n)^2\). Thus every genuine residue satisfies
\[
 (g-u^2)\bigl(v^4-(10g+8n)v^2+(3g-4n)^2\bigr)=0\pmod\ell .
\]
Divide by 9 to make the cubic monic, then combine its coefficients by CRT. If the product of the primes is \(M>n^7\), even the all-ratio bound \(g<n^2<M^{2/7}\) lies within the univariate cubic small-root bound. Given an integer root, test \(g\) and \(g+4n\) for squares and verify the proposed factors by multiplication. [D. Coppersmith, *Small solutions to polynomial equations, and low exponent RSA vulnerabilities*](https://doi.org/10.1007/s001459900030)

On ARSE-100 and ARSE-250 a blinded decoder received only \(n\) and one winding residue at each successive prime starting at 5. The generator used the known factors and drew an independent uniform choice among the six genuine addresses at each prime. The CRT product first exceeded \(n^7\) at 256 and 562 primes, respectively. On both inputs \(g<n\). For the combined cubic \(F\), LLL on \(M x^i,x^i F\) for \(0\le i\le2\), with coefficient weights \(n^j\) in degree \(j\), gave a degree-five integer polynomial of weighted coefficient sum below \(M\). Its value at the true \(g\) is divisible by \(M\) and has magnitude below \(M\), hence vanishes. The decoder verified both factorizations in 0.00815 and 0.01937 CPU seconds respectively, excluding report generation. Applying an independent nonzero additive shift to each prime's residue gave zero verified factorizations.

A modulus-only comparison kept an address when its discriminant was square or zero at the current prime. Given a fair parity branch \(m\), draw \(A\bmod\ell\) uniformly until \(\Delta=(A-D-1)^2+(2m-1)n\) passes, lift to that parity in \(1\le A<n\), and emit \(c=(A-m)/2\bmod\ell\). For \(c_0=-(2m-1)n\bmod\ell\), the identity \((z-y)(z+y)=c_0\) gives exactly \((\ell+(\frac{c_0}{\ell}))/2\) eligible residues \(z=A-D-1\). Hence the conditional probability of any of the six genuine winding residues is at most \(\min(1,12/(\ell-1))\) per prime. With independent reports the product bounds the probability that the true gap satisfies every cubic. This filter gave 11 genuine residues among the 256 on ARSE-100 and 10 among the 562 on ARSE-250. The cubic decoder returned no proper divisor on these controls and on the 28 ARSE challenge inputs.

An elliptic order certificate can supply a genuine winding before a divisor is known. Suppose a good reduction at a prime \(r>3\) dividing \(n\) has trace zero, and an affine Kummer coordinate \(x\) has prime order \(\ell>3\) at both reductions. Here the order is that of either point \(P\) over \(x\), certified by \(\psi_\ell(x)=0\bmod n\) with \(\ell\), the discriminant and the curve ordinate squared all units. At \(r\), Frobenius takes \(P\) to \(\pm P\) because \(x\) is rational. Its square fixes \(P\), and the trace-zero Frobenius equation gives \(\pi_r^2=[-r]\). Thus \(r=-1\bmod\ell\) and the other factor is \(-n\bmod\ell\). Choosing their order as \((-n,-1)\) in the \(a=b=1\) formula gives the genuine residue \(c=(n-1)/2\bmod\ell\). This acquisition requires a trace-zero reduction and the certified common order. [A. Sutherland, *18.783 Elliptic Curves*, Lecture 8, p. 2](https://math.mit.edu/classes/18.783/2025/LectureNotes8.pdf#page=2)

For \(n=10403\), the first product in a census of all unordered pairs of distinct primes in \([101,139]\), the curve \(y^2=x^3-x\) has trace zero at the unique prime \(r=3\bmod4\), as certified by the Jacobi symbol \((\frac{-1}{n})=-1\) and cancellation at opposite abscissas. Starting at \(x_0=6271\), 31 Kummer doublings with unit denominators gave \(x=5863\). The original section gcds cleared before \(\psi_{13}(5863)=0\bmod10403\), the 68th prime-order test in the replay. The residue \(c=1\bmod13\) gave \(10403=101\cdot103\) on the 30th candidate division. Using the two direct divisor classes \(10,12\bmod13\) took seven. On the 28 challenge inputs, 112 distinct eligible terminal coordinates tested at all 16 primes from 5 through 61 yielded no common order certificate in 1,792 tests.

On 28 solved controls including ARSE-100 and ARSE-250, integer discriminants and gcds verified all 168 factor-generated midpoint addresses. An exhaustive scan of all 476,294 addresses on twelve eight-bit-prime controls found exactly the six on each input. For each address, at the first eligible prime above \(\sqrt n\) the residue decoder verified a divisor by direct gcd. At the first eligible prime above \(n^{1/4}\), both prime residues lay in the computed list in all 168 cases.

The single public slide \(A=D\) concentrates all starting top-left entries at the same address for a given \(D\). Its roots are \(D\pm\sqrt{[D^2]_n}\). If \(D\) is a uniform unit and \(m=\lfloor\sqrt n\rfloor\), the probability of two positive integer roots below \(n\) is exactly
\[
                \frac{2(m-\lfloor m/p\rfloor)}{\varphi(n)}.
\]
Indeed, for every unit \(1\le h\le m\) the congruence \(D^2=h^2\bmod n\) has four solutions. The two trivial signs give an endpoint root \(0\) or \(n\). For each of the other two, \(h<D<n-h\), since \(\min(D,n-D)\le h\) would imply equality of two ordinary squares below \(n\). Different \(h\) have distinct squares below \(n\), and \(q>m\). The probability has order \(n^{-1/2}\). In the primitive-vector control \(D\) is a uniform unit conditional on \(c,D\) being units, since it is the product of the second coordinates.

With the same 32 starts and the factors withheld, the equal-diagonal slide split all twelve products of eight-bit primes, compared with two for the original lift. It succeeded on 45 of 3,424 eligible section matrices and on 37 of 3,499 eligible controls. The controls also split all twelve inputs. For sixteen-bit primes the counts were zero of 4,608 section matrices and one of 4,607 controls. On ARSE-100 and ARSE-250 combined, the generated 512-bit-prime pair and the 28 challenge inputs, neither method split an input in respectively 768, 384 and 10,752 eligible matrices per method.

### Geometric homomorphisms from three selected CM fields

Let \(R=\mathbb Z/n\mathbb Z\), where \(n=pq\) for distinct primes greater than five. For a negative fundamental discriminant \(D\), let \(h_D\) be its class number and \(H_D\) its monic Hilbert class polynomial. A negative Jacobi symbol \((D/n)\) says that exactly one of \(p,q\) is inert in the CM field. To construct a curve of invariant \(J\), work in \(A_D=R[J]/H_D(J)\). Require \(D\), \(\operatorname{disc}(H_D)\) and the norms of all model denominators and the Weierstrass discriminant to be units, testing by gcd. The polynomial discriminant makes \(A_D\) finite étale of rank \(h_D\). Use \(y^2=x^3+3kx+2k\), \(k=J/(1728-J)\), with \(y^2=x^3+1\) at \(J=0\) and \(y^2=x^3-x\) at \(J=1728\).

Choose three distinct fields with negative Jacobi symbol and retain their three unordered pairs. At least two fields are inert at the same prime. There every geometric conjugate of each curve is supersingular by Deuring's reduction theorem. Any two supersingular elliptic curves are geometrically isogenous, and their geometric endomorphism algebra is quaternionic. At the other prime the reductions are ordinary, with geometric endomorphism algebras equal to their distinct CM fields. An isogeny would identify these algebras. Thus the selected pair has Hom of rank four over one algebraic closure and zero over the other. For the Weil restrictions from \(A_{D_i},A_{D_j}\) to \(R\), the corresponding geometric ranks are \(4h_{D_i}h_{D_j}\) and zero, by taking all pairs of geometric factors. The certificate supplies a list containing such a pair. Its native prime and a homomorphism realizing the positive rank remain unknown. [Deuring, Die Typen der Multiplikatorenringe elliptischer Funktionenkörper (1941), pp. 197–272](https://doi.org/10.1007/BF02940746). [Silverman, The Arithmetic of Elliptic Curves, second edition, V.3.1](https://doi.org/10.1007/978-0-387-09494-6).

One negative fundamental discriminant \(D\) suffices to construct three candidates. The Jacobi character on the positive squareclasses generated by \(2,3,5\) has kernel of dimension at least two. Choose independent kernel elements represented by squarefree divisors \(b,c\) of 30. The fields \(\mathbb Q(\sqrt D),\mathbb Q(\sqrt{Db}),\mathbb Q(\sqrt{Dc})\) are distinct and imaginary. Their fundamental discriminants have negative Jacobi symbol and magnitude at most \(120|D|\). The model guards still apply, and the new class numbers determine the required algebra ranks.

In the 28-input challenge panel, the nine class-number-one fields supplied three usable fields on 24 inputs. Enumerating all negative fundamental \(D\) with \(|D|\le500\) added eighteen class-number-two fields. We ordered the candidates by \((h_D,|D|)\), computed \(H_D\) with PARI and retained the first three passing the symbol and unit tests. The four remaining inputs, ARSE-330, ARSE-360, ARSE-470 and ARSE-500, required \(D=-15,-88,-35,-35\), respectively. Thus all 28 inputs yielded explicit triples. For each of the three pairs on each of those four inputs, we evaluated the classical cyclic-isogeny polynomial \(\Phi_L(J_i,J_j)\) at \(L=2,3,5,7\) and took the determinant of multiplication in \(A_{D_i}\otimes_R A_{D_j}\). All 48 norm gcds were units. Independent characteristic-zero resultants gave the same residues. The largest prime divisor of the resulting integers was \(70{,}201\).

For the individual Weil restrictions let \(W_i\) denote their first cohomology. Define \(a_{r^2}(W)=[T^2]\det(1-T\,\mathrm{Frob}_r\mid W)^{-1}\) using Frobenius roots of absolute value \(\sqrt r\) on \(W_i\), and put \(a_{n^2}=a_{p^2}a_{q^2}\). If at least one \(h_{D_i}=1\), then
\[
 a_{n^2}(W_1\otimes W_2)\equiv 2\,a_{n^2}(W_1)a_{n^2}(W_2)\pmod n.
\]
Indeed, at a common supersingular prime \(r\) the roots on each restriction are \(\pm z_i\), each with multiplicity \(h_{D_i}\), with \(z_i^2=\pm r\). For a split coefficient algebra this follows from trace zero over the prime field. For a quadratic field component, the squared Frobenius is \(\pm[r]\) since it differs from \([r]\) by an automorphism at the regular invariant. Induction to the prime field gives the stated multiplicities. Consequently \(a_{r^2}(W_i)=h_{D_i}z_i^2\), and the tensor coefficient is twice their product. At a common ordinary prime the rational curve has just one nonzero Frobenius root modulo that prime. Scaling the other restriction's unit roots by this root makes the tensor coefficient the product of the two individual coefficients locally. For opposite supersingular primes both global expressions vanish modulo \(n\). All 84 pairs on the 28 inputs meet the rational-factor hypothesis. Of these, 76 have two rational models, and eight have one quadratic model. For an individual quadratic restriction the ordinary unit roots are \(u,\pm u\). Indeed, two split components have conjugate or associate norm-prime Frobenius elements in the same CM order, whose units are \(\pm1\); an irreducible quadratic component gives opposite unit roots by induction. Their second complete homogeneous function is \(u^2\) or \(3u^2\). Thus for either rank the gcd of the individual \(a_{n^2}\) with \(n\) is the supersingular prime. Acquiring the Euler coefficient from the large modulus alone remains open.

We tested a separate, finite quotient of translated polynomial powers. For each registered cubic put \(U_i=f_i(X+t_i)^{(n-1)/2}\bmod(X^m-s)\), with \(m=8,17\) and \(s=\pm1\). Put \(k=[n-1]_m\), \(l=[2(n-1)]_m\). Compare the separate-variable coefficient \(U_i[k]\otimes U_j[k]\) with the shared-variable slot \((U_iU_j)[l]\), computed in the tensor of the coefficient rings with the same wrap sign \(s\). At \(n=13081,13589,13843,15481\) use two independent translation settings per curve. Among 32 pair-settings where the full, unaliased coefficient at \((n-1,n-1)\) gave a proper divisor, the shared slot gave a unit in all 32. The separate-variable quotient split once there, giving the other prime. Outside those 32 the shared slot split \(15481\) by 137 once. Permuting the second coefficient array gave the same factor. On the 28 challenge inputs, one translation setting and all three pairs per modulus gave 336 tests per readout. The individual slots, separate-variable tensors, shared slots, neutral-operand slots and permuted shared slots all returned units. The complete two-cohort run used 72.27 CPU seconds.

Sharing an abscissa also changes the curve whose coefficients are measured. For \(f=X^3-X\) and \(g_t=(X-t)^3+1\), the product \(v=yz\) on \(y^2=f,\ z^2=g_t\) gives the quotient \(v^2=fg_t\), of genus two when the sextic is squarefree. Translating \(t\) preserves both elliptic isomorphism classes but can change this quotient. For every prime \(100<r<600\) with \(r\equiv11\pmod{12}\) and \(1\le t\le16\), we tested smoothness and the rank of the Hasse–Witt matrix \(\big([X^{ir-j}](fg_t)^{(r-1)/2}\big)_{1\le i,j\le2}\). The genus-two Jacobian was ordinary on 314 of 322 smooth pairs although both elliptic reductions were supersingular. At \(r\equiv1\pmod{12}\), all 246 smooth pairs had ordinary Jacobian. [Harvey and Sutherland, Computing Hasse–Witt Matrices of Hyperelliptic Curves in Average Polynomial Time, §2](https://doi.org/10.1112/S1461157014000187)

### A common quaternion parameter and two scalar roots

For each pair of selected discriminants let \(d\) be the squarefree part of \(D_1D_2\). Choose the first prime \(c\nmid n\) congruent to \(-n^{-1}\) modulo \(8\operatorname{lcm}(|D_1|,|D_2|)\), and set \(C=cn\). In the rational tensor algebra \((D_1,-C)\otimes(D_2,-C)\), write \(I_i^2=D_i,\ J_i^2=-C,\ J_iI_i=-I_iJ_i\). Then \(e=(1+J_1J_2/C)/2\) is an idempotent. Conjugation by \(I_1\) exchanges it with \(1-e\), so its geometric rank is two. The corner with identity \(e\) has basis \(e,Ke,J_1e,KJ_1e\) for \(K=I_1I_2\). Since \(K^2=D_1D_2\) and \(KJ_1=-J_1K\), this corner is \((d,-C)\). At a prime dividing \(2d\), \(-C\) is a local square. At \(c\), both discriminants are squares by quadratic reciprocity. At infinity \(d>0\). Its only possible ramification is therefore at \(p,q\), with local symbols \((D_1/r)(D_2/r)\) for \(r=p,q\). The corner is a matrix algebra exactly when the two fields have the same inert prime. At least one of the three pairs has this property. [Voight, Quaternion Algebras, Chapter 12](https://link.springer.com/chapter/10.1007/978-3-030-56694-4_12).

A rational zero divisor in the corner is equivalent to a primitive solution of \(a^2+Ct^2=db^2\). Indeed, the reduced norm of \(z+wJ_1\) vanishes exactly when \(\operatorname{Nm}(z/w)=-C\) for a nonzero element, with \(z,w\in\mathbb Q(\sqrt d)\). A prime \(r\mid\gcd(b,n)\) would divide \(a\) and then \(t\), since \(v_r(C)=1\). Thus \(a/b\bmod n\) is a scalar square root of \(d\). Conversely, combine a scalar root modulo \(n\) with a root modulo the known prime \(c\). This gives the root of \(d\bmod C\) in the Legendre conic certificate. Its other root is \(1^2\equiv-C\bmod d\), so the certificate algorithm produces a rational point. A formal root in \(R[J]/H_D(J)\) supplies a root after scalar extension. Using it in this calculation requires its value in \(R\). For example, at \(n=35\) the pair \((-4,-11)\) gives \(c=181,d=11\). The points \((a,b,t)=(1,24,1),(54,29,1)\) give roots 19 and 26 modulo 35, and their difference gives 7. [Cremona and Rusin, Efficient Solution of Rational Conics](https://johncremona.github.io/papers/conics.pdf).

All 84 challenge pairs gave the projector above. For each input we also reconstructed 1,297 numerical roots from the earlier calculations and included the unit. Comparing all products and ratios of their squares with \(d\) and \(D_1D_2\) gave unit product gcds in all 134 distinct modulus-target cases. A separate search took \(m=1,c\). For \(x^2-dy^2=mn\) it tried the first 2,048 integers \(x\ge\sqrt{mn}\), and for \(x^2-dy^2=-mn\) the first 2,048 integers \(y\ge\sqrt{mn/d}\). Exact square tests at 688,128 leading coordinates returned zero roots on the 28 challenge inputs. The same search returned zero roots on the 28 solved ARSE controls.

Euler composition supplies two scalar roots on an explicit family. Independently choose \(T\le a,c'<4T/3\), \(T\ge8\), with \(a\equiv1\bmod6\), \(c'\equiv3\bmod6\), accepting prime \(p=a^2-2,\ q=c'^2-8\). The fields of discriminants \(-4,-8\) are inert at \(p\equiv23\bmod24\) and split at \(q\equiv1\bmod24\). Both representations
\[
 x_\pm=ac'\pm4,\qquad y_\pm=2a\pm c',\qquad x_\pm^2-2y_\pm^2=n
\]
have positive ordinates. Expanding \((ac'-4)^2-n\) and \((ac'-7)^2-n\) gives \(4<ac'-\sqrt n<7\). Two separate three-address searches from \(\lceil\sqrt n\rceil\), at offsets \(0,1,2\) and \(8,9,10\), give roots \(x_-/y_-\) and \(x_+/y_+\) with local coordinates \((-a,c'/2)\) and \((a,c'/2)\) at \((p,q)\). Their sum and difference split all six structured products, 257 to 2,050 bits, and neither search returned a root on six matched products. The matched generation added independent multiples of 24 in \([-T,T]\) before primality acceptance. All 24 primes were certified. A family-aware comparison also split every structured input from either single folded root. Indeed \(x\le\lceil\sqrt n\rceil+10\), \(y\le8(\lfloor n^{1/4}\rfloor+1)\), and twice the product of these bounds was below \(n\) throughout. Rational reconstruction with both signs recovers \(x/y\). Trying \(ac'=x\pm4\) and using \((2a+c')^2-(2a-c')^2=8ac'\) recovers the factors by exact verification.

For independent primes in \([Y,2Y]\), the fraction admitting two roots of the same \(d\) outside one global-sign orbit in such windows is at most \(Y^{-1+o(1)}\). This includes all squarefree \(1<d\le H\), multipliers \(1\le m\le H\), either sign and widths up to \(H=Y^{o(1)}\), even if selected from \(n\). Write \(mn=A u^2-B v^2\), with \((A,B)=(1,d)\) or \((d,1)\), and \(u=\sqrt{mn/A}+O(H+1)\). Then \(v\le Y^{1/2+o(1)}\), giving at most \(Y^{3/2+o(1)}\) products with one representation. For two, \(u_2=\sqrt{m_2A_1/(m_1A_2)}\,u_1+Y^{o(1)}\), so there are only \(Y^{1+o(1)}\) leading pairs. Set
\[
 T_0=A_1m_2u_1^2-A_2m_1u_2^2=B_1m_2v_1^2-B_2m_1v_2^2.
\]
When \(T_0=0\), the two slopes \(A_i u_i/v_i\) agree up to sign over the rationals. Otherwise, write \(a_0=B_1m_2,\ b_0=B_2m_1\). If \(a_0b_0\) is square, the two linear factors of \(a_0T_0\) allow only \(Y^{o(1)}\) completions. Otherwise write \(a_0b_0=k^2D\) with \(D\) squarefree. The equation becomes \((a_0v_1)^2-D(kv_2)^2=a_0T_0\). Divide by the squared coordinate gcd to obtain primitive norm \(h\). Its ordinate is a unit modulo \(|h|\), so there are at most \(2^{\omega(|h|)+1}\) slopes there. Two solutions of the same slope differ multiplicatively by a norm-one unit of \(\mathbb Z[\sqrt D]\). Their heights are polynomial in \(Y\), and successive positive unit ratios larger than one have trace at least three. Hence each slope contributes \(O(\log Y)\) solutions. The divisor bound gives \(Y^{o(1)}\) completions per leading pair, proving the stated fraction among \(Y^{2-o(1)}\) ordered prime pairs.

### A trace-one endpoint on a specified family

For \(j=-32768\) use the rational model above, with CM by the maximal order of discriminant \(-11\). Suppose \(4p=1+11t^2\) for odd \(t\) and a prime \(p>11\) of good reduction. The element \((1+t\sqrt{-11})/2\) has norm \(p\). The two prime ideals above \(p\) are conjugate and the only units are \(\pm1\), so an ordinary Frobenius has trace \(\pm1\). One quadratic twist therefore has exactly \(p\) points. Its \(p-1\) nonidentity points give \((p-1)/2\) distinct abscissas. If \(q\) is inert and \(1.3p<q<1.6p\), both twist orders at \(q\) are \(q+1\), coprime to \(n=pq\). On a regular starting abscissa from the order-\(p\) twist, multiplication by \(n\) reaches infinity only at \(p\). The gcd of its homogeneous denominator with \(n\) recovers \(p\) in \(O(\log n)\) modular operations.

The blind solver received only the moduli of eight generated products, two at each smaller-prime width \(128,256,512,1024\) bits. Their products occupied 255 to 2,048 bits. Eight ordinary controls had the same size bands and split/inert conditions, with \(p\) drawn without the trace constraint. On each modulus the solver used up to twelve public abscissas from the SHAKE256 rule below, checking \(x f(x)\) by gcd before the binary Kummer ladder. At scalar \(n\) it split all eight trace-one products at the final denominator in 19 starts and 0.423 CPU seconds. It split zero of eight ordinary controls in 96 starts and 3.221 CPU seconds. The matched scalar \(2^{\operatorname{bitlength}(n)}\) split zero of eight in each cohort, with 96 starts apiece. Exact division verified every split and the subsequent primality check certified all 32 generated primes. For example, on the product of \(190425176349942119459821260152477001433\) and \(293527993230064708039018328104118608961\), the second start returned the first factor. The imposed equation allows only \(O(\sqrt Y)\) candidates for \(p\in[Y,2Y]\); this endpoint calculation establishes success on the specified family.

On the 28 challenge moduli, a further 64 independent uniform abscissas on each eligible rational CM model gave 7,104 starts across 111 model–modulus pairs. Another 256 starts covered four models on the separate CSAIL2019 modulus. Every origin guard and final denominator was a unit. For any specified eligible curve with a trace-\(\pm1\) side at \(p\), a nonidentity abscissa on the order-\(p\) twist forces a nonunit in one of these tests. After trial through 1,024 the probability of 64 entirely unit starts on that curve is at most \(((p+1)/(2p))^{64}<5.771\cdot10^{-20}\), over the independent abscissas.

### Recovering a common abscissa of two doubles

For \(y^2=x^3-x\) and \(y^2=x^3+1\) the two doubled abscissas at a common \(x\) are
\[
 (U:V)=((x^2+1)^2:4(x^3-x)),\qquad (Y:Z)=(x^4-8x:4(x^3+1)).
\]
Their determinant is \(UZ-YV=4(x+1)F(x)\), where \(F(X)=3X^4+6X^3-5X^2-X+1\). When \(2(x+1)VZ\) is a unit modulo \(n\), equality at a native prime is equivalent to the vanishing of \(F(x)\) there.

Suppose \(n=pq\), \(p=F(x)/2\) for a positive integer \(x\), and \(|q-3p/2|=O(p^\gamma)\) for fixed \(\gamma<7/8\). The modulus determines a polynomial-time search for \(x\). Round the large positive solution of \(F(u)/2=\sqrt{2n/3}\) to \(x_0\). Since \(|\sqrt{2n/3}-p|\le(2/3)|q-3p/2|\) and \((F/2)'\asymp p^{3/4}\) between \(x\) and \(u\), the search radius is \(O(1+p^{\gamma-3/4})\). After clearing 3 by gcd, take the monic representative \(f(z)\) of \(3^{-1}F(x_0+z)\bmod n\). For the unknown divisor \(p\asymp\sqrt n\) the degree-four small-root bound detects all \(|z|\le n^{1/16-\epsilon}\) for each fixed \(\epsilon>0\). The radius lies in this range for some \(\epsilon>0\) depending on \(\gamma\). [May, New RSA Vulnerabilities Using Lattice Reduction Methods, Theorem 6](https://digital.ub.uni-paderborn.de/hsmig/download/pdf/3235#page=34)

The blind test used \(\gamma=4/5\) and \(W=8\lceil n^{1/40}\rceil\). Reduce the coefficient rows of \(nz^j\) for \(0\le j<4\) and \(z^jf\) for \(0\le j<12\) by LLL, scaling column \(k\) by \(W^k\). A row of scaled \(\ell^1\) norm below \(\sqrt n/2\) vanishes over the integers at every root in the window modulo a divisor at least \(\sqrt n/2\). Factor that row as an integer polynomial and test each integer root by gcd. If the LLL bound failed at a radius of at most 65,536, we tested every address directly.

At each width \(w=129,193,257\) we sampled \(x\equiv3\pmod4\) in \([3\cdot2^{w-2},13\cdot2^{w-4})\) until \(p\) was prime. Matched controls drew \(p\) from the corresponding interval of \(F/2\)-values with only a primality condition. For both cohorts a fair sign and uniform offsets of that sign with magnitude in \([L,2L]\), \(L=\lfloor p^{4/5}\rfloor\), selected a prime \(q\) around \(\lfloor3p/2\rfloor\). From the moduli alone, the fixed window split the 1,031-, 1,543- and 2,055-bit structured products. On each, the rounded address gave a unit, both doubles moved at both primes, and their abscissas agreed only at \(p\). The direct quartic gcd recovered the same three divisors. The first informative odd sum \(3p+2q\) for the generalized Fermat test \(S^2-24n\) lay beyond 308-, 461- and 616-bit counts of skipped candidates, respectively. The same window returned zero splits on the three matched controls, all 28 challenge inputs and all 28 solved ARSE controls. The complete searches on all 62 inputs used 0.927 CPU seconds. Elliptic primality certificates verified the twelve generated primes.

Allowing different origins gives the fiber \(M_1(x)=M_2(y)\) of the two duplication maps above. Each degree-four cover has group \((\mathbb Z/2)^2\) from translations by two-torsion. The branch triples have just \(-1\) in common, so any common quadratic subcover would branch at most once. Their compositum has degree 16, and its five branch values all have inertia two in characteristic zero or greater than three. Riemann–Hurwitz gives genus five, hence independent uniform finite origins at a good prime \(r\) agree at a finite endpoint with probability \(1/r+O(r^{-3/2})\). Over \(\mathbb Q\), a finite common endpoint \(t\) would make both \(t(t-1)\) and \(t^2-t+1\) squares, by direct substitution. Their product gives the quotient \(v^2=s(s^2-s+1)\) with \(s=1-1/t\) for \(t\ne0\). Two-isogeny descent has image sizes one and four on this curve and its partner \(v^2=s(s-1)(s+3)\), giving rank zero. Reduction at 5 and 7 bounds torsion by eight. The order-four points \((1,\pm1)\) have no rational half, since \(X^4-4X^3+2X^2-4X+1\) has none of its possible rational roots \(\pm1\). The only finite candidates are \(t=0,1\), both excluded by the first duplication map. The eight rational origin pairs are all common poles. At the finite origins \((2,3)\), the projective determinant is \(25\cdot112-24\cdot57=8\cdot179\), giving a proper gcd at \(179\cdot181\). [Dixit, Murty and Pathak, descent via a two-isogeny, §2](https://www.imsc.res.in/~anupdixit/rankproblem.pdf#page=2).

### Aligning the three branch values

For the Legendre curve \(E_\lambda:y^2=x(x-1)(x-\lambda)\), the doubled abscissa is \(M_\lambda(v)=(v^2-\lambda)^2/[4v(v-1)(v-\lambda)]\). Take \(\lambda=-a^2\) with \(2a(1+a^2)\) a unit modulo \(n\). The transformation \(L(T)=(\lambda-1)T/[2\lambda-(\lambda+1)T]\) sends the branch values \(0,1,\lambda\) to \(0,1,-1\). We compare \(M_{-1}(u)\) with \(L(M_\lambda(v))\). Put \(d=2(1+a^2)\) and write
\[
 A=u^2+1,\quad B=u^2-2u-1,\quad C=u^2+2u-1,\qquad
 P=-2a^2A^2,\quad Q=B^2-a^2C^2.
\]
Then \(P/Q=L^{-1}(M_{-1}(u))\). Require \(u(u^2-1)PQ(P-Q)(P-\lambda Q)\) to be a unit, so the target is finite and away from the branch values. For \(\tau=\pm1\) put
\[
 z_\tau=\frac{B(v+a^2)+\tau aC(1-v)}{aA}.
\]
If \(\Phi_\tau=(aA)^2(z_\tau^2-d)\), expansion gives
\[
 \Phi_+\Phi_-=-Q\bigl(4P v(v-1)(v+a^2)-Q(v^2+a^2)^2\bigr).
\]
Thus over each native field equality holds precisely when some \(z_\tau^2=d\). Each square root \(z\) gives two preimages \(v=a(zA-aB-\tau C)/(B-\tau aC)\). The denominators divide the unit \(Q\), and the four preimages are distinct because the target is unramified. A negative Jacobi symbol \((d/n)\) guarantees four preimages at one prime and zero at the other. Given a regular first origin, a uniform second origin therefore gives a proper determinant gcd with probability \(4/r\), where \(r\) is the prime at which \(d\) is square. For uniform \(a\bmod n\), the probability of a unit parameter with that symbol is
\[
 \frac{(p-2-\chi_p(-1))(q-2-\chi_q(-1))-4\chi_n(2)}{2n},
\]
where \(\chi_r\) is the Legendre symbol and \(\chi_n\) is the Jacobi symbol. Indeed \(r-2-\chi_r(-1)\) parameters are regular at \(r\), and their sum of \(\chi_r(2(a^2+1))\) is \(-2\chi_r(2)\) by the quadratic character sum. A proper gcd in the parameter guard already splits the input.

The same determinant factors through two one-variable maps. Put \(U(v)=v^2+2a^2v-a^2\) and \(V(v)=v^2-2v-a^2\). Its negative is \(B^2U(v)^2-a^2C^2V(v)^2\). With unit denominators, all comparisons between two lists of \(K\) origins are therefore collisions between \((B/C)^2\) and \((aV/U)^2\). Evaluating the monic product over one list at every value in the other by a product and remainder tree tests all \(K^2\) pairs, with gcds and descent through the tree to resolve multiple hits.

Forward enumeration for every prime \(11\le r\le199\) and integer \(2\le a\le8\) passing the parameter guard confirmed the predicted sets at all 27,096 regular first origins. On the 28 challenge moduli, the first eligible \(2\le a\le64\) registered this asymmetric fiber in every case. For reproducibility, each of 32 indices \(j=0,\ldots,31\) used the SHAKE256 digest of the ASCII string `legendre-three-branch-v1/n/j/first`, with decimal \(n,j\) substituted. We reduced the first \(\lfloor(\operatorname{bitlength}(n)+127)/8\rfloor\) digest bytes, big-endian, modulo \(n\). For trial values \(z=\lfloor\sqrt d\rfloor,2,d^{\lfloor(n\pm1)/4\rfloor},d^{\lfloor(n\pm1)/8\rfloor}\bmod n\) we checked both \(z^2-d\) and the actual doubling determinant at
\[
 v=\big(P+azAB+a^2zAC-a(1+a^2)BC\big)/Q.
\]
An independent second origin replaced the final string component by `second`. All 896 first origins were regular. The direct square tests, both determinant tests and their guards gave zero proper divisors across the 28 inputs, and also on 28 solved ARSE controls. Among 72 generated products, 12 split including guard hits, all with eight-bit factors. On this cohort the programmed and independent determinants each split ten inputs. The registered four-versus-zero fiber specifies where a divisor can appear. Locating one of its four second origins is the remaining arithmetic problem.

### Odd multiplication on a common elliptic curve

Write \(x=R(u)=(B/C)^2\) and \(y=S(v)=(aV/U)^2\) for the two preceding maps. Then \(1+x=2(A/C)^2\) and \(1+y=(1+a^2)((v^2+a^2)/U)^2\). At the prime where \(d=2(1+a^2)\) is a nonsquare, the two characters of these units differ. This distinction persists under odd elliptic multiplication on \(E_t:Y^2=z(z+1)(z-t)\), with \(t(t+1)\) a unit. Let \(K_e\) be its multiplication-by-\(e\) map on the abscissa line, with \(e\) odd and coprime to \(n\). The function \((K_e(z)+1)/(z+1)\) is a square in \(\mathbb Q(z)\). The inverse images of the branch value \(-1\) and of infinity have even multiplicity except at their respective two-torsion preimages \(-1\) and infinity. The ratio therefore has even divisor and leading value \(1/e^2\) at infinity. The same proof works at primes of good reduction prime to \(e\). On the regular chart a new equality is confined to the square-side prime. There it means that \(e\) kills the sum or difference of the two starting points on their common twist.

For \(t=2,5,11\) we used eight origins on each side and compared all 64 pairs at \(e=1,3,15,105,1155\), testing each branch endpoint by gcd. The SHAKE byte rule above used the ASCII string `odd-elliptic-slice-v1/n/t/j/role`, with decimal parameters, indices 0 to 7, and role `left` or `right`. The same schedule compared \(R(u)\) with \(R(v)\) and raw abscissas with one another. On twelve products of 16-bit primes, the mixed comparison rose from zero inputs at \(e=1\) to five, the single-map comparison also split five and the raw comparison split four. All three missed the 48 generated products with 64- to 1,024-bit primes, both 28-input ARSE panels and CSAIL2019. At \(n=37{,}171\cdot41{,}143\), \(a=3,t=11\), indices four and two gave starting abscissas at 37,171 of 8,774 and 20,417. Both points had order 6,150, and their sum and difference had orders 1,025 and 15. At \(e=15\) the common abscissa was 22,933, while the abscissas at 41,143 were 7,111 and 9,791. The determinant recovered 37,171 with both endpoints regular.

Choosing the curve after seeing both abscissas gives additional numerical information. Put \(M=x(x+1)y(y+1)\), choose a unit \(k\), and take \(t=(k^2x-My)/(k^2-M)\) when the denominator is a unit. For \(f(z)=z(z+1)(z-t)\), \(\eta=f(x)\) and \(h=k(t-x)\), one has \(h^2=\eta f(y)\). The points \((\eta x,\eta^2)\) and \((\eta y,\eta h)\) lie on \(Y^2=X(X+\eta)(X-\eta t)\). With unit curve discriminant and unit \(\eta(x-y)\), chord addition gives both numerical relative abscissas. A pole of either after odd multiplication detects the corresponding relative order directly. The fixed-\(t\) experiment instead takes its abscissas from separately chosen origins and grades the relative orders after division.

A structured test isolates tripling itself. Fix \(a=t=u=2\), so \(R=1/49\) and \(S(v)=4(v^2-2v-4)^2/(v^2+8v-4)^2\). Here
\[
 K_3(z)=z\left(\frac{z^4+12z^2-8z-12}{3z^4-4z^3-12z^2-4}\right)^2.
\]
The primitive numerator of \(K_3(R)-K_3(S(v))\) has the two stage-one quadratic factors and two new irreducible factors of degree 16. Define \(H\) as the primitive factor with positive leading coefficient 2,085,355,249. For \(b=16,32,64\), take the first prime \(p=H(2^b+j)\) at an odd \(1\le j\le8191\). Independently choose a prime \(q\in[H(2^b),2H(2^b))\) with \((10/q)=-1\). The reference instead draws an independent prime \(p'\) in the same interval with \((10/p')=1\) and a fresh \(q\). From each modulus alone, round \((\operatorname{bitlength}(n)-62)/32\) to the nearest integer \(b\), breaking half ties upward, and test all 4,096 offsets. Check every single branch and return and each of the nine cross-comparisons at stages one, two and three.

The tripling determinant gave one proper divisor on each of the 575-, 1,087- and 2,111-bit structured products, at \(j=269,11,1319\), respectively. Each was the only nonunit among these single and mixed tests over the entire window. Affine grading found a relative point of exact order three at every winning prime. The three references, ARSE-100 and ARSE-250 gave unit gcds throughout. All 12 generated primes had verified ECPP certificates. The full eight-input run took 10.369 CPU seconds. The degree-16 gcd alone found the same three primes at the same addresses in 0.207 CPU seconds. A subsequent use of the identical solver on the 28 challenge moduli and CSAIL2019 checked 118,784 addresses, including all four components of the full tripling determinant. Every gcd was a unit in 54.177 CPU seconds.

### A genus-one torsor in a registered factor plane

Fix a nonzero integer \(N\). In this subsection \(x,y\) denote integer factor candidates with \(xy=N\), \(u,v\) denote auxiliary torsor coordinates, and \(X,Y\) denote elliptic coordinates. Choose integer coefficients \(a,b,c,d\) and work first over a characteristic-zero field \(K\). If coefficients were supplied only modulo \(N\), fix their integer lifts before forming the following characteristic-zero intersections. Put
\[
 F(u,v)=(1-au^2)v^2+cuv+bu^2-d,\qquad
 A=c^2-4(b+ad),\qquad \Delta=A^2-64abd.
\]
Suppose \(abd\Delta\ne0\). The substitution \(w=2(1-au^2)v+cu\) gives
\[
 w^2=4ab u^4+A u^2+4d
\]
on \(F=0\), with inverse \(v=(w-cu)/(2(1-au^2))\) on that open chart. The quartic has four simple geometric roots. Its smooth projective double cover of the \(u\)-line therefore has genus one by Riemann--Hurwitz. Denote this smooth projective model by \(C\). It is a torsor under its Jacobian, with any supplied \(K\)-point furnishing an origin. [The Stacks Project, Riemann--Hurwitz](https://stacks.math.columbia.edu/tag/0C1B)

The associated elliptic quotient is
\[
 E:\quad Y^2=X(X^2+AX+16abd),\qquad
 \phi:C\longrightarrow E,\qquad
 (X,Y)=(4abu^2,4abuw).
\]
Substitution verifies the equation on the affine chart. The two generic preimages differ by \((u,w)\mapsto(-u,-w)\), so the map has degree two. It extends uniquely to the smooth projective model because the target elliptic curve is proper. The affine points with \(u=0\) map to \(T=(0,0)\), and those with \(v=0\) map to \(B=(4ad,4acd)\). These formulas concern points of \(C\) and its intersections with other supplied loci. [The Stacks Project, extension of rational maps from normal curves](https://stacks.math.columbia.edu/tag/0BXZ)

To register an intersection with the factor hyperbola, explicitly identify the auxiliary plane with the factor plane by \(u=x,\ v=y\). Over \(K\), the hyperbola \(H_N:xy=N\) has coordinate ring \(K[x,x^{-1}]\), with \(y=N/x\). Thus its intersection with \(F=0\) is defined by
\[
 x^2F(x,N/x)=bx^4-Dx^2+N^2,\qquad D=d+aN^2-cN.
\]
Since \(x\) is invertible on \(H_N\), this quartic defines exactly the same intersection scheme as the restricted equation. Holding \(N,b,D\) fixed preserves that scheme as \(a,c,d\) vary. A desired integral pair \((p,q)\) belongs to it precisely when the additional equation \(F(p,q)=0\) holds. Reducing the registered plane modulo \(N\) instead gives \(uv=0\), where \(F\) restricts to \(v^2+bu^2-d\). The modular formulas have good reduction when \(2abd\Delta\) is a unit. Coordinate lifts of a modular incidence have product divisible by \(N\), with equality to \(N\) requiring the integer equation. Restricting \(\phi\) to \(C\cap H_N\) gives a map on that intersection; a correspondence defined on all of \(H_N\) must be supplied separately.

More explicitly, let \(b,t\in K^\times\) and supply the hyperbola mark \((u_0,v_0)=(t,N/t)\) in this registered plane. Compiling \(d\) through the mark forces
\[
 \begin{aligned}
 d&=bt^2+N^2/t^2-aN^2+cN,\qquad D=bt^2+N^2/t^2,\\
 bx^4-Dx^2+N^2&=(x^2-t^2)(bx^2-N^2/t^2).
 \end{aligned}
\]
Consequently changing \(a,c\) while retaining \(N,b,t\) and recompiling \(d\) preserves the registered intersection. If \(b\) is nonsquare in \(K\), its only \(K\)-rational points are \(\pm(t,N/t)\). If \(b=\beta^2\) for \(\beta\in K^\times\), the additional candidates are \(\pm(N/(\beta t),\beta t)\). The two pairs coincide exactly when \(bt^4=N^2\). In that case the quartic is \(b(x^2-t^2)^2\), giving two geometric points of multiplicity two. The factorization holds for every supplied mark, including coefficient choices outside the smooth genus-one locus. For an integral member the chosen coefficients and compiled \(d\) must be integral, and each listed point must have integral coordinates to give an integer factor pair. The Jacobian, induced dynamics and cost of reaching this preserved intersection may vary with \(a,c\), so an efficiency claim requires separate analysis of the action and sampling law.

One can vary both the source curve and the elliptic quotient while preserving this intersection. Fix \(N,a,b\in K^\times\) and \(D\in K\), and let
\[
 d(c)=D-aN^2+Nc,\qquad
 A(c)=c^2-4\bigl(b+ad(c)\bigr),\qquad
 \Gamma(c)=16abd(c).
\]
Every member has the same registered quartic \(bx^4-Dx^2+N^2\). The smoothness condition is \(d(c)(A(c)^2-4\Gamma(c))\ne0\). Its excluded polynomial has degree five, so at most five geometric parameter values are excluded. For the quotient \(E_c:Y^2=X(X^2+A(c)X+\Gamma(c))\), the Weierstrass invariants are
\[
 \begin{aligned}
 c_4(E_c)&=16\bigl(A(c)^2-3\Gamma(c)\bigr),\\
 \Delta_E(c)&=16\Gamma(c)^2\bigl(A(c)^2-4\Gamma(c)\bigr),\\
 j(E_c)&=\frac{256\bigl(A(c)^2-3\Gamma(c)\bigr)^3}
 {\Gamma(c)^2\bigl(A(c)^2-4\Gamma(c)\bigr)}.
 \end{aligned}
\]
These follow by substituting \(a_1=a_3=a_6=0\), \(a_2=A(c)\) and \(a_4=\Gamma(c)\) in the cubic invariants. The leading terms of \(A(c)\) and \(\Gamma(c)\) are \(c^2\) and \(16abNc\). Hence \(j(E_c)\) has a pole of order six at infinity, with leading Laurent term \(c^6/(a^2b^2N^2)\). Its image on the smooth parameters is infinite, giving infinitely many geometrically nonisomorphic elliptic quotients with the same registered intersection. [J. S. Milne, *Elliptic Curves*, II.2.1 and II.7](https://www.jmilne.org/math/Books/ectext6.pdf#page=84)

The source curves can be classified separately through their Jacobians. Write \(h=4ab\), \(k=4d\), so \(\Gamma=hk\) and \(\Delta=A^2-4\Gamma\). Over \(K(s)\), where \(s^2=k\), the quartic \(C:w^2=hu^4+Au^2+k\) has the birational map
\[
 \begin{aligned}
 X'&=A+\frac{2s(w+s)}{u^2},&Y'&=\frac{2sX'}{u},\\
 u&=\frac{2sX'}{Y'},&w&=\frac{(X'-A)u^2}{2s}-s
 \end{aligned}
\]
to \(E':Y'^2=X'(X'^2-2AX'+\Delta)\), on the dense open charts where the displayed denominators are nonzero. Substitution verifies the equations and inverses, which extend to the smooth projective curves. Replacing \(s\) by \(-s\) changes the map by
\[
 (X',Y')\longmapsto\left(\frac{\Delta}{X'},-\frac{\Delta Y'}{X'^2}\right),
\]
the translation by \((0,0)\) on \(E'\). Translations act trivially on \(\operatorname{Pic}^0(E')\), so the induced Jacobian isomorphism descends to \(K\). Thus \(\operatorname{Jac}(C)\simeq_K E'\), and the cubic invariants give
\[
 j\bigl(\operatorname{Jac}(C)\bigr)
 =\frac{16(A^2+12\Gamma)^3}{\Gamma(A^2-4\Gamma)^2}.
\]
In the family above this has a pole of order three at infinity, with leading Laurent term \(c^3/(abN)\). It therefore proves infinitely many geometric isomorphism classes of the source genus-one curves as well. This conclusion uses the source Jacobian invariant explicitly. [Milne, *Elliptic Curves*, IV.7.19 and its proof](https://www.jmilne.org/math/Books/ectext6.pdf#page=148). For integral \(N,a,b,D,c\), one has \(d(c)\equiv D\pmod N\), so the modular axis restriction is preserved. Parameters \(c\) congruent modulo \(N\) give the same reduced coefficients and modular models. Independence of finite-prime samples and efficiency of the induced actions require separate arguments.

Two supplied sections give an exact further restriction. Write
\[
 q_i(x)=b_i x^4-D_i x^2+N^2,\qquad
 \delta_b=b_2-b_1,\qquad \delta_D=D_2-D_1
\]
in \(R=K[x,x^{-1}]\). Equal pairs \((b_i,D_i)\) define the same scheme. If \(\delta_b=0\) and \(\delta_D\ne0\), their common intersection is empty because \(q_2-q_1=-\delta_Dx^2\) is a unit. If \(\delta_b\ne0\), put \(r=\delta_D/\delta_b\). The common ideal is \((x^2-r)\) precisely when
\[
 b_1\delta_D^2-D_1\delta_D\delta_b+N^2\delta_b^2=0,
\]
and is the unit ideal otherwise. Indeed, subtracting the equations gives \(q_2-q_1=x^2(\delta_bx^2-\delta_D)\). Since \(x\) is a unit, this forces \(x^2=r\). The remaining constant \(q_1\bmod(x^2-r)\) is \(b_1r^2-D_1r+N^2\). Multiplication by \(\delta_b^2\) gives the displayed condition. That condition forces \(r\ne0\), so the surviving scheme is reduced in characteristic zero, has two geometric points, and has \(K\)-rational points exactly when \(r\) is a square in \(K\). The criterion is conditional on acquiring sections containing the desired target. Their acquisition and its cost remain to be supplied.

Tensor powers distinguish a section's zeros from a space's common zeros. The registered section is \(f_{b,D}=bx^2-D+N^2x^{-2}\in R\), whose zero scheme agrees with \(q=x^2f_{b,D}\). For a nonzero section \(f\), the power \(f^m\) preserves zero support and multiplies every zero multiplicity by \(m\). A product \(fg\) has the union of the two zero supports. Their common intersection has ideal \((f,g)\), while their scheme union has ideal \((f)\cap(g)\). At common zeros the product ideal \((fg)\) adds multiplicities, whereas the scheme union takes their maximum.

Let \(\mathcal S\subset R\) be a nonzero finite-dimensional section space, let \(I(\mathcal S)\) be the ideal generated by its sections, and let \(\mathcal S^{(m)}\) span all products of \(m\) members, for \(m\ge1\). Multiplying generators proves
\[
 I\bigl(\mathcal S^{(m)}\bigr)=I(\mathcal S)^m.
\]
Thus the common base support stays fixed and its positive multiplicities are multiplied by \(m\). In particular, for \(\mathcal V=\langle x^2,1,x^{-2}\rangle_K\),
\[
 \mathcal V^{(m)}=\langle x^{2j}:-m\le j\le m\rangle_K,
 \qquad\dim_K\mathcal V^{(m)}=2m+1.
\]
The graded multiplication algebra \(\bigoplus_{m\ge0}\mathcal V^{(m)}\) is \(K[Z_+,Z_0,Z_-]/(Z_+Z_--Z_0^2)\), with the abstract degree-one generators mapping to \(x^2,1,x^{-2}\) in degree one. The relation follows from multiplication, and the degree-\(m\) dimensions show that it generates the kernel. On the compactification \(H_N\simeq\mathbb G_m\subset\mathbb P^1\), the complete space
\[
 H^0\!\left(\mathbb P^1,\mathcal O(2m[0]+2m[\infty])\right)
 =\langle x^j:-2m\le j\le2m\rangle_K
\]
has dimension \(4m+1\), including odd powers. It is larger than this multiplication image. Individual linear combinations of supplied sections can have additional zeros, even though their common base support is fixed. In the supplied \(N=6\) fixture, \(q_1=x^4-13x^2+36\) and \(q_2=2x^4-17x^2+36\) have gcd \(x^2-4\), while \(q_1+q_2=(x^2-4)(3x^2-18)\) also vanishes at the new points \(x=\pm\sqrt6\).

For a supplied fixture over \(\mathbb Q\), take \(N=6\) and
\[
 \begin{aligned}
 F_0(u,v)&=v^2+u^2-13,\\
 F_1(u,v)&=(1-u^2)v^2+6uv+u^2-13,\\
 F_2(u,v)&=v^2+2u^2-17.
 \end{aligned}
\]
Here \(F_1-F_0=-uv(uv-6)\), so the first two curves have the same registered restriction. The genus-one member \(F_1\) has \(A=-20\) and \(\Delta=-432\ne0\). Both first restrictions give \(x^4-13x^2+36=(x^2-4)(x^2-9)\), with points \((2,3),(3,2),(-2,-3),(-3,-2)\). The independent section \(F_2=0\) restricts to \(2x^4-17x^2+36\); its gcd with the first polynomial is \(x^2-4\). The common intersection therefore consists of \((2,3),(-2,-3)\), and adding \(u-2=0\) retains \((2,3)\). The fixture supplies all its coefficients and points. Selecting coefficients from \(N\) alone to retain a desired unknown integral factor pair at the required computational cost remains unresolved.

A paired pilot tested these distinctions on five fresh balanced semiprimes: two with 16 decimal digits, two with 50 and one with 100. Work over \(\mathbb Z/N\mathbb Z\), with a common unit origin \((u_0,v_0)\), \(t_0=u_0v_0\), and fixed \(b,d\) for each input and seed. Set \(c_0=(d-bu_0^2-v_0^2)/t_0\). Then \(c(a)=c_0+at_0\) places the origin on every curve and gives
\[
 F_{a_i}(u,v)-F_{a_j}(u,v)=(a_i-a_j)uv(t_0-uv).
\]
When \(a_i-a_j\) is a unit, these differences reuse the same zero support. On the quotient use weighted projective coordinates \((X_p:Y_p:Z_p)\), with \(X=X_p/Z_p^2\), \(Y=Y_p/Z_p^3\), and put
\[
 \rho=Y_p-cX_pZ_p,\qquad
 \eta=2aZ_p(4bZ_p^2-X_p).
\]
Substitution in \(\phi\) gives \(uv=\rho/\eta\) on the chart where \(\eta\) is a unit. The pilot tested \(\rho-kt_0\eta\) for \(k=1,2,3\), and
\[
 Q_k=(\rho-kt_0\eta)^2-dt_0^2\eta^2,\qquad k=0,1.
\]
Here \(d\) is the same torsor coefficient, chosen with Jacobi symbol \((d/N)=-1\). On the valid chart, \(Q_k=0\) requires \((uv/t_0-k)^2=d\), so it can occur only at the native prime where \(d\) is a square. This eligibility statement supplies no success probability for the origin-dependent target \(t_0\). The sections \(\rho^2\), \(Q_0^2\) and \(\rho(\rho-t_0\eta)\) were controls for powers and products. Their zero supports are those already counted by their factors.

For comparison with the integer factor plane, fix curve and section coefficient lifts over a characteristic-zero field \(K\), with \(N\ne0\), in the smooth locus above. Using \(\rho,\eta\) formed from the same fixed lifted curve coefficients and the chosen lifts \(\widetilde d,\widetilde t_0\) of the section coefficients, define
\[
 \widetilde Q_k=(\rho-k\widetilde t_0\eta)^2-\widetilde d\,\widetilde t_0^2\eta^2.
\]
The pullback assertion below applies to this construction and does not assert the same identity for arbitrary coefficientwise lifts of the expanded modular polynomial. The registration \(K[u,v]\to K[x,x^{-1}]\), \(u\mapsto x\), \(v\mapsto N/x\), sends every polynomial \(P(uv)\) to the constant \(P(N)\). In particular,
\[
 \begin{aligned}
 q_k(u,v)&=(uv-k\widetilde t_0)^2-\widetilde d\,\widetilde t_0^2,\\
 q_k(x,N/x)&=(N-k\widetilde t_0)^2-\widetilde d\,\widetilde t_0^2.
 \end{aligned}
\]
On \(U=(C\cap H_N)\cap\phi^{-1}(\eta\ne0)\), the normalized pullback is \(\phi^*(\widetilde Q_k/\eta^2)=q_k\). Its zero scheme therefore equals all of \(U\) if the displayed constant vanishes, and is empty otherwise. A section depending only on \(uv\) adds no constraint that distinguishes the \(x\)-coordinates of this registered intersection. The quotient map here has domain \(C\), and only its restriction to \(U\) is used. Distinct \(Q_k\) can still select different modular orbit fibers, without implying a sampling law. The all-or-none conclusion uses the field \(K\): over a composite residue ring a nonzero constant can be a nonunit.

Origins used SHAKE256 of the ASCII string `torsor-axis-walk-v1/N/seed/counter`, replacing the fields with decimal integers and starting the counter at zero. Each big-endian word used \(\lceil\operatorname{bitlength}(N)/8\rceil+8\) bytes, with rejection of the upper incomplete residue block. The first accepted units with Jacobi symbols \(+1,-1\) supplied \(b,d\), followed by two unrestricted units \(u_0,v_0\). The same origin was retained across \(a=1,2,3,5\). The frozen order was seeds \(0,\ldots,7\), then these \(a\)-values, then the five inputs in increasing size order. Each curve computed \([M_L]\phi(u_0,v_0)\) for the three clocks \(M_L=\operatorname{lcm}\{1,3,5,\ldots,L\}\), for \(L=255,2047,8191\), before the next 300-second threshold check. There was no stop on a divisor. Each cell evaluated the five candidate sections above, the two axis sections, scalar infinity, \(\rho\) and the three power/product controls. Integer lifts used \(d_{\mathrm{lift}}=d-aN^2+cN\), hence \(D=d\), but incidence of an unknown integral factor pair on \(H_N\) was not asserted.

The run closed normally after 201 of the planned 480 cells, comprising 67 complete three-bound groups. Each 16-digit input received 42 cells and each larger input 39. The other 279 cells were unstarted. All completed cells passed the model and projective regularity checks, with 188 unit \(\eta\)-charts. Proper divisors occurred only on the two 16-digit controls: 13 cells gave scalar infinity together with a chart-denominator divisor, and nine gave the \(u=0\) section. The \(\rho\), \(\rho^2\) and product controls repeated those nine section hits. The shifted returns and both quadratic candidates gave no proper divisor. Neither 50-digit input nor the 100-digit input split. An independent grade checked all 67 saved models, 2,412 section gcds and 62 witness records, with 68 native-field scalar replays on selected rows. These finite observations do not establish independent samples or a complexity improvement.

The recorded interval took 302.725 seconds wall time and 137.594514 seconds process CPU. The threshold was checked between complete curve groups, so 300 seconds was not a hard deadline. The CPU interval excludes imports, clock preparation, calibration and freeze writing, and ends before final row hashing and summary serialization. Cell costs summed to 135.443895 seconds, already including origin/model setup, multiplication and all section checks. Origins were charged once per input and seed, model/cache setup once per curve, and the increasing bounds shared a scalar cache. Thus their per-bound costs are incremental. All twelve section checks were timed jointly, so individual marginal section costs were not measured.

A two-hour continuation used the three larger generated inputs, the same sections and clocks, and seeds \(4,\ldots,1027\) in the same nested order. The runner stopped at the soft wall limit after \(11{,}709\) of \(36{,}864\) planned cells, with \(3{,}903\) per input and no verified proper divisors. The other \(25{,}155\) cells were unstarted. The arithmetic grade checked \(3{,}903\) curve models and \(140{,}508\) section gcds, with \(24\) native scalar replays on \(12\) selected rows. The runner recorded \(7{,}200.240\) seconds wall time and \(7{,}199.280\) seconds timed-loop CPU, including \(7{,}140.029\) seconds for scalar multiplication and \(4.700\) seconds for the joint section checks. The completed prefix shares origins and scalar caches as above and supplies no independent-draw success estimate.

For a repeat-until-success search at a fixed modulus, let \(F\) be the random setup, with conditional mean setup cost \(S_F\). Suppose setup itself supplies no divisor, and a complete trial given \(F\) has mean cost \(A_F\) and split probability \(p_F\). With \(F\) retained and conditionally independent, identically distributed trials, the mean work is \(\mathbb E[S_F+A_F/p_F]\) when \(p_F>0\) almost surely. Trial \(j\) is reached with conditional probability \((1-p_F)^{j-1}\), independently of its own cost. If \(p_F=0\) with positive probability, the retained-setup search can run forever. With independent complete trials that each redraw \(F\), and \(\mathbb E p_F>0\), the same sum gives \(\mathbb E[S_F+A_F]/\mathbb E p_F\). An aggregate search also needs a uniform cost bound for evaluation and divisor recovery, including any required precision and exact checks. It also needs a success estimate under its own trial law.

**A conic-selected twist and its local incidence.** On the good unit chart of the elliptic quotient, write \(\Gamma=16abd\), \(\beta=4ab\), and let \(Z=(X_0,Y_0)\) be the image of a supplied origin with unit \(u_0\), so \(X_0=\beta u_0^2\). Use the conic \(w^2=\beta(z^2+Az+\Gamma)\) through \((X_0,w_0)\), where \(w_0=Y_0/u_0\). A finite slope \(t\) gives the second point
\[
 z=X_0+\frac{\beta(2X_0+A)-2w_0t}{t^2-\beta},
 \qquad w=w_0+t(z-X_0).
\]
These slopes, excluding poles, enumerate the affine conic once with \((X_0,-w_0)\) omitted. A point with \(z\ne X_0\) has its unique slope. At \(z=X_0\) the tangent gives the base point when \(w_0\ne0\), and is vertical otherwise. At a pole, cancellation of the numerator would imply \(\beta^2(A^2-4\Gamma)=0\).

Over an odd semiprime \(N\) with good reduction at both primes, retain proposals with unit \(z,w\) and Jacobi symbol \((\lambda/N)=-1\), where \(\lambda=z/\beta\). The conic supplies \((\lambda z,\lambda^2w)\) on the twist with coefficients \(\lambda A,\lambda^2\Gamma\). At the prime where \(\lambda\) is square, this corresponds to \(Q=(z,\sqrt{\lambda}\,w)\) on \(E\). At the other prime, odd multiples on both curves retain their respective abscissa squareclasses, each the class of \(\beta\). Rescaling the twist abscissa by \(1/\lambda\) puts it in the opposite squareclass there. A comparison that is finite with nonzero abscissas at both primes therefore gives a proper gcd when it agrees at the square prime. The comparison uses only the rescaled abscissa. [Silverman, *The Arithmetic of Elliptic Curves*, Proposition X.4.9](https://www.pdmi.ras.ru/~lowdimma/BSD/Silverman-Arithmetic_of_EC.pdf#page=350).

Fix the setup and the square prime, and take independent uniform slope proposals modulo \(N\). For an orientation of positive acceptance probability, the active slope is uniform on its eligible set by the Chinese remainder theorem. The same holds conditional on acceptance within a fixed proposal cap. If \(H\) is the kernel of the local abscissa squareclass map, the eligible finite slopes lift bijectively to \((Z+H)\setminus(E[2]\cup\{-Z\})\), by fixing a square root of \(z/\beta\) for each eligible \(z\) and choosing the root at \(X_0\) to be \(u_0\). For a negation-invariant event we may give the lift a fair sign. Its weights are one on the coset away from two-torsion, with weight one half at each of \(\pm Z\) when \(Z\) is outside two-torsion.

Fix an odd \(m\) and a width \(W\ge1\). Set \(R=[m]Z\), \(S=R+[m]H\), \(\kappa=|H[m]|\), and \(B=2W^2+W\). The single-point comparisons on the doubled marks use \(i\) and \(2Wj\), \(1\le i,j\le W\). With infinity checks these test annihilation by every integer through \(B\), since the integers \(2Wj\pm i\), the centers \(2Wj\), and \(1,\ldots,W\) cover that interval. Assume \(\operatorname{ord}(2R)>B\). Let \(S_{>}=\{V\in S:\operatorname{ord}(2V)>B\}\), and let \(U\) consist of the \(V\in S\) with \([j]V=\pm[i]R\) for some positive odd \(i,j\le2W-1\). The exact native probability of a linked return conditional on \([m]Q\in S_{>}\) is
\[
 \frac{\kappa |U\cap S_{>}|-1}{\kappa |S_{>}|-1}.
\]
Each image in \(S\) has \(\kappa\) preimages. Omitted two-torsion maps outside \(S_{>}\), and the two half-weight deficits map to the distinct points \(\pm R\) in \(U\cap S_{>}\). Repeated cells are counted by the union of their solution sets, including when multiplication by an index has a nontrivial kernel. A finite-field census of slopes over the seven odd prime fields through 19 checked the omitted point and the weights, including \(w_0=0\). The order hypotheses here are native statements. A composite run that yields no proper gcd can still have simultaneous equalities, and the conditional formula supplies no frequency for acquiring a favorable setup.

### All additive translations of the five-torsion abscissas

For two rational short Weierstrass curves, let \(U,V\) be their five-division polynomials in the original abscissa, cleared to primitive integral form. At a prime of good reduction away from 2, 3, 5 and the coefficient denominators and leading coefficients, each has twelve distinct geometric roots, one for each pair \(\{\pm P\}\) of nonzero five-torsion points. Form \(H_U(W)\) with roots \((u_i-u_j)^2\), \(i<j\), by taking the primitive squarefree part in \(W=Z^2\) of
\[
      Z^{-12}\operatorname{Res}_X\bigl(U(X),U(X+Z)\bigr).
\]
The product over ordered root pairs shows that this quotient is even. Its leading coefficient is a unit at the primes under consideration, so removing content and repeated factors preserves its root set on reduction. Define \(H_V\) likewise. If \(x\mapsto ax+c\) with \(a\ne0\) aligns two distinct roots of \(U\) with roots of \(V\), their squared difference is a common root of \(H_U(W),H_V(a^2W)\). A unit resultant excludes every translation \(c\), including over the algebraic closure. A base-field translation giving a common block can be checked separately.

Use the ordered \(j\)-pairs \((1728,0)\) and \((8000,-32768)\), with models \(y^2=x^3-x,\ y^2=x^3+1\) for the first pair. For the second take \(y^2=x^3+3kx+2k\) with \(k=j/(1728-j)\). At \(a=1\) the degrees of the two difference polynomials were respectively \((36,66)\) and \((66,66)\). Both resultants were units on all 28 challenge inputs. On \(11009\) the second resultant vanished modulo the whole input. Set \(T(C)=\operatorname{Res}_X(U(X),V(X+C))\). Two distinct common roots give a repeated root of \(T\) at the corresponding shift. Euclid on \(T,T'\), normalizing each unit leading coefficient before division, reached degree 116 with leading coefficient 6976. Its gcd with \(11009\) was 109, giving \(11009=101\cdot109\).

A trajectory supplies a scale from the modulus alone. Start both curves at the same abscissa \(x\), put \(x_i'=x([m]P_i)\) with \(m=2^{31}\), and take \(a=(x_2'-x)/(x_1'-x)\). Check doubling denominators and both displacements by gcd. When these are units the affine map with this scale taking \(x\) to \(x\) also takes \(x_1'\) to \(x_2'\). Run Euclid on the difference polynomials and test each divisor's leading coefficient by gcd. With seed zero for \(x\), the two curve pairs together split 11 of twelve products of eight-bit primes. The same test at \(a=\lfloor\sqrt n\rfloor\) split nine, and at a separate hashed scale it split seven. The start and hashed scale used seeds 0 and 431 in SHAKE256 of the ASCII string `cm-control-v1/n/seed/retry`, reading the byte length of \(n\) and rejecting the upper incomplete residue block starting with retry zero. All three choices gave zero splits on the 60 larger generated inputs and the 28 challenge inputs. On the generated inputs six of the ten proper intermediate pivots at the trajectory scale had unit final resultants.

For a fresh uniform \(x\bmod n\), the following bound covers the setup gcds, intermediate pivots and a positive-degree final gcd. Write \(u=\deg H_U,\ v=\deg H_V,\ h=\min(u,v)\) and \(D=2v\sum_{j=0}^{h-1}(u-j)\). Require a full Euclidean divisor degree sequence \(h,h-1,\ldots,0\) with unit leading coefficients at \(a=2\), and two regular starts whose scales differ by a unit. At each native prime the anchor makes every principal subresultant of order \(0\le j<h\) a nonzero polynomial in \(a\). Its determinant uses \(u-j\) rows of scaled coefficients of degree at most \(2v\). Thus at most \(D\) scales can interrupt the full degree sequence among nonzero scales. The Kummer map induced by \([m]\) has degree \(m^2\) and fixes infinity, so its denominator has degree at most \(m^2-1\). The displacement numerator has degree at most \(m^2\). The ratio of displacements is nonconstant by the two-start check and has degree at most \(2m^2\). Each exceptional scale has at most \(2m^2\) preimages. The two final denominators and the two displacement numerators contribute at most \(4m^2\) more exceptional starts, since a doubling pole stays at infinity. A union bound over both primes now gives
\[
             \Pr(\text{exception at a fresh start})\le (4+2D)m^2(1/p+1/q).
\]
Both certificates passed for each curve pair on the 28 challenge inputs, 28 solved ARSE inputs and CSAIL2019. The finite split counts above used fixed hashed starts. [W. S. Brown and J. F. Traub, *On Euclid's Algorithm and the Theory of Subresultants*](https://doi.org/10.1145/321662.321665) [A. Sutherland, *18.783 Elliptic Curves*, Lecture 5](https://math.mit.edu/classes/18.783/2023/LectureSlides5.pdf#page=18)

### A rational cyclic kernel as a tensor section

Let \(n=pq\) with distinct primes \(p\equiv3\pmod4\) and \(q\equiv1\pmod4\), and let \(E:y^2=x^3-x\). Fix a prime \(\ell\equiv1\pmod4\) coprime to \(n\) with \((n/\ell)=-1\). For a cyclic subgroup of order \(\ell\), its monic kernel polynomial has as roots the abscissas of its \((\ell-1)/2\) nonzero point pairs \(\{\pm P\}\). Suppose a monic polynomial \(k\) over \(\mathbb Z/n\) reduces at both primes to kernel polynomials of this kind. Then
\[
 \gcd\bigl(n,\,[X]k,\,[X^3]k,\ldots\bigr)=q .
\]
The diagonal which gives this test is on two copies of the Kummer line of \(E\). Compare \(x(\alpha P)\) and \(x([a]P)\), where \(\alpha(x,y)=(-x,iy)\), \(i^2=-1\), and \(a^2=-1\bmod\ell\).

Indeed, the roots of each reduction of \(k\) describe a Frobenius-stable line in \(E[\ell]\). At \(p\), pairing \(x\) and \(-x\) gives trace zero and Frobenius has characteristic polynomial \(X^2+p\). Thus a stable line exists precisely when \((p/\ell)=1\), and there are then two. Frobenius conjugates \(\alpha\) to \(-\alpha\), interchanging its two eigenlines. Neither is Frobenius-stable. At \(q\) the two operators commute. Frobenius preserves the two \(\alpha\)-eigenlines and has nonsquare determinant \(q\bmod\ell\), so its eigenvalues there are distinct. These two lines exhaust the rational kernels. Negation of every abscissa preserves a kernel's root set exactly when \(\alpha\) preserves the line. Since the monic kernel polynomial has even degree, this is equivalent to the vanishing of every odd coefficient. Every one of the four CRT pairings on an eligible arm with \((p/\ell)=1\) therefore gives the claimed factor. An arbitrary factor of the division polynomial of the prescribed degree may contain roots from several different lines. [Sutherland, *Isogeny kernels and division polynomials*, Lecture 5](https://ocw.mit.edu/courses/18-783-elliptic-curves-fall-2025/mit18_783_f25_lec05.pdf)

At \(\ell=5\), write \(k=X^2-SX+C\). Doubling interchanges its roots. Substituting the other root \(C/x\) into the duplication formula gives \((x^2+1)^2=4C(x^2-1)\) modulo \(k\). Its two coefficients give \(5C^2+2C+1=0\) when \(S=0\), and otherwise \(C^2-4C-1=0,\ S^2=6C-2\). In a post-run check on historical and size-matched controls, seven inputs admitted bilateral lines at the prescribed arm five. Each of their 28 CRT kernel polynomials divided the fifth division polynomial, had unit discriminant and duplication denominators, and returned the ordinary prime by \(\gcd(S,n)\).

For the nine maximal class-number-one imaginary quadratic orders of discriminant \(D=-3,-4,-7,-8,-11,-19,-43,-67,-163\), take a rational CM model at good odd primes and impose \((D/n)=-1,\ (D/\ell)=1\) in addition to the preceding arm conditions \(\ell\equiv1\bmod4,\ (n/\ell)=-1\). In this generalization \(p\) denotes the inert prime and \(q\) the split prime. Exclude ramification and assume \(p>4\ell\deg\alpha\), with \(\alpha\) an integral generator of the order. One may take \(\deg\alpha\le41\). For any common rational cyclic kernel \(K\) as above, the symmetric Vélu quotient gives
\[
 \gcd\bigl(n,\,j(E/K)-j(E)\bigr)=q
\]
on unit denominators. At the split prime Frobenius commutes with the split quadratic action on \(E[\ell]\). At the inert prime its trace is zero and the existence of a stable line forces \((p/\ell)=1\); thus the determinant at \(q\) is a nonsquare. The two stable lines at \(q\) are the CM eigenlines, kernels of generators of the principal ideals above \(\ell\), and both quotients have the original \(j\)-invariant. At \(p\), Frobenius exchanges those two CM eigenlines. If a quotient by a rational line there had the original \(j\), a geometric isomorphism back to \(E\) would yield an endomorphism \(\beta\) of degree \(\ell\) whose kernel is that line. Commutation with \(\alpha\) would preserve the line. A nonzero commutator has zero differential and hence degree at least \(p\), but the degree parallelogram identity gives \(\deg(\alpha\beta-\beta\alpha)\le4\ell\deg\alpha\). This proves the quotient test. Vélu's sums use symmetric functions of the kernel abscissas. [Sutherland, *The Hilbert class polynomial*, Lecture 21](https://ocw.mit.edu/courses/18-783-elliptic-curves-fall-2025/mit18_783_f25_lec21.pdf) [Vélu's formula, Theorem 5.13](https://ocw.mit.edu/courses/18-783-elliptic-curves-fall-2025/mit18_783_f25_lec05.pdf)

A generator with rational abscissa must satisfy \(\pi_r P=\pm P\), a stronger condition than stability of its line. At \(\ell=5\), however, the multiplicative group of eigenvalues modulo sign has order two. All abscissas of a stable line lie in \(\mathbb F_{r^2}\). On a viable Gaussian arm, \((-5/r)=-1\) at both primes, so the one public quadratic algebra \((\mathbb Z/n)[\sqrt{-5}]\) supplies these two fields. This accounts for the degree of the coordinates needed to describe a generator; the search must still obtain a point of order five.

The base-field search took the first eligible prime \(\ell\equiv1\bmod4\) through 97 and four modulus-derived abscissas, with the entire \(\ell\)-part removed from \((n^2-1)\operatorname{lcm}(1,\ldots,256)\) before multiplying. It split none of the 28 hard challenges, 28 historical controls or 28 independent controls matched in size. Among 48 small generated products, thirteen had a proper gcd during the search. On just one, \(344{,}283{,}083=18{,}217\cdot18{,}899\), the section succeeded while all preparation and order checks on that input gave no divisor. At seed 1 and \(\ell=5\), independent affine arithmetic gave points of exact order five on both sides. The abscissa comparison with \([2]P\) returned 18,217; on the same kernel Vélu's quotient has \(j=57{,}731{,}401\bmod n\), with \(\gcd(j-1728,n)=18{,}217\). The roughness condition on the quotient theorem has a finite exception in the controls. At \(n=247\), all four supplied kernels had \(j(E/K)=1728\bmod n\), although the odd-coefficient test gave 13.

For the nine fields and eleven indicated primes through 97, the after-run census found at least one bilateral rational line on every historical and size-matched control. The first publicly eligible field and arm supported a line on 13 of 28 in each cohort. A generator on that first choice could have base-field abscissa at both primes on only four historical inputs and one size-matched input. Four modulus-only starts on the first publicly chosen pair gave no divisor on any of the three large cohorts. For independent primes in a common growing dyadic interval, the limiting probability of a bilateral line somewhere on this finite menu is \(537137267983/549755813888\). To count it, assign each field either the equal-character case (weight two), or one of the two inert/split orientations (weight one each). For an arm \(\ell\), let \(c_\ell\) count the distinct unequal orientations on fields split at \(\ell\). Its two native characters then have \(4-c_\ell\) failing assignments out of four. Average the product of these failure fractions over the \(3^9\) weighted field patterns and take the complement. The quadratic characters are independent by their fundamental squareclasses, CRT, and the prime number theorem in fixed progressions. This probability counts lines on a menu; it leaves the cost of acquiring a line to the chosen search.

A second modulus-only search used four paired starts in each algebra \(w^2=-5,-1\), with the same numerical coefficients, on the Gaussian arm at five. Both choices gave zero verified divisors across the three large cohorts. On \(3{,}269{,}183=1{,}693\cdot1{,}931\), the \(w^2=-1\) chart produced two bilateral order-five sections, one with no preceding factor on its trial. The inert prime \(1931\equiv1\bmod5\) forbids a base-field abscissa of order five on either twist of this Gaussian curve. The quadratic-algebra run therefore reached an address that the base-field starts could not reach on this input. A paired repeat on this same input fixed the two predicted rates before drawing 512 fresh starts. The \(w^2=-5\) chart then gave 112 proper order-five sections and the \(w^2=-1\) chart gave 40. Both succeeded on seven starts. These counts estimate rates for this specific semiprime.

### Cross-center comparisons on two vertical five-kernels

The four nonhorizontal five-kernels above give squared abscissa sums \(w=10+6h\) and \(\bar w=10-6h\), where \(h^2=5\). In the quartic algebra \(X^4-20X^2-80=0\), take \(U_c=(c+X)/(c-X)\). After checking \(D_c=c^4-20c^2-80\) for a factor, the trace on the sheet \(X^2=w\) is
\[
 Y_c=U_c+U_c^{-1}
     =\frac{2(c^4+80)+24c^2h}{D_c}.
\]
Write \(V_0=2,\ V_1=Z,\ V_j=ZV_{j-1}-V_{j-2}\). For two centers \(c<d\), a native zero of the norm of \(V_k(Y_c)-V_k(\bar Y_d)\) is a coincidence of two powered traces on conjugate sheets. Equivalently, in one sheet orientation the powered units are equal or inverse. With both denominators units, the gcd is identical to the integer test on
\[
 R_k(c,d)=\operatorname{Norm}_{\mathbf Q(\sqrt5)/\mathbf Q}
 \!\left[D_c^kD_d^k\{V_k(Y_c)-V_k(\bar Y_d)\}\right].
\]
For a fixed menu of centers and exponents these integers can be prepared before receiving the input.

The interleaved modulus-only test used \(c,d=1,\ldots,8\), all \(c\le d\), scalar endpoints \(\pm2\), and the two clocks \(E=\operatorname{lcm}(1,\ldots,256)\) and \(E(n^4-1)\). It repeated the entire procedure at scale 3, with \(X^2=3w\). On 48 ordinary small products, scales 1 and 3 split respectively 30 and 29, with 32 distinct inputs split across the two scales. Each scale split zero of the 28 historical moduli, 28 hard moduli, 28 generated size-matched products and four high-bit smooth-successor controls. Both split the separate sanity input 247. Independent Dickson recurrences reproduced 1,692 powered traces.

The ordinary section at centers 6 and 8 recovered \(7{,}212{,}061\) from \(49{,}862{,}220{,}861{,}347\) using \(E\). The two folded traces agreed there at \(1{,}780{,}393\), with common residual order 389. A scalar comparison misses this input at unit multiplier and succeeds when its multiplier schedule reaches 389. For the same-center comparison there is a lower-degree expression. Put \(x^2=w,\ y^2=\bar w,\ s=xy\), so \(s^2=-80\). The trace of \(U_c(x)U_c(y)\) equals
\[
  Z=\frac{2(c^4+20c^2-80+4c^2s)}{D_c}.
\]
Indeed the conjugation of \(s\) gives the quotient orientation; for units \(A,B\) the product \((AB+(AB)^{-1}-2)(A/B+B/A-2)\) equals \((A+A^{-1}-B-B^{-1})^2\). Thus \(\operatorname{Norm}_s(V_e(Z)-2)\) recovers the squared intersheet trace difference using one quadratic Lucas calculation. With smoothness bound 8192 and three centers, the diagonal and a one-start Jacobi-selected Lucas comparator each split 19 of 48 ordinary small controls, sharing four. The diagonal split one of four high-bit smooth-successor controls and the comparator all four. Neither split a historical, hard, or size-matched large input in the three cohorts of 28.

A frozen follow-up fixed centers 6 and 8, clock \(e=E(n^4-1)\), and both sheet orientations at each multiplier pair \(1\le i,j\le1024\). A product and remainder tree tested \(2\cdot1024^2\) signed comparisons per scale on each unsuccessful input. On twelve new products with 27- to 34-bit prime factors, each scale split nine; eight successes overlapped, giving ten distinct splits. Eight of these inputs eluded the single-center endpoints at both scales. The complete width schedule split zero of the 28 hard, 28 historical, 28 size-matched and four smooth-successor controls.

There is also a distinct probability bound for two independently uniform numerical centers at a grading prime \(r>5\). Fixing the first legal center gives at most \(2gj\) possible second centers for one folded equality. Reversing the argument bounds its joint conditional probability by \(2g\min(i,j)/(r-4)\). Here \(g\) is the largest gcd of \(e\) with the relevant torus orders, since the Cayley map is injective and equality of traces permits inversion. When \((5/r)=1\), the orders are \(r-1\) or \(r+1\); otherwise they divide \(r^2-(-5/r)\), using the norm \(-80\) of \(w\). At most four pole or zero centers per scale are excluded. Summing over orientations, both scales, setup and endpoint events, and using \(\sum_{i,j\le W}\min(i,j)=W(W+1)(2W+1)/6\), the known factors give an upper bound of \(2^{-58}\) on the expected number of historical splits and \(2^{-414}\) on the size-matched controls at \(W=1024\). The empirical run used the two fixed written centers.

A designed positive control used the first eligible prime of 464 to 2,048 bits obtained from these integer resultants, visiting odd primes \(k\le251\) and then pairs in \(1\le c<d\le8\). Strip the primes dividing the denominators, the degree-one resultant, \(k\), and the small primes through 100,000. The first qualifying divisor of a remaining integer was a proven 493-bit prime at \(k=23,c=3,d=7\). A separately generated prime of the same bit length produced a 986-bit product. Given this decimal modulus alone, the original quartic solver returned the planted prime at both prewritten exponents. Every scalar endpoint, same-center comparison, different center pair and comparison at scale \(3w\) missed. Direct evaluation in the planted prime field found two reciprocal ratios of exact order 23 among the eight square-root choices. The public integer scan returned the same prime on probe 213 using either \(R_k\) or \(R_k/R_1\). The two integer menus together took 0.0046 process CPU seconds, and the quartic solver took 1.15 seconds. The planting chose the prime through this trace coincidence.

A separate modulus-only sweep used all 563 odd primes through 4093 and the same 28 center pairs, with one batch gcd per prime and individual replay on every nonunit. It found zero divisors on the 28 challenges, zero on the 28 historical products with supplied splits, zero on the 28 size-matched generated controls, and zero on the four earlier smooth-successor controls. Only the separate planted input split. Direct integer powers in the quartic ring verified four prescribed modular norm values per input, 356 in total.

The finite menu has a uniform limitation. Under either real embedding of \(\mathbf Q(\sqrt5)\), \(X\) is real on one sheet and purely imaginary on the other. At positive centers the respective Cayley units have absolute values different from one and equal to one, so no trace equality holds over the number field. For \(c\le8\), both embeddings of \(D_c^kV_k(Y_c)\) have absolute value below \(2\cdot2^{14k}\), by expanding \((c+X)^{2k}+(c-X)^{2k}\) and using \(|X|<5,\ |c^2-\bar w|<88\). Also \(|D_c|<2^{12}\), whence \(0<|R_k(c,d)|<2^{4+52k}\). The total base-two logarithm of the 563-prime portfolio is below 1,558,112,640. At most 3,365,254 distinct primes of at least 464 bits can occur anywhere in it. The modulus-dependent exponent in the quartic experiment is outside this fixed-portfolio count.

### The third summation polynomial as a moving section

On a good short Weierstrass curve \(E:y^2=x^3+ax+b\), the third summation polynomial gives a section on three copies of the Kummer line. Its affine expression is
\[
 f_3(x,u,z)=(x-u)^2z^2-2\big((x+u)(xu+a)+2b\big)z
              +(xu-a)^2-4b(x+u).
\]
Homogenizing separately in the three abscissas gives degree \((2,2,2)\). Specifying \(x=x(P)\) and \(u=x(Q)\) leaves a quadratic section in \(z\). If \(x-u\) is a unit and \(P,Q\) are finite, the elliptic addition formulas give
\[
 f_3(x,u,z)=(x-u)^2\big(z-x(P+Q)\big)\big(z-x(P-Q)\big).
\]
A move can now replace \(P,Q\) or the test point \(R\) by its next multiple. At a good prime, a zero at \(z=x(R)\) certifies a signed relation among the three points. A gcd with \(n\) detects a relation at exactly one prime. If the polynomial vanishes at both, the two signed differences can still give separate proper divisors. [I. Semaev, *Summation polynomials and the discrete logarithm problem on elliptic curves* (2004)](https://eprint.iacr.org/2004/031)

On \(y^2=x^3-29274^2x\), take \(P_1=(41328,5930568)\), \(P_2=(142188,52467372)\) and \(P_3=(35301,3706605)\). Compute multiples 1 to 16 on each lane. Check the coordinate denominators, ordinates and pairwise abscissa differences by gcd before evaluating regular triples. For \(n=2271894953\), the points \(8P_1,6P_2,10P_3\) sum to the identity modulo 61381. All four sign choices up to simultaneous negation fail modulo 37013. Thus this triple gives the proper divisor 61381.

The strict section test split six of twelve products with 16-bit prime factors. The guards split two additional inputs. All 225,280 triples on 26 previously factored ARSE challenges, 28 hard ARSE inputs and CSAIL2019 passed the guards and gave unit gcds. The direct addition calculation verified the displayed factorization on every regular triple.

There is a finite support bound for this particular search. Write each abscissa as a coprime numerator and positive denominator. Evaluate the separately homogenized polynomial on those pairs. All 4,096 resulting integers are nonzero, and the sum of their absolute-value bit lengths is \(12{,}222{,}404\). Every prime exposed on a regular triple divides one of these integers. A 512-bit prime contributes at least 511 bits to their total log size, so at most \(23{,}918\) distinct 512-bit primes can be exposed by this entire grid over all input moduli.

### Addition with five marked points and comparison on three matched pairs

Five points on one curve can be selected directly from the modulus. Draw five affine coordinate pairs from a public pseudorandom stream and fit a long Weierstrass equation by solving for the coefficients of \(1,x,y,x^2,xy\). Check all nonunit pivots and the discriminant by gcd. Complete the square over the odd residue ring. Apply one common scalar \(M\) to the five marked points. The section compares the abscissas of \(iP_1+jP_2\) and \(kP_3+lP_4+mP_5\). Evaluate the product of the linear factors from the left list at the right list, descend on a nonunit, and check both signs at a global abscissa coincidence. At width 16 this covers \(16^5\) positive index tuples. Zero indices give its lower-dimensional restrictions.

There is an explicit local probability calculation for this choice of points. In the uniform-coordinate experiment, fix a smooth long equation over \(\mathbb F_r\) with group \(G\) of order \(h>55\). Every affine tuple with invertible evaluation matrix occurs with the same weight. Thus the five points have the law of independent uniform group elements conditioned on being finite and giving full rank. At each interpolation step an outstanding linear condition on the next point has the form \(A(x)+B(x)y=0\), with degrees at most two and one. Eliminating \(y\) gives a nonzero polynomial of degree at most five by irreducibility of the smooth cubic. This excludes at most ten affine points, as well as the point at infinity. The conditioning event has probability at least \(1-55/h\).

For a fixed signed coefficient vector with gcd \(d\), the sum of the five scaled independent points is uniform in \([dM]G\), by the integer Bézout identity. The smaller invariant factor of \(G\) divides \(r-1\). If \(C_d\) counts positive five-tuples of indices at most 16 with gcd \(d\), a union bound over both orientations gives the local upper bound
\[
 \frac{2}{h-55}\sum_{d=1}^{16} C_d\,\gcd\bigl(h,dM\gcd(dM,r-1)\bigr).
\]
This statement concerns the five-coordinate zero in the random-coordinate experiment; a split during interpolation or on a lower-dimensional restriction is recorded separately. [A. Sutherland, *Elliptic Curves*, Lecture 7](https://math.mit.edu/classes/18.783/2013/LectureNotes7.pdf)

Using the lcm through 43 for \(M\), one five-point curve split 13 of 24 fresh balanced controls with 27--37 bits per prime. Three factors first appeared in a full five-coordinate section. At \(n=10967061267457223434061\) the index tuple \((9,4,6,12,3)\) yielded the divisor \(96636603233\); independent group arithmetic found the negative orientation there and neither orientation at the cofactor. On a disjoint 96-input panel the three-point width-32 and five-point width-16 searches shared the same curve sequence and the first three points. With restarts and an 80 millisecond CPU cap each split 57; nine splits were exclusive in either direction. Raising the lcm bound to 1021 increased the single-curve count to 19/24 on the first panel. Each bound gave 0/28 historical ARSE, 0/28 challenge-size balanced controls and 0/28 hard ARSE. For the short clock, inserting the known grading primes and Hasse's lower bound into the preceding inequality gives a summed upper bound below \(5.42\cdot 10^{-112}\) over the size-matched controls.

Multiplying the lcm through 1021 by \(n^2-1\) again gave 19/24 and zero on each large panel. There is a modulus-only explanation for a limit of resampling points on these same curves. Put \(m=8192\) and let \(U\) be the first marked point after the longer multiplication. Form the finite points \([i]U\), \(1\le i\le m\), and \([jm]U\), \(1\le j\le m\), with unit-checked denominators. Compare the abscissas of the second table against the first \(m-1\) entries of the first table. An order \(t\le m^2\) either makes a giant step the identity, or gives \([jm]U=[i]U\) with \(j=\lceil t/m\rceil\) and \(i=jm-t>0\). On all 84 large inputs the tables were finite and the resultant was a unit. Thus at every native prime of every hard challenge this particular projected point has order greater than \(67{,}108{,}864\). The same one-point search split 22 of the 24 fresh small controls in 2.39 process seconds, versus 19 in 0.91 seconds for the five-coordinate scan with the same clock.

Fix the two native curves of a cleared semiprime. The image of multiplication by \(dM\) contains an element of order greater than \(m^2/d\). Using the previous interpolation conditioning and \(\sum_d dC_d=1091056\), a fresh uniform five-point sweep on these curves has probability at most \(4\sum_d dC_d/(m^2-55)<0.06504\) of a full-five-coordinate hit at either prime. The expected number of inputs hit among the 28 challenges is below 1.83 for this one choice of signs inside the two sums. Testing all eight internal sign choices on the same fresh points multiplies the union bound by eight.

The same width and longer clock were also tested using the first five published generators of \(y^2=x^3-531670544130^2x\). The squareclass pairs \((x,x-d)\), \(d=531670544130\), together with both rational two-torsion images have binary rank seven. This verifies independence of the chosen points modulo torsion. On a further 24 balanced products the fixed and interpolated curves each split 16, with five exclusive successes each. On the 28 size-matched controls each gave zero. Post-run point counting on all 56 native prime fields of that panel gave image sizes under the longer clock ranging from 453 to 1020 bits on the fixed curve. These are group sizes measured using the grading primes. [A. Dujella, A. S. Janfada and S. Salami, *A Search for High Rank Congruent Number Elliptic Curves*, §5](https://cs.uwaterloo.ca/journals/JIS/VOL12/Janfada/janfada3.pdf)

On the fixed curve the 256 left and 4,096 right abscissas were distinct within each list and the lists were disjoint at all 112 historical and size-matched grading primes. On the interpolated curves a separate repeat used only the 28 size-matched products. With the same longer clock, it compared \(x(iP_1\pm jP_2)\) against \(x(kP_3\pm lP_4\pm mP_5)\) for all eight sign choices and all indices from 1 to 16, writing \(P_a\) for the scaled points. All 3,584 batch products of abscissa differences were units modulo their respective inputs. Thus none of the \(28\cdot8\cdot16^5=234{,}881{,}024\) comparisons gave equality at either native prime, in either relative orientation.

A correspondence between two distinct curves gives a different section. Take \(y^2=f(a)\), where \(f(a)=a^3-ta^2-(t+3)a-1\), and a second elliptic curve with monic cubic whose roots are the squares of the roots of \(f\). On their matched two-torsion sheets set \(U=(c+a)/(c-a)\), \(V=(c^2+a^2)/(c^2-a^2)\), after unit checks. For \(e=n,n^2\) form \(A=2U^eV^e\), \(B=U^{2e}+1\) in the cubic algebra, in the basis \(1,a,a^2\). A shared affine relation \(A=\lambda B+\mu\) on all three conjugate pairs is detected by \(D(c)=\det(1,B,A)=B_1A_2-B_2A_1\) at a prime where \(B\) is nonconstant. For \(n=666137,t=503271,c=429877,e=n\) the scalar was 5322 and its gcd was 887. There the relation was \(A=879B+773\); at the cofactor 751 the determinant was a unit. The two-, four- and six-fibre sections split 41, 51 and 68 of the 210 unordered pairs of distinct primes from 11 to 97, respectively. The six-fibre determinant split zero of 384 fresh products in four larger prime bands starting at 4096, and each of the three large panels gave zero splits. A repeat on the 28 size-matched controls used six origins and exponents \((n-1)L+1,(n+1)L-1\), with \(L=\operatorname{lcm}(1,\ldots,256)\). All 728 setup gcds and 336 determinant gcds were one.

Here a regular origin has \(c,c\pm a,c^2+a^2\) invertible in the smooth cubic algebra. Opposite regular origins give the same determinant gcd. Reflection inverts \(W=U^e\) and fixes \(V\). Multiplication by \(W^2\) sends the reflected columns to \((B-1,B,A)\), so \(\operatorname{Norm}(W)^2D(-c)=-D(c)\), even for constant \(B\). With the original clock \(e=n\) on the example above, enumeration over the two prime fields found no zero among 750 regular origins modulo 751 and exactly the opposite pair 318 and 569 among 886 modulo 887. A uniform origin modulo this particular product therefore gives a regular proper determinant gcd with probability \(750\cdot2/666137\).

Three distinct images can also give dependent power columns. In the basis \(1,X,X^2\) modulo \(X^3-3X+3\), take \(z=((c+X)/(c-X))^B\). At \(n=44115227104391\), \(c=5630635930711\), \(B=\operatorname{lcm}(1,\ldots,4096)\), the coefficient determinant of \(1,z^{774},z^{n+371}\) has gcd \(6223727\) with \(n\). Direct powering at this divisor gives three distinct conjugate values at both exponents, at their difference and at exponent one. Across the panels the translated search selected \(X^3-3X+a\) with Jacobi-negative discriminant and a modulus-seeded center. It compared exponents \(i+1,n+j+1\) for \(1\le i,j\le1024\) and split zero inputs in each large panel. A separate 957-bit control was constructed with \(a=3,c=2,B=1\). Clearing the denominator gives \(5z=-1+8X+4X^2\). Writing \((5z)^i=a_i+b_iX+c_iX^2\), the integer minors \(b_i c_j-b_j c_i\) and the modular power columns gave the same sole proper gcd over \(1\le i<j\le128\), the planted 479-bit prime at \((87,94)\).

## High coefficients on normalized diagonal covers

### A simple genus-two quotient of three elliptic curves

Let \(B=(1-2x)(1-3x)(1-4x)\). Use the three elliptic double covers
\[
 y_1^2=1+x+x^2+x^3+x^4,\qquad y_2^2=B(1-x),\qquad y_3^2=B.
\]
Each has a rational point over \(x=0\). Identify their abscissas and normalize the fibre product. The coordinate \(Y=y_1y_2y_3/B\) gives the genus-two quotient \(Y^2=1-x^5\). Three elliptic sources are necessary for this particular product quotient over \(\mathbb Q\) with a common rational abscissa, even after rational Möbius changes on the sources. With two sources the branch set would be the symmetric difference of two Galois-stable sets of four points. Six branch points would require a one-point intersection. The four primitive fifth roots form one Galois orbit in the desired difference. Whichever source contains that orbit has no branch point left for the intersection.

The Jacobian of \(Y^2=1-x^5\) is absolutely simple in characteristic zero. The prime-degree argument below proves this using the two holomorphic characters \(1,2\bmod5\) of the fifth-root automorphism.

### A matrix at the composite index

Take a smooth double cover \(y^2=Q(x)\) of genus \(g\), with \(\deg Q\le 2g+2\) and \(Q(0)=1\). For the translated chart \(x=U/(1-cU)\), define
\[
 Q_c=(1-cU)^{2g+2}Q\bigl(U/(1-cU)\bigr),\qquad
 G_c=Q_c^{-1/2}=\sum_{m\ge0}B_m(c)U^m,\qquad B_0=1.
\]
Set \(B_m=0\) for \(m<0\). For \(N=rs\) with distinct odd prime factors of good reduction, form \(M_k=(B_{ik-j})_{1\le i,j\le g}\). In characteristic \(\ell\mid N\),
\[
 C_\ell(a,j)=[U^{\ell a-j}]Q_c^{(\ell-1)/2},\qquad
 M_N=M_{N/\ell}^{(\ell)}C_\ell ,
\]
where the superscript raises each entry to the \(\ell\)-th power. Indeed \(G_c=Q_c^{(\ell-1)/2}G_c^\ell\), and the polynomial factor has degree at most \((g+1)(\ell-1)\). Thus only exponents \(\ell a-j\) with \(1\le a\le g\) contribute. These are the Cartier entries before inverse Frobenius on the basis \(U^{j-1}dU/\sqrt{Q_c}\). The change from the original differential basis is triangular with unit diagonal, hence preserves rank. The formula also holds in a quadratic coefficient algebra by the power-series identity. [J. Achter and E. Howe, Hasse–Witt and Cartier–Manin matrices](https://arxiv.org/abs/1710.10726)

For \(Q=1-x^5\), at \(c=0\) a position \((a,j)\) of \(C_\ell\) is nonzero exactly when \(5\mid a\ell-j\), for \(\ell>5\). Each supported coefficient is a signed binomial with top \((\ell-1)/2<\ell\). The ranks in every chart are
\[
\begin{array}{c|cccc}
 \ell\bmod 5&1&2&3&4\\ \hline
 \operatorname{rank}C_\ell&2&1&1&0 .
\end{array}
\]
The two rank-one matrices at zero have a single off-diagonal entry. Their second Cartier iterates vanish, so the displayed ranks measure one application.

For any such \(Q\), the coefficient of \(c^m\) in \(B_m(c)\) is \(\binom{m+g}{g}\). This follows by expanding \(G_c=(1-cU)^{-g-1}G_0(U/(1-cU))\). The degree of \(\det M_r\) is at most \((r-1)g(g+1)/2\), and the coefficient at that degree is \(r^{g(g+1)/2}\). Indeed, the polynomials \(F_j(z)=\binom{g+z-j}{g}\) vanish at zero for \(1\le j\le g\). Once a factor \(z_i\) is removed from each evaluation row, the determinant of \(F_j(z_i)/z_i\) is a constant times the Vandermonde. At \(z_i=i\) the original matrix is lower triangular with diagonal one. Scaling every \(z_i\) by \(r\) gives the claimed coefficient. In particular, if \(s\equiv1\bmod5\) and \(r\not\equiv1\bmod5\), the determinant of \(M_N\) vanishes at \(r\) in every chart. At \(s\) a nonvanishing \(\det M_r\) suffices, and its leading coefficient is \(r^3\).

### Which prime pairs give a proper gcd

Sample two primes independently from a common growing dyadic interval and condition on distinctness. A mixed residue pair with exactly one prime \(s\equiv1\bmod5\) has probability \(3/8+o(1)\) by the prime number theorem in arithmetic progressions. Without the factors, draw \(D,c_0,c_1\) uniformly modulo \(N\), use \(c=c_0+c_1 Z\) with \(Z^2=D\), and take the gcd of \(N\) with both scalar coordinates of the determinant. At \(s\), \(D\) is nonsquare with probability \((s-1)/(2s)\). In that event \(c\) is uniform in \(\mathbb F_{s^2}\), and \(\det M_r\) vanishes with probability at most \(3(r-1)/s^2\). Two independent draws therefore split at least \(3/4-o(1)\) of the mixed cases in probability.

The first row in the unshifted chart adds a disjoint class. Its only possible nonzero entry has \(j=[N]_5\in\{1,2\}\), with \([z]_5\) the least nonnegative residue. The entry is \(4^{-e}\binom{2e}{e}\), \(e=(N-j)/5\). In base \(r\) the low digit of \(e\) is \(([s]_5r-j)/5\) and the next is \(\lfloor s/5\rfloor\). On the dyadic band the upper digit cannot cause a carry when doubling. The low digit causes one exactly for \([s]_5>2\). Applying the binomial carry criterion at each prime gives a proper joint first-row gcd exactly at the unordered residue pair \(\{2,3\}\). It returns the \(2\bmod5\) prime. This contributes \(1/8+o(1)\). The first row and the two random quadratic determinants together have limiting lower success probability \(13/32\), conditional on obtaining the indicated coefficients. Independent direct-binomial evaluations verified the unshifted criteria in 1,160 finite cases, including other odd degrees.

A modulus-only test evaluated \(c=0,1\) and two predetermined quadratic charts on products of distinct primes in \([19,109]\) of ratio at most two. Within each residue stratum, ordering by the SHA-256 hash of \(\texttt{tensor-three-cyclotomic/v1/}\) followed by the decimal modulus selected 40 mixed inputs, all seven available with both primes \(1\bmod5\), and eight with neither. Each quadratic parameter uses SHAKE256 on \(\texttt{bielliptic-prescribed-row/v1/}\) followed by the decimal modulus, tag and rejection index, separated by slashes. The tags are \(\texttt{formal/arcs/}i\texttt{/}z\), with \(i=0,1\) and \(z\) the literal D, c0 or c1. Take the low \(\operatorname{bitlen}(N)\) bits of the first whole-byte block covering that width, interpreted big-endian. Increment the rejection index from zero until the result is less than \(N\). The determinant split 40, six and zero inputs respectively. All 40 mixed inputs split already at \(c=1\). In 31 of the 55 panel inputs the determinant produced a proper divisor and all three individual elliptic coefficient tests missed across the same four charts. Independent evaluation at the disclosed primes checked 1,760 native matrices and found all three elliptic sources ordinary at both primes in each of these 31 cases. The implementation computes dense inverse-square-root coefficients through \(2N-1\), using \(O(N)\) coefficient slots and \(\widetilde O(N)\) ring operations by Newton iteration. On the 28 historical, 28 size-matched and 28 hard inputs these high coefficients remain unevaluated. Native classification with disclosed factors gives eight historical and thirteen size-matched cases of mixed rank. The unshifted first row or determinant supplies three further historical and two further size-matched cases by the binomial carry test. The resulting counts of 11/28 and 15/28 describe coefficient opportunities. A challenge-scale extraction at the proposed cost remains open.

The same three fixed elliptic curves were then tested on 40 earlier inputs stratified modulo six, independently of the residue classes modulo five. The determinant split 16/40 and the first-row gcd split 22/40, with 32/40 inputs split by at least one test. The three source counts were 3, 2 and 2. Thirteen determinant wins and 26 wins across either test were missed by all three sources. In each of the 13 the three sources were ordinary at both primes. A separate \(j=0\) elliptic coefficient split 25/40. It shared 19 of the 32 wins of the two genus-two tests. Nine of the 32 survived comparison with all four elliptic controls. At the larger prime sizes \(431\) through \(659\), one chart \(c=1\) split 2/6 unfiltered pairs and 6/6 selected for the rank difference. The two cohorts share two moduli, giving 6/10 distinct determinant splits, four missed by all three elliptic tests.

On exactly the same four charts, the genus-two method uses the determinant and first-row gcd, and the scalar method accepts a split from either of the curves with \(j=0\) and \(j=1728\). In the mod-five panel the genus-two tests split 52/55 and the scalar tests split 43/55. They shared 40 successes, leaving 12 exclusive genus-two splits and three exclusive scalar splits. In the mod-six panel the counts were 32/40 and 35/40, with 27 shared, five exclusive genus-two and eight exclusive scalar splits. Both methods split the three moduli present in both panels (\(9797,10403,10807\)). On the 37 distinct repeat inputs absent from the first panel the counts were 29 and 32. Charging each modulus its measured genus-two CPU time and counting only completed pairs of scalar evaluations preserved exactly the fixed-chart scalar successes in both panels. The relative running time at challenge size remains unknown.

### Detecting intermediate ranks

Let \(r,s\) be the two prime factors of \(N\), and suppose the rank of \(C_r\) is smaller than that of \(C_s\). Put \(k=1+\operatorname{rank}C_r\). The joint gcd of \(N\) with all scalar coordinates of all order-\(k\) minors of \(M_N\) is divisible by \(r\) in every chart. This remains true in a nonfield auxiliary algebra at \(r\), since \(C_r(c)\) is an invertible change of basis on either side of the constant matrix \(C_r(0)\). In a quadratic field at \(s\), the larger rank survives with probability \(1-O_g(r/s^2)\) on a uniform chart. Indeed, \(\det M_r(c)\) has the nonzero leading coefficient proved above. On the distinct-prime dyad, two independent quadratic charts therefore give conditional success at least \(3/4-o(1)\) for any unequal native ranks. For \(g=2\) the two determinantal ideals give the joint gcd of the four entries and the gcd of the determinant.

The original first-row test already detects rank zero versus rank one with the same generic guarantee for genus two. With \(A_{ij}=(-c)^{i-j}\binom{g-j}{i-j}\) for \(i\ge j\) and zero above the diagonal, the change of differential basis gives \(C_s(c)=A^{(s)}C_s(0)A^{-1}\). Column \(j\) of the first row of \(M_r A\) has degree at most \(r-j\), and its coefficient there is
\[
 \sum_{u=0}^{g-j}(-1)^u\binom{g-j}{u}\binom{r+g-j-u}{g}=\binom rj .
\]
On the odd dyad the two leading coefficients \(r,\binom r2\) are units modulo \(s\). The two degrees \(r-1,r-2\) are distinct, so the row pairs nontrivially as a polynomial with any fixed nonzero vector in the image of \(C_s(0)\). On the original 55-input panel, nine individual charts gained a proper divisor from the joint entry gcd. All nine were at \(c=0\) and every affected modulus already split on another chart. There were no extra input-level splits on that panel, the 40-input repeat or the 12-entry medium cohort. The earlier 28-input native grades of 11 historical and 15 size-matched opportunities increase to 19 and 22 when all rank differences and the unshifted tests are counted. These are grades with disclosed factors. The hard panel has no numerical high-coefficient divisions.

### A seventh-root section and its elliptic comparators

Let \(t_i\) be the three conjugates of \(2\cos(2\pi/7)\), roots of \(T^3+T^2-2T-1\), and \(F_i=1-t_i x+x^2\). Then \(\prod_i F_i=\Phi_7(x)\). With \(B=(1-2x)(1-3x)\), take \(y_i^2=BF_i\) and \(v^2=B(1-x)\). The three conjugate covers and their product descend over \(\mathbb Q\) by restriction of scalars from the real cubic field. On the common abscissa the quotient coordinate \(v y_1y_2y_3/B^2\) has square \(1-x^7\). The three alternative covers \(w_i^2=(1-x)F_i\) give the same quotient via \(\prod_i w_i/(1-x)\). Three suffice and are minimal among common-rational-abscissa elliptic double covers with Galois-stable family and this product square class. Two individually fixed four-point branch sets cannot contain the six-point primitive-root orbit in their symmetric difference. If Galois exchanges the two sets, neither rational branch point \(1,\infty\) can belong to their symmetric difference.

In fact for each odd prime \(d\ge5\) the Jacobian of \(Y^2=1-x^d\) is absolutely simple in characteristic zero. Set \(g=(d-1)/2\). The holomorphic characters of \(x\mapsto\zeta_d x\) on the differentials \(x^{i-1}dx/Y\) are \(H=\{1,\ldots,g\}\). Their negatives account for the rest of first cohomology, a rank-one space over \(K=\mathbb Q(\zeta_d)\). After complexification its \(K\)-eigenlines have distinct labels. A rational Hodge endomorphism with a nonzero entry between labels \(i,j\) has nonzero Galois conjugates between \(ai,aj\) for every unit \(a\). Preservation of Hodge type thus requires \((j/i)H=H\). The sum of \(H\) is \(-1/8\bmod d\), a unit, so \(j=i\). Every geometric endomorphism is diagonal in these lines and belongs rationally to their centralizer \(K\). A field has no nontrivial idempotents, proving simplicity.

For the degree-seven test the ranks for residues \(1,2,3,4,5,6\bmod7\) are \(3,1,2,1,2,0\). With the unshifted entries also available, disclosed factors yield 26/28 prospective coefficient opportunities on each of the historical and size-matched high panels. Of these, 22 historical and 20 size-matched moduli have different Cartier ranks. The 40 earlier mod-six-stratified moduli were reused with the same four charts. The shifted quartics above require good reduction away from \(2,3,7,127,1093\), with the last two primes supplied by \(\Phi_7(2)\) and \(\Phi_7(3)\). Seven moduli met the factor 127 in that guard. On the 33 smooth four-source controls, the joint ideals of orders one, two and three split 13, 18 and four inputs, with 25 distinct inputs split. All 24 of the rank-separated cases succeeded. The four constituent scalar tests, including the coefficient gcds and cubic norm, split three. At \(11021=103\cdot107\), the common gcd of the nine order-two minors gave \(107\) at \(c=1\) while both extremal orders and the source menus missed. The three alternative cubic sources are smooth on all 40. Their scalar and norm tests split 11/40, while the same three ideal tests split 32/40. They shared ten successes. Independent native calculations checked 3,520 coefficient registers, 320 further conjugate-source registers and 6,720 minor and norm calculations.

A new blind comparison took 12 prime pairs from \([173,346)\) by a frozen SHA-256 ordering with no residue or rank filter. Hash inputs were the prefix `rumor/cyclotomic-5-vs-7/matched-ordinary/v1/2026-12-16` followed by the smaller and larger decimal primes, separated by slashes. All were new to the 55- and 40-input panels. At the same four charts each model used its order ideals, together with individual entries at the unshifted chart. The degree-five and degree-seven sections each split 10/12, with eight shared successes and two unique to each, at 3.45 and 5.06 CPU seconds respectively. The determinants alone split six and two. Order ideals alone split nine and ten. This comparison grades the two sections directly. Independent native grading matched 192 matrices and 2,304 minors. The small dense calculations still extend to \(gN-1\).

### Incidence on a dyadic interval and a public rank selector

For prime degree \(d=2g+1\), the unshifted matrix has at most one supported position in each row and column. For \(p<q\) in a dyadic interval, write \(a=p\bmod d\), \(b=q\bmod d\) and \(u=q/p\). In row \(i\), the supported column exists when \(j=[iab]_d\le g\). Its entry is \(4^{-e}\binom{2e}{e}\) for \(e=(iN-j)/d\). At \(q\) this entry is nonzero when \([ia]_d\le g\). At \(p\) nonvanishing requires \([ib]_d\le g\) and \(2iu<d\) in the dyadic limit. Doubling the two base-prime digits of \(e\) gives these conditions. The exact boundary shifts of size \(O_d(1/p)\) have zero limiting mass. Thus each individual zero-chart entry is tested by its row gcd. The limiting distribution of \(u\) has cumulative probability \(5-4/u-u\) for \(1\le u\le2\), by area in the unit dyadic square.

To compute the following bounds, sum uniformly over the two prime residues at each degree. Partition \([1,2]\) at the interior points \(d/(2i)\). Residues for distinct degrees are independent by the prime number theorem in arithmetic progressions. Give probability one to a differing nonzero status in any supported unshifted entry. Otherwise assign success \(1-4^{-h}\), where \(h\) counts the rank-separated degrees when their two quadratic discriminants are sampled independently between degrees. With common discriminants and shared charts, \(h\) counts distinct primes having the higher rank in at least one separated section. Field status is independent at distinct primes by CRT, and a union bound controls the exceptional roots even with a common \(c\). This gives the limiting lower probabilities below, conditional on obtaining the numerical registers.
\[
\begin{array}{l|c|c|c}
 \text{degree}&\text{unshifted entry succeeds}&
 \text{some unequal ranks}&\text{two quadratic charts per degree}\\ \hline
 5&67/320&5/8&407/640\\
 7&133/432&13/18&4325/6048\\
 5,7&27079/60480&43/48&
 239447/276480\text{ (shared)}
\end{array}
\]
For independent charts between the two degrees the last entry increases to \(866323/967680\). Both random protocols retain the unshifted row reads. At degree five the earlier determinant and first-row gcd without the joint entry test already give \(199/320\) by the first-row argument. Their improvement to \(407/640\) comes from the ordered residue pairs \((1,3),(3,1)\) in the region \(u>5/4\). The proof uses numerical coefficients at indices proportional to \(N\).

The rank itself is \(R_d(r)=\#\{i\in H:[ir]_d\in H\}\). Gauss's lemma gives \((r/d)=(-1)^{g-R_d(r)}\). Thus a public prime \(d\) with \((N/d)=-1\) certifies opposite rank parities at the unknown factors. For general \(d\) there is an explicit elliptic realization. Let \(F_i=1-(\zeta_d^i+\zeta_d^{-i})x+x^2\) for \(i=1,\ldots,g\), take the \(g\) conjugate covers \(y_i^2=BF_i\), and descend them as above. For odd \(g\), append \(v^2=B(1-x)\). For even \(g\), append \(v^2=B_3(1-x)\) and \(w^2=B_3\), where \(B_3=B(1-4x)\). Removing the common square in the product gives \(1-x^d\). Collisions in the source branch sets are tested by gcds, including \(\Phi_d(2),\Phi_d(3)\). The quotient itself has good reduction away from \(2d\).

After the coefficients are known, Smith form gives a deterministic rank comparison. In a degree-\(h\) chart algebra replace each matrix entry by its \(h\)-by-\(h\) matrix of multiplication, lift the resulting \(hg\)-by-\(hg\) matrix to integers, and take the gcd of \(N\) with each Smith invariant factor. At a native prime the rank is the number of invariant factors that are nonzero there. A higher-rank field component occupying the whole chart algebra gives base-field rank \(hR_d(s)\) whenever \(M_r\) is invertible. At the other prime the rank is at most \(hR_d(r)\), including in a nonfield algebra, by the constant-image bound for \(C_r(0)\) and its two invertible basis changes. Different ranks thus force a proper gcd without a random projection. [R. Kannan and A. Bachem, Polynomial algorithms for computing the Smith and Hermite normal forms of an integer matrix](https://doi.org/10.1137/0208040)

For arbitrary ratios choose \(h=\lceil\log_2(64g^2N)\rceil\), a uniform monic degree-\(h\) auxiliary polynomial over \(\mathbb Z/N\mathbb Z\), and a uniform chart parameter in its quotient. At the higher-rank prime \(s\) irreducibility has probability at least \(1/(2h)\) by the finite-field irreducible count. In that case a uniform parameter in \(\mathbb F_{s^h}\) misses \(\det M_r\ne0\) with probability at most \((r-1)g(g+1)/(2s^h)\). Consequently \(O(h)\) independent charts give constant conditional success throughout the range of prime ratios on a certified rank difference. The computation of \(M_N\) itself remains the expensive step.

The solver took the first prime \(d\) in \([5,43]\) with \((N/d)=-1\) and screened the branch guard by a gcd. The rule found a degree with unit guard on all 84 large inputs. The 28 hard challenges selected degrees \(5,7,11,13,23,41\) on respectively \(9,10,6,1,1,1\) inputs. These settings certify a rank difference on every hard input and yielded zero verified hard divisors. A dense pilot split all 12 previously used dyadic controls. A separate blind holdout took the first 16 prime pairs in a frozen SHA-256 ordering from \([101,211)\), excluding all earlier inputs, with no residue or rank filter. The second ordering used the same slash-separated encoding with prefix `adaptive-prime-section-holdout-1`. The retained matrix registers were the leading minors after two base-ring matrix multiplications, plus all individual unshifted entries. For each chart the two row-major square mixing matrices were drawn successively with Python’s random generator, using seed `prime-section-compression/v1` followed by the decimal modulus, chart index starting at zero and degree, separated by slashes. The selected degrees were 5 on six inputs, 7 on seven, 11 on one and 19 on two. On the same chart schedule the adaptive section split 16/16 in 3.14 CPU seconds, and the fixed degree-five section split 12/16 in 1.22 CPU seconds. All guards were units. The single chart \(c=1\) split 16 and ten respectively. Independent native reconstruction verified 352 projected and 338 unshifted-entry gcds. The tested moduli had 14 to 16 bits. A retrospective work-matched check on the four differing cases rebuilt the degree-five matrix at \(c=1\), then applied 256 fresh projections per input. All four split within their individual adaptive CPU allowances. The same random projections of the identity matrix also split all four. At these small primes a projection itself can produce a proper gcd. The constructor selected the degree on the large panel without evaluating the high coefficient there.

An integer Smith calculation then tested the actual ranks on exactly these 16 moduli, using the rational matrix or its doubled quadratic regular representation as appropriate. Across the four charts the adaptive rank test split \(5,16,16,16\) inputs and fixed degree five split \(1,10,10,10\). Combining rank tests across charts gave 16/16 and 10/16. The unshifted individual entries added two fixed-degree splits. The identity matrix always has unit Smith factors. Independent Gaussian elimination verified all 256 native ranks. Total measured chart CPU times were 3.25 seconds adaptive and 1.24 seconds fixed. This distinguishes a genuine difference in the ranks of the acquired matrices from the additional factors found by random projections.

A scalar control used the same selected discriminant \(\Delta=(-1)^{(d-1)/2}d\). It started the Lucas trace at \(2(x^2+\Delta)/(x^2-\Delta)\) for \(x=2,3\), checked the denominators by gcd, then tested the targets \(\pm2\) along the three starting powers \(1,N-1,N+1\), multiplying successively by each maximal prime power at most 256. It split 15/16 holdout moduli in 0.017 CPU seconds. On the three large panels it found no proper divisor in 18,480 gcd comparisons per panel. Both short coefficient scans split all 16 holdout inputs and zero of 28 in each large panel. At the selected degree they tested the gcd of each \(B_m(c)\), \(1\le m\le H\), and of \(\det M_h(c)\) at powers of two with \(gh\le H\). The settings were \((c,H)=(1,4096)\) and \((\lfloor\sqrt N\rfloor,256)\). The rank certificate at height \(N\) still requires high coefficients.

For either chart, even testing every height \(gh\le H\) for unequal ranks has vanishing incidence when \(H=T^{o(1)}\) and the distinct primes are sampled uniformly in \([T,2T]\). Fix the finite degree menu above. At \(c=1\), expansion of \(G_c\) gives
\[
 B_m(1)=\sum_{j=0}^{\lfloor m/d\rfloor}4^{-j}\binom{2j}{j}\binom{m+g}{dj+g}.
\]
Clearing the power of four gives a positive integer of \(O_d(H)\) bits for each coefficient. For each matrix of positive rational rank, clear the denominators of one nonzero minor of maximal order. Its numerator also has \(O_d(H)\) bits by the determinant expansion. A rank drop at an odd prime forces that prime to divide this integer. The product of all witnesses and coefficient numerators has \(O_d(H^2)\) bits, hence at most \(O_d(H^2/\log T)\) prime divisors in the dyad. The prime number theorem gives incidence \(O_d(H^2/T)\) for either factor.

At \(c=\lfloor\sqrt{pq}\rfloor\), fix either prime \(p\). Each residue of \(c\bmod p\) has boundedly many integer representatives in the dyad, and each representative permits \(O(1)\) integers \(q\) by squaring the defining floor inequalities. For \(H+g<T\), the leading coefficients \(\binom{m+g}{g}\) and \(h^{g(g+1)/2}\) proved above are units modulo \(p\). The coefficient and full determinant polynomials together have \(O_d(H^2)\) roots counted across all tests. A rank discrepancy forces a determinant zero at one prime. Counting prime partners gives incidence \(O_d(H^2\log T/T)\), also after a union bound over the fixed menu. These bounds concern the two short scans. At height \(N\), the degree-five and degree-seven unshifted rows in the table require at most five gcds with \(\binom{2e}{e}\); obtaining those values at challenge size remains open.

### Two elliptic sources with a prescribed Cartier column

A second construction selects a local difference from \(N\). Take the first good class-number-one CM model \(E:y^2=f(u)=u^3+au+b\) in the discriminant order \(-4,-3,-7,-8,-11,-19,-43,-67,-163\) with Jacobi symbol \((\delta/N)=-1\). The corresponding rational \(j\)-invariants are \(1728\), \(0\), \(-3375\), \(8000\), \(-32768\), \(-884736\), \(-884736000\), \(-147197952000\) and \(-262537412640768000\). For the first two take \((a,b)=(-1,0),(0,1)\). For the others put \(z=j/(1728-j)\) and \((a,b)=(3z,2z)\). At a prime dividing a model denominator or discriminant, a gcd tests for a factor. For good primes greater than three the CM splitting criterion makes \(E\) supersingular at one factor \(r\) and ordinary at the other \(s\). Choose \(x_0\) with \(d=f(x_0)\) a unit. On the twist \(f_d(u)=u^3+d^2au+d^3b\), the point \(R=(u_0,y_0)=(dx_0,d^2)\) has tangent slope \(m=(3x_0^2+a)/2\). Write \(2R=(A,Y)=(m^2-2u_0,m(u_0-A)-y_0)\) and guard \(Y\) for invertibility.

At a root \(\alpha\) of \(f_d\), division of \(f_d(u)\) by \(u-\alpha\) gives \((m-y_0/(u_0-\alpha))^2=A-\alpha\). The monic cubic norm has the following expansion.
\[
 h(X)=\operatorname{Norm}\bigl(X-m+y_0/(u_0-\alpha)\bigr)
     =X^3-mX^2+(u_0-A)X-Y .
\]
Indeed the norm equals \((X-m)^3 f_d(u_0+y_0/(X-m))/y_0^2\), a polynomial identity by Taylor expansion. Thus \(h(X)h(-X)=f_d(A-X^2)\). Choose a unit \(b_0\) with \(h(1/b_0)h(-1/b_0)\) a unit. The constructed quartics and their normalized product are
\[
 L_\pm(X)=(1-b_0 X)h(\pm X)/(-Y),\qquad
 H(X)=L_+(X)L_-(X)/(1-b_0 X)^2=f_d(A-X^2)/Y^2 .
\]
The constructor tests the cubic discriminant, the resultant of the two cubics and the fourth branch points. Proper failed-unit gcds give factors. The quotient \(v^2=H(X)\) has two elliptic maps with \(u=A-X^2\). They take \(y'=Yv\) on \(y'^2=f_d(u)\) and \(w=YXv\) on \(w^2=(A-u)f_d(u)\). Their pullbacks span complementary differential eigenspaces for \(X\mapsto-X\). The quotient maps and their duals give a product isogeny of degree a power of two, so their elliptic \(p\)-ranks add in odd characteristic.

The differential from the selected elliptic curve is proportional to \(X\,dX/v=U\,dU/\sqrt{H_c}\). In the matrix convention above its column is exactly
\[
 \bigl(C_t(1,2),C_t(2,2)\bigr)=(0,a_t(E_d)\bmod t)
\]
at either native prime \(t\), where \(a_t=t+1-\#E_d(\mathbb F_t)\). At \(c=0\) evenness gives the first zero. In the second entry the coefficient of \(X^{2t-2}\) selects the degree-\((t-1)\) term of \(f_d^{(t-1)/2}\) because the higher candidate binomials \(\binom{j}{t-1}\) vanish modulo \(t\). The normalization \(Y^{t-1}\) is one. Naturality of Cartier under the displayed differential change preserves this column. Consequently \(B_{tj-2}=a_t B_{j-2}^{\,t}\) for \(j\ge2\). At the supersingular prime \(B_{N-2}=0\). At the ordinary prime its survivor \(B_{r-2}\) has leading coefficient \(\binom r2\), nonzero for distinct odd primes in one dyadic interval. At arbitrary ratios with \(r\equiv1\bmod s\), the additional index \(2N-2\) has survivor leading coefficient \(\binom{2r}2\equiv1\bmod s\). This is a polynomial nonvanishing statement on the ordinary side. It holds for every reduction type of the complementary elliptic quotient. The normalized sextic can also be formed directly from \(E_d\) and \(2R\) to obtain exactly the same coefficient.

Full ordinary source curves occur frequently under uniform public choices. The fourth branch abscissa \(A/d\) is the elliptic duplication map in \(x_0\), of degree four. The complementary quotient's \(j\)-invariant is a degree-at-most-six nonconstant rational function of this abscissa. Each source likewise has \(j\) of degree at most six in its fourth branch \(1/b_0\). The number of supersingular \(j\)'s in \(\mathbb F_t\) is \(O(\sqrt{t}\log t)\). Thus the two source curves and the complementary quotient are ordinary at both primes with conditional probability \(1-O(\log r/\sqrt r+\log s/\sqrt s)\), including the bounded-degree guard losses. [R. Schoof, Counting points on elliptic curves over finite fields](https://www.numdam.org/article/JTNB_1995__7_1_219_0.pdf)

For the public choices of \(x_0,b_0\), the same SHAKE256 rule uses tags \(\texttt{cm/tensor/anchor/}i\) and \(\texttt{cm/tensor/pole/}i\), starting at \(i=0\). All 84 large inputs passed the first pair without a setup factor. The 28 historical ARSE and 28 independent size-matched controls each had both source quartics ordinary at both primes, an ordinary complementary quotient, and genus-two ranks one and two. Independent PARI arithmetic verified 392 witnesses \([t+1]T\ne O\) of ordinary reduction at these primes. On the 28 hard challenges the public CM choice certifies the difference in the specified column. The two full ranks there remain ungraded. None of the three large panels supplied a numerical high coefficient in this experiment. Among 40 small controls, 14 returned a setup gcd and 26 produced smooth curves. All 26 had different native ranks, including 12 with both source curves ordinary at both primes. At \(1763=41\cdot43\) the increasing coefficient vectors of the sources were \((1,380,677,425,534)\) and \((1,465,448,1522,1229)\). The source traces at 41 were \(2,-6\), with quotient traces \(-10,-10\). At 43 they were \(-8,-8\), with quotient traces \(0,8\). This gives ranks two and one.

## An integral lattice for three or more shifted copies

Let \(P_1,\ldots,P_k\) be monic polynomials of positive degree, for instance the fibers \(R(x_j,Z)\). Put \(A=\mathbb Z[Z]/P_1\), with basis \(1,Z,\ldots,Z^{e-1}\) for \(e=\deg P_1\). Form the integer lattice \(I\subset\mathbb Z^e\) generated by the coefficient vectors of
\[
                   Z^iP_j\bmod P_1,\qquad 0\le i<e,\quad 2\le j\le k .
\]
The lattice is the additive group of the ideal these polynomials generate in \(A\). Its quotient as an abelian group has free rank \(t=\deg\gcd_{\mathbb Q[Z]}(P_1,\ldots,P_k)\), since division by the monic \(P_1\) commutes with extension to \(\mathbb Q\). Let \(a_1\mid\cdots\mid a_{e-t}\) be the positive Smith invariant factors of the lattice matrix, retaining factors equal to one.

If the \(P_j\) have a common **monic** divisor of degree \(u>t\) modulo \(M\), then \(M\) divides each of the largest \(u-t\) invariant factors. In particular a single shared residue suffices when \(t=0\). Indeed for \(\ell^v\parallel M\) the quotient maps onto a free \(\mathbb Z/\ell^v\)-module of rank \(u\) by reduction modulo the common divisor. Reduce the source modulo \(\ell^v\) and multiply both sides by \(\ell^{v-1}\). Each free summand and each invariant factor divisible by \(\ell^v\) contributes one dimension over \(\mathbb F_\ell\). At least \(u-t\) invariant factors must therefore be divisible by \(\ell^v\). The factors are nested, so the same final positions work at every prime. The proof also allows locally different divisors of degrees at least \(u\) at each prime power of \(M\). Counting distinct root residues over a nonfield alone does not establish that their linear factors divide jointly. Smith and Hermite forms have polynomial bit algorithms. [R. Kannan and A. Bachem, *Polynomial Algorithms for Computing the Smith and Hermite Normal Forms of an Integer Matrix*](https://doi.org/10.1137/0208040)

Here is a case with three translates of the very same polynomial. Set \(S=\{0,2,13\}\), \(P(Z)=\prod_{w\in S}(Z-w)\), and use \(P(Z-s)\) for \(s\in S\). Over the integers the three root lists are \(\{0,2,13\},\{2,4,15\},\{13,15,26\}\). Every pair shares a root, while the triple has none. The triple intersection of the listed residues is also empty modulo \(22\). Nevertheless both \(2\) and \(13\) make all three *polynomials* zero modulo \(22\). For example the third polynomial at \(2\) has a factor divisible by \(11\) and another divisible by \(2\). With the unshifted polynomial first, the three Smith factors are \(3,6,102960\). For the illustrative input \(n=667\), the computation on the supplied translates gives \(\gcd(2^{102960}-1,667)=23\). The effective gain in this example is one monic linear factor modulo \(22\). All pairwise resultants vanish over the integers. Choosing these shifts uses the example's target modulus.

## Computing the lattice for binary repetition counts

A shifted tensor can present exponentially many parameters even when its factors are specified by small lists. Fix a monic \(P\) of degree \(e\) and a list of finite nonempty integer sets \(A_i\). Its permitted shifts are the sums obtained by choosing \(m_i\) elements independently with repetition from each \(A_i\) and adding a supplied offset. The multiplicities \(m_i\ge 0\) are binary. The joint lattice for the entire support is computable in time polynomial in \(e\), the written input sizes and the coefficient heights in bits, independently of the cardinality of the support.

Write \(\tau_a P(Z)=P(Z-a)\). Begin with the integral span \(L\) of the coefficient vector of \(P\) in degree at most \(e\). For each set \(A_i\), choose \(a_i\in A_i\), accumulate \(m_i a_i\) in the common offset, and center the set by subtracting \(a_i\). For a centered set \(D\), replace the current lattice by the lattice sum
\[
 L\ \longmapsto\ \sum_{h\in D}\tau_h L
 =\operatorname{span}_{\mathbb Z}\{\tau_h W:h\in D,\ W\in L\},
\]
and repeat this replacement \(\min(e,m_i)\) times, using a column Hermite basis after each step. The single-operator shortcut \(W\mapsto\sum_{h\in D}\tau_h W\) is insufficient: it keeps only one linear combination of the translates. For example, with \(e=2\), \(P=Z^2+Z-3\), \(A_1=\{0,1,3\}\) and \(m_1=1\), the exact span of \(P(Z),P(Z-1),P(Z-3)\) has rank \(3\), while the single sum has rank \(1\). Indeed \(\tau_h-1\) lowers degree. After \(r\) replacements the lattice is the sum of the images of the starting lattice under all compositions of \(r\) translation operators from \(D\), and since \(0\in D\) shorter products pad to length \(r\). Expanding any product of \(m_i\) translations as a product of \(1+(\tau_h-1)\) leaves only terms with at most \(e\) differences; each retained operator term is an integral combination of compositions of at most \(e\) translation operators. Hence the expansion places every \(m_i\)-fold translate in the lattice sum after \(\min(e,m_i)\) replacements, and padding with \(0\) gives the reverse inclusion. Finally translate by the total offset. The resulting lattice is the exact integral span of the polynomials at all permitted shifts.

Each intermediate lattice has a generating set of true translates of bit height polynomial in the written data and \(e\). Indeed the shift magnitude is bounded by the sum of the absolute offset and \(2\sum_i m_i\max_{a\in A_i}|a|\) at the centered stages. Expanding a translate with the binomial formula bounds its coefficient bit lengths. Hermite basis entries have bit lengths polynomial in that bound and the dimension, by the bounds on minors. Thus the basis updates charge polynomial bit work throughout. The update acts on the at most \(e+1\) Hermite basis vectors, so its cost is polynomial in \(|D|\), \(e\) and the bit heights; the listed sets \(A_i\) are part of the written input. Select one permitted shift by always choosing the anchor. Use the corresponding monic polynomial for \(P_1\), reduce the final basis modulo \(P_1\), and multiply those reductions by the first \(e\) powers of \(Z\) as above. This computes the simultaneous quotient for all words without enumerating them. Word multiplicities or probabilities enter a different calculation.

There is a concrete saturation test. If \(m_i\ge e\) for one set with at least two distinct elements, then for each difference \(h\) of elements of this set the support contains a full length-\(e+1\) arithmetic progression of shifts at spacing \(h\), by fixing the other choices. The \(e\)-th difference of the corresponding monic translates is the constant \((-h)^e e!\). It belongs to the joint ideal. Writing \(g\) for the positive gcd of internal differences, the quotient is annihilated by \(e!\,g^e\). In particular consecutive shifts at fixed degree cannot produce a prime in its torsion greater than \(e\) once this repetition count is reached. This statement concerns simultaneous vanishing over the full support. A concentration on a selected proper subset need not satisfy the simultaneous equations.

## General integral twists and a selected class of words

Let \(v\in\mathbb Z^D\) and let a finite alphabet act by supplied integral \(D\)-by-\(D\) matrices. Assume the alphabet contains the identity. For binary \(m\) the exact integer span of the endpoint vectors of all words of length \(m\) is computable in time polynomial in the written data and \(\log(2+m)\). The transformations may be noncommuting. This calculation uses the polynomial-time theory of integer-linear invariants of matrix orbits. We give the stopping bound for a prescribed finite word length. [E. Lefaucheux, J. Ouaknine, D. Purser and J. Worrell, *Porous invariants for linear systems*, Theorem 10](https://doi.org/10.1007/s10703-024-00444-3)

Start at \(\mathbb Z v\) and at each step take a Hermite basis of the sum of all letter images of the current lattice. The identity makes the sequence ascending. The rational span stabilizes after at most \(D\) steps, since equality of successive rational spans makes that subspace invariant under all letters. If \(m\) is reached earlier, stop there. Otherwise let \(s\) be the stabilized rank and choose \(s\) independent vectors from words of length at most \(D\). The lattice they span in the saturation of this rational subspace has finite index bounded by the absolute value of any nonzero \(s\)-row minor of these vectors. For \(\|v\|_\infty\le 2^h\) and matrix entries of absolute value at most \(2^g\), the vectors have norm at most \(2^h(D2^g)^D\). The logarithm of the index is polynomial in \(D,h,g\). Every further strict inclusion reduces the remaining saturation index by a factor of at least two. Equality of successive lattices makes the lattice invariant. This bounds the number of actual iterations. Even a literal word of this bounded length has polynomial coefficient bit sizes, so all Hermite computations have polynomial bit cost. The zero vector gives the zero lattice immediately.

A finite automaton can specify which words to retain. Use a direct sum of one vector space per state, start in a single state, and send each letter and its coefficient-vector action to the corresponding destination state. Each word stays in a single state, so projecting onto the accepting states and adding their coefficient vectors gives exactly the desired span. The idle letter must fix the state and vector. In particular a shell indexed by a running score modulo \(J\) costs dimension \(JD\). A small finite-state description is charged in full. There is also an exact-length version without an idle letter when a supplied word of positively bounded length \(b_0\) acts as the identity, including on the state register when used. Apply the preceding proof in blocks of \(b_0\) letters and append the remaining \(m\bmod b_0\) steps. A block update takes \(b_0\) ordinary span updates. Its effective matrix entry bit bound grows by at most a polynomial in \(b_0,D,g\), and the procedure charges the numerical length \(b_0\). A letter and its inverse give a two-letter example.

For polynomial mode families the matrices may, for example, act on binary forms of fixed degree \(e\) by integral linear substitutions in the two homogeneous variables. After dehomogenizing, one known monic member is sufficient to apply the simultaneous quotient construction. Other members may have smaller affine degree or nonunit leading coefficient. The operation measures a simultaneous algebraic relation on the chosen words. A signed tensor contraction or the probability of that class under a physical sampling law requires additional information about the coefficients.

## Using a concentrated fiber

Assume \(\gcd_{\mathbb Q[Z]}(R_0,\ldots,R_d)=1\). Compute polynomials \(A_i\in\mathbb Z[Z]\) and a nonzero integer \(C_0\) with
\[
                   \sum_i A_i(Z)R_i(Z)=C_0 .
\]
One may run the extended rational polynomial gcd and clear denominators, or solve directly for the coefficients of a Bézout identity. Successively combining at most \(d+1\) degree-\(e\) polynomials gives a degree bound \((d+1)e\) on its multipliers. Linear algebra over the rationals and the determinant bound for integer matrices give polynomial bit cost in the expanded data. The identity can be verified by multiplication.

Let \(X,Y\) be integer-valued random variables. For one fixed residue \(b\bmod M\), suppose
\[
      \Pr[F(X,Y)=0,\ H(X,Y)=b\bmod M]\ \ge\ \eta>0 ,
\]
where both equations are taken modulo \(M\). The dependence between \(X\) and \(Y\) is unrestricted. There are two distinct sufficient hypotheses on \(X\).

**A sampler for ordinary integer parameters.** Suppose \(d\ge1\), independent draws from the marginal law of \(X\) are available, and \(\max_j\Pr[X=j]\le\eta/(2d)\). Draw \(\lceil4(d+1)/\eta\rceil\) times. Form the integer \(V\) given by the product of the positive pairwise differences among the sorted *distinct* values drawn, using one for an empty product. With probability at least \(1/2\), \(M\mid C_0 V\). Indeed, couple the draws to independent full observations. After at most \(d\) distinct successful parameter values have been seen, a new successful value has probability at least \(\eta/2\). The expected waiting time for \(d+1\) distinct successful values is at most \(2(d+1)/\eta\). Markov's inequality gives the stated probability. Their evaluation matrix in degrees \(0,\ldots,d\) annihilates the coefficient vector \((R_i(b))\) modulo \(M\). Its Vandermonde determinant divides \(V\), so the adjugate gives \(M\mid V R_i(b)\) for every \(i\). The integer Bézout identity finishes the argument. The procedure observes neither \(Y\) nor the successes. With \(T\) probes of at most \(h\) bits, \(V\) has \(O((h+1)T^2)\) bits. This also gives a deterministic version when a supplied list is guaranteed to contain \(d+1\) distinct successful parameters.

**Dispersion in residue classes.** Alternatively suppose for each \(\ell^k\mid M\) and all \(u\) the marginal mass of \(X=u\bmod\ell^k\) is at most \(\ell^{-k}+\eta/(2d)\). For example a uniform interval of at least \(2d/\eta\) successive integers has this property for every prime power. For \(B=\lfloor 2d/\eta\rfloor\) we then have
\[
                  M\mid C_0\,\operatorname{lcm}(1,\ldots,B)^d .
\]
This public integer requires no observations. To prove the claim, take \(\ell^a\parallel M\) and let \(v\) be the least valuation of a coefficient \(R_i(b)\). The Bézout identity gives \(v\le v_\ell(C_0)\). If \(v<a\), put \(k=\lceil(a-v)/d\rceil\). The reduced polynomial \(R(X,b)/\ell^v\) has a coefficient prime to \(\ell\). Its roots modulo \(\ell^{a-v}\) meet at most \(d\) classes modulo \(\ell^k\). Otherwise interpolate at \(d+1\) such roots from distinct classes. Each Lagrange denominator has valuation at most \(d(k-1)<a-v\), so every coefficient of the interpolation has positive valuation, a contradiction. The mass hypothesis now gives \(\eta\le d(\ell^{-k}+\eta/(2d))\), hence \(\ell^k\le B\). This pays the missing exponent \(a-v\). When \(d=0\), one successful point suffices to give \(M\mid C_0\) directly under the same Bézout hypothesis. If only the dispersion assumption modulo primes is available, the same argument over the residue fields gives the weaker completion with exponent \(\lceil\log_2(n+1)\rceil\) in place of \(d\).

The ordinary sampler can succeed when the dispersion condition fails completely. Conversely the second bound needs no way to sample the marginal. The common-value condition in both arguments concerns one residue \(b\) over the whole successful population. For \(F=Y^2-X^2,\ H=Y-X\), the entire branch \(Y=X\) has \(H=0\) over the integers. In this case all \(R_i\) have the common factor \(Z\), so the nonzero Bézout certificate does not exist. Several public equations for the same fixed residue may be used together if their combined coefficient polynomials admit an integer Bézout identity. The bit bounds here charge the numerical degrees and bit lengths of the expanded data.

## Coverage of fixed polynomials in the input

There is a limit on using a menu of fixed low-degree polynomial order multiples to supply the missing fiber for every input. For each large \(X\), predeclare at most \(\exp(O(Q))\) nonzero integer polynomials \(P\) of bounded degree and coefficient bit lengths \(O(\log X)\), where \(Q=(\log X)^{1/4}(\log\log X)^{3/4}\). Allow any input-dependent choice among the menu, either sign, and any positive multiplier supported on primes \(\le B\), where \(2\le B\le\exp(O(Q))\). Among pairs of distinct primes \(p,q\in[X,2X]\), the fraction for which \(p-1\) or \(p+1\) divides such a nonzero product \(P(pq)E\) tends to zero. The same conclusion holds when either operand is allowed to be the shifted prime.

Here is a count. Put \(Y=X^{1/3}\) and \(B_0=\max(8,B)\). For either sign, first discard the \(p\) for which the \(B_0\)-smooth part of \(p\pm1\) exceeds \(Y\). Their number, even counting integer \(p\), is at most
\[
   3X\sum_{\substack{s>Y\\s\ {\rm smooth}}}\frac1s
   \le 3X\exp\!\left(-\frac{\log X}{3\log B_0}+O(\log B_0)\right).
\]
Indeed take the moment \(1/\log B_0\) and expand the Euler product. The sum of its logarithms is \(O(\log B_0)\) since \(\ell^{1/\log B_0}\le {\rm e}\) and the finitely many small primes have uniformly bounded factors. This discard is common to the whole menu. For a remaining \(p\), write \(p\pm1=sd\) with \(s\le Y\) smooth and \(d\) coprime to all primes at most \(B_0\). If the order divides \(P(n)E\), then \(d\) divides \(P(\mp q)\), since \(p=\mp1\bmod d\). For fixed \(q,P\) with nonzero evaluation there are at most \(Y\,\tau(|P(\mp q)|)\) possible \(p\). The evaluation has size \(X^{O(1)}\), and its number of divisors is \(X^{o(1)}\) uniformly. For instance separate prime divisors at \(\sqrt{\log X}\). The small bases contribute \(\exp(O(\sqrt{\log X}\log\log X))\); the remaining exponents sum to \(O(\log X/\log\log X)\). Each polynomial has only boundedly many exceptional \(q\) at which its evaluation vanishes. Summing these counts and dividing by the \(\gg X^2/\log^2 X\) ordered distinct prime pairs proves the assertion.

In particular this coverage calculation applies when the curve calculation explicitly produces a fixed low-degree \(C_0=P(n)\) from such a menu and uses the small-prime completion. The sampled Vandermonde can depend on arithmetic data outside that menu. An all-input result at \(L_n[1/4,O(1)]\) would require a construction of an appropriate public family and, where used, a sampler with a proved fiber probability \(\eta\ge1/L_n[1/4,O(1)]\), all within the same cost. That construction remains open.

This also gives a test for fixed-dimensional matrix constructions. Suppose the initial coefficient vector and each twist matrix have entries that are polynomials in \(n\) from a predeclared family with bounded degrees and \(O(\log X)\)-bit coefficients. Fix the dimensions, keep an idle letter, and allow at most \(\exp(O(Q))\) choices of complete systems and letters per system. Include in every joint ideal a monic base polynomial whose coefficients obey the same polynomial-in-\(n\) bounds and whose degree in \(Z\) is fixed. For any binary length, the rational span on a given input has a basis among words of length at most \(D\) (or the length itself, if shorter). Multiplying their polynomial images by \(1,Z,\ldots,Z^{e-1}\) and reducing by the monic base therefore also spans the joint ideal rationally. Their columns belong to the integer ideal. Hence its largest positive Smith factor divides any nonzero minor of maximal rank chosen among these columns. This follows by putting the full ideal lattice in Smith form, in which every maximal minor of columns in the lattice is a multiple of the product of its positive invariants. All candidate short-word minors are fixed polynomials in \(n\) of bounded degree and the required height. Only \(\exp(O(Q))\) candidates arise, because the dimensions are fixed. The coverage bound thus applies even if the algorithm chooses the length and the nonzero minor on each input. The same reasoning works with a fixed automaton satisfying the idle condition by using the enlarged fixed dimension and projecting its short words. Growing degrees or dimensions, and twists obtained from other arithmetic operations on \(n\), remain open possibilities.

## Reproducible finite checks

The pair test used all \(64^2\) ordered parameter pairs in \(0,\ldots,63\) to compare the integer Sylvester determinant with its factored expression for \(F=Y^2-X,\ H=X+Y\). For moduli \(2,\ldots,48\), enumeration of the ordinates graded 712 shared-value pairs with nonzero determinant, 197 ordinary-zero pairs and 12,739 successful triples against the Vandermonde divisibility. A separate check evaluated six explicit curve families at both neighbor orders of each of ten small primes from 3 through 31. It graded 1,896 fixed-residue populations, including 809 empty events, against the integer completion and included examples violating the constant-fiber, dispersion and Bézout hypotheses.

For the three-translate example the columns \(Z^iP(Z-s)\bmod P(Z)\) in order \(s=2,13\), \(i=0,1,2\), give the matrix
\[
 \begin{pmatrix}
 -120&0&0&-5070&0&0\\
 72&36&468&897&-4056&-8112\\
 -6&-18&-234&-39&312&624
 \end{pmatrix}.
\]
The gcds of minors of orders \(1,2,3\) are \(3,18,1853280\), giving the stated Smith factors. The lattice-sum iteration above was checked against explicit Hermite bases for degrees \(1,\ldots,4\), coefficients \(4j-3\) at powers \(0\le j<e\) and a monic leading term. Take first palettes \((2,3,5),(-3,1),(4)\), second palette \((-2,4)\), and repetition counts \(0,\ldots,6\) and \(0,\ldots,3\). All 336 spans agreed; the single-operator shortcut fails on the rank-\(3\) example above. Twelve further cases used repetitions \(2^{80}+13,3^{51}\) with an independently enumerated degree-truncated reference and the full base translation. These finite computations check the algebra and the examples. The balanced-prime coverage conclusion follows from the counting proof.
