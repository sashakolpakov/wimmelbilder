# Elliptic group orders from one address and a polynomial root test

Let \(n\) be odd. A seed address \(x_0\) has \(x_0,x_0+1,x_0+2\) all units. A sampler at this seed returns an address \(x\bmod n\) whose three consecutive units have the same local square classes as the seed. Suppose that for a fraction \(\gamma\) of seed parameters its address law is uniform on **all** such addresses. A reading of the mean of the following bit to \(12(L+1)\) fractional bits, for \(L=\lceil\log_2(2n)\rceil\), gives a factoring reduction with expected \(O(1/\gamma)\) attempts per split. The bit uses a single ordinary draw, the seed address, and public randomness. The reading holds the seed and one public choice \(c\) fixed. The degree-six test below gives a multiple of a local order. A degree-24 test at the end recovers the full curve order from one reading with the seed fixed. Both tests take polynomial expected work per draw.

For two sufficiently large prime bases with one split and the other inert in \(\mathbb Q(i)\), the rational conic source supplies \(\gamma\gg1/(1+\log n)\) for arbitrary exponents and unequal sizes. The same bound holds for up to three inert bases. The reduction applies to any number of prime bases when the source and its accuracy guarantee hold on every composite reached. Computing the probability at this precision remains an extra operation. [Mixed-prime construction](three-integer-sections-for-mixed-prime-witness-addresses.md) · [Three inert bases](three-elliptic-sections-at-three-inert-prime-bases.md)

## The local count

Strip primes through 257, test primality and handle perfect powers by exact roots. At a residual composite take \(t=x_0+1,\ d=t^3-t\). The curve \(E_d:Y^2=X^3-d^2X\) has good reduction at every base, and the seed point is \(P=(dt,d^2)\). At a prime base \(v\), put \(g_v=\#E_d(\mathbb F_v)\). The coset \(P+2E_d(\mathbb F_v)\) has size \(g_v/4\). Its intersection with the four rational two-torsion points, including infinity, is empty or a coset of a subgroup of that torsion. Denote its size by \(c_v\in\{0,1,2,4\}\). Each admissible reduced address has exactly two ordinate lifts among the remaining points, so the number of reduced addresses is
\[
                    D_v=(g_v/4-c_v)/2,\qquad g_v=8D_v+4c_v.          \tag{1}
\]
All \(v^{e-1}\) lifts of each address to \(v^e\parallel n\) remain admissible, since unit square classes are determined by reduction at an odd prime. Let \(R=\prod_{v^e\parallel n}v^{e-1}\) and \(m=\omega(n)\). The full number of addresses is \(N_0=R\prod_vD_v\in[1,n]\), with products over distinct bases. At a full-uniform seed the reductions of the fresh address are independent and uniform on their local sets. [Address coset and square-class correspondence](exact-elliptic-orbits-of-a-three-square-class-witness.md)

## A positive root test

Choose \(c\) uniformly from \(\{0,1,2,4\}\) once per attempt. On a fresh address compute
\[
                  g=\gcd(n,(x-x_0)^L\bmod n),\qquad f_j(Z)=\prod_{h=1}^j(Z-h).
\]
The saturated gcd \(g\) contains the whole prime powers at precisely those bases where \(x\equiv x_0\pmod v\). Draw \(z\) uniformly modulo \(n\) and test both congruences
\[
                       f_2(z)=0\pmod{n/g},\qquad f_{2+c}(z)=0\pmod g.       \tag{2}
\]
A congruence modulo one always holds. Since all bases exceed six, the roots \(1,\ldots,j\) are distinct modulo every base for \(j\le6\). At most one factor \(z-h\) can be a nonunit at each base, so the roots over a whole prime power are exactly the same \(j\) named residues. Thus at a site \(v^e\parallel n\) there are two choices of \(z\bmod v^e\) at a nonmatching address and \(2+c\) choices at a matching address. The latter occurs with probability \(1/D_v\) on a full-uniform seed. CRT gives the identity
\[
                         B_c=\Pr[(2)]=\frac1n\prod_v(2+c/D_v).            \tag{3}
\]
The algorithm uses only gcds, modular powering and written polynomials of degree at most six for this test.

Put \(\theta=2^{-4(L+1)}\). With probability \(1-\theta\), output the bit \(\mathbf1\{x=x_0\}\). With probability \(\theta\), output the test (2). Its mean on a full-uniform seed is
\[
                          F=(1-\theta)/N_0+\theta B_c.                    \tag{4}
\]
This bit costs polynomial expected work. It uses the ordinary address after its usual goodness test. It requires no group indices, roots or repeat of a previously sampled random address.

## Decoding a local order multiple

Suppose \(|\widehat F-F|\le\delta=2^{-12(L+1)}\). On a full-uniform seed the nearest integer to \((1-\theta)/\widehat F\) is \(N_0\). Indeed the error is at most \(N_0^2(\theta+\delta)/(1-\theta-N_0\delta)<1/2\), using \(N_0\le n<2^L\). Next round
\[
                  (8^Ln/\theta)\bigl(N_0\widehat F-(1-\theta)\bigr).
\]
The error is at most \(8^Ln^2\delta/\theta<1/2\). The integer obtained is
\[
          H=8^L nN_0 B_c=8^L R\prod_v(2D_v+c)
             =R\,2^m8^{L-m}\prod_v(8D_v+4c).                         \tag{5}
\]
It is positive, at most \(8^Ln^2\), and has \(O(L)\) bits. For any fixed site \(v\), its local order \(g_v\) divides \(H\) whenever \(c=c_v\), an event of probability \(1/4\). The decoder needs neither \(m\) nor \(R\).

To split the input, choose an independent uniform seed parameter \(t'\bmod n\) with \(d'=t'^3-t'\) a unit. A nontrivial gcd in generating it already splits \(n\). Rejection costs polynomial expected work since the fraction \(\prod_{v\mid n}(1-3/v)\) is inverse-polynomial in \(L\): order the distinct primes increasingly and bound each \(v_i\ge i+3\). At a fixed site the probability of matching the original twist class is at least \(1/3\). In fact the number of parameters in a specified class is \((g_v-4)/2\) for its twist, among \(v-3\) available, and Hasse's bound suffices for \(v>257\). On a match, the point order at this site divides \(H\) if \(c=c_v\).

Fix any other site. Conditional on both new twist classes, the two point-order laws are independent and equal to those of uniform points off the rational two-torsion on the two corresponding twists. The following event has probability at least \(1/10\): the two point orders have different two-adic valuations. At the site with larger two-primary group exponent, demand a point of maximal two-primary order. At the other demand a point in twice the group. In full groups these have respective probabilities at least \(1/2\) and \(1/4\), and deleting the four two-torsion points still gives product greater than \(1/10\) by Hasse's bound. This estimate holds for every choice of the two twist classes, including the match just imposed. [The twist bijection and separation estimate](integer-index-collisions-on-one-elliptic-witness.md#why-a-fresh-seed-separates-two-bases)

Apply the doubling ladder to \([\operatorname{odd}(H)](d't',d'^2)\) on \(E_{d'}\). A division-polynomial gcd at each step detects the sites at infinity after reduction. Once enough doublings have been taken, at least the covered site is at infinity. If other sites are still finite this gives a proper gcd. If every site is covered, the two different two-adic point orders ensure a proper gcd at an earlier rung. \(O(L)\) doublings suffice by Hasse's bound. A proper gcd is a certificate even when it splits a prime power only partly. [The one-base coverage algorithm](integer-index-collisions-on-one-elliptic-witness.md)

Run one attempt per seed, with the choice of \(c\) independent of the seed. Outside the full-uniform event the formulas need not hold. Restart on a nonpositive reading, an out-of-bounds rounded count, or failure to verify a proper factor. All decoded integers can be capped at the displayed bounds. On a residual with two distinct bases the probability of a verified split per attempt is at least \(\gamma/120\), from full uniformity, the chosen \(c\), a matching twist, and conditional separation. The same argument uses any two fixed sites in a residual with more bases. Attempts are independent. The expected work per split is at most \(120/\gamma\) times the mean bounded attempt cost, including the reading. Recurse with primality and perfect-power reductions, requiring the source and its reading guarantee on each residual class reached.

## The address marginal after the small root test

On a promised two-base residual the address alone conditioned on (2) can already be sampled. Given the ordinary \(x\), the saturated gcd \(g\) reveals the number \(j\) of matching sites: it is zero, one or two according as \(g=1\), \(1<g<n\) or \(g=n\). The conditional hit probability given \(x\) is \(2^2(1+c/2)^j/n\), irrespective of the address law. Accept \(x\) with probability \((1+c/2)^{j-2}\) and retry on failure. This gives the exact conditional address marginal in at most nine trials in expectation. With a supplied count of three bases the identical construction costs at most 27 trials: a proper saturated gcd contains one or two bases, distinguished by testing whether it is a prime power. These samplers use the conditional weights up to a common factor.

Keeping the auxiliary word \(z\) from the same conditioned record is stronger. Conditional on \(x\) and a hit, its residues at the bases are independent, each uniform on a named root set of size between two and six containing 1. At any two different bases the event that just the first residue equals 1 has probability at least \(1/12\). Thus the joint conditioned record gives a verified factor by \(\gcd(z-1,n)\) with at least this probability, including on seeds whose unconditioned address support is smaller. Exact sampling of the conditional address alone does not evaluate its hit probability or generate this joint record.

## A fixed root test that gives the full curve order

The public choice of \(c\) can be eliminated by counting halves of four written points. The bit uses one fresh address and one independent uniform residue. On a full-uniform seed its mean determines \(\#E_d(\mathbb Z/n)\), including the formal factors at repeated primes.

Strip primes through \(80(L+1)+8\), with \(L=\lceil\log_2(2n)\rceil\), and retain the earlier notation \(P=(dt,d^2)\), \(D_v=(g_v/4-c_v)/2\), \(N_0=R\prod_{v\mid n}D_v\). For each \(T\in\{O,(0,0),(d,0),(-d,0)\}\) let \(A_T=X(P+T)\). These abscissas are computable by the torsion translation formula. At a nonzero \(T=(e,0)\) it gives \(A_T=e+\prod_{f\ne e}(e-f)/(X(P)-e)\), where \(f\) ranges over the other cubic roots. All denominators are units. At every residue prime \(P+T\) is finite with nonzero ordinate, since adding a two-torsion point preserves the complement of the two-torsion subgroup.

Use the monic quartic
\[
                 G_T(Z)=(Z^2+d^2)^2-4A_T Z(Z^2-d^2).
\]
Over an algebraic closure of each residue field its roots are exactly the four distinct abscissas of the points doubling to \(P+T\). Indeed the duplication formula is \(X(2U)=(X(U)^2+d^2)^2/[4X(U)(X(U)^2-d^2)]\). The four halves exist and are distinct since multiplication by two is separable of degree four. Two different halves cannot have the same abscissa, as opposite halves would make \(P+T\) its own negative. This accounts for all four roots; equivalently the cubic poles never satisfy the quartic. A rational root gives a rational half, since Frobenius preserves the target and fixes the abscissa of its unique signed half. The number of roots over \(\mathbb F_v\) is therefore four if \(P+T\in2E_d(\mathbb F_v)\) and zero otherwise. Each simple rational root lifts uniquely to \(v^e\). Summing over the four \(T\) gives \(4c_v\) roots with multiplicity across the four lists, because \(P+T\) is a double exactly when \(T\in P+2E_d(\mathbb F_v)\). This argument also applies when \(P\) has local order four.

Put \(B(Z)=\prod_{j=1}^8(Z-j)\). Start with \(B\) and adjoin the four quartics successively. For each new one choose an integer \(h_T\) such that \(G_T(Z+h_T)\) and the product already built have unit resultant modulo \(n\). The old degree is at most 20. At any one prime at most \(4\cdot20=80\) shifts can identify an old geometric root with a new one, by taking their pairwise differences. The candidates \(0,\ldots,80L\) are distinct modulo every remaining prime. There are at most \(L\) prime bases, so at least one candidate works simultaneously. Testing the fixed-degree resultants by gcd takes polynomial bit work. Write \(G=\prod_T G_T(Z+h_T)\). Thus \(BG\) has \(8+4c_v\) simple roots at \(v\), and \(B\) has eight.

Draw \(z\) uniformly modulo \(n\), independently of the fresh address \(x\). Test both congruences
\[
          B(z)G(z)=0,\qquad (x-x_0)^L B(z)=0\pmod n .
\]
At \(v^e\parallel n\), the second test is automatic if \(x=x_0\bmod v\) since \(e\le L\). Otherwise it requires \(B(z)=0\bmod v^e\). The local number of allowed residues of \(z\) is consequently \(8+4c_v\,\mathbf1_{\{x=x_0\bmod v\}}\). On a full-uniform seed the reduced addresses are independent across bases with respective hit probabilities \(1/D_v\). The mean \(A\) of this bit satisfies
\[
                nN_0 A
                 = R\prod_{v\mid n}(8D_v+4c_v)
                 = R\prod_{v\mid n}g_v
                 = \#E_d(\mathbb Z/n).
\]

With probability \(\theta=2^{-4(L+1)}\) use the root test and otherwise test \(x=x_0\bmod n\). Its mean is \(F=(1-\theta)/N_0+\theta A\). From \(|\widehat F-F|\le 2^{-12(L+1)}\) round \((1-\theta)/\widehat F\) to recover \(N_0\). Indeed its deviation is at most \(n^2(\theta+2^{-12(L+1)})/[1-\theta-n\,2^{-12(L+1)}]<1/2\). Next round \(n[N_0\widehat F-(1-\theta)]/\theta\) to the curve order; its error is at most \(n^2\,2^{-12(L+1)}/\theta<1/2\). The bit and its setup have polynomial cost even on seeds where the address law is different. Using the recovered order on a fresh matching twist gives the scalar factor test above.
