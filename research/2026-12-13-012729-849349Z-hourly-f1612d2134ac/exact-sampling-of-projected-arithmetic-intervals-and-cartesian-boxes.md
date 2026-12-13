# Exact sampling of projected arithmetic intervals and Cartesian boxes

Alexander Kolpakov — Thanksgiving 2026

For every odd composite \(n\), a randomized classical algorithm samples a site with weight \((\Pi1_B)^2\) for any Cartesian box \(B\) of arithmetic intervals, where \(\Pi\) removes the margins modulo each distinct prime divisor. The sampler returns the amplitude sign in expected time polynomial in the dimension and input bit length. On a single circle it also samples the product \((\Pi1_I)^2(\Pi1_J)^2\) at one site. Its expected cost is polynomial in \(\log n\) and the inverse of a public overlap parameter computable with two Euclidean floor sums. Two intervals of equal length \(2\le H\le n/2\) displaced by one common step have uniformly bounded inverse overlap. A prescribed projector value on a short family of centered steps recovers the factors of a distinct semiprime at absolute error strictly below \(1/(2n)\).

For a single physical coordinate, these margins have a divisor interpretation. The translate \((X-a)(X-a-1)\) has simple zeros at \(a,a+1\) and a double pole at infinity. At a residue field of odd characteristic \(r\), an integer array with margins \(M_i\) contributes \(M_i+M_{i-1}\) at each finite point \(i\). All coefficients vanish exactly when the margins do, since the cycle has odd length. For several coordinates the theorem below uses the full residue vector modulo each prime as one margin. If a separate one-dimensional projection is applied in each coordinate, independent draws give its product-box law.

## Prime margins and a retained proposal

Let \(\mathcal P\) be the distinct prime divisors of \(n\), \(s=|\mathcal P|\), and use normalized counting measure on \((\mathbb Z/n)^d\). The operator \(A_r\) averages over sites with a fixed residue vector modulo the prime \(r\), including when \(r^2\mid n\). Write \(A_0\) for the global average. The Chinese remainder theorem gives \(A_rA_{r'}=A_0\) for distinct prime bases, so the projections \(A_r-A_0\) are pairwise orthogonal and
\[
 \Pi f=f-\sum_{r\in\mathcal P} A_r f+(s-1)A_0 f .
\]
An interval consists of the sites \(a+vj\bmod n\), \(0\le j<H\), with \(\gcd(v,n)=1\) and \(0\le H\le n\). Unit affine changes preserve the margins, and complementing an indicator reverses its projected sign. An empty or full box has zero projection.

For a single interval of density \(\alpha=H/n\) with \(0<H<n\), put \(S=1_I-\alpha\) and \(V=\alpha(1-\alpha)\). At a residue modulo \(r\), the count of interval indices is either \(\lfloor H/r\rfloor\) or \(\lceil H/r\rceil\). If \(t=H\bmod r\), then
\[
 |A_r1_I-\alpha|\le r/n,\qquad
 \frac{\operatorname{Var}(A_r1_I)}{V}
  =\frac{t(r-t)}{H(n-H)}\le\eta_r:=\frac{r-1}{n-1}.
\]
For \(t>0\), concavity on \(H\equiv t\bmod r\) puts the minimum of \(H(n-H)\) at \(H=t\) or \(n-r+t\). The resulting ratios are \((r-t)/(n-t)\) and \(t/(n-r+t)\), each at most \(\eta_r\). For \(t=0\) the variance vanishes. Orthogonality gives the exact energy of the interval,
\[
 \|\Pi1_I\|_2^2= V-\frac1{n^2}\sum_{r\in\mathcal P}(H\bmod r)\bigl(r-(H\bmod r)\bigr).
\]
Each margin of \(\Pi1_I\) vanishes. Since \(nA_r1_I\) and \(nA_0 1_I\) are integer-valued, \(n\Pi1_I\) is an integer divisor relation.

At each cleared dyadic radius \(R\ge2\) the algorithm has trial-divided the remaining cofactor through \(R\) and stripped each discovered prime completely. Test for a remaining cofactor of one, a prime, or an exact power of a prime by testing integer roots through the cofactor's bit length and using polynomial-time primality testing. Until the factorization is complete, at least two distinct unknown primes exceed \(R\). The second largest prime base \(t\) then exceeds \(R\), and for each \(r\) the product of the other bases is at least \(3^{s-2}t\). Hence
\[
 \sum_{r\in\mathcal P}r/n\le s/(3^{s-2}t)\le 2/R .
\]
This bound includes the primes already found.

Both samplers below use a public proposal \(Q\), an unknown target \(P\), and increasing rational subprobabilities \(L_R(x)\le\min(P(x),Q(x))\). Draw one \(x\sim Q\) and one independent uniform binary ticket \(u\). Return the site at the first cleared radius with \(uQ(x)<L_R(x)\). By nesting, the total mass returned at \(x\) through that radius is exactly \(L_R(x)\). Binary comparisons use integer cross-multiplication. At a fixed site and cutoff, the probability of needing more than \(b\) binary digits is at most \(2^{1-b}\). Summing this bound over the \(O(\log n)\) cutoffs pays the precision cost even with a retained ticket.

At the deterministic stage of complete factor discovery, discard the original proposal and ticket. Write \(L\) for the last cleared subprobability, or zero if the factorization completed before any comparison. Draw \(z\sim P\) until accepted with probability \(1-L(z)/P(z)\). If \(\rho=1-\sum_x L(x)>0\), this branch has conditional output law \((P-L)/\rho\). Its mean \(1/\rho\) draws cost one target draw in unconditional expectation. Together the early and terminal branches return \(P\). Each application specifies how the terminal computes the normalization, draws \(P\), and returns its sign.

## Cartesian boxes in every dimension

Let \(B=\prod_{i=1}^d I_i\) have density \(0<\alpha=\prod_i\alpha_i<1\), where \(\alpha_i=|I_i|/n\). Write \(V=\alpha(1-\alpha)\). The goal is to sample \(P(x)=(\Pi1_B(x))^2/(n^d E)\), where \(E=\|\Pi1_B\|_2^2\). With \(b_i=A_r1_{I_i}\) in one coordinate, \(A_r1_B=\prod_i b_i\) and \(|b_i-\alpha_i|\le r/n\). Independence across coordinates and the variance estimate give

\[
 \mathbb E[(A_r1_B)^2]\le\alpha\prod_i[\alpha_i+\eta_r(1-\alpha_i)]
 \le\alpha[\alpha+\eta_r(1-\alpha)] .
\]
For the last inequality expand the product. Its terms of positive degree in \(\eta_r\) sum to at most \(\eta_r(1-\alpha)\). By orthogonality of centered margins,
\[
 E=\|\Pi1_B\|_2^2\ge V\left(1-\sum_r\frac{r-1}{n-1}\right)\ge V/2 .
\]
If there are two or more distinct primes, the last bound follows by merging factors via \((a-1)+(b-1)\le ab-1\) and then \(2[(a-1)+(b-1)]\le ab-1\) for \(a,b\ge3\). A single prime divisor gives \(n\ge r^2\).

For \(S=1_B-\alpha\), draw \(x\sim Q=S^2/(n^dV)\) by choosing a uniform site in \(B\) with probability \(1-\alpha\), and a uniform site in its complement with probability \(\alpha\). In the complement choose the first failing coordinate with weights \((1-\alpha_i)\prod_{j<i}\alpha_j\), then fill the conditioned and unrestricted coordinates uniformly. Telescoping the difference of the products \(\prod b_i-\prod\alpha_i\) gives \(\|\Pi1_B-S\|_\infty\le 2d/R\) while the factorization is incomplete. Since \(E\le V\), take
\[
 L_R(x)=\frac{(|S(x)|-2d/R)_+^2}{n^d V},\qquad
 1-\sum_x L_R(x)\le \frac{4d\,\mathbb E|S|}{RV}=\frac{8d}{R}.
\]
A successful comparison certifies the sign of \(S(x)\) for the projected amplitude. Doubling the trial radius costs \(O(R)\) more divisions, hence the displayed bound pays \(O(d)\) expected divisions per stage.

For the final residual correction take \(g=1_B\) or \(1_{B^c}\) to use the minority side, of density \(\beta\le1/2\). The squared-amplitude envelope \((s+2)[g^2+\sum_r(A_rg)^2+(s-1)^2\beta^2]\) has mean at most \(O((1+s)^3)\beta\), while \(E\ge\beta/4\). For \(g=1_B\) the row squares are products of known one-coordinate tables. For the complement use
\[
 1-\prod_i b_i=\sum_i (1-b_i)\prod_{j<i} b_j.
\]
Its square is a positive sum of at most \(d^2\) product measures, each sampled by choosing independent coordinates from two-level local tables. Thus this entire mixture and its exact weights have polynomial complexity in \(d,\log n\), even for a complement of extremely small density. Sum the same known component moments to compute \(E\) by orthogonality. Rejection from the envelope gives \(P\) in expected polynomial bit time in \(d,\log n\), for any minority density. For a semiprime in one dimension the four-term envelope has mean at most \(16\beta\), so its acceptance is at least \(1/64\) by \(E\ge\beta/4\). Sample a row with probability proportional to its squared count, then draw a uniform member of the row. The two row-count groups are consecutive in the index coordinate. If the complement supplied the proposal, reverse its projected sign on returning to the original box. The terminal applies the retained-mass correction.

## Two projected intervals at the same site

On \(\mathbb Z/n\) take two proper nonempty intervals \(I,J\), with independently specified starts, lengths \(H,K\), and unit strides. Put

\[
 \alpha=|I|/n,\quad\beta=|J|/n,\quad
 S=1_I-\alpha,\quad T=1_J-\beta,\quad
 V_I=\alpha(1-\alpha),\quad V_J=\beta(1-\beta).
\]

Define

\[
 F=\Pi1_I,\qquad G=\Pi1_J,\qquad B=ST,\qquad
 W=\mathbb E B^2,\qquad V_*=\max(V_I,V_J),\qquad c=W/V_*.
 \tag{1}
\]
Since \(|S|,|T|\le1\), the public rational parameter \(c\) lies in \((0,1]\).

**Theorem.** On every odd composite, including prime powers, the algorithm either certifies \(FG=0\) identically or returns a site with law
\[
       P(x)=\frac{F(x)^2G(x)^2}{nE},\qquad E=\mathbb E(FG)^2 ,
 \tag{2}
\]
together with the sign of \(F(x)G(x)\). Its expected bit cost is polynomial in \(\log n,c^{-1}\). It computes its proposal and all early stopping thresholds from \(n,I,J\).

To compute (1), let \(\gamma=|I\cap J|/n\). Then
\[
\begin{split}
 W={}&\gamma(1-\alpha)^2(1-\beta)^2
 +(\alpha-\gamma)(1-\alpha)^2\beta^2\\
 &+(\beta-\gamma)\alpha^2(1-\beta)^2
 +(1-\alpha-\beta+\gamma)\alpha^2\beta^2.
\end{split}
 \tag{3}
\]
The intersection count is obtained by two Euclidean floor sums. Indeed, parameterize \(I\) and write membership in \(J\) as \([aj+b]_n<K\). Its count for \(0\le j<H\) is
\[
 H-\sum_{j<H}\left(
  \left\lfloor\frac{aj+b+n-K}{n}\right\rfloor
  -\left\lfloor\frac{aj+b}{n}\right\rfloor\right).
 \tag{4}
\]
The usual Euclidean recursion computes each sum in polynomial bit time. Remove the integer parts of \(a/n,b/n\), then interchange the two lattice-coordinate directions.

Complementing either interval negates its centered amplitude and its projection, preserving (2), \(W\) and \(c\). Thus one may consider minority intervals \(\alpha,\beta\le1/2\). If \(\gamma\ge\theta\max(\alpha,\beta)\), then (3) gives \(c\ge\theta/16\).

For equal lengths \(H\le n/2\) and a shift by one step in their common stride, \(|I\cap J|=H-1\). If \(H\ge2\),
\[
 \frac WV\ge(1-1/H)(1-\alpha)^3\ge\frac1{16},
 \qquad V=\alpha(1-\alpha).
 \tag{5}
\]
This includes the one-site overlap at \(H=2\). For disjoint singletons one obtains
\[
                   c=\frac{2n-3}{n^2(n-1)}.
 \tag{6}
\]
In this case the cost bound grows polynomially in \(n\).

For equal lengths the exact expression is \(W=\gamma(1-2\alpha)^2+\alpha^3(2-3\alpha)\). Conditioning on removal of shared physical sites changes both the proposal and its normalization.

To sample \(Q(x)=B(x)^2/(nW)\), proceed as follows. Draw from \(S^2/(nV_I)\) by choosing a uniform site in \(I\) with probability \(1-\alpha\), and a uniform site in its complementary arithmetic interval with probability \(\alpha\). Accept with probability \(T(x)^2\). The mean acceptance is \(W/V_I\ge c\), and the accepted site has law \(Q\).

At any incomplete dyadic stage set \(\epsilon=2/R\le1\). The prime-margin bounds in the first section and \(\eta_r\le r/n\) give
\[
 \|F-S\|_\infty,\ \|G-T\|_\infty\le\epsilon,\qquad
 \|F-S\|_2^2\le\epsilon V_I,\quad \|G-T\|_2^2\le\epsilon V_J .
 \tag{7}
\]
The expansion \(FG-ST=(F-S)T+S(G-T)+(F-S)(G-T)\) gives

\[
\begin{split}
 |FG-B|&\le\epsilon(|S|+|T|)+\epsilon^2,\\
 \|FG-B\|_2
 &\le\epsilon\left(\sqrt{V_I}+\sqrt{V_J}
             +\sqrt{\epsilon\min(V_I,V_J)}\right).
\end{split}
 \tag{8}
\]
Define the public integer
\[
 k_0=\left\lceil3\sqrt{V_*/W}\right\rceil,
 \qquad U_R=W(1+k_0\epsilon)^2.
 \tag{9}
\]
Integer squared comparisons compute \(k_0\) exactly. Equations (8)–(9) imply \(E\le U_R\), with every \(U_R\) rational. If \(R\ge4k_0\) is cleared, they also give \(E\ge W/4>0\).

Start the trial procedure at the least dyadic \(R_0\ge4k_0\), stopping as soon as the full factorization is known. This initial stage costs polynomially in \(c^{-1},\log n\) because \(k_0\le4/\sqrt c\). If complete, use the direct terminal below, which also tests \(E=0\). If incomplete, \(E\ge W/4\) and the sampler uses its retained proposal and ticket with

\[
 L_R(x)=\frac{\left(|B(x)|-\epsilon(|S(x)|+|T(x)|)-\epsilon^2\right)_+^2}{nU_R}.
 \tag{10}
\]
This is pointwise at most both \(P\) and \(Q\). Its numerator increases and its denominator decreases with \(R\). A positive lower mass certifies that \(FG\) has the sign of \(B\) there.

All quantities in (10) are rational. For example put \(s_x=n1_I(x)-H\), \(t_x=n1_J(x)-K\) and \(B_0=\sum_x(s_xt_x)^2=n^5W\). Then
\[
 L_R(x)=
 \frac{\left(R^2|s_xt_x|-2Rn(|s_x|+|t_x|)-4n^2\right)_+^2}
 {R^2(R+2k_0)^2B_0}.
 \tag{11}
\]
This is the exact expression used in the reference executable.

To price the continuation probability \(\rho_R=1-\sum_xL_R(x)\), use \(\mathbb E|B|\le\sqrt{V_IV_J}\le V_*\) and \(|S|+|T|\le2\). The elementary inequality \(a^2-(a-b)_+^2\le2ab\) yields
\[
 \rho_R\le\min\left(1,2k_0\epsilon+\frac{4\epsilon+2\epsilon^2}{c}\right)
          \le\min\left(1,\frac{28}{cR}\right).
 \tag{12}
\]
Here \(k_0\le4/\sqrt c\) and \(\epsilon\le1\). Thus the \(O(R)\) divisions at the next dyadic stage have expected cost \(O(c^{-1})\) times a bit polynomial. There are only \(O(\log n)\) stages. The retained-proposal argument supplies the exact residual once the factorization is complete.

**Prefix counts with the factors known.** Let \(N_{I,r}(x)\) count interval indices in the residue class of \(x\) modulo \(r\). For \(I=\{a+vj:0\le j<H\}\) and \(j_0=[(x-a)v^{-1}]_r\), it equals \(\lfloor H/r\rfloor+1_{j_0<H\bmod r}\). Thus
\[
 nF(x)=n1_I(x)-\sum_{r\in\mathcal P}rN_{I,r}(x)+(s-1)H .
 \tag{13}
\]
Expanding \((nF)^2(nG)^2\) uses \(O((s+2)^4)\) terms, each with at most four affine-residue interval indicators. To sum a term over \(0\le x\le X\), write each constraint \([ax+b]_m<K\) as \(0\le ax+b-mu<K\) with one integer variable \(u\). For each feasible \(x\) all these quotients are unique. The resulting bounded rational polytope has dimension at most five. Barvinok's fixed-dimensional counting theorem computes its number of integral points in polynomial bit time. Signed expansion coefficients and sums are exact integers. The complete prefix tests for zero energy and gives the normalization. A uniform integer below the total weight and binary search through prefixes give the site even at small positive energy. Since \(s\le\log_2 n\), both the prefix terminal and the full sampler satisfy the stated cost bound. [Alexander I. Barvinok, “A Polynomial Time Algorithm for Counting Integral Points in Polyhedra When the Dimension Is Fixed,” *Mathematics of Operations Research* 19 (1994), 769–779](https://doi.org/10.1287/moor.19.4.769).

## Prescribed values and numerical controls

For a semiprime \(n=pq\) with distinct odd primes, one can encode the prime bits in centered step vectors that vanish at the requested site. For \(b\ge1\) define \(\beta_b(t)=\lfloor t/2^b\rfloor-2\lfloor t/2^{b+1}\rfloor\), \(h=\lfloor n/2^{b+1}\rfloor\), and \(k=\lfloor n/2^b\rfloor\). In canonical coordinates take
\[
 g_b=2{\bf1}_{[1,h]}-{\bf1}_{[1,k]}+\beta_b(n){\bf1}_{\{n-1\}} .
\]
Intervals here are inclusive, with an empty interval if its upper endpoint is zero. One has \(|g_b|\le1,\ g_b(0)=0\), and \(\sum g_b=0\). Among the multiples of \(p\) its sum is \(2\lfloor q/2^{b+1}\rfloor-\lfloor q/2^b\rfloor=-\beta_b(q)\); the correcting site \(n-1\) is a unit. Consequently
\[
 n(\Pi g_b)(0)=p\beta_b(q)+q\beta_b(p).
\]
At a bit where the primes differ this gives a prime. Since both are odd, some such bit is nonleast. With additive error strictly below \(1/(2n)\), rounding and testing the \(O(\log n)\) predetermined answers factors \(n\).

**Single intervals.** A registered standard-library implementation on \(n=15,35,77,143,323\) checked every proper interval length. For 588 lengths it compared all 131,564 projected sites with direct native row averages, checked 491,236 cutoff-site minorization inequalities, and checked the exact residual identity on every site. All 29 centered dyadic readings matched the bit formula. Across small and larger \(n=1009\cdot1013\) fixtures the operational sampler made 1,328 fixed-seed draws, of which 839 used the positive residual. On the larger fixture 127 of 128 draws cleared without discovering a divisor. The longest observed residual took 1,368 envelope proposals. At each small modulus the signed draws used starts \(n-3\), strides 1 and 2, and lengths \(1,\lfloor n/3\rfloor,\lfloor n/2\rfloor,n-2,n-1\), with 24 draws per case. At \(1009\cdot1013\) the start was \(\lfloor n/7\rfloor\), the stride was 5, and the lengths were \(1,31,\lfloor n/3\rfloor,n-17\), with 32 draws per length. The trial stream used seed 367013.

**Cartesian boxes.** The second registered standard-library suite compared 826 single-prime variance bounds, the full projections of 25,466 physical sites on ten two-dimensional grids, and 37,010 lower-mass inequalities with direct local counts. It also checked the masses of the positive row-square expansions, including dense complements. On three larger moduli, \(3\cdot101\cdot103\), \(7\cdot101^2\), and \(3\cdot1009\cdot1013\), the factor-blind interface made 72 three-coordinate signed draws. Forty-two cleared after discovering a small prime while the remaining cofactor was still unresolved, and 30 used the exact residual law. Every returned sign agreed with the separate known-factor grade. The side vectors were \((2,n-2,n-3),(n-1,n-2,n-3)\) and \((\lfloor n/2\rfloor,\lfloor n/3\rfloor,\lfloor n/5\rfloor)\), with eight draws per modulus and box, using seed 202612130021.

**Common-site interval products.** Using seed 202612130917, the semiprime suite checked 80 Euclidean intersection counts against literal sets at each of \(n=15,35,77,143\). Twelve profiles at \(n=35,77,67\cdot71,257\cdot263\) included unequal lengths, independent strides, identical intervals, one-site overlaps, half-density pieces and disjoint singleton controls. It graded 145,144 native sites against independently counted rows, 1,139,436 exact cutoff-site inequalities, and 44 complete lower/residual mass identities. All norm upper bounds, monotonicity inequalities, continuation bounds and returned signs passed.

For reproducibility write \((a,v,H)\) for an interval. The first eight pairs below received 16 draws each and the last four received 128 each.
\[
\begin{array}{c|cc@{\qquad}c|cc}
 n & I & J & n & I & J\\ \hline
 35&(0,1,2)&(1,1,2)&77&(3,2,7)&(3,2,7)\\
 35&(0,1,3)&(1,2,4)&77&(0,1,3)&(1,1,5)\\
 35&(2,3,17)&(5,2,14)&77&(0,1,5)&(2,2,4)\\
 35&(0,1,1)&(1,1,1)&77&(0,1,38)&(17,3,31)\\
 67\cdot71&(0,1,2)&(1,1,2)&257\cdot263&(0,1,2)&(1,1,2)\\
 67\cdot71&(0,1,5)&(2,2,4)&257\cdot263&(5,3,7)&(8,3,5)
\end{array}
\]
The trial stream processed the four moduli in increasing order and each group of rows from top to bottom. The operational interface made 640 seeded draws. Of these, 401 returned on a cleared stage, 111 used the residual correction and 128 found a factor in the initial deterministic search. No zero-state fixture occurred. The componentwise graders used the reference factors. The samplers received only the modulus and interval descriptions.

The all-composite product suite (seed 202612131140) used \(n=9,25,45,75,105,225,7\cdot101^2,3\cdot101\cdot103,3\cdot257\cdot263\), with the pairs \((0,1,2),(1,1,2)\) and \((0,1,5),(2,2,4)\) at each modulus. It made 16 draws per pair at each of the first six moduli and 64 at each of the last three. It checked 611,746 native sites and 1,747,020 cutoff-site inequalities, including twelve incomplete stages where the sum-of-primes bound was independently graded. Among 576 seeded draws, 201 cleared with a previously found small factor and an unresolved cofactor, 55 used the residual correction and 320 completed during the initial search. All signs and exact mass identities passed. These fixtures had positive energy. The finite supplement uses deterministic primality on the explicitly bounded range below \(2^{64}\) and exact powers. Both finite product terminals enumerated their circles. The fixed-dimensional prefix counter supplies the arbitrary-bit bound.

The sampling steps use composition and rejection. [Luc Devroye, *Non-Uniform Random Variate Generation*, Chapter II, Springer, 1986](https://doi.org/10.1007/978-1-4613-8643-8). The cofactor checks use deterministic polynomial-time primality testing. [Manindra Agrawal, Neeraj Kayal and Nitin Saxena, “PRIMES is in P,” *Annals of Mathematics* 160 (2004), 781–793](https://doi.org/10.4007/annals.2004.160.781).
