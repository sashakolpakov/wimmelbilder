# First-alias counts after removing a supplied factor

Alexander Kolpakov — Thanksgiving 2026

Let \(w>1\) be odd and nonsquare. For \(j^2<2w\) consider the complete multiplier mean
\[
 A_w(j)=\frac1w\sum_{t\bmod w}
       \left|\sum_{i=-j}^j(-1)^i\exp(2\pi i t i^2/w)\right|^2 ,
 \qquad j\in\mathbb Z_{\ge0}.
\]
Suppose a prime power \(P\mid w\) is supplied with its prime base. For any upper cutoff \(J^2<2w\), one can compute the jump locations of \(1+4j-A_w(j)\) for **all** \(0\le j\le J\) in deterministic bit work
\[
       O\!\left(\left(1+\frac{\sqrt{(J-\sqrt w)_+}}{P^{1/4}}\right)
          \operatorname{polylog}(2w)\right).                            \tag{1}
\]
A lookup of an individual absolute mean then takes polynomial bit work in \(\log(2w)\). The proof applies an existing all-divisors listing algorithm to a smaller modulus. With two large, named prime factors one can also reuse the resulting divisor table across several different moduli, or compute only the jumps between two given cutoffs.

## Removing known factors from the operand interval

Write \(C_w(j)=\#\{u<v:uv=w,\ u+v\le2j\}\) for positive operands. Orthogonality gives \(A_w(j)=1+4j-8C_w(j)\). Indeed the equal square magnitudes give \(1+4j\), and unequal nonnegative magnitudes in the same residue class must satisfy \(i^2-k^2=w\). Every pair gives \(i=(u+v)/2,\ k=(v-u)/2>0\), with eight contributions of sign \(-1\). There are no jumps when \(J^2<w\). Otherwise put \(\Delta=J^2-w\), \(\rho=\sqrt{\Delta/w}\). The eligible smaller operands are exactly the divisors of \(w\) in the inclusive integer interval
\[
 [L,U]=[J-\lfloor\sqrt\Delta\rfloor,\ \lfloor\sqrt w\rfloor].
\]
The direct method lists them there at cost \(O((1+\sqrt{J-\sqrt w})\operatorname{polylog}(2w))\). [First deviation and direct interval algorithm](https://github.com/sashakolpakov/wimmelbilder/blob/57af5633d7b52d0cca9587a434761b23ba68dbe5/research/2026-12-12-122247-126156Z-hourly-581e09adbf3a/first-deviation-of-a-quadratic-mean-square-and-factor-pairs.md)

More generally, let \(B\mid w\) be supplied with its prime factorization, and put \(r=w/B\). For each \(g\mid B\), list the divisors \(x\mid r\) in
\[
 I_g=[\lceil L/g\rceil,\ \lfloor U/g\rfloor]\cap[1,r].
\]
Retain \(u=gx\) when \(\gcd(x,B/g)=1\). In fact, every \(u\mid w\) has the unique decomposition \(g=\gcd(u,B)\), \(x=u/g\). The relation \(x\mid (B/g)r\), together with this gcd condition, gives \(x\mid r\). Conversely every retained \(gx\) divides \(w\) and has \(\gcd(gx,B)=g\). Thus partially supplied prime powers and overlaps between \(B\) and \(r\) are allowed. Record each verified \((u+w/u)/2\) in sorted order. The number of records at most \(j\) gives \(C_w(j)\).

Here are the exact sizes of the divisor-search blocks. For \(r\ge2\), put \(b_r=\lfloor\log_2 r\rfloor+1\). On \(2^a\le x<2^{a+1}\), use consecutive blocks of \(2^{v(a)}\) integers, where \(v(a)=\lfloor a^2/b_r\rfloor\). All divisors of \(r\) in one such block can be listed in \(\operatorname{polylog}(2r)\) deterministic bit work. For \(v<3\) test the integers. Otherwise the cited binary-length version splits the block into at most eight pieces, takes the monic polynomial \(X+x_0\) for a piece starting at \(x_0\), dimension \(4b_r\), and multiplicity \(4a\). The resulting nonzero integer polynomial of degree below \(4b_r\) vanishes at every required offset. Integer root extraction and division verify the whole list. These parameters give uniform bit cost even at dyadic endpoints. For \(r=1\) check \(x=1\) directly. [All-divisors listing lemma and binary parameters](https://github.com/sashakolpakov/wimmelbilder/blob/a302cb02c7e437cdde2f5eb308d692037a6153f7/research/2026-12-09/sharp-divisor-heat-sums-in-supplied-operand-residues.md)

Writing \(N_{g,a}=\#(I_g\cap[2^a,2^{a+1}))\), the work in blocks and divisor-list setup, up to a factor \(\operatorname{polylog}(2w)\), is at most
\[
       \tau(B)+\sum_{g\mid B}\sum_{a:N_{g,a}>0}
                            \left\lceil N_{g,a}/2^{v(a)}\right\rceil.   \tag{2}
\]
This bound is computable from the supplied factorization and interval endpoints. It includes listing the \(g\)'s. Each \(I_g\) meets only a bounded number of bands because \(J-\sqrt\Delta>\sqrt w/(1+\sqrt2)\). In a band it meets, \(\sqrt w/g=O(2^a)\), and \(N_{g,a}\le 1+\sqrt\Delta/g=O(1+\rho\,2^a)\). Since \(a-a^2/b_r\le b_r/4\), (2) gives the uniform upper bound
\[
          O\!\left(\tau(B)(1+\rho\,r^{1/4})\operatorname{polylog}(2w)\right). \tag{3}
\]
All endpoints use integer division and integer square roots. Each block returns polynomially many integers of bit length \(O(\log w)\), so sorting and verifying the jumps are included. For \(B=P\), \(\tau(P)\le1+\log_2 w\), and \(\Delta=(J-\sqrt w)(J+\sqrt w)\) gives (1).

For example, when \(P\asymp\sqrt w\), the entire range \(J-\sqrt w\le w^{1/4}\exp(O(Q_w))\) costs \(\exp(O(Q_w))\), where \(Q_w=(\log w)^{1/4}(\log\log w)^{3/4}\) for large \(w\). The earlier co-translation evaluates a full translated grid at a given shift, and one of its exact-integration bounds uses \(1+\Delta/P\) such operations. Here the output is a list of jumps of the complete mean. In the ranked-pad application the required outer cutoffs can have \(J-\sqrt w\) of order \(\sqrt w\exp(-O(\sqrt{\log w}))\), beyond the range supplied by (1). When \(w/P\le\exp(O(Q_w))\), (3) does cover the complete first-alias range. [Co-translated grids](https://github.com/sashakolpakov/wimmelbilder/blob/2f9dfd1eded7c5b0da07daecc103c97d54f98cbf/research/2026-12-12-124024-826847Z-hourly-31ec42d681d7/co-translated-prime-power-grids-for-a-quadratic-mean-square.md) and [ranked prime padding](https://github.com/sashakolpakov/wimmelbilder/blob/08ddbac9cb4b6eca59621244aef9c1b72ac9c78c/research/2026-12-12-123858-715746Z-hourly-4d467b5b3bf9/ranked-divisors-of-a-prime-pad-for-one-modulus-factor-recovery.md)

## Tables shared by several moduli

Let \(w=w_0\ell_1\ell_2\) with distinct supplied primes \(\ell_1,\ell_2\in[Y,2Y]\) coprime to \(w_0\), and suppose \(\ell_1\ell_2>J+\sqrt{J^2-w}\). Every eligible pair has one of these primes on each operand. Name the operand containing \(\ell_1\). For \(w\le j^2\le J^2<2w\), write \(h_j=\lfloor\sqrt{j^2-w}\rfloor\). Then
\[
 C_w(j)=\#\{x\mid w_0:x\in I(j)\},\qquad
 I(j)=\left[\left\lceil\frac{j-h_j}{\ell_1}\right\rceil,
            \left\lfloor\frac{j+h_j}{\ell_1}\right\rfloor\right].       \tag{4}
\]
The other operand equals \(\ell_2 w_0/x\). Naming the factor by its prime counts each unordered pair once even when the named operand is larger.

Consider a family with common \(w_0\) and bounded ratios as above. Suppose all \(\log(\ell_2/\ell_1)\) lie in an interval of length \(\lambda\), and all \(\sqrt{(J^2-w)/w}\le\rho_*\). The real intervals in (4) lie around \(\sqrt{w_0\ell_2/\ell_1}\): each endpoint is within \(O(\rho_*\sqrt{w_0})\) of that center. All the centers lie in an interval of length \(O(\lambda\sqrt{w_0})\). Thus a single enclosure of length \(O(1+(\lambda+\rho_*)\sqrt{w_0})\) suffices. Its endpoints stay within a fixed factor of \(\sqrt{w_0}\). In every band there \(a=(\log_2 w_0)/2+O(1)\), so the native block length is \(\gg w_0^{1/4}\). For bounded \(w_0\) test its divisors directly. One sorted list therefore gives the absolute counts throughout the family at setup cost
\[
       O\!\left((1+(\lambda+\rho_*)w_0^{1/4})
                           \operatorname{polylog}(2w_{\max})\right),    \tag{5}
\]
followed by two rank lookups per query. For a written family, add polynomial bit work per entry to collect exact integer minima and maxima. Disjoint enclosures can be priced individually using (2). For arbitrary comparable auxiliary primes the setup in (5) is \(O(w_0^{1/4}\operatorname{polylog}(2w_{\max}))\). The numerical sizes of the two auxiliary primes enter through their ratios, relative cutoffs and bit lengths.

## All increments above a given cutoff

Fix one such \(w\) and integer cutoffs \(\sqrt w\le j_1\le j_2\le J\). The intervals \(I(j)\) are nested. To compute the entire jump list in \((j_1,j_2]\), apply the same native listing to the two endpoint strips swept by (4). The exact cutoffs of a divisor \(x\) in these strips are given by \((\ell_1x+\ell_2w_0/x)/2\). If a rounded interval is empty, take the integer points of the differences of the original nested real intervals; this convention includes a jump exactly at \(j_2\) and excludes one at \(j_1\).

Write \(f(j)=j+\sqrt{j^2-w}\). The two real endpoints in (4) are \(f(j)/\ell_1\) and \(w/(\ell_1 f(j))\). Since \(f(j)\ge\sqrt w\), each strip contains at most \(1+(f(j_2)-f(j_1))/\ell_1\) integers. Preprocessing therefore costs
\[
 O\!\left(\left(1+\frac{f(j_2)-f(j_1)}{Y w_0^{1/4}}\right)
                      \operatorname{polylog}(2w)\right).               \tag{6}
\]
For \(d=j_2-j_1\) one has \(f(j_2)-f(j_1)\le d+\sqrt{2j_2d}\). The parenthesized factor in (6) is at most a constant times
\[
        1+\sqrt{d/Y}+\frac{d}{Yw_0^{1/4}} .
\]
Away from the lower threshold one may also use \(f(j_2)-f(j_1)\le d(1+j_2/\sqrt{j_1^2-w})\). Thus an interval of \(Y\exp(O(Q_w))\) successive cutoffs has a compressed increment table constructible at \(\exp(O(Q_w))\) cost, when contained in the stated range. It gives \(A_w(j)-A_w(j_1)=4(j-j_1)-8(C_w(j)-C_w(j_1))\) by a rank lookup. Absolute means require one anchor value or the full native table of (5). Writing separate answers for all the cutoffs incurs their output length.

## Integer controls

The frozen checker compared (2) with direct signed square-class sums on 14,660 triples \((w,B,j)\), with 190 odd nonsquares and 718 choices of \(B\). In 72 choices \(B\) and \(w/B\) shared a prime. On four 398–410-bit powers multiplied by small cofactors, the complete first-alias jump lists used 1–22 clipped native blocks and matched direct enumeration from the fixture factors. Seven native tables shared across auxiliary pairs gave 177,474 exact count comparisons and 6,633 increment-list comparisons. A supplementary check recovered the larger operand at all 45 terminal brackets using the last multiples of two known primes. The checker scans the short native blocks on these fixtures. The polynomial cost per large block in (1)–(6) comes from the cited lattice theorem.
