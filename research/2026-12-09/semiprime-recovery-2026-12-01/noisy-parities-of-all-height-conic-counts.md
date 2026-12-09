# Predicting a parity of conic counts

For a semiprime with distinct odd factors, a single scale and prime ordinates give a binary pattern with at most eight occupied positions modulo each auxiliary prime. A public randomized rule predicts its parity against a random mask with correlation at least a constant times \(1/\sqrt r\), on every input. A weighted integer decoder would factor every such input if a public rule reached mean absolute correlation \(C\sqrt{n/P}\) across primes \(r\asymp P\), where \(n=\lceil\log_2(24N)\rceil\) and \(C\) is a sufficiently large absolute constant. Thus the ratio between the sufficient correlation and the public guarantee is \(O(\sqrt n)\). The stronger prediction remains an assumption.

Pooling prime sizes up to \(\exp(\Theta(Q))\), with \(Q=n^{1/4}(\log(2n))^{3/4}\), improves the sufficient factor over the publicly achieved scale to \(O(\sqrt{n/Q})\). The decoder accepts different correlations at different primes.

## The arithmetic bit

Let \(N=pq\), \(p<q\). Put \(Q=n^{1/4}(\log(2n))^{3/4}\), and choose an integer \(n^8\le P\le\exp(C_0Q)\) with fixed \(C_0\). Sieve the primes in \([P,2P]\) congruent to 5 modulo 12. As before trial division through \(256P\) handles small input primes. For a remaining input and each such \(r\), choose \(c=2\) or 6 with \(-cN\) a square modulo \(r\), and fix \(b^2\equiv-cN\pmod{r^2}\). The forms have scale one. For a half-ordinate \(t\), write \(C(t)\) for the number of primitive points at all positive heights and \(C_0(t)\) for the publicly enumerable contribution in which the two input primes divide the same side of the divisor pair. [Bijection and single-scale reduction](all-height-conic-divisor-queries.md)

Let \(G_r=\mathbb F_r^*/\{\pm1\}\), and write \([y]\) for the class of \(y\). For every \(z\in G_r\) choose one odd prime \(\ell\) coprime to \(6Nr\) with \([b\ell]=z\). These auxiliary ordinates may exceed \(r\). Choose a representative, impose the corresponding residue on \(\ell\bmod r\) and \(\ell=1\bmod6\), and sieve until the classes are covered. Linnik's theorem bounds the necessary search by \(r^{O(1)}\). If a chosen prime divides \(N\), its gcd gives a factor directly, since \(r^{O(1)}<N\) for large inputs. Checking every choice and enumerating the divisors of \(c\ell^2\) takes polynomial work in \(P,n\). [Heath-Brown, least prime in an arithmetic progression](https://doi.org/10.1112/plms/s3-64.2.265)

Define the bit in bin \(z\) by \(v(z)=(C(\ell)-C_0(\ell))\bmod2\). Its exact formula is
\[
    v=v_q,\qquad
    v_x={\bf1}_{[x]U}\mathbin{\oplus}{\bf1}_{[N/x]U},
    \qquad U=\{[d]: d\mid c,\ d>0\}.
\]
Indeed, the two sides of a mixed divisor pair have product \(cN\ell^2\). If both are divisible by \(\ell\), the coordinate \(x_0=(D-E-2b\ell)/r^2\) is divisible by \(\ell\). Otherwise the side free of \(\ell\) is \(pd\) or \(qd\), \(d\mid c\). It specifies one point exactly when its class is \([b\ell]\). The orientation is fixed by \(D\equiv b\ell\bmod r\). The coordinate \(x_0\) is odd and prime to \(\ell\), hence the point is primitive. The distinct divisors of \(c\) have distinct sign classes for the large \(r\) in use.

For uniform independent fair mask bits \(M_z\), the prediction target in sign convention is \(\chi_v(M)=(-1)^{\sum_z M_z v(z)}\). Using raw counts in place of excess counts only introduces a known sign. Each hypothetical factor residue \(x\in\mathbb F_r^*\) has a publicly computable pattern \(v_x\).

Any given bin occurs in at most \(4\tau(c)\le16\) residue patterns counted with multiplicity, since \([xd]=z\) or \([(N/x)d]=z\) for some \(d\mid c\). Each nonzero pattern has at most eight occupied bins and at most 16 preimages. The empty pattern has at most four preimages. Indeed \(U\) has trivial multiplicative stabilizer for \(r>2c^2\). A stabilizer sends \(1\) to some \([d]\in U\) and sends \([c]\) to \([dc]\in U\). Because \(dc<r/2\), the latter equality forces \(dc\le c\), so \(d=1\). Consequently an empty pattern requires \(x^2\equiv\pm N\bmod r\).

## An actual public predictor

Deduplicate the nonempty patterns and make two patterns neighbors when their supports meet. Each vertex has at most \(8(16-1)=120\) neighbors. Greedy coloring uses \(K\le121\) colors and gives disjoint supports within a color. All operations on this public family have polynomial cost in \(r,n\).

Choose a color uniformly. Set \(b_*=1/\lceil\sqrt r\rceil\), and return a random sign with conditional mean
\[
       \tfrac12\operatorname{Im}\prod_{w\text{ of this color}}
                       (1+i b_*\chi_w(M)).
\]
Its absolute value is bounded by \(e^{1/2}/2<1\). It is rational with polynomial bit length, so the sign can be sampled exactly in expected polynomial bit time. Disjoint nonempty supports are linearly independent over \(\mathbb F_2\). By expansion and character orthogonality, a target in the color has correlation \(b_*/2\). For a different nonempty target the contribution vanishes unless it is a sum of patterns in the color. Its expression is unique, a term of even degree is real, and a contributing odd degree must be at least three. Thus each other color contributes at worst \(-b_*^3/2\). Before handling the empty target the average correlation for every nonempty target is at least \(b_*/(2K)-b_*^3/2\), and the output has mean zero.

With probability \(b_*/(8K)\) return \(+1\) in place of the preceding experiment. This gives every target, including the empty one, correlation \(\gg r^{-1/2}\) for sufficiently large \(r\). The probability of a correct answer is one half plus half the correlation. This guarantee holds on each fixed semiprime, with probability over the mask and the procedure's coins. It uses the public dictionary and gives no preference to the true residue. For any sign predictor on the same fixed dictionary, Parseval limits its squared correlations with distinct patterns to a sum of at most one. There are at least \((r-1)/16\) distinct patterns, so this construction has the best possible order of uniform correlation over that dictionary.

## Combining weak predictions across primes

A different procedure may read all of \(N\). Give it \(r\) and a mask \(M\) and denote its output sign by \(Y\). On a fixed input let
\[
 \beta_r(x)=\mathbb E_{M,Y}[Y\chi_{v_x}(M)] .
\]
By Parseval applied to \(\mathbb E[Y\mid M]\) and the multiplicity bound, \(\sum_x\beta_r(x)^2\le16\). This also allows constant predictors and the empty pattern.

Write \(k\) for the number of prime indices, \(h=\lfloor\log_2P\rfloor\), \(S=kh\asymp P\) by the prime number theorem in a fixed progression, and \(a=\lceil\log_2(2N)\rceil\). Set \(D=\lceil\sqrt P\rceil\), \(\eta=1/D\). Using fresh masks and predictor coins, estimate all correlations for one \(r\) from the same \(O(P\log(2P))\) samples. Hoeffding's inequality and a union bound over at most \(2Pk\) scores give simultaneous errors at most \(\eta\) with probability at least \(3/4\), by a fixed choice of the sample constant. Each empirical score is rational. On that event the integer multiplicity
\[
       m_{r,x}=\left\lfloor D\max(0,|\widehat\beta_r(x)|-\eta)\right\rfloor
\]
satisfies \(D(|\beta_r(x)|-2\eta)-1\le m_{r,x}\le D|\beta_r(x)|\).

For a polynomial \(G\in\mathbb Z[X]\) write \(G^{[j]}(x)\) for the coefficient of \(Y^j\) in \(G(x+Y)\). Impose the homogeneous coefficient-lattice conditions \(G^{[j]}(x)=0\bmod r^{m_{r,x}-j}\) for \(0\le j<m_{r,x}\). Their joint index is at most \(2^B\), where
\[
       B=(h+2)\sum_{r,x}m_{r,x}(m_{r,x}+1)/2 .
\]
On the accurate event \(B\le32SD^2\), since \(m(m+1)/2\le m^2\) for each nonnegative integer \(m\). Skip the trial if \(B=0\). Take polynomial degree at most \(d=\max(1,\lceil\sqrt{B/a}\rceil)\). The usual integer LLL coefficient bound gives a nonzero \(G\) with \(\log_2|G(q)|\le ad+B/(d+1)\le2\sqrt{aB}+a\) if \(G(q)\ne0\). Here the coefficient norm is at most \(2^{d/4+B/(d+1)}\), and \(\sqrt{d+1}\,2^{d/4}\le2^d\). The earlier list decoder uses these same estimates with multiplicity one. [Coefficient lattice and integer-root verification](small-ordinates-on-scaled-conics-and-prime-residue-lists.md)

If \(q\equiv x\bmod r\), its Taylor expansion shows \(r^{m_{r,x}}\mid G(q)\). Thus, with \(\mu=k^{-1}\sum_r|\beta_r(q\bmod r)|\), a sufficient condition for \(G(q)=0\) is
\[
              \mu>2\eta+D^{-1}+2\sqrt{32a/S}+a/(SD).
\]
Factor \(G\) over the rationals and verify the integer roots by gcd. All linear algebra, multiplicities, coefficient lengths, mask generation and statistical work cost \(\operatorname{poly}(n,P)\) bit operations and calls, including on an inaccurate trial. A uniform expected call cost \(\exp(O(Q))\), with independent fresh coins, therefore suffices for an expected \(\exp(O(Q))\) factorization if this correlation inequality holds on every remaining \(N\). Independent repetitions handle the at most \(1/4\) estimation failure probability. A single prime's correlation or an average over input integers does not establish the fixed-input hypothesis.

## Combining different prime sizes

One can save a factor by pooling all sizes of auxiliary primes in a single polynomial. Choose an effective integer \(U\) with \(\log U\asymp Q\), and trial-divide through \(256U\). Take all eligible primes \(n^8\le r\le U\) in the same progression. In this section put \(g_r=\lceil\sqrt r\rceil\), \(\lambda_r=\lfloor\log_2r\rfloor\), and
\[
     L=\sum_r\frac{\lambda_r}{g_r^2},\qquad
     \Gamma=\frac1L\sum_r\frac{\lambda_r}{g_r^2}\,g_r|\beta_r(q\bmod r)|.
\]
The fixed-progression prime number theorem and partial summation give \(L\asymp\log U\asymp Q\). This is a mean of correlations after multiplication by the natural scale \(g_r\) of each predictor. The rule above has \(\Gamma\gg1\) on every remaining input.

Set \(D=U^2\) and \(\eta=1/U\). Estimate the scores simultaneously to error \(\eta\), and use the multiplicities
\[
 m_{r,x}=\left\lfloor \frac D{g_r} \max(0,|\widehat\beta_r(x)|-\eta)\right\rfloor .
\]
All estimates and the subsequent lattice computation have polynomial cost in \(n,U\) and use polynomially many calls. The logarithmic index bound with the weights \(\lambda_r+1\) in place of \(h+2\) now gives \(B\le32D^2 L\) on the accurate event. The base-two logarithm of the guaranteed prime divisibility at the true root, divided by \(D\), is at least
\[
      L\Gamma-2\eta\sum_r\lambda_r/g_r-D^{-1}\sum_r\lambda_r
          = L\Gamma-O(U^{-1/2}).
\]
Here \(\sum_{r\le U}\log r=O(U)\) and partial summation gives \(\sum_{r\le U}(\log r)/\sqrt r=O(\sqrt U)\). The condition \(L\Gamma-O(U^{-1/2})>2\sqrt{32aL}+a/D\) therefore suffices. In particular \(\Gamma>C_1\sqrt{n/Q}\) for a sufficiently large absolute constant suffices when \(\log U\sim Q\). This improves the sufficient enhancement over the public guarantee to order \(n^{3/8}/(\log n)^{3/8}\). Its attainment with the full input remains open.

## What a local predictor can supply

Here is an unconditional limitation on meeting this particular sufficient threshold. Consider a predeclared predictor whose distribution at \(r\) depends only on \(N\bmod r\), \(r\) and the mask. For balanced primes \(X\le p<q\le2X\), define \(Z_r=\beta_{r,pq\bmod r}(q)^2\le1\), setting it to zero on nonunit integer pairs. On the complete residue box modulo \(r\), its mean is at most \(16/r\). To see this, fix the nonzero product residue and sum over \(q\bmod r\) by Parseval as above. When the shell depends on the bit length, first split the interval into its \(O(1)\) bit lengths and fix that choice.

Take \(t_0=\lfloor\log X/\log(2P)\rfloor\). The product of any \(t_0\) distinct indices is at most \(X\). In the integer box each complete residue pair modulo that product occurs at most \(O((X/\prod r)^2)\) times. CRT therefore bounds the box expectation of the elementary symmetric sum \(e_{t_0}(Z_r)\) by \(O(1)\binom{k}{t_0}(16/P)^{t_0}\). Passing to prime pairs costs \(O(\log^2 X)\) by the ordinary prime number theorem.

If the sufficient correlation threshold is met, Cauchy–Schwarz gives \(L=\sum_r Z_r\ge k\mu^2>128a/h\), and \(a/h\ge 2t_0\). Because each \(Z_r\le1\), ordered sampling of distinct indices gives \(t_0!e_{t_0}\ge L(L-1)\cdots(L-t_0+1)\). Thus the fraction of prime pairs meeting the threshold is at most
\[
      O(\log^2 X)\left(\frac{O(1)}{n}\right)^{t_0},
\]
using \(k=O(P/\log P)\). Uniformly over the specified shell sizes this is \(\exp[-\Omega(n^{3/4}(\log n)^{1/4})]\). Taking a union over \(\exp(O(Q))\) fixed tables, even when a table and its shell are selected after inspecting all of \(N\), preserves this order of bound. This argument concerns the stated correlation threshold and local distribution of the predictor. A procedure can use other arithmetic of the full integer before making each individual prediction. Obtaining sufficient correlation in that setting remains open.

For the pooled predictor apply the same argument to \(Z_r=(\lambda_r/\log_2 U)\beta_{r,pq\bmod r}(q)^2\). The sum of the complete residue means is \(O(1)\) by \(\sum_{r\le U}(\log r)/r=O(\log U)\). With \(t=\lfloor\log X/\log U\rfloor\), the CRT box estimate gives \(\mathbb E[e_t(Z_r)]\le O(1)C_2^t/t!\) before prime conditioning. By Cauchy–Schwarz, \(\sum_r Z_r\ge L\Gamma^2/\log_2 U\). At the sufficient threshold above, increasing its absolute constant if necessary, this exceeds \(4t\). Ordered sampling then gives a prime-pair fraction at most \(O(\log^2 X)(C_3/t)^t\). This is again \(\exp[-\Omega(n^{3/4}(\log n)^{1/4})]\), uniformly across a library with \(\exp(O(Q))\) predeclared choices. No restriction on general factoring algorithms follows from this local count.
