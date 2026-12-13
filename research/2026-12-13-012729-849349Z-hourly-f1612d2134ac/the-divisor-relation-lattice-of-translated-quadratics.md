# The divisor relation lattice of translated quadratics

Alexander Kolpakov — Thanksgiving 2026

Let \(n=pq\) for distinct odd primes \(p,q\). The \(n\) translates of \(X(X-1)\) give a concrete tensor lattice on the two special fibers of the projective line. Its shortest relations use four translates. Prescribing \(0\) and \(1\) as opposite corners uniquely determines the other two labels as the mixed idempotents of \(\mathbb Z/n\mathbb Z\). Given the support of *any* nonzero sparse relation, pairwise gcds recover a factor. A shifted product of the alternating column has four Fourier peaks at the signed half-sums of the primes. Their interval probabilities give a factor at constant absolute precision.

## Divisors of the translates

For \(a\in\mathbb Z/n\mathbb Z\) put \(f_a(X)=(X-a)(X-a-1)\). Write \(\bar f_{a,r}\) for its reduction to \(\mathbb F_r[X]\), \(r=p,q\). For integer exponents \(m=(m_a)_a\) define
\[
 F_r(X)=\prod_a\bar f_{a,r}(X)^{m_a}\in\mathbb F_r(X)^\times,\qquad
 \mathcal D(m)=(\operatorname{div} F_p,\operatorname{div} F_q).
\]
The target records integer orders at individual points. Passing to divisor classes would send every such principal divisor to zero.

Use CRT coordinates \(a\leftrightarrow(i,j)=(a\bmod p,a\bmod q)\), and let \(R_i=\sum_jm_{ij}\), \(C_j=\sum_i m_{ij}\), \(M=\sum_{i,j}m_{ij}\). A translate has simple zeros at \(a,a+1\) and a double pole at infinity, giving
\[
 \operatorname{div}F_p=\sum_{i\in\mathbb F_p}(R_i+R_{i-1})[i]-2M[\infty],
 \qquad
 \operatorname{div}F_q=\sum_{j\in\mathbb F_q}(C_j+C_{j-1})[j]-2M[\infty].
\]
If \(R_i+R_{i-1}=0\) for all \(i\), going around the odd cycle gives \(R_i=-R_i\) in \(\mathbb Z\), hence \(R_i=0\). The same applies to the columns. Conversely, zero margins kill every order, including at infinity. On this kernel both \(F_p\) and \(F_q\) equal \(1\), since all linear factors cancel with their monic normalizations.

## The lattice and its shortest relations

For \(r=p,q\) let \(A_{r-1}=\{z\in\mathbb Z^r:\sum_i z_i=0\}\), with coordinate vectors \(e_i\) in the ambient lattice. The integral kernel in the CRT coordinates is
\[
 \ker\mathcal D=A_{p-1}\otimes_{\mathbb Z}A_{q-1},
 \qquad \operatorname{rank}\ker\mathcal D=(p-1)(q-1).
\]
Indeed any matrix with zero margins is \(\sum_{i\ne0,\,j\ne0}m_{ij}(e_i-e_0)\otimes(e_j-e_0)\). The entries off the base row and column prove independence, and the zero margins determine the remaining entries. Viewing the entries as oriented edges gives the integral flow lattice of the complete bipartite graph. Its length-four cycles are the rectangle moves for tables with fixed margins. [Bacher, de la Harpe and Nagnibeda, *Bulletin de la Société Mathématique de France* 125 (1997), 167–198.](https://doi.org/10.24033/bsmf.2303) [Diaconis and Sturmfels, *Annals of Statistics* 26 (1998), 363–397.](https://doi.org/10.1214/aos/1030563990)

Each occupied row and each occupied column contains at least two nonzero entries. Thus any nonzero relation has squared Euclidean norm at least four. Equality requires exactly four entries of size one on two rows and two columns, alternating in sign. Every such rectangle gives a relation, so the number of signed shortest vectors, counting a vector and its negative separately, is
\[
 2\binom p2\binom q2=\frac{n\varphi(n)}2.
\]

The public labels \(0\) and \(1\) occupy \((0,0)\) and \((1,1)\). Their rectangle has a unique completion, even when its support is supplied as an unordered set. The other labels \(u,v\) have coordinates \((1,0),(0,1)\), so \(u^2=u\), \(v^2=v\) and \(u+v=1\bmod n\). With positive signs at the prescribed corners the relation is \(e_0+e_1-e_u-e_v\), now in the label basis of \(\mathbb Z^n\). For \(n=15\) its support is \(\{0,1,6,10\}\), and \(f_0 f_1/(f_6 f_{10})=1\) on each fiber.

For a supplied sparse integer vector, coalesce equal labels and remove zero coefficients. A nonzero total gives an immediate certificate at infinity. Otherwise, if \(s>0\) labels remain, fix any label \(a\) with positive coefficient and compute \(\gcd(a-b,n)\) over the negative labels \(b\). In a relation, both the row and the column of \(a\) contain a negative entry. Since the labels are distinct, one difference gives \(p\) and another gives \(q\). A single pass gives a factor in \(O(s\,\operatorname{poly}(\log n))\) bit operations after normalization; if every tested gcd is one, the row of \(a\) has positive margin and the vector is certified to lie outside the kernel. Conversely, knowing a proper factor gives \(p,q\); extended gcd computes \(u=q(q^{-1}\bmod p)\) and \(v=1-u\bmod n\), producing the four-term relation. Constructing a shortest relation from \(n\) alone and factoring \(n\) therefore reduce to each other in polynomial time. The shortest-vector count by itself supplies no list of labels.

There is also a dense relation evaluable from \(n\) alone. Its coefficient at \(a\) is the Jacobi symbol \((a/n)\). In CRT coordinates this equals \((i/p)(j/q)\), so both margins vanish by cancellation of each Legendre character and its support has size \(\varphi(n)\). Conditional on either prescribed nonzero sign, a uniform label has uniform nonzero row and column marginals: for each fixed nonzero row precisely half the nonzero columns give that sign, and conversely. Thus two independent draws with any prescribed signs share a row or column with probability at most \(1/(p-1)+1/(q-1)\). Evaluating dense coefficients and producing a matched pair are different operations. In fact let \(T_{ab}=((a-b)/n)\) denote the circulant of these translates and \(\Pi\) the real orthogonal projection onto the relation space. The local Legendre translate Gram matrix is \(rI-\mathbf1\mathbf1^\top\): at nonzero shift \(d\), the substitution \(t=x/(x+d)\) gives \(\sum_x(x/r)((x+d)/r)=\sum_{t\ne1}(t/r)=-1\), while the diagonal is \(r-1\). Taking the CRT tensor product gives \(TT^\top=n\Pi\). Thus the public translates span the rational relation space, and their integer span contains \(n\ker\mathcal D\).

## The orthogonal complement and the idempotent harmonic

For the ordinary real inner product on arrays, every \(b_{ij}=u_i+v_j\) pairs to zero with the relation lattice. Conversely, testing the displayed rectangle basis gives \(b_{ij}=b_{i0}+b_{0j}-b_{00}\). Under the discrete Fourier transform on \(\mathbb Z/n\mathbb Z\), this space has precisely the row and column axes as its allowed frequencies. A function of \(a\bmod p\) has period \(p\), giving frequencies divisible by \(q\); functions of \(a\bmod q\) give frequencies divisible by \(p\). The converse follows by Fourier inversion, counting the constant frequency once.

For example, write \(e_d(x)=\exp(2\pi\mathrm{i} x/d)\) and \(S_h=\sum_{z^2=z\bmod n}e_n(hz)\), with one summand per residue. The four idempotents \(0,u,v,1\) give
\[
 S_{2k}=(1+e_p(2kq^{-1}))(1+e_q(2kp^{-1})).
\]
Here each inverse is taken in the indicated field. Both factors are nonzero since \(p,q\) are odd. Consequently \(k\mapsto\log|S_{2k}|\) is a row function plus a column function and annihilates every relation. This applies to the logarithm before clipping. Finding an individual nonconstant Fourier frequency on these axes would give a proper gcd with \(n\); the support identity alone does not locate one.

## More squarefree factors

Let \(n=\prod_{i=1}^{r}p_i\) be odd and squarefree. The same odd-cycle calculation identifies the kernel on all field fibers with the simultaneous kernel of the one-coordinate marginals. Write \(E_i=\mathbb Z^{p_i}=\mathbb Z e_0\oplus A_{p_i-1}\). The marginal keeping coordinate \(i\) applies the coordinate-sum map in every other slot of \(\bigotimes_j E_j\). It kills every summand with an augmentation factor in a discarded slot. In its surviving slots, the all-\(e_0\) term and the single \(A_{p_i-1}\) term map to independent summands of \(E_i\). Hence the integral relation lattice is exactly the direct sum of the summands with at least two augmentation factors.

For a four-term relation \(e_0+e_1-e_u-e_v\) with distinct labels, each coordinate must have \(\{u_i,v_i\}=\{0,1\}\). Choosing a nontrivial idempotent \(u\) gives \(v=1-u\bmod n\); exchanging \(u,v\) has the same support. There are \(2^{r-1}-1\) such anchored completions. This extension uses the CRT product of fields. For repeated prime factors the field fibers forget lifts of labels, so these calculations do not describe divisors on a nonreduced base.

## Four Fourier peaks of a shifted projection

Assume \(p<q\). Let \(h_r(x)=(-1)^{[x]_r}\), \(g_r=h_r-1/r\), and \(e_r(t)=\exp(2\pi it/r)\). Each fiber of the alternating column \(h_n\) has odd length and alternating sum \(h_r\). Hence \(M=n(I-\Pi)h_n+1=p h_p+q h_q\), with \(M(0)=p+q\). Project the product \(M(x)M(x+1)\) back onto the relation space. The single-coordinate terms vanish and the cross terms center, leaving \(nF(x)\), where
\[
 F(x)=g_p(x)g_q(x+1)+g_p(x+1)g_q(x).
\]
At \(t=qk+pl\bmod n\) the mean-normalized Fourier transform with negative exponent gives
\[
 \widehat F(t)=\widehat g_p(k)\widehat g_q(l)(e_p(k)+e_q(l)),\qquad
 \widehat g_r(k)=\frac{2}{r(1+e_r(-k))}\quad(k\ne0),\qquad \widehat g_r(0)=0.
\]
The geometric sum gives the local formula. At \(k=(p\pm1)/2,\ l=(q\pm1)/2\), each local squared magnitude is at least \(4/\pi^2\) and the phase sum has magnitude at least \(2\cos((\pi/p+\pi/q)/2)\ge1\). The energy \(Z=\mathbb E_x|F(x)|^2\le4\) by the triangle inequality in \(L^2\). Thus each signed label \(t_*=(\pm p\pm q)/2\) has probability at least \(4/\pi^4>1/25\). Either \(t_*^2+n\) or \(t_*^2-n\) is a square, yielding both primes by multiplication checks. With interval mass estimates accurate to \(1/200\), bisect and keep children estimated at least \(1/40\). At most 50 disjoint children survive at any depth, including all four peaks.

A single finer reading also determines \(p+q\). The circular autocorrelations of \(h_r\) at \(d=1,2\) are \((-1)^d(1-2d/r)\). Subtracting \(1/r^2\) and dividing by \(V_r=1-r^{-2}\) gives the first two real local Fourier moments \(m_r(1)=-(r-1)/(r+1)\) and \(m_r(2)=1-4r/(r^2-1)\). Expanding the phase sum in \(|\widehat F|^2\) gives
\[
 C=\mathbb E_{t\sim|\widehat F|^2/Z}\cos(2\pi t/n)=\frac{2m_p(1)m_q(1)+m_p(2)+m_q(2)}{2+2m_p(1)m_q(1)},\qquad
 p+q=\frac{(1-C)(n+1)^2}{n-1+(1-C)(n+1)} .
\]
Clipping a reading to \([-1,1]\) and using the derivative bound \((n+1)^2/(n-1)<2n\), absolute error \(1/(8n)\) suffices for rounding.

**Sampling physical sites and local frequency indices.** If \((x+1,n)=1\), neither local sign wraps at the shift and \(F(x)=-2h_p(x)h_q(x)+2/n\). A uniform site retained on this gcd test with probability \((1-1/n)^2\) is a subprobability of the exact site law \(|F(x)|^2/(nZ)\). On the remaining branch, of probability \(\rho\le1/p+1/q+2/n\), trial division finds \(p\). The exact \(Z=2(V_pV_q+D_pD_q)\), \(D_r=-(1-1/r)^2\), follows from the same autocorrelations. The residual can now be sampled by subtracting the retained mass at each proposed uniform site and using constant density envelope since \(|g_r|\le4/3\) and \(Z\ge2V_pV_q\). This costs \(O(1/\rho)\) draws conditional on taking the branch, hence polynomial expected bit work overall.

The signed odd offsets \(i=2k-p,\ j=2l-q\) of a Fourier sample also have an exact sampler. Define \(w_r(i)=[r\sin(\pi i/(2r))]^{-2}\) for \(0<|i|<r\), and zero otherwise. Propose the two offsets independently with \(\nu(\pm(2s-1))=1/(2s(s+1))\) per sign (take the integer part of the reciprocal of a uniform ticket for the magnitude index \(s\)). Since \(w_r(i)\le i^{-2}\le4\nu(i)\), accept with probability
\[
 A=\frac{w_p(i)w_q(j)}{64\nu(i)\nu(j)}
       |\exp(\pi\mathrm{i}\,i/p)+\exp(\pi\mathrm{i}\,j/q)|^2 ,
\]
where \(\mathrm{i}^2=-1\). The mean acceptance is \(Z/64\), bounded below by an absolute constant. Reject any index of magnitude at least \(n\). To compare a uniform ticket \(V\) with \(A\), form \(A_\infty\) by using \(4/(\pi^2i^2),4/(\pi^2j^2)\) for the two weights and 4 for the squared phase sum. If \(p>R\ge2\max(|i|,|j|)\), then \(|A-A_\infty|\le7(i^2+j^2)/R^2\): use \(0\le z-\sin z\le z^3/6,\ \sin z\ge2z/\pi\) for \(0\le z\le\pi/4\) and \(1-\cos u\le u^2/2\). Trial divide up to \(\min(\sqrt n,R)\), choosing \(R\) twice the larger of \(2\max(|i|,|j|)\) and \(\sqrt{7(i^2+j^2)/|V-A_\infty|}\). Upon finding a factor, compare the same ticket \(V\) to the exact \(A\). In the other branch the limiting comparison is certified. Dyadic enclosures suffice for both comparisons. The truncated first absolute moment of each proposal is \(O(\log n)\), and the expected inverse square root of ticket clearance is at most four for every fixed proposal. The resulting work is polynomial in \(\log n\). On the clear branch \(p>2\max(|i|,|j|)\), so \(t_0=(qi+pj)/2\) is the centered representative. Its parity equals \((ni+j)/2\bmod2\), since \(q\equiv np\bmod4\). The factor branch supplies the same mark directly. The sign is also known when \(i,j\) have the same sign or \(|i|\ge|j|\), including all four peaks. Obtaining the unrestricted numerical frequency or its interval masses remains open.

For general odd \(n\) use the projection \(\Pi=I-J-\sum_{r\mid n,\ r\ {\rm prime}}(A_r-J)\), where \(J\) is the global average and \(A_r\) the field-fiber average. Then \(M\) is \(\sum r h_r\) plus a constant. After the shifted product is projected, each distinct prime pair \(r,s\) contributes \(rs\) times its two centered cross terms. Their Fourier supports are disjoint: the pair occupies \(t=(n/(rs))t'\) with \(t'\) a unit mod \(rs\), also at repeated powers. Except for the squarefree semiprime case, any such frequency yields the proper gcd \(n/(rs)\). Among at most \(L^2\) pairs, \(L=\lceil\log_2(2n)\rceil\), one has mass at least \(1/L^2\); its conditional four peaks have the bounds above. The interval search therefore splits every odd input with two or more prime bases with thresholds and errors divided by \(L^2\). Primality and perfect-power checks complete the reduction. Its quarter-exponent conclusion requires interval measurements at that cost.

**Fourier checks.** Exact fiber projections and finite transforms on seven semiprimes from 15 through 505 gave minimum peak probabilities from \(0.1465\) to \(0.1915\). At the two extremes of permitted error, all fourteen interval runs split their inputs in 24–90 readings and both moment roundings succeeded. Six further interval runs split \(175,385,525\). Among 256 physical-site draws on each of 35 and 1,022,117, respectively 90 and zero used the residual branch. The interval and moment reference values were computed with the fixture factors.

## Concentration from independently shifted character tests

The divisor relation at opposite corners 0 and 1 admits a tensor made from literal translates of the same quadratic. This also gives a statement for nonsquare moduli with repeated prime factors. Remove even inputs, primes and perfect powers by the usual elementary tests, and test primes up to 512 by trial division. Write \(f_a(t)=(t-a)(t-a-1)\). Sample independent shifts \(t\) uniformly subject to \(f_0(t)f_1(t)\) being a unit modulo \(n\), and define
\[
 H_c(t)=f_0(t)f_1(t)f_c(t)f_{1-c}(t),\qquad
 B_t(c)={\bf1}_{(\frac{H_c(t)}{n})=+1}.
\]
A shift and the binary weight \(B_t(c)\) can be computed using the unfactored modulus. Rejection for a shift has polynomial expected cost in \(\log n\): the acceptance probability is \(\prod_{p\mid n}(1-3/p)\ge\prod_{p\mid n}(1-1/p)^4\ge(1+\log_2 n)^{-4}\). For the last inequality order the distinct primes increasingly and bound the \(i\)-th factor \(p/(p-1)\) by \((i+1)/i\).

At a prime power where \(c=0\) or 1 the polynomial value \(H_c(t)\) is a unit square for every admitted shift. Hence every idempotent survives the product \(\prod_{\ell=1}^K B_{t_\ell}(c)\). At a prime \(p\) where \(c\) is neither 0 nor 1, \(H_c\) is nonsquare as a polynomial over \(\mathbf F_p\). In fact its multiplicities of linear roots modulo two are obtained by applying \(I+\text{cyclic shift}\) to the parity vector of the four labels \(0,1,c,1-c\). That vector is nonzero, since label 0 occurs just once, and has support at most four. The kernel of \(I+\text{cyclic shift}\) on a single cycle over \(\mathbf F_2\) consists of constants. Since \(p>512\), the resulting multiplicity vector is nonzero. The complete Weil bound for a multiplicative character gives a local character sum of magnitude at most \(7\sqrt p\), since the degree is eight. All three omitted shifts \(0,1,2\) contribute zero to that sum. [R. Lidl and H. Niederreiter, *Finite Fields*, second edition, Theorem 5.41](https://doi.org/10.1017/CBO9780511525926)

If such a \(p\) occurs to odd exponent in \(n\), its conditional mean character has magnitude at most \(7\sqrt p/(p-3)<1/3\). The admitted shift is independent across prime-power components by CRT, and the other local mean characters have magnitude at most one. Thus \(\Pr[B_t(c)=1]\le(1+|\mathbb E(\frac{H_c(t)}n)|)/2\le2/3\). Choose \(K\) with \(n(2/3)^K\le\eta\). Independence across shifts and a union bound give the following two conclusions with probability at least \(1-\eta\).

* For squarefree \(n\), the support is exactly the idempotents. Each nonidempotent disagrees at some prime of odd exponent.
* For any remaining nonsquare \(n\), every survivor other than 0 and 1 gives a proper divisor from either \(\gcd(c,n)\) or \(\gcd(c-1,n)\). Indeed a site for which both are units fails the local equality at every prime, including at least one of odd exponent. The exact idempotents still supply at least two nontrivial survivors when \(n\) has two or more distinct primes.

The bank therefore has \(O(\log(n/\eta))\) public shifts, and a uniform draw from its surviving sites would split any such input with probability at least one half on a good bank. Constructing and evaluating the bank at a specified site have polynomial bit cost in \(\log(n/\eta)\). Sampling uniformly from the surviving sites within the quarter-exponent budget remains open. The direct test \(c(c-1)=0\bmod n\) already recognizes an idempotent at a given site; the character construction establishes concentration for the specified family of shifted tensors.

**Finite checks.** At \(n=15\), direct integer orders on both fibers selected exactly the predicted 60 relations from all 25,960 nonzero vectors of squared norm at most four. At \(n=15,21,35,55,77\), all 4,016 signed rectangles had zero divisors and yielded both factors by pairwise gcd. An independent checker using the single-positive-label scan returned a verified factor on all 192 supplied longer relations across six moduli. A direct Fourier transform of the logarithm at those five moduli had normalized unit-frequency coefficients of absolute value below \(10^{-10}\). At \(n=105,1155\), enumerating all unordered negative pairs for the positive anchors \(0,1\) gave respectively 3 and 7 completions. The complete local character sums were tested for \(p=521,523,541\). On six deterministic seed fixtures at \(n=521\cdot523\) and \(523\cdot541\), all four idempotents and no other sites remained after 15–20 shifts out of each full bank of 42.
