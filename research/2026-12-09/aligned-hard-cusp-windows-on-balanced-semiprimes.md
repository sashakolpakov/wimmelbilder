# Aligned hard cusp windows on balanced semiprimes

On a rectangle of balanced prime pairs in one native length band, the expected total absolute contribution of the aligned windows is \(O(XD\log(2J)/m)\). The count includes composite denominators of every factorization type. The argument for summing the row contributions without a smoothness restriction was also obtained independently by the joint divisor-cusp reviewer. The two-coordinate sieve below supplies the prime-pair estimate.

## Inputs and windows

Fix a sufficiently large \(L\) and put \(m=L+\lceil\log_2(L+1)\rceil+9\), \(q=2^m\), \(X=\sqrt{q/m}\), \(V=2\pi m/\log 2\), and \(t=2\pi V/q\). Take two intervals of positive reals, each of length \(\asymp X\) with endpoints \(\asymp X\), whose product rectangle satisfies \(2^{L-2}<xy\le2^{L-1}\) throughout. Constants in these comparisons are fixed across lengths. Draw \(p_1,p_2\) independently and uniformly from the primes in the respective intervals and set \(N=p_1p_2\). The prime number theorem gives \(\asymp X/\log X\) primes in each interval. Conditioning on distinct primes changes upper bounds by \(1+o(1)\). The common band ensures \(N\asymp X^2\), \(N\le q/(64m)\), and the same \(q\) on every draw. [Native length parameters](a-single-kloosterman-heat-coefficient-for-the-divisor-sum.md) · [Prime number theorem](https://dlmf.nist.gov/27.2.E3)

Let \(1\le D\le C\sqrt m\), \(J\ge1\) with \(\log(2J)=o(m)\). For each \(0<|j|\le J\) include all odd denominators
\[
 X/D\le c\le X,\qquad (c,j)=1,\qquad c\mid 2N-jq .
\]
At each such pair allow at most a fixed number of intervals \(I\subset[-C_1m,C_1m]\), each of length at most \(C_2/|j|\), common to the reduced numerators of that row. Choices may depend arbitrarily on \(N,j,c\). This includes the two intervals \(I_+=[1-1/(4|j|),1]\) and \(I_-=[1-1/|j|,1-3/(4|j|)]\) used to prescribe opposite signs. With \(e(z)=\exp(2\pi iz)\) and \(A(\tau)=\sum_{n\ge1}\sigma_1(n)e(n\tau)\), the normalized full row is
\[
 H_c(I)=\frac{2e^{tN}}q\sum_{h\bmod c}^{*}
  \ \sum_{\substack{a\in\mathbb Z\ {\rm odd}\\ a-qh/c\in I}}
    e(-Na/q)A((a+iV)/q).
\]
Row occurrences and overlaps are counted in the sum. The same bound holds for its elementary part obtained by using \(B_c\) below. [Aligned sign windows](selecting-smooth-divisors-for-resonant-hard-cusp-rows.md#a-certified-sign-on-the-actual-input)

## Uniform prime-pair count in a unit product class

For every \(X/D\le c\le X\) and every \(a_0\) coprime to \(c\),
\[
 \#\{(p_1,p_2):p_1p_2\equiv a_0\bmod c\}
 \ll \frac{X^2}{\varphi(c)\log^2 X}.                                    \tag{1}
\]
To prove this, first count integer pairs in the rectangle with \(xy\equiv a_0\bmod c\), \(d_1\mid x,d_2\mid y\), where \((d_1d_2,c)=1\). On dividing out \(d_i\), the integer intervals have counts \(n_i=T_i/d_i+O(1)\), with \(T_i\asymp X\) the original real lengths. Exact character orthogonality expresses the count as
\[
 \sum_{h,k\bmod c}
 \widehat I_1(h)\widehat I_2(k)\,\mathrm{Kl}_c(h,k a'),
 \qquad a'=a_0(d_1d_2)^{-1}\bmod c ,
\]
where \(\widehat I_i(h)=c^{-1}\sum_{n\in I_i} e(-hn/c)\) for the divided integer interval \(I_i\), and \(\mathrm{Kl}_c(h,b)=\sum_{u\bmod c}^{*}e((hu+b\bar u)/c)\). The zero pair contributes \(\varphi(c)n_1n_2/c^2\). A nonzero centered frequency satisfies \(|\widehat I_i(h)|\ll1/|h|\) by the geometric sum.

With both frequencies nonzero the composite Weil–Estermann bound is \(\ll\tau(c)\sqrt{c}\,(c,h,k)^{1/2}\), where \(\tau(c)\) counts the divisors. Majorize the gcd factor by \(\sum_{s\mid(c,h,k)}\sqrt{s}\). Summing \(1/|h|\) over nonzero multiples of \(s\) costs \(O(\log(2c)/s)\), and \(\sum_{s\ge1}s^{-3/2}<\infty\). With one frequency zero the Ramanujan bound is \(|c_c(h)|\le(c,h)\), giving a frequency sum \(O(\tau(c)\log(2c))\) times the zero interval coefficient. Replacing the two integer lengths in the zero pair by the real lengths costs \(O(1+X/c)\). Thus the integer count equals
\[
 \frac{\varphi(c)T_1T_2}{c^2d_1d_2}
 +O\!\left(\tau(c)\sqrt c\,\log^2(2c)
       +(1+X/c)\tau(c)\log(2c)\right).                                  \tag{2}
\]
The error is \(X^{1/2+o(1)}\), uniformly in \(d_i,a_0,c\) here, by \(\tau(c)=c^{o(1)}\). [Weil's bound](https://doi.org/10.1073/pnas.34.5.204) · [Estermann's composite-modulus bound](https://doi.org/10.1112/S0025579300002187)

For completeness, set \(z=X^\delta\) with a fixed small \(\delta>0\) specified below. Split primes at most \(z\) and coprime to \(c\) into the disjoint blocks \((z^{2^{-i-1}},z^{2^{-i}}]\), \(i=0,1,\ldots\), stopping once the upper endpoint is below 2. In every block \(\sum1/p\le C_3\), by partial summation from \(\pi(u)\ll u/\log u\), and its survival product \(V_i=\prod(1-1/p)\) is at least \(e^{-2C_3}\). On each coordinate majorize the indicator of no divisibility by the block primes by the inclusion-exclusion sum through order \(2(t_0+i)\), with \(t_0\) a fixed positive integer. This even Bonferroni upper function is nonnegative. In the independent model of divisibilities with probabilities \(1/p\), its expectation lies between \(V_i\) and \(V_i+C_3^{2(t_0+i)}/(2(t_0+i))!\), by the preceding odd truncation. The product of these expectations over all blocks is at most a fixed constant times \(\prod_i V_i\), since the relative errors have finite sum. The two coordinate upper functions can be multiplied pointwise, and all prime pairs in our rectangle survive the sieve for sufficiently large \(X\) and \(\delta<1\).

In the expansion on one coordinate every squarefree divisor occurs at most once, with coefficient \(+1\) or \(-1\). Each is at most \(z^{\sum_{i\ge0}2(t_0+i)2^{-i}}=z^{4(t_0+1)}\). Applying (2) term by term therefore costs at most \(z^{8(t_0+1)}X^{1/2+o(1)}\) in absolute error. Choose, for example, \(\delta=1/[64(t_0+1)]\). This error is \(O(X^{3/4})\) for all sufficiently large \(X\). In the main term of (2) the factors \(1/(d_1d_2)\) give exactly the expectations in the independent model, separately on each coordinate. The full product over primes through \(z\) satisfies \(\prod_{p\le z}(1-1/p)\le(\sum_{n\le z}1/n)^{-1}\ll1/\log z\) by the finite Euler product. Omitting primes dividing \(c\) costs at most \(c/\varphi(c)\). Hence the main term is
\[
 \ll \frac{X^2\varphi(c)}{c^2}
          \left(\frac{c}{\varphi(c)\log z}\right)^2 .
\]
Since \(\delta\) is fixed and \(\varphi(c)\le X\), this proves (1), including the total sieve error. In particular the desired product residue has probability \(O(1/\varphi(c))\). This bound includes all divisors of \(c\) and requires no factorization to define the input law.

## Summing the aligned rows

On \(|s|=|a-qh/c|\le C_1m\) the transformed height is \(Y=qV/[c^2(s^2+V^2)]\gg_{C_1}X^2/c^2\gg_{C_1}1\). The exact cusp expansion has elementary part
\[
 B_c(s)=[1-q^2/(c^2(s+iV)^2)-6iq/(\pi(s+iV))]/24 .
\]
The transformed nonconstant part has magnitude at most \(q^2/(c^2V^2)\sum_{\ell\ge1}\ell^2 e^{-2\pi\ell Y}\). Including the normalization bounds the absolute value per admitted address, for either part or the full row, by \(O_{C_1}((1+X^2/c^2)/m)\). [Exact cusp expansion](hard-moderate-cusp-rows-and-their-resonant-prime-denominators.md)

As \(h\) runs over units, \(k=ca-qh\) runs once through the odd integers coprime to \(c\) in \(cI\). Inclusion-exclusion over the primes of \(c\), retaining odd integers at each divisor, gives at most
\[
 \frac{|I|\varphi(c)}2+O(2^{\omega(c)})\ll\frac{\varphi(c)}{|j|}
\]
admitted sites. Here \(\omega(c)\) counts distinct primes. The bound holds uniformly for all endpoints since \(2^{\omega(c)}=c^{o(1)}\), \(\varphi(c)\ge c/(1+\log_2 c)\), and \(c\ge X/D\) while \(J=q^{o(1)}\). In particular it permits intervals selected after seeing the primes.

Now \(c\mid 2N-jq\) is the unit product class \(N\equiv j(q/2)\bmod c\), since \(c\) is odd and \((j,c)=1\). Its probability by (1) cancels the factor \(\varphi(c)\) in the site bound. By summing magnitudes one obtains
\[
 \mathbb E\sum_{j,c,I}|H_c(I)|
 \ll \frac1m\sum_{1\le |j|\le J}\frac1{|j|}
          \sum_{X/D\le c\le X}(1+X^2/c^2)
 \ll \frac{XD}{m}\log(2J).                                               \tag{3}
\]
If \(\log(2J)=O(m^{1/4}(\log m)^{3/4})\), (3) is \(o(X)\) even at \(D\asymp\sqrt m\). Markov's inequality bounds the probability of a contribution exceeding any fixed positive fraction of \(X\) by \(o(1)\). The bound holds simultaneously for input-dependent subcollections and coefficients of modulus at most one, since the total site majorant is independent of those choices. For a product of two distinct balanced primes, \(\sigma_1(N)-(N+1)=p_1+p_2\asymp X\). Thus these narrow aligned windows give only \(o(X)\) in probability toward that scalar gap. This is a population estimate on the stated rectangle. Individual aligned examples can have much larger contributions. [Explicit composite-denominator construction](rough-denominators-and-aligned-composite-cusp-rows.md)
