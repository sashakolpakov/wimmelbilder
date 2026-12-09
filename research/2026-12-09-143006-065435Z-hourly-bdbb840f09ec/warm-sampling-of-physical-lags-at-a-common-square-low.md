# Warm sampling of physical lags at a common square low

Let \(n>1\) be odd, \(m\ge1\) a binary integer, \(L=\lceil\log_2(2n)\rceil\), and \(e_b(x)=\exp(2\pi i x/b)\). Put \(F(z)=\sum_{s^2=1\bmod n^2}e_{n^2}(sz)\). On \(u\in(\mathbb Z/n)^\times,\ J_1,J_2\in\mathbb Z/n\), give each triple weight
\[
                 |F(u+nJ_1)|^{2m}|F(u+nJ_2)|^{2m}
\]
and normalize once over all triples. The low \(u\) uses its representative in \([0,n)\). For \(z_j=u+nJ_j\bmod n^2,\ y_j=z_j^2\bmod n^2\), the common square low is \(u^2\bmod n\). Our sole output is the full physical lag
\[
           \Delta=(y_1-y_2)/n\bmod n=2u(J_1-J_2)\bmod n.                    \tag{1}
\]
Division is well defined because changing either lift of \(y_j\) changes the quotient by a multiple of \(n\). Equivalently one can start with two unit roots whose **squares** have equal lows. For each choice of the first root low, any second root low differs by a root of one modulo \(n\), which lifts uniquely to a root of one modulo \(n^2\). Multiplying the second root by that lift preserves \(F\) and its square and identifies the lows. All common unit square lows have the same root multiplicity. [Unit-global replica law and its local coordinates](heavy-cofactors-in-globally-normalized-same-low-replicas.md)

**Theorem.** On the promise \(p>2m\) for every prime divisor \(p\mid n\), \(\Delta\) admits an exact sampler in expected \(\operatorname{poly}(L,\log(2m))\) bit work. On every odd input it admits an exact sampler in expected
\[
             (1+\min\{m^{1/4},n^{1/4}\})\operatorname{poly}(L,\log(2m))     \tag{2}
\]
bit work. Both statements also hold for the separate experiment which first chooses a uniform unit \(u\) and then independently normalizes the two replicas at this low. The global law instead weights \(u\) by its squared one-replica normalizer. The algorithms use the corresponding low law in each branch.

## Exact local promotion when \(p>2m\)

Write \(D=p^e\parallel n,\ P=n/D\), and let \(r=[2P^{-2}u]^{\rm signed}_D\). Define \(k_j\bmod D\) by
\(2P^{-2}z_j=r+Dk_j\bmod D^2\), using signed representatives for \(r,k_j\). CRT gives independent components. The global local triple weight is \(w_r(k_1)w_r(k_2)\) on signed units \(r\) and signed sites \(k_j\), where
\[
 w_r(k)=\cos^{2m}\big(\pi(k+r/D)/D\big).
\]
Indeed the two local roots of one give opposite characters, and each local change of variables is bijective. Write \(\delta=k_1-k_2\bmod D\). From (1) we need \(w=u_D P\delta\bmod D\), where \(u_D=[2^{-1}P^2r]_D\). Thus learning the distribution of \(\delta\) alone generally leaves a correlation with \(u_D\).

Let \(h_a=\binom{2m}{m+a}/\binom{2m}{m}\) for \(|a|\le m\), zero otherwise. Apart from a constant, the Fourier expansion of \(w_r(k)\) is \(\sum_a h_a e_{D^2}(ar)e_D(ak)\). If \(p>2m\), the labels are distinct modulo \(D\), and the row sum is constant. The unit \(u_D\) is therefore uniform in both experiments. The conditional Fourier coefficients of \(\delta\) are \(h_a^2\) on these labels, including the coefficient \(h_0^2=1\) at zero. The phases cancel, so \(\delta\) is independent of \(u_D\). It follows that
\[
 \Pr(p^j\mid\delta)=p^{-j}\quad(0\le j<e),\qquad
 \Pr(\delta=0\bmod D)=C_m/D,\qquad
 C_m=\sum_a h_a^2=\frac{\binom{4m}{2m}}{\binom{2m}{m}^2}.                  \tag{3}
\]
For \(j<e\), summing on the multiples of \(p^j\) kills all labels except those divisible by \(p^{e-j}\), and only zero qualifies. The last identity is Vandermonde convolution.

Multiplication by the independent uniform unit \(Pu_D\) distributes every nonzero valuation stratum uniformly. Thus a local draw of \(w\) starts from a uniform residue and, **only at valuation exactly \(e-1\)**, replaces it by zero with probability \((C_m-1)/(p-1)\). The uniform mass \((p-1)/D\) in this stratum then becomes \((p-C_m)/D\), while the zero atom gains \((C_m-1)/D\). For \(e=1\) the eligible stratum is the unit stratum. In density relative to uniform, the resulting law is
\[
       1+(C_m-1)R_D(w),\qquad
 R_D(w)=
 \begin{cases}1&w=0\bmod D,\\-1/(p-1)&p^{e-1}\mid w,\ w\ne0\bmod D,\\0&\text{otherwise}.\end{cases}       \tag{4}
\]
The same \(R_D(w)\) is the average of \(e_D(cw)\) over all units \(c\), by subtracting the sum over multiples of \(p\) from the complete character sum.

For \(a>0\), multiplying the \(a\) ratios \((m-i+1)/(m+i)\) gives \(h_a\le\exp(-a^2/(2m))\) using \(1-v\le e^{-v}\). Symmetry and Gaussian integral comparison yield \(C_m-1\le\sqrt{\pi m}\). The coin in (3) is computable to \(B\) bits in polynomial work in \(B,\log(2m),L\). Use \(\log((4m)!)+4\log(m!)-4\log((2m)!)\). For \(s=B+C(\log_2(2m)+L+1)\), evaluate small factorials of arguments \(O(s)\) directly. Otherwise use \(O(s)\) terms in the log-gamma Stirling expansion with its positive-real first-omitted-term bound. Taking the direct cutoff a sufficiently large multiple of \(s\) gives a \(2^{-s}\) remainder, since \(|B_{2j}|\le4(2j)!/(2\pi)^{2j}\). The \(O(s)\) Bernoulli numbers and arithmetic guards use polynomially many bits. The bound on \(C_m\) pays exponentiation; refining against a uniform tape gives an exact coin. [Stirling expansion and remainder](https://dlmf.nist.gov/5.11#ii)

## Implementing the promotions without the prime list

Consider bases known to be at least an integer \(X_0\), for which (4) is a probability law. Start with a uniform residue on their joint modulus. Partition \([X_0,n]\) into bands \([X,2X)\) by doubling \(X\). Give each band \(L\) independent uniform tapes, conceptually assigned to its hidden bases in increasing order, with unused positions. Open the band if the minimum tape is at most \(\min(1,\lceil2\sqrt m\rceil/(X-1))\). A closed band makes no promotions. On opening a band, use the factorial-block algorithm of Pollard and Strassen to identify its bases, for example by finding all prime divisors through \(\min(2X,\lfloor\sqrt n\rfloor)\) and testing the remaining cofactor when the square-root limit was reached. Keep only the band's bases. Test the relevant valuation of the original uniform residue, and compare the same assigned tape to \((C_m-1)/(p-1)\). Set the promoted whole components to zero by CRT and keep the original residue on their coprime complement. This gives independent local coins even though the search decision uses their tapes. The cost of refining comparisons is bounded by performing them on all their original unrestricted tapes with known primes. [All prime divisors below a supplied bound](sampling-product-congruences-by-prime-size.md)

Each search costs \(O(\sqrt X\operatorname{poly}(L))\). The opening probability is at most \(O(L\sqrt m/X)\), so the expected cost of all the searches is \(O(L\sqrt{m/X_0}\operatorname{poly}(L))\). Empty bands also obey this estimate, and their tape handling takes polynomial work. Under the promise in the theorem take \(X_0=2m+1\), proving its first assertion. This includes distinct balanced semiprimes \(p\le q\le Rp\) for \(m<\sqrt{n/R}/2\).

## Exact draws at supplied components

Here \(p,e,D\) are known, while \(m\) can be large. In the per-low model draw \(r\) uniformly on signed units and draw the two \(k\)'s independently at that row. For the global model first draw \(r\) with weights \(w_r(0)^2\) on signed units. Then propose the two \(k\)'s independently from a common envelope \(E(k)\ge w_r(k)/w_r(0)\) whose mass satisfies
\[
 \sum_k E(k)\asymp\max(1,D/\sqrt m),\qquad
 \sum_k w_r(k)/w_r(0)\gg\max(1,D/\sqrt m)
\]
uniformly in \(r\). Accept each proposed \(k\) with its relative weight divided by \(E(k)\). Keep the triple only if both coins accept in this attempt; otherwise redraw the row as well. The final weight is proportional to \(w_r(k_1)w_r(k_2)\), and the success probability is bounded below. The shifted-cosine envelope takes value one inside twice the rounded width and \(2^{-2j}\) on its \(j\)-th outer dyadic band, as proved in the binary-power sampler. [Pointwise envelope, lower mass and bit guards](equality-powers-of-centered-digits-and-physical-differences.md#exact-full-draws-with-binary-exponent-and-known-factors)

To draw the preliminary global row, divide all weights by the value at \(r=1\). Integration of \(\tan z\ge z\) bounds their ratios by \(\exp[-2\pi^2m(r^2-1)/D^4]\) for \(|r|\ge1\). Use width \(b=\max(1,\lceil D^2/\sqrt m\rceil)\), envelope one on \(|r|<2b\) and \(2^{-2j}\) on \(2^jb\le|r|<2^{j+1}b,\ j\ge1\), truncated at \((D-1)/2\). Reject nonunits. The envelope mass is \(O(\min(D,b))\). The two sites \(\pm1\) give constant actual relative mass. When \(\min(D,b)\) is large, the unit sites with \(1\le |r|\le\min((D-1)/2,D^2/(16\sqrt m))\) contribute \(\gg\min(D,b)\): their relative weights are bounded below using \(\tan z\le2z\) for these angles, and at least two thirds of a prefix of positive integers are \(p\)-units. Thus this rejection also has constant success probability. Bin lengths and heights give rational proposals. For every weight ratio, compute the difference of log cosines before exponentiation, using an absolute exponential cutoff. Cosines at the finite fine grid have size at least \(D^{-2}\); the rounded widths and dyadic envelopes require only polynomially many guard bits in the input and comparison precision. Exact lazy coins give polynomial expected bit work for either supplied-component sampler.

## Controlling overlaps at an arbitrary prime base

Set \(B_0=\lceil128\sqrt{mL}\rceil\). Find all bases \(p\le B_0\) and their whole powers by the small-prime search; once the full square-root limit is reached, finish the factorization and use the supplied-component sampler throughout. This costs at most \((1+\min\{m^{1/4},n^{1/4}\})\operatorname{poly}(L,\log(2m))\). Otherwise sample the small components exactly. Write the remaining modulus as \(N\), and retain \(P=n/D\) from the original input in each local physical formula.

Consider one remaining \(D=p^e\), so \(p>B_0\) and \(m<n^2\). Formally collect the Fourier coefficients and their truncations as
\[
 g_j(r)=\sum_{a\equiv j\bmod D}h_a e_{D^2}(ar),\qquad
 l_j(r)=\sum_{\substack{a\equiv j\bmod D\\ |a|<p/2}}h_a e_{D^2}(ar).
\]
There is at most one term per truncated label. Uniformly in \(r\),
\[
 \|g-l\|_1\le E:=2m\exp(-p^2/(8m))\le2n^2 e^{-2048L},\qquad
 \|g\|_1,\|l\|_1\le A:=2m+1 .
\]
Also \(g_0\) is positive real and \(|g_0-1|\le E\). In the following averages \(r\) is a uniform signed unit and \(\delta_r=w/(Pu_D)\bmod D\) at the specified physical output \(w\). Define \(V_r=\sum_j |g_j(r)|^2e_D(j\delta_r)\). Character orthogonality in the two digit sums gives the exact physical density relative to uniform:
\[
 D\mu_D(w)=
 \begin{cases}
       \mathbb E_r V_r\,/\,\mathbb E_r g_0(r)^2 &\text{unit-global law},\\
       \mathbb E_r[V_r/g_0(r)^2] &\text{uniform low followed by conditional draws}.
 \end{cases}                                                               \tag{5}
\]
The square of the row sum appears in the first denominator because the unnormalized triples give that row its actual global weight.

Replacing \(g\) by \(l\) in \(V_r\) costs at most \(2AE\) pointwise, by the difference of the squared magnitudes. Replacing either denominator by one costs at most \(8A^2E\) in the resulting density, since \(|V_r|\le A^2\) and \(E<1/4\). For the truncated expression the \(r\)-dependent phases in \(|l_j|^2\) cancel. Each nonconstant retained \(a\) is a unit, and \(u_D\) in the indicated uniform average is a uniform unit. Its character average is consequently \(R_D(w)\). Restoring the omitted scalar sum of \(h_a^2\) costs at most \(E\), since \(h_a\le1\). In either model, (4) therefore approximates \(D\mu_D(w)\) with absolute error at most \((2A+8A^2+1)E<n^{-100}\). This bound is simultaneous over every residue and includes overlap of labels modulo \(D\) as well as the low reweighting.

Let \(\nu_D\) be the probability law with density (4) on the remaining components; it is positive because \(C_m-1\le\sqrt{\pi m}\) and \(p>B_0\) imply \(D\nu_D\ge1/2\). Under CRT their product \(\nu\) and the true product \(\mu\) on \(N\) satisfy
\[
                        |\mu(w)/\nu(w)-1|\le\eta,\qquad \eta=n^{-10}.         \tag{6}
\]
Indeed every individual ratio differs from one by at most \(2n^{-100}\), and there are at most \(L\) factors. For \(N=1\) the small components already suffice.

## Correcting the residual exactly

With probability \(1-\eta\) draw the rough output from \(\nu\) by the promotion procedure starting at \(X_0=B_0+1\). Its expected cost is \(O((1+m^{1/4})\operatorname{poly}(L,\log(2m)))\). With probability \(\eta\) instead obtain the rough factors by trial division. Propose \(w\sim\nu\), and accept it with probability
\[
                         \frac{1+(\mu(w)/\nu(w)-1)/\eta}{2}.
\]
Retry with fresh proposals until acceptance. Bound (6) makes this a valid probability, its \(\nu\)-mean is exactly \(1/2\), and its accepted density gives the residual \((\mu-(1-\eta)\nu)/\eta\). Thus the complete rough output is exact. Combine it with the earlier independent small-component draws by CRT.

For the rare comparison, evaluate \(\mu_D(w)\) directly. In the unit-global model its numerator is \(\sum_{r\ {\rm unit}}\sum_k w_r(k)w_r(k-\delta_r)\) and denominator \(\sum_{r\ {\rm unit}}(\sum_k w_r(k))^2\), using cyclic arguments. In the per-low model normalize the inner autocorrelation by its own squared row sum and then average over signed units. Each needs \(O(D^2)\) weight evaluations. On these rough components \(m/D^2<1\), so every row includes \(w_r(0)\) bounded below absolutely. The product denominator \(\nu(w)\ge (2^{\omega(N)}N)^{-1}\ge n^{-2}\), and \(\eta^{-1}=n^{10}\). These inequalities allow evaluation of the acceptance probability to absolute error \(2^{-b}\) in \(O(n^2\operatorname{poly}(b,L,\log(2m)))\) bit work, by logarithmic evaluation of the binary powers and precision increased for the polynomially bounded divisors of accuracy. In particular this work is polynomial in the *bits* of precision. Uniform lazy comparison and the mean acceptance \(1/2\) give the same numerical invoice per visit to this branch. Its probability \(\eta\) pays this cost and the rare factorization. If \(m\ge n\), one may simply use full factorization at \(n^{1/4}\operatorname{poly}(L)\) followed by the exact local draws. This proves (2).

For the split conic, the Fourier line \(f_1-f_2=1\bmod n^2\) has \(y=f_1+f_2\). At a unit square \(y=z^2\), its amplitude is \(nF(z)\), and it vanishes off unit squares. Thus (1) for the unit-global law is the measured lag on two such lines sharing their low. At the factor-recovering power \(m\asymp d^2\) with \(d\) the smallest whole prime power, this particular warm bound gives \(O(\sqrt d\,\operatorname{poly}(L))\). For balanced semiprimes this is still \(n^{1/4}\operatorname{poly}(L)\); a separate faster full factorization algorithm may always be substituted. [Physical line identity, multiplicity and gcd receiver](factoring-from-a-lag-on-two-split-conic-fourier-lines.md)

The promotion interpretation and the all-input correction were developed in joint discussion of the physical lag.
