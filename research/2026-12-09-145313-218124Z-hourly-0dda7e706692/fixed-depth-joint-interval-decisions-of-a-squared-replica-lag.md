# Joint interval decisions on one squared replica lag

For odd \(n>1\) put \(L=\lceil\log_2(2n)\rceil\) and \(F(z)=\sum_{s^2=1\bmod n^2} e_{n^2}(sz)\), where \(e_N(t)=\exp(2\pi i t/N)\). Given \(m\ge1\), weight triples \((u,J_1,J_2)\), with \(u\in(\mathbb Z/n)^\times\) and \(J_i\bmod n\), by \(|F(u+nJ_1)F(u+nJ_2)|^{2m}\) and normalize over all triples, taking \(u\in[0,n)\). Form the squared scalar lag \(A=[2(J_1-J_2)]^2\bmod n\). A binary tree of depth at most \(d\) tests whether \([aA+\beta]_n\) belongs to a supplied cyclic interval. Each stride, offset and interval can depend on preceding answers. Write \([x]_N\) for the least nonnegative residue.

**Theorem.** For fixed \(d\) and a supplied bound \(h\ge\omega(n)\), the entire transcript on this one \(A\) has an exact sampler on unfactored \(n\). Its expected bit cost is at most
\[
     O\big(2^d(1+h)M_h^2\big)\operatorname{poly}_d(m,L,\text{written test lengths}),
     \qquad M_j=C^j,\quad C=4(1+\lceil2\sqrt m\rceil).
\]
One may cap \(h\) at \(L\). For fixed \(h\) this is polynomial in numerical \(m\) even for arbitrarily small nonempty leaves. The theorem applies to arbitrary integer strides, including nonunits. Its single-lag law and one-interval foundations are derived in [Quadratic phase coins and interval bins](quadratic-phase-coins-and-interval-bins-of-a-squared-replica-lag.md) and [Arbitrary intervals of a squared replica lag](arbitrary-intervals-of-a-squared-replica-lag.md).

## Local laws and affine fibers

Use the valuation preprocessing of the one-interval sampler just cited. Here are its inputs to the proof. Remove and price by trial division the prime bases through \((16(m+1))^{128}\). Sample the actual pair at their full powers, including the global low tilt. On the remaining part, every \(p>2m\). At a whole \(D=p^e\), the local coordinate of \(W=2(J_1-J_2)\) is \(P x_D\bmod D\), with \(P=n/D\). The \(x_D\) are independent with density relative to uniform
\[
  f_D(x)=\sum_{|j|\le m} h_j^2e_D(jx),\qquad
  h_j=\binom{2m}{m+j}/\binom{2m}{m},\qquad
  0\le f_D(x)\le C_m:=\sum_jh_j^2\le1+\sqrt{\pi m}.
\]
The physical lag is a unit times \(W\). Draw its marginal on the remaining modulus and retain only its gcd with that modulus. This gives the true vector of local valuations. Trial division factors the gcd in expected polynomial work because the chance of hitting a base \(p\) is at most \(C_m/p\). Discard the auxiliary draw, sample the coordinates on each hit conditional on the indicated valuation, and retain their squares with the original cofactor. The untouched coordinates stay independent, now conditioned on \(p\nmid x_D\). These preparations take expected \(\operatorname{poly}(m,L)\) work. [Exact gcd promotion and hit-stratum sampling](arbitrary-intervals-of-a-squared-replica-lag.md#conditioning-on-divisibility-of-the-lag)

In the remaining calculation the modulus is \(N\), with at most \(j\) unknown prime bases. Define
\[
 X_N=\sum_{D\parallel N}(N/D)x_D\pmod N,\qquad V=[c+sX_N^2]_N,
\]
where the sum is over whole prime powers and \(s\) is a known unit. Initially, if \(K=n/N\) and \(v_0=A\bmod K\) is the acquired small-and-hit residue, write \([A]_n=v_0+K V\). Then \(c=-K^{-1}v_0\bmod N\) and \(s=K\bmod N\), since \(W\equiv K X_N\bmod N\). Take \(v_0=0\) if \(K=1\); if \(N=1\) the original transcript is known. The following affine pullback applies both now and at each recursive step. For \(z=r+S y\), \(N=SR\), \(0\le r<S\),
\[
 [a z+\beta]_N=[a r+\beta]_S+ S[a y+\lfloor(a r+\beta)/S\rfloor]_R.
\]
Thus intersecting a cyclic interval with this progression gives a cyclic interval on the new affine test, possibly empty or full. The displayed integer carry works for signed strides and offsets as well.

For a known \(D=p^e\parallel N\), the local unit probability \(U_D\) before conditioning is \(1-C_m/p\) if \(e=1\) and \(1-1/p\) otherwise, so \(U_D>1/2\). The density of \(V\bmod D\) at a supplied \(r\), relative to uniform, is zero unless
\[
                  x^2=(r-c)/(s(N/D)^2)\pmod D
\]
has a unit root. When it does, its density is \(\rho_D(r)=2 f_D(x)/U_D\), independent of the choice of sign. Hence \(0\le\rho_D\le C\). Testing a unit square modulo \(p\), finding a root there and lifting by its unit derivative take expected polynomial bit work once \(p\) is known. The harmonic sum takes polynomial work in \(m,L\) and the precision. Products of these densities give the full point density, bounded by \(M_j\). [Unit-square density and root evaluation](arbitrary-intervals-of-a-squared-replica-lag.md#two-estimates-on-the-remaining-unit-squares)

## Counting a leaf and sampling a site in it

A proposed leaf is a set \(E\) of residues satisfying at most \(d\) cyclic interval tests, with complements for negative decisions. Split wrapped intervals into at most two pieces each. On each resulting piece use one integer \(z\in[0,N)\) and one quotient per tested stride. For an ordinary interval \([l_i,u_i)\), the constraint is \(l_i\le a_i z+\beta_i-Nq_i\le u_i-1\). Every valid \(z\) determines all quotients uniquely. These bounded rational polytopes have dimension at most \(d+1\). Count their integer points exactly to obtain \(b=|E|/N\) in polynomial time at fixed \(d\). Adding \(z\le t\) gives every prefix count; drawing an integer rank and bisecting draws a uniform member of any nonempty \(E\). [Barvinok and Pommersheim, Algorithm 5.2](https://library.slmath.org/books/Book38/files/barvinok.pdf#page=22)

For \(b>0\) write \(t_E=\Pr(V\in E)\). We construct a coin of mean \(t_E/(M_j b)\) at cost at most \(O((1+j)M_j/b)\operatorname{poly}_d(m,L,\text{test lengths})\). If all factors are known, draw \(z\) uniformly in \(E\) and return a coin of mean \(\prod_D\rho_D(z)/M_j\). This proves the formula even with unused prime-count allowance. At \(N=1\) the empty product is one.

## The search at density \(b\)

Set \(H=(1+2L)^d\) and \(T=\lceil(8H M_j/b)^2\rceil\). Search for a prime factor up to \(\min(T,\lfloor\sqrt N\rfloor)\) by the factorial method of Pollard and Strassen. Its cost is \(O((1+\sqrt T)\operatorname{poly}(L))\), including an empty search. If the square-root limit is reached, complete the factorization within this cost and use the known-factor coin. [Factorial prime-range search](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

If the search finds \(p\), extract its whole power \(S=p^e\parallel N\) and put \(R=N/S\). Draw \(z\) uniformly in \(E\), retain \(r=[z]_S\), and open a coin of mean \(\rho_S(r)/C\). On failure return zero. For an open coin take the fiber \(E_r=\{y\bmod R:r+Sy\in E\}\) using the affine pullback above. Its relative size is \(b_r=|E_r|/R>0\). Since \(X_N\equiv S X_R\bmod R\), the conditional digit \((V-r)/S\bmod R\), given \(V=r\bmod S\), has offset \(S^{-1}(c-r)\) and unit stride \(sS\) on \(X_R^2\). Return the recursive coin for this fiber and allowance \(j-1\). A zero-density residue never requires a conditional draw. Independence across coprime components gives the success probability
\[
    \sum_{r:b_r>0}\frac{b_r}{S b}\frac{\rho_S(r)}{C}
                 \frac{t_{E_r}}{M_{j-1}b_r}=\frac{t_E}{M_j b}.
\]
The same cancellation prices the work: over the initially drawn \(r\), \(\mathbb E[1/b_r]=\#\{r:b_r>0\}/(Sb)\le1/b\). Multiplication by the probability of reaching the recursive call can only reduce the nonnegative cost. As there is at most one call per level, its bound adds to the present \(O(HM_j/b)\) search cost.

## The Fourier coin after an empty search

The remaining case has \(N>1\), \(j\ge1\) and all its prime factors greater than \(T\). For an address \(a\bmod N\) put \(Q=N/(a,N)\) and \(\Phi(a)=\mathbb E e_N(aV)\). Then
\[
                     |\Phi(a)|\le M_j/\sqrt Q .
\]
For details, a local factor on \(D\) uses coefficient \(\gamma=as(N/D)\) on \(x_D^2\); take the offset phase \(e_N(ac)\) outside the product. Insert \(f_D/U_D\) and subtract multiples of \(p\) from each complete quadratic sum. The complete normalized sum for harmonic \(k\) has modulus at most \(\sqrt{(a,D)/D}\) by gcd reduction and square completion. The subtracted term is \(1/p\) times a normalized sum with modulus \(D/p\), quadratic coefficient \(p\gamma\) and linear coefficient \(k\); its magnitude satisfies the same bound since \((p\gamma,D/p)\le p(a,D)\). The sum on modulus one is one. Multiplication by \(2 C_m/U_D\le C\) bounds each active factor. At \(D\mid a\) the normalized factor is exactly one. Thus only primes dividing \(Q\) require computation. After factoring \(Q\), lift each prime to its full exponent in \(N\) by division, recovering the actual cofactor \(N/D\). The explicit quadratic Gauss formulas then evaluate \(\Phi(a)\) to any required absolute precision in polynomial work in \(m,L\) and the precision in bits. [Complete and unit-restricted Gauss evaluations](arbitrary-intervals-of-a-squared-replica-lag.md#two-estimates-on-the-remaining-unit-squares)

For each test interval let \(K_i(k)=N^{-1}\sum_{x\in I_i}e_N(-kx)\). Use the dyadic weights \(v(0)=1\), \(v(k)=2^{-\lfloor\log_2|k|\rfloor}\) on signed nonzero representatives. The geometric sum gives \(|K_i(k)|\le v(k)\), and \(V_0=\sum_k v(k)\le1+2L\). Draw \(k_i\) independently with probabilities \(v(k_i)/V_0\) by choosing signed dyadic shells with weights equal to their size times their per-site weight. Put \(a=\sum_i a_i k_i\bmod N\) and
\[
  Z=\operatorname{Re}\!\left[\Phi(a)\prod_i
       \frac{K_i(k_i)e_N(k_i\beta_i)V_0}{v(k_i)}\right].
\]
Replace \(Z\) by zero whenever \(a=0\). In the Fourier expansion the excluded terms sum to the exactly counted uniform baseline \(b\), including all tuples with cancelling frequencies. Hence \(\mathbb EZ=t_E-b\). On a nonzero address, \(|Z|\le HM_j/\sqrt Q\) and \(Q>T\).

At zero address return a coin of mean \(1/M_j\). At a nonzero address set \(\theta=2HM_j/(b\lfloor\sqrt Q\rfloor)\), which lies in \((0,1)\) by the choice of \(T\). With probability \(1-\theta\) return the same baseline coin. On opening, factor \(Q\) and return a coin of mean
\[
                         M_j^{-1}\big(1+Z/(\theta b)\big).
\]
Since \(|Z|/(\theta b)\le1/2\) and \(M_j\ge4\), this is a probability at every tuple. Its mixture has the desired mean \(t_E/(M_j b)\). Factoring costs \(Q^{1/4}\operatorname{poly}(L)\); multiplying by this tuple's gate probability bounds its expected contribution by \(O(H M_j/b)\operatorname{poly}(L)\). All rational gates and lattice counts have polynomial bit length in \(L,d,\log M_j\). In the open comparison \(\theta b\ge1/\sqrt N\), so the additional guard from the division is \(O(L)\) bits. Uniform lazy comparisons and the positive square-root tests above include their expected precision and retry costs. These estimates give the claimed induction bound.

## Obtaining the whole transcript

Conditional on the acquired preprocessing values, draw a uniform word modulo the remaining modulus, run the given tree at that word with the pulled-back tests, and take its reached leaf \(E\) as proposal. Accept using the coin above with allowance \(h\). Each nonempty leaf is proposed with probability \(b\), so the mean acceptance is \(1/M_h\) and the accepted path has its true joint law. Moreover \(\mathbb E[1/b]\) under this proposal equals the number of nonempty leaves, at most \(2^d\). Independent retries therefore give the stated expected cost even when some leaves contain one word. Averaging over the directly sampled components completes the proof. The uniform-leaf proposal, density-dependent prime search, and recursive fiber correction were developed in discussion with ROOT.
