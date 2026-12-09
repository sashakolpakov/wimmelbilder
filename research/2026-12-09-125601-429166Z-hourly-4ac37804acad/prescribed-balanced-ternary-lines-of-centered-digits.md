# Prescribed balanced ternary lines of independent centered digits

Let \(n>1\) be odd and supply the exact count \(r=\omega(n)\le4\). For \(m\ge1\) supply arbitrary low digits \(0\le u_i<n\). Independently draw \(U_i=u_i+nj_i\bmod n^2\) from the law proportional to \(\left|\sum_{z^2=1\bmod n^2} e_{n^2}(U_i z)\right|^2\), conditional on its indicated low. Here \(e_D(v)=\exp(2\pi i v/D)\), and \([v]_D\) is the least nonnegative residue. Given offsets \(b_1=0,b_2,\dots,b_m\bmod n\), prescribe the line
\[
 \mathcal L_b=\{j_i=c_i x+b_i\bmod n,\quad 1\le i\le m\},
 \qquad c_i=3^{i-1},\quad x=j_1 .
\]

One can compute \(n^{m-1}\Pr(\mathcal L_b)\) to absolute or relative error \(2^{-v}\) in \(\exp(O(m))\operatorname{poly}(v,\text{input bits})\) bit work. Conditional on this line, the complete path of any fixed-depth tree of affine strided interval tests of the digit vector has an exact sampler in \(\exp(O(m))\operatorname{poly}(\text{input bits})\) expected bit work. The polynomial assumes polynomial-time construction of the tests from the public input and preceding bits. One may also draw and freeze independent public randomness for those rules. The test depth is fixed independently of \(m\). In particular, the observation need not specify all the hidden words. This extends the two-copy calculation and arose in joint discussion of its normalization. [The prescribed lag of slope three](lag-conditioned-affine-tests-of-two-centered-digits.md)

## The probability of a line

For each whole prime power \(D=p^e\parallel n\) put \(P_D=n/D\). Conditional on \(u_i\), the density of \(j_i=y\bmod D\) relative to uniform is
\[
 f_{i,D}(y)=1+\tfrac12\sum_{z=\pm2}e_{D^2}(P_D^{-2}u_i z)e_D(P_D^{-1}yz).
 \tag{1}
\]
The inverses are in the indicated residue rings. Expanding the local two-root squared magnitude gives the mean-one density (1) on each CRT coordinate. The coordinates are independent over \(D\), and independence also holds across the \(m\) draws. In particular \(f_{i,D}\) is one plus a cosine at a \(D^2\)-th root of unity. As \(D\) is odd,
\[
 2/D^4\le 1-\cos(\pi/D^2)\le f_{i,D}(y)\le2.
 \tag{2}
\]
The first inequality follows from \(\sin a\ge2a/\pi\) on \([0,\pi/2]\). [Conditional sign expansion at any low digit](exact-centered-norm-tests-with-up-to-four-distinct-primes.md)

Define \(V_D(x)=\prod_i f_{i,D}(c_i x+b_i)\) and \(\mu_D=D^{-1}\sum_{x\bmod D}V_D(x)\). Since the first coordinate is \(x\), each site of a local line occurs once. Independence gives
\[
 n^{m-1}\Pr(\mathcal L_b)=\prod_{D\parallel n}\mu_D,\qquad
 x\bmod D\mid\mathcal L_b\ \text{has density }V_D/\mu_D
 \tag{3}
\]
with independent conditioned CRT coordinates. The product runs over whole prime powers. Every term is strictly positive.

Each of the \(3^m\) words \(z=(z_i)\in\{0,2,-2\}^m\) in \(V_D\) has \(x\)-frequency \(P_D^{-1}\lambda(z)\bmod D\), with \(\lambda(z)=\sum_i c_i z_i\). Balanced ternary gives the \(3^m\) distinct even integers between \(-(3^m-1)\) and \(3^m-1\), including only one zero. Indeed after division by two the successive three translates of the interval for the preceding digits are consecutive and disjoint. If \(D>3^m-1\), only the zero word contributes to the mean and \(\mu_D=1\).

By trial division through \(3^m\) acquire all whole prime powers whose base is at most \(3^m\). This costs \(\exp(O(m))\operatorname{poly}(\log n)\) bits of work, even using all successive integers and removing each divisor completely as encountered. Let \(P\) be their product and \(N=n/P\). For a known \(D\le 3^m-1\) sum the \(D\) positive terms defining \(\mu_D\). All other means in (3) are one. Each local mean lies between \((2/D^4)^m\) and \(2^m\), so their product is at least \(n^{-4m}\) and at most \(2^{mr}\). Precision \(v+O(m\log(2n)+m+\log(m+1))\) per cosine suffices for both errors by bounded product propagation, rational summation and these lower bounds. Only \(\exp(O(m))\) terms are evaluated. When every whole \(D>3^m-1\), the probability is exactly \(n^{1-m}\) for every offset vector. In that case the vector \(([j_i-c_i j_1]_n)_{i=2}^m\) is uniform. One may draw any independently samplable vector anchor from its prior and then use the line sampler at its required translated offsets to condition their sum on a prescribed value.

## Named prime powers and the remaining coefficient

At a known \(D>3^m-1\) propose \(x_D\) uniformly and accept with probability \(V_D(x_D)/2^m\). The mean acceptance is \(2^{-m}\). At a known \(D\le3^m-1\), compute all the cumulative masses of the \(D\) sites normalized by \(D\mu_D\), and locate a single uniform binary fraction between these boundaries by progressively refining the enclosures. For \(v\) fractional bits of absolute CDF precision, (2) gives an \(O(m\log(2D)+m+\log(m+1))\) addition to the working precision. Reading \(v+3\) random bits leaves ambiguity probability \(O(\min(1,D2^{-v}))\) after that refinement. Polynomial precision cost per site and \(D\le3^m\) give \(\exp(O(m))\operatorname{poly}(\text{input bits})\) expected work, without rejection on a small line probability. For the acceptance coin in the first case there is just one boundary per trial, and evaluating \(V_D/2^m\) to \(v\) fractional bits takes polynomial bit work in \(v,m,\log n\). Combine the independent accepted coordinates into \(x_P=[x]_P\), with \(x_P=0\) for \(P=1\). When \(N=1\) this is already the whole parameter \(x\).

Otherwise put \(x=x_P+Ps\), \(s\bmod N\). The conditional density relative to uniform \(s\) is \(\sum_k C(k)e_N(ks)\). For each \(i\), let \(Z_i\bmod N^2\) encode its labels on the squares of the whole prime powers in \(N\), and let \(a_i\) count its nonzero local labels. The product of the corresponding terms in (1) has frequency \(k=[\sum_i c_iZ_i]_N\) and coefficient
\[
 2^{-\sum_i a_i}
 e_{N^2}\!\left(P^{-2}\sum_i u_iZ_i\right)
 e_N\!\left(P^{-1}\sum_i(c_i x_P+b_i)Z_i\right).
 \tag{4}
\]
Folding the CRT character onto \(N^2\) multiplies its argument by \(P^{-2}\). Inserting \(n=PN\) and the value of \(x\) gives both the \(P^{-1}\) constant phase and the positive \(s\)-frequency. Formula (4) needs no further normalization since the local means on \(N\) all equal one.

Every difference of two distinct word sums is twice a nonzero integer of magnitude at most \(3^m-1\), so the difference is a unit modulo \(N\). For a supplied frequency \(k\), compute \(g_z=\gcd(N,k-\lambda(z))\) over the \(3^m\) words. These pairwise coprime gcds must have product \(N\) for a hit. On a hit each block specifies all \(m\) labels and is a unitary divisor of \(N\). The CRT on the block squares recovers each \(Z_i\). For its active block product \(E_i=\prod_{z:\,z_i\ne0}g_z\), we need \(a_i=\omega(E_i)\). The counts of \(E_i,N/E_i\) sum to the known \(\omega(N)=r-\omega(P)\). One and prime powers have recognizable counts zero and one by exact integer roots and primality testing. If neither side has such a count, both must have two. This evaluates (4) for each requested hit in \(\exp(O(m))\operatorname{poly}(\text{input bits},v)\) work to \(v\) fractional bits. There are at most \(S=3^{m\omega(N)}\) hits and each coefficient has modulus at most one.

## Exact path selection

On the line each affine test becomes \([C(x_P+Ps)+D_0]_n\in I\). Writing \(r_0=[Cx_P+D_0]_P\), its least residue is \(r_0+P[Cs+(Cx_P+D_0-r_0)/P]_N\). Restricting the cyclic interval \(I\) to the sites \(r_0\bmod P\) therefore gives a single cyclic interval modulo \(N\), allowing the empty and full intervals. All leaf indicators are products of a fixed number \(h\) of one-dimensional interval factors.

For a leaf indicator \(H(s)\), its \(N^{-1}\sum_s H(s)e_N(ks)\) has the nonnegative dyadic Fourier envelope of the univariate test algorithm. The envelope mass on a frequency interval is computed by fixed-dimensional lattice counting in \(\operatorname{poly}_h(\log n,\text{written parameters})\) work. Its total is at most \(B=(1+2\lceil\log_2(2N)\rceil)^h\). Bisection pruning at envelope mass \(\varepsilon\) uses \(O((1+B/\varepsilon)\log(2N))\) queries and discards leaf terms of total modulus at most \(S\varepsilon\). At retained, verified frequencies the physical leaf character sums are evaluated by the same fixed-dimensional weighted counting. Dimension depends on test depth and the single parameter \(s\). [Envelope, weighted sums and lazy CDF comparison](exact-centered-norm-tests-with-up-to-four-distinct-primes.md)

Use \(\varepsilon=2^{-v}/(16\cdot 2^h S)\) at refinement \(v\), pricing each retained weighted term to that absolute error. All cumulative leaf boundaries have error at most \(2^{-v}/8\). Comparing to one independent uniform fraction leaves ambiguity probability \(O_h(2^{-v})\), also when boundaries coincide. Through \(v=\lceil\log_2(2N)\rceil\) the per-level cost is \(2^v\exp(O(m))\operatorname{poly}_h(\text{input bits})\). On the \(O_h(1/N)\) ambiguous branch thereafter scan all \(N\) addresses once, cache the at most \(S\) hits and use those terms for subsequent refinements. Geometric ambiguity pays for polynomial precision growth. This proves the claimed expected work for the entire transcript. It prices full coordinates on the named prime powers and the specified hard decisions on the remaining component.

## Other supplied slopes

The same argument applies to binary integer \(c_i\), \(c_1=1\), when supplied named whole prime powers form \(P\), \(N=n/P\), and all \(3^m\) words have pairwise unit differences \(\lambda(z)-\lambda(z')\bmod N\). For \(N=1\) the latter condition is vacuous. Check the named primes and exponents by primality, exact division and coprimality, and check the difference condition by \(O(9^m)\) gcds. On \(N\) this certificate suffices for (3) with local means one and for (4), independently of the sizes of the slopes. Written slope lengths enter the polynomial bit cost.

There is also a uniform way to handle arbitrary collisions on each named \(D\). Compute \(\mu_D\) by summing (1) over just the zero-frequency words in the product expansion, enumerating all \(3^m\) words and checking \(D\mid\lambda(z)\). Each summand is a rational-angle phase times a dyadic rational of modulus at most one. Bound (2) gives the same \(O(m\log(2D)+m+\log(m+1))\) additive guard for relative evaluation even with cancellation. The nonnegative function \(V_D\) has at most \(3^m\) distinct frequencies. Each Fourier coefficient has modulus at most its mean, so \(V_D(x)\le3^m\mu_D\) everywhere. Accept uniform \(x\bmod D\) with probability \(V_D(x)/(3^m\mu_D)\) by a lazy certified comparison. The acceptance rate is exactly \(3^{-m}\). This permits an arbitrary distribution of label collisions on the known components at the stated cost. The pairwise unit certificate on an unfactored remaining component is still part of this extension.
