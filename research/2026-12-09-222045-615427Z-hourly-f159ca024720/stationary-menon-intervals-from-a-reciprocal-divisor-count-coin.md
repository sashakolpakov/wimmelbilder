# Stationary Menon intervals from a reciprocal divisor-count coin

Let \(n>1\) be odd. Write \(L=\lceil\log_2(2n)\rceil\), let \(\tau(n)\) count the positive divisors and let \(\varphi\) denote Euler's totient. Suppose a source gives independent bits with success probability \(x=1/\tau(n)\) at this single modulus. The stationary Menon residue has law
\[
       \Pr(r=z)=\frac{\gcd(z,n)\,\mathbf1_{\gcd(z-1,n)=1}}
                           {\varphi(n)\tau(n)} .
\]
Given a written partition of the residue circle into intervals with integer endpoints, the cell containing \(r\) has an exact sampler with polynomial expected bit work and polynomial expected calls to the source. Every call uses \(n\). Refining the partition also returns the zero flag and all membership bits for an overlapping interval list on the same residue. Conditioning on \(r\ne0\) costs at most four trials in expectation. A numerical value of \(\tau(n)\) implements the source by drawing a uniform integer. [The stationary unit-action law](menons-normalizer-for-a-critical-unit-action.md)

Conversely, a single zero flag at \(n\) supplies the reciprocal-count bit. Even if the only observations available are singleton bits conditioned on nonzero, a reduction using one padded modulus gives the bit with constant expected calls.

## Divisor grids on a common tape

Choose \(m\mid n\) uniformly and put \(d=n/m\). Draw \(u\) uniformly in \(0\le u<m\) subject to \(\gcd(du-1,n)=1\), and set \(r=du\). Each prime \(p\mid m\) with \(p\nmid d\) excludes the residue \(u=d^{-1}\bmod p\). Let \(S\) be the product of these primes. The size of the allowed grid satisfies
\[
 B_m=m\prod_{p\mid S}(1-1/p)\ge\varphi(m),\qquad
 \varphi(d) B_m=\varphi(n).
\]
For an admissible \(z\), the total probability of \(z\) is thus \(\sum_{d\mid\gcd(z,n)}\varphi(d)/(\varphi(n)\tau(n))\), the stationary mass. The algorithm uses this representation without drawing its hidden divisor.

For \(0\le z<h\), let \(F_m(h)\) be the prefix probability on grid \(m\). Inclusion-exclusion on \(S\) evaluates it exactly from the factors of \(m\). Each divisor \(v\mid S\) prescribes one class modulo \(v\), hence one progression of step \(dv\) on the physical circle. Its count differs from \(h/(dv)\) by at most one. The main terms sum to \(h B_m/n\), including when \(m,d\) share primes. Consequently, writing \(\omega(m)\) for the number of prime bases,
\[
  |F_m(h)-h/n|\le\Delta_m,\qquad
  \Delta_m=2^{\omega(m)}/\varphi(m),\qquad \Delta_1=1.
\]
The exact computation takes at most \(2^{\omega(m)}\operatorname{poly}(L)\) bit operations per endpoint.

Split wrapped cells at zero and sort the distinct endpoints. Write \(K\) for the number of resulting cells. A one-cell answer is immediate. Draw a uniform binary tape \(V\in[0,1)\); let \(i_0\) be its cell under the uniform residue law. Let \(\eta\) be its distance to the nearest interior cumulative endpoint \(h/n\). For this tape, inversion of \(F_m\) returns \(i_0\) whenever \(\Delta_m<\eta\). For any fixed \(z\ge0\), \(\Pr(\eta\le z)\le2Kz\).

## Enumerating the possible exceptions

The function \(\Delta_m\) is multiplicative. At \(p^j\parallel m\), \(j\ge1\), its factor \(2/[p^{j-1}(p-1)]\) is at most one for odd \(p\). Every divisor with \(\Delta_m\ge\eta\) therefore has all prime bases at most \(1+2/\eta\).

Trial-divide through dyadic bounds \(R=2,4,8,\ldots\), extracting the full power of each discovered prime. Stop when \(2/(R-1)<\eta\) or the remaining cofactor is one; cap the final search at \(n\). The test against \(\eta\) uses rational tape endpoints. The chance of proceeding from \(R\) to \(2R\) is at most \(4K/(R-1)\), which pays for its \(O(R\operatorname{poly}(L))\) search. There are \(O(L)\) bounds.

Enumerate divisors built from the named primes in increasing prime order. Start at 1. At a retained divisor try each allowed positive power of each larger named prime and recurse only if the child has \(\Delta\ge\eta\). Thus every possible exception is reached once; along each branch \(\Delta\) can only decrease. Each retained divisor has at most \(L\) proposed children. Compute its cell by exact inclusion-exclusion and keep an entry if the cell differs from \(i_0\). Denote the number of kept entries by \(C\).

Both enumeration and grid counts have polynomial expected cost, since
\[
 \mathbb E\sum_{\substack{m\mid n\\\Delta_m\ge\eta}}2^{\omega(m)}
 \le 2K\sum_{m\mid n}\frac{4^{\omega(m)}}{\varphi(m)}
 \le 2K\prod_{p\mid n}\left(1+\frac{4p}{(p-1)^2}\right).
\]
The product is bounded by \(\exp(6\sum_{p\mid n}1/(p-1))\le e^6(L+1)^6\): the \(j\)-th distinct prime satisfies \(p_j-1\ge j\). This estimate pays the inclusion-exclusion terms, as well as a polynomial cost for each pruned child. It bounds \(\mathbb E C\) as well.

The search schedule and enumeration can all use the same finite-bit tape comparisons. Each grid CDF and uniform endpoint has denominator at most \(n\); the \(\Delta\) and stopping tests add or subtract a rational with denominator at most \(2n\) from a uniform endpoint. Every threshold has \(O(L)\) bits. The chance that any rational of these heights remains ambiguous after \(h\) tape bits is at most \(2^{O(L)-h}\), by a union bound over a fixed set independent of the search. At an initial sufficiently large multiple of \(L\) bits the preceding mean bound pays the comparisons. Beyond it even the crude \(n^{O(1)}\operatorname{poly}(K,L,h)\) worst-case visit and arithmetic count is paid by the geometric precision tail. Exact boundary ties have probability zero.

## Selecting a changed cell with the original coin

If \(C=0\), return \(i_0\). Otherwise, with probability \(C/\tau(n)\) choose a uniform kept entry and return its cell. On the complement return \(i_0\). For each tape this is precisely the distribution obtained by choosing one uniform divisor and looking up its cell.

If the full factorization is known, \(C/\tau(n)\) is a written rational. Otherwise let \(N\) be the product of named full prime powers. All exceptional divisors divide \(N\), and \(n/N>1\) is coprime to \(N\). Hence \(C\le\tau(N)\le\tau(n)/2\). This slack permits simulation of \(b=Cx\) in \(O(1+C)\) expected flips of the original bit. [Huber's linear Bernoulli factory, Theorem 1](https://arxiv.org/pdf/1308.1562#page=4)

Here are bit-work details using a bounded martingale. First simulate \(z=b/(1+b)\) by repeating rounds. With probability \(C/(C+1)\) test \(x\), returning one on success and retrying on failure; on the remaining branch return zero. Each \(z\)-coin costs at most \(C+1\) expected rounds and each round costs \(\operatorname{poly}(L)\) auxiliary bit work. To convert \(z\) to its odds, use stages \(j\ge0\) with \(D_0=1\), \(D_{j+1}=D_j(1+2^{-j-3})\), and barrier \(K_j=128\cdot2^j\). Start with exponent \(i=1\). A step decreases the exponent with probability \(D_j b/(1+D_j b)\) and increases it otherwise. Generate it by taking a down step on a \(z\)-head and an up step on a tail with independent probability \(1/D_j\), retrying the step otherwise. At zero return one. At the upper barrier continue with the same exponent at the next stage with probability \((D_j/D_{j+1})^{K_j}\), else return zero. [The odds-walk construction](exact-sampling-of-one-poisson-marked-difference-without-the-factor-list.md#an-exact-coin-from-a-verified-partial-prime-list)

The walk preserves the mean of \((D_j b)^i\), including at the barrier change. Since \(D_j<e^{1/4}\) and \(b\le1/2\), the upward drift is greater than \(1/5\). The expected steps per reached stage are at most \(5K_j\), by summing the drift until exit, first with a bounded stopping time. A stage continues with probability at most \(e^{-14}\), since \(K_j\log(1+2^{-j-3})\ge128/9\). The bounded martingale therefore terminates with success probability \(b\). The rationals \(D_j\) have polynomial bit length in \(j+1\), and the barrier test can use at most \(K_j\) independent rational coins. The stage tail gives \(O((1+C)\operatorname{poly}(L))\) expected work conditionally on the tape. Its mean is polynomial by the enumeration bound.

## Recovering the count bit from observations

Include the singleton \(\{0\}\) as a partition cell to return the zero flag jointly with the requested label. Its stationary probability is \(A_n=n/[\varphi(n)\tau(n)]\). Intersect this flag with an independent unit indicator from a uniform residue modulo \(n\) to obtain a bit of mean \(1/\tau(n)\). For \(p^e\parallel n\) the local zero probability is \(p/[(e+1)(p-1)]\le3/4\). Repeating the joint observation until nonzero thus gives the conditioned label in at most four mean trials. This proves the same-modulus equivalence for unconditioned interval observations.

If only conditioned singleton bits are available, first suppose \(3\nmid M\), \(M>1\). At \(3M\) query the singleton \(r_*=2\bmod3,\ 0\bmod M\), computed by CRT. The local component at 3 is zero with probability \(3/4\) and equals 2 otherwise. Independence gives this singleton conditional probability
\[
                   s=\frac{A_M}{4-3A_M}.
\]
Return one on a fresh \(s\)-success. On a failure return zero with probability \(1/4\), retrying otherwise. This uses at most four expected calls and has success probability \(4s/(1+3s)=A_M\). A unit indicator at \(M\) again supplies the factor \(\varphi(M)/M\). For a general odd input remove \(3^e\) first and multiply the final bit by an independent \(1/(e+1)\)-coin; \(M=1\) is deterministic. The padded input adds at most two bits. Thus the nonzero-only converse uses a padded modulus, whereas every call in the forward sampler stays on its original modulus. The construction leaves the acquisition of the reciprocal-count bit itself open on arbitrary unfactored inputs.
