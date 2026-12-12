# Conditioning polynomial observations at modular powers

Let an odd integer \(n>1\), a positive exponent \(d\) in binary, and \(k\ge2\) prescribed unit readings be given. Choose a uniform monic degree-\(k\) polynomial modulo \(n\), choose independent uniform units \(U_i\), and observe the polynomial at the hidden addresses \(t_i=U_i^d\). Use the square and independent unit fill described below. **The complete posterior of the lower coefficients, the parent units and all addresses has an exact sampler in expected bit work polynomial in \(k,\log n,\log(2d)\).** The algorithm takes the unfactored modulus as input. Even an image consisting of a single residue at several prime divisors is covered. A useful ingredient in its own right is a way of factoring the complete prime-power part of a random exponent gcd at polynomial expected cost.

Write \(L=\lceil\log_2(2n)\rceil\). The output at an address with value \(z\) is \(zV^2\) at prime-power components where \(z\) is a unit, and an independent uniform unit at the other components. The randomizers are independent between observations. This defines an experiment over the unfactored modulus because \(\gcd(z^L,n)\) selects exactly the whole prime powers on which \(z\) reduces to zero. The [uniform-address posterior](https://github.com/sashakolpakov/wimmelbilder/blob/038b55aa1d713ea62b898cce83bfae0361b48055/research/2026-12-12-083659-376984Z-hourly-67ed2cb9ecf7/conditioning-polynomial-observations-at-hidden-addresses.md) gives the corresponding proof when the addresses themselves are uniform on the whole ring. Here both the distribution of the addresses and the cost of identifying their coincidences change.

## Factoring a randomly selected part of the modulus

For a written positive exponent \(e\), sample a uniform unit \(X\bmod n\). A prime \(p\mid n\) is selected if \(X^e=1\bmod p\). These selections are independent, with probabilities
\[
  a_p(e)=\frac{\gcd(e,p-1)}{p-1}.
\]
Compute \(C=\gcd((X^e-1)^L,n)\) by modular exponentiation. We can return the factorization of \(C\) in expected bit work polynomial in \(L,\log(2e)\), where the expectation includes the initial draw of \(X\). There is no corresponding runtime claim for an externally supplied \(C\).

To see this, maintain coprime blocks of \(C\), terminating any block that is a prime power. Primality and prime-power recognition cost polynomial bit work by testing primality and integer roots for exponents up to \(L\). Write \(e=2^s u\) with \(u\) odd. In each round use a fresh uniform unit modulo \(n\). Refine all remaining blocks by the saturated gcds with \(Y^{2^j u}-1\), for \(0\le j\le s\). Saturation keeps full prime powers together. Consider any distinct \(p,q\) occurring in the initial \(C\). The last test alone separates them with probability \(a_p(1-a_q)+a_q(1-a_p)\). Unless both probabilities equal one, this is at least \(\frac12\max(a_p,a_q)\), since every proper subgroup of a cyclic group has index at least two. If both are one, the ladder separates them with probability at least one half. Indeed \(Y^u\) is then uniform on the 2-primary subgroup at each prime, independently. At the prime with larger 2-primary order, a maximal-order element occurs with probability one half. If the orders differ, that event separates them. With equal orders the indicators of maximal order differ with probability one half.

For this pair the expected waiting time until it is separated, conditional on inclusion, is at most \(2/\max(a_p,a_q)\). Its initial inclusion probability is \(a_pa_q\). The number of rounds until all included pairs are separated is bounded by the sum of their waiting times. Consequently the expected number of rounds is at most
\[
  2\sum_{p<q\mid n}\min(a_p(e),a_q(e))\le L^2 .
\]
Singleton and empty selections take only the initial recognition work. No independence between the waiting times of different pairs is needed. At most \(L\) blocks are split in a round. Uniform unit generation by rejection has polynomial expected cost, for instance by \(n/\varphi(n)\le\zeta(2)(1+\log n)\). This proves the stated factoring cost. A rare initial draw may lead to an expensive conditional run.

## The occupancy law on a power image

At \(p\mid n\) there are
\[
  m_p=(p-1)/\gcd(d,p-1)
\]
distinct power residues of units. The hidden addresses reduce independently and uniformly to these residues. Given a partition of the observations into blocks of equal addresses, a block of size \(h\) contributes relative likelihood \(1/p+(1-1/p)2^{h-1}\) if the target Legendre signs in it all agree, and \(1/p\) if both signs occur. Indeed distinct-address evaluations are independent uniform field elements, and a zero has uniform output whereas a nonzero value forces its sign. Let \(\theta_p\) denote the posterior probability of any coincidence. At a named prime the labeled partition recursion from the uniform-address proof applies with \((m_p)_b/m_p^k\) as the probability of each particular partition into \(b\) blocks. The field size in the likelihood is still \(p\). It computes \(\theta_p\) exactly, and samples a partition conditional on either status with positive probability, in polynomial bit work.

Put \(B=128k^2(L+1)^2\). For \(m_p>B\), the probability of any coincidence before observation is at most \(k(k-1)/(2m_p)\). If the partition has \(b\) blocks, its likelihood is at most \(2^{k-b}\) and equals one for all singletons. Exposing addresses one by one bounds the mean of \(2^{k-b}\) by \(\prod_{j=0}^{k-1}(1+j/m_p)\). Subtracting the probability of all singletons, then dividing by that probability as a lower bound on the normalization, gives \(\theta_p\le2k^2/m_p\).

## Acquiring every required coincidence

Use one exponent test with
\[
  E=d\operatorname{lcm}(1,\ldots,B)
\]
and \(H=8k^2\) further tests with exponent \(d\). Use a fresh independent uniform unit for each. The integer \(E\) has polynomially many bits in the input. Factor the selected prime-power product separately for every test using the preceding argument; the expectation bound applies before taking the union. The resulting proposed primes are independent across prime divisors, with explicitly computable proposal probability at each named prime
\[
 h_p=1-(1-a_p(E))(1-1/m_p)^H .
\]
For \(m_p\le B\), \(p-1\mid E\) and inclusion is certain. For \(m_p>B\), \(h_p\ge H/(2m_p)\ge\theta_p\). Thus on each proposal draw the coincidence indicator with probability \(\theta_p/h_p\), independently. The indicators, including zeros at unproposed primes, have precisely the required joint posterior law. The large-exponent test gives deterministic coverage even when fewer than \(k\) power residues exist. Crucially, every proposed prime is processed locally, including one at which the indicator is zero.

At a proposed prime sample its local partition with the chosen coincidence status. For each new block generate a uniform nonzero parent modulo \(p\) until its power image is distinct from the previously assigned block images. For \(b\le m_p\) assigned images the mean number of trials is at most \(b(1+\log b)\), by summing \(m_p/(m_p-j)\) for \(0\le j<b\). For each additional member of the same block multiply its representative parent by an independent \(Z^{m_p}\), for uniform \(Z\in\mathbb F_p^\times\). This is uniform on the kernel of the \(d\)-th power map. Lift every parent independently and uniformly to the full prime power and compute the actual powered address. To draw the polynomial, set a mixed block's field evaluation to zero; in a pure block of size \(h\) choose zero with probability \(1/[1+(p-1)2^{h-1}]\), otherwise choose a uniform element of the required nonzero sign. Solve the field evaluation constraints on the lower coefficients, choose uniformly from their affine solution set, and lift the coefficients uniformly. Higher digits of the prescribed readings contain no further likelihood information.

On the product of the **unproposed** prime powers all image sizes exceed \(B\) and all posterior blocks are singletons. Draw independent unit parents on this remaining modulus and reject the vector if any difference of their power addresses is a nonunit. The rejection probability is at most \(Lk(k-1)/(2B)<1/2\), and all passing parent vectors have equal likelihood. The Vandermonde determinant is a unit there. As in the uniform-address construction, for reading \(r_i\) draw a uniform residue \(w_i\), saturate its gcd, keep \(w_i\) on the zero-reduction components and use \(r_iV_i^{-2}\) on the others for a fresh uniform unit \(V_i\). This draws the exact independent evaluation posteriors; interpolation after subtracting the monic term gives the coefficients. Combine all blocks by CRT. The proposal and thinning variables depend on the hidden state only through the sampled coincidence indicators in this construction, so extra knowledge of the proposed primes does not change the conditional within-block laws.

The same large binary exponent can give very different image sizes at the unknown primes. Their separate power maps still have independent parent coordinates across CRT components. A single Bernoulli choice shared across all components, such as an address selected from the two ordinary integers zero and one, has a different joint law. The factor-revealing sign-count experiment in the companion paper still requires a supplier for this shared choice after conditioning.
