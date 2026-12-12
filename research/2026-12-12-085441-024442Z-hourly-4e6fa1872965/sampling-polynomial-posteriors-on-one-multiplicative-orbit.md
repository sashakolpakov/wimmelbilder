# Sampling polynomial posteriors on one multiplicative orbit

Let \(n>1\) be odd and let \(k\ge2\) unit targets \(r_1,\ldots,r_k\bmod n\) be written. A uniform unit \(U\bmod n\) supplies all addresses \(t_i=U^i\) for \(1\le i\le k\). Choose independently a monic degree-\(k\) polynomial \(f\) with uniform lower coefficients. At each prime power \(p^e\parallel n\), return \(f(t_i)V_i^2\) if \(p\nmid f(t_i)\), and \(W_i\) otherwise, with fresh independent uniform units \(V_i,W_i\) for each observation. A saturated gcd \(\gcd(f(t_i)^L,n)\), \(L=\lceil\log_2(2n)\rceil\), implements this forward rule without the factors.

The posterior of the polynomial, the single parent unit, its power addresses and all scramblers conditional on the specified targets can be sampled **exactly** in expected bit work
\[
 \exp\!\big(O(k^{2/3}(\log(2k))^{1/3})\big)\,\mathrm{poly}(k,L).
                                                                    \tag{1}
\]
In particular the work is at most \(\exp(O(Q_n))\) when \(k=O((\log n)^{3/8}(\log\log n)^{5/8})\), where \(Q_n=(\log n)^{1/4}(\log\log n)^{3/4}\) for large \(n\). For balanced semiprimes a separate exact sampler stays polynomial in expectation up to a fixed fraction below \(\log_2\sqrt n\). At a larger observation count, a polynomial-cost approximation has an explicit total variation error. On a balanced mixed-sign target, improvement by any fixed fraction of that error would give a factor with a corresponding probability.

Each address here comes from the **same** unit. Independent parent units raised to a single binary exponent have a different coincidence law and their posterior has a polynomial sampler. [Polynomial observations at modular powers](https://github.com/sashakolpakov/wimmelbilder/blob/5e503d7c8a4a04808ac0f310a0d87d58ea9cc95c/research/2026-12-12-084007-064546Z-hourly-4ee529537721/conditioning-polynomial-observations-at-modular-powers.md)

## The local order distribution

Write \(d=\operatorname{ord}_p U\) and \(\epsilon_i=(r_i/p)\) at a prime base. Different addresses among the first \(k\) powers are indexed by the occupied residue classes of \(i\bmod d\). The evaluations on these distinct field sites are independent uniform by interpolation. For a block \(C\) of size \(h\), its relative likelihood against independent Haar-unit readings is
\[
 w_p(C)=
 \begin{cases}
  p^{-1}+(1-p^{-1})2^{h-1}, &\epsilon_i\text{ is constant on }C,\\
  p^{-1},&\text{otherwise}.
 \end{cases}
\]
This follows by splitting the common field evaluation into its zero case and its two nonzero sign cases. For odd prime powers each nonzero branch is uniform on the entire sign coset after squaring the independent scrambler. Let \(W_d\) be the product of these block weights. For \(d\ge k\) all blocks are singletons and \(W_d=1\). For \(d<k\) all \(d\) classes are occupied and \(W_d\le 2^{k-d}\). Put
\[
 D_p=\{1\le d<k:d\mid p-1\},\quad
 T_p=\sum_{d\in D_p}\varphi(d),\quad
 B_p=\sum_{d\in D_p}\varphi(d) W_d.
\]
The unnormalized order masses are \(\varphi(d)W_d\), by cyclicity of the field unit group. The relative normalizer and the probability of a repeated address modulo \(p\) are
\[
 Z_p=\frac{p-1-T_p+B_p}{p-1},\qquad
 a_p=\frac{B_p}{p-1-T_p+B_p}.                                    \tag{2}
\]
All prime bases have independent posterior laws, also for nonsquarefree \(n\). At a named prime these rational numbers take polynomial time and polynomially many bits in \(k,L\), by testing divisibility for \(d<k\) and accumulating the block products over the common denominator \(p^k\).

Since \(T_p\le k^2\) and \(\sum_{d\ge1}\varphi(d)2^{-d}\le\sum_{d\ge1}d2^{-d}=2\), one has \(B_p\le2^{k+1}\). Trial-divide \(n\) through \(B=128(k+1)^2(L+1)^2\), retaining full powers. All remaining primes satisfy
\[
 a_p\le C\,2^k/p,\qquad 1-a_p\ge 2^{-k-4}                        \tag{3}
\]
for instance with \(C=8\). A named small prime permits enumeration of all \(p-1\) parents with the prescribed likelihood; hence it can be processed directly even if every order is below \(k\).

## Revealing a sparse random set of unknown prime divisors

The following construction returns the actual selected prime bases. It applies beyond the power-address experiment. On a dyadic interval \(R<p\le 2R\), suppose prime bases of \(n\) have independent desired inclusion probabilities \(a_p\), computable at a named prime, with \(0\le a_p\le CK/p\) and \(1-a_p\ge2^{-h}\). We may clip the interval at its ends or apply a decidable filter. Take \(1\le K\le R\), a fixed known \(C\ge1\), and
\[
 H=\min(1,2CLK/R),\qquad q_I=1-\prod_{p\mid n,\ p\in I}(1-a_p)
\]
for any written subinterval \(I\) of this band. Always use the same \(H\) within the band.

We use the established exact coin of mean \(q_I/H\). Its expected cost is \(\mathcal L_{2R+2}[2/3,O(1)]\) times a polynomial in \(L,h\) and the local bit costs; put \(\mathcal L_v[\alpha,c]=\exp(c(\log v)^\alpha(\log\log v)^{1-\alpha})\) for \(v\ge3\). The analytic input is Lenstra, Pila and Pomerance's bounded-time algorithm returning every prime factor through \(v\) with probability at least one half. Its output is checked for primality and divisibility. Independent repetitions give a verified partial list with arbitrarily small omission probability. The cited coin proof uses the partial list for a lower estimate and, on a rare public branch, complete trial division plus a bounded odds conversion to correct the missing mass exactly. The scaled coin is valid even on empty subintervals. The numerical value of \(K\) enters the coin through the written scale \(H\); a numerical loop of length \(K\) is not required. [Lenstra, Pila and Pomerance, *A hyperelliptic smoothness test I*, Corollary 1.2, p. 397](https://math.dartmouth.edu/~carlp/hyperI.pdf#page=1) · [Exact product coin from a verified partial list](https://github.com/sashakolpakov/wimmelbilder/blob/c60326839cbfc91fe2156cf0c80143a42c7245b2/research/2026-12-09-175705-421983Z-hourly-5a9c05d6e3d2/exact-sampling-of-one-poisson-marked-difference-without-the-factor-list.md#an-exact-coin-from-a-verified-partial-prime-list)

First use a public \(H\)-coin, and on success the scaled whole-band coin. A negative result returns the empty set. For a positive interval \(I\) containing more than one integer, bisect it into \(I_1,I_2\). Generate their statuses conditional on at least one hit by independent attempts. Choose a child \(i\) fairly and flip its \(q_{I_i}/H\)-coin. On failure start another attempt. On success mark child \(i\) positive and generate the other child's ordinary hit indicator via \(H\) times its own fresh scaled coin. Accept those statuses with probability one divided by the number of positive children. On rejection start another attempt.

Indeed let \(x\) be either singleton success pattern or the double success pattern, and let \(P(x)\) be its unconditional probability under the two independent child statuses. Each choice of a positive distinguished child contributes \(P(x)/(2H|x|)\) per attempt, where \(|x|\) counts the positive entries. Thus an attempt outputs \(x\) with probability \(P(x)/(2H)\) and succeeds with probability \(q_I/(2H)\). This uses no numerical estimate of \(q_I\). Recurse independently into the positive children; a positive one-integer interval names a selected prime divisor.

The probability a node is reached is exactly \(q_I\). Its conditional expected number of attempts is \(2H/q_I\), so its unconditional contribution is bounded by \(O(H)\) expected scaled-coin costs. Calls made to its empty children are charged at this node. The same cost bound holds when a call's running time and result are correlated, by independence of each fresh attempt from whether it is reached. At any depth only intervals containing an actual divisor of \(n\) can have \(q_I>0\); their number is at most \(L\), although their locations are unknown. There are at most \(O(L)\) depths. The cost of the entire band, including its initial test, is at most
\[
   \mathrm{poly}(k,L,h)\big[1+H\mathcal L_{2R+2}[2/3,O(1)]\big]   \tag{4}
\]
for the local evaluations in (2). The resulting list has exactly the independent Bernoulli law on the named searchable primes. An interval that cannot contain a selected prime is never recursively searched.

For (3) take \(K=\min(R,2^k)\). If \(R<2^k\), increasing the absolute \(C\) to at least two suffices since \(p\le2R\) and \(a_p\le1\). Let \(X=\max(3,2C L2^k)\). Through \(R\le X\) the per-band cost is at most \(\mathrm{poly}(k,L)\mathcal L_{2X+2}[2/3,O(1)]\). Above \(X\), the factor \(H\) is \(O(X/R)\). For fixed \(c\) and large \(X\), \(\mathcal L_{2R+2}[2/3,c]/\mathcal L_{2X+2}[2/3,c]\ll_c (R/X)^{1/2}\) since the logarithmic derivative with respect to \(\log R\) tends to zero. Summing (4) over the dyadic bands, each clipped to the rough part through \(n\), proves (1). The extra \(\log L\) in \(\log X\) contributes at most a polynomial in \(L\), by splitting at \(k=\log L\). All band coins and recursive calls use fresh randomness.

## Completing a transcript

For each selected large prime, sample \(d\in D_p\) with weights \(\varphi(d)W_d\). To draw a uniform element of exact order \(d\), raise a uniform field unit to the power \((p-1)/d\) and test exact order against the prime divisors of the small integer \(d\). The acceptance rate is \(\varphi(d)/d\). Lift the parent uniformly modulo \(p^e\), and use its actual powers as addresses. At each distinct field site independently choose the evaluation given its block. A mixed block forces zero. In a pure block of size \(h\) choose zero with probability \(1/[1+(p-1)2^{h-1}]\); otherwise draw uniformly among nonzero elements of the specified sign. Interpolate to obtain uniform lower coefficients in the affine solution space modulo \(p\), then lift them uniformly modulo \(p^e\). At a unit evaluation, select a uniform square root of \(r_i/f(t_i)\) for \(V_i\) modulo the known prime power and fill \(W_i\) uniformly. At a nonunit evaluation force \(W_i=r_i\) and draw a uniform unit \(V_i\). Field square roots and unique lifts of nonzero field roots have polynomial expected bit cost.

The remaining unselected rough modulus \(m\) is known, via removal of full powers for the listed primes. Sample a uniform unit \(U\bmod m\) until every \(U^j-1\), \(1\le j<k\), is a unit. Its acceptance rate is at least \(1-\sum_{p\mid m} k^2/(p-1)>1/2\). Conditional on passing, all field sites are distinct and the likelihood is constant. The Vandermonde determinant on the actual sites is a unit modulo \(m\). Reverse each singleton observation independently: for a uniform residue \(z\) and independent uniform unit \(V_i\), put \(g=\gcd(z^L,m)\), keep the evaluation \(z\bmod g\), and set it to \(r_iV_i^{-2}\bmod m/g\). Choose \(W_i=r_i\bmod g\) and uniform on the complement. Both prior zero and nonzero branches give a Haar-unit output after averaging their field values, so this reverse draw preserves their conditional probabilities. Interpolate after subtracting the monic term. CRT returns the full transcript. Trivial moduli require no draw. The singleton reversal and interpolation are described in detail in [Conditioning polynomial observations at hidden addresses](https://github.com/sashakolpakov/wimmelbilder/blob/038b55aa1d713ea62b898cce83bfae0361b48055/research/2026-12-12-083659-376984Z-hourly-67ed2cb9ecf7/conditioning-polynomial-observations-at-hidden-addresses.md).

## A balanced cost and an attained approximation error

Suppose \(n=pq\) with distinct primes in \([P,cP]\) for a known \(P\) and fixed \(c\). For \(P\le B\) both factors can be obtained by polynomial work in \(k,L\). Otherwise (3) bounds the probability \(\beta=1-(1-a_p)(1-a_q)\) of any repeated site by \(h=\min(1,2C2^k/P)\). Flip the public \(h\)-coin. On success factor \(n\), compute \(\beta\), then choose the nonempty branch with probability \(\beta/h\). On that branch sample the independent repeat indicators conditional on being nonempty, by choosing the first success with its explicit probability and sampling subsequent indicators independently. The empty branch always uses the singleton constructor above. A verified factoring algorithm of expected cost \(F(n)\) therefore gives a sampler of expected cost
\[
           \mathrm{poly}(k,L)+O(h F(n)).
\]
In particular \(F(n)=n^{o(1)}\) unconditionally, so for any fixed \(\eta>0\) this is polynomial throughout \(k\le(1-\eta)\log_2 P\). The potential full factorization is undertaken only on the initial rare branch. [Lenstra and Pomerance, *A rigorous time bound for factoring integers*, Theorem 10.5](https://doi.org/10.1090/S0894-0347-1992-1137100-0)

On rough balanced inputs the singleton constructor alone has total variation distance **exactly** \(\beta\) from the true posterior. It is the conditional law on the complementary event, which has probability \(1-\beta\). This gives an attained error for all written targets.

For a quantitative factoring implication choose a unit \(b\) of Jacobi sign \(-1\); use \(r_1=b\), \(r_i=1\) for \(2\le i\le k\). Call the primes \(p_+,p_-\) according to the Legendre sign of \(b\). At \(p_+\) the mass of order one is at least \((1-1/p_+)2^{k-1}\) before division by the order normalizer \(p_+-1-T_{p_+}+B_{p_+}\le p_++2^{k+1}\). Together with (3) this gives
\[
    a_{p_+}\asymp_c \min(1,2^k/P).
\]
At \(p_-\), every \(d<k\) places index one in a mixed block of size \(\lceil k/d\rceil\). The other blocks have product at most \(2^{k-\lceil k/d\rceil-(d-1)}\). From (2), \(d+k/d\ge2\sqrt k\), and \(\sum_{d<k}\varphi(d)\le k^2\), one obtains
\[
  a_{p_-}\ll_c k^2\,2^{k-2\sqrt k}/P^2 .                         \tag{5}
\]
Whenever exactly one prime has order less than \(k\), the list \(\gcd(U^j-1,n)\), \(1\le j<k\), contains a proper factor. Thus the true split probability from this list is at least \(\beta-a_{p_+}a_{p_-}\). If a supplied sampler has TV error at most \((1-\eta)\beta\), its split probability is at least \(\beta(\eta-a_{p_-})\).

For example take \(k=\lfloor\log_2 P-AQ_n\rfloor\) for a fixed \(A>0\) on sufficiently large inputs. Then \(\beta\asymp_c 2^k/P=\exp(-O(Q_n))\) and \(a_{p_-}=o(1)\). Any fixed-fraction improvement over the attained singleton error, at expected cost \(\exp(O(Q_n))\), would therefore factor this balanced family in expected \(\exp(O(Q_n))\) work. The verification is a list of ordinary gcds of the sampled parent. Neither (1) nor the subcritical rare-factor bound provides that improvement at this value of \(k\).

Reweighting or cloning earlier parents across successive observations also has a concrete limit. Suppose every returned parent must be one of the algorithm's original independent Haar draws, though the number of draws, stopping rule and subsequent choice of parent may be adaptive. For a fresh draw and the same balanced input, the chance of any order below \(k\) is at most \(2k^2/(P-1)\). If the mean number of fresh draws is \(M\), a union bound over the draws actually reached gives a split probability from the stated gcd list at most \(2Mk^2/(P-1)\). In particular producing such a split with probability \(s\) requires \(M\ge s(P-1)/(2k^2)\). Updates that change the physical parent or factor by a different statistic require a separate analysis.

## Finite checks

The accompanying exact enumeration uses both orientations of the target word at each of \(n=77,143,323\), taking \(k=\lceil\log_2 p_+\rceil\). It checks the conditional order masses and the total variation against enumeration of every unit parent. Seven rational two-child configurations in the sparse-discovery kernel give the predicted per-attempt mass for every nonempty child configuration, including a zero-probability parent. In a separate check after those results were available, we evaluated every gcd in the stated list on the same parents. At \(n=77,b=2,k=3\), the all-generic approximation has total variation \(79/135\), a single test with \(j=1\) splits with probability \(103/270\), and the full list splits with probability \(191/330\). All six orientations satisfy the lower bound \(\beta-a_{p_+}a_{p_-}\). These finite counts test the probability identities. The runtime in (1) follows from the prime-extraction analysis.
