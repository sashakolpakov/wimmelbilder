# Shared elliptic root tests at a binary match count

Suppose a local polynomial root is enabled only when at least \(r\) of \(J\) elliptic addresses match a seed modulo the prime in question. The prime searches in an exact sampler can be priced at \(J/r\). Both \(J\) and \(r\) are binary inputs. Requiring exactly \(r\) matches saves a further factor of order \(\sqrt r\) in the expected work spent on those searches.

## Distribution and cost

Use the eligible modulus \(n\), seed and four quartics of the shared root test, including its small-prime preprocessing. Write \(L=\lceil\log_2(2n)\rceil\). The underlying law draws \(J\) independent uniform full addresses and one uniform word \(z\bmod n\). At \(v^e\parallel n\) there are \(D_v\ge v/16>2\) admissible reduced addresses, all with equal numbers of lifts. The count \(K_v\) of matches modulo \(v\) is binomial with parameters \(J\) and \(1/D_v\), independently over the distinct bases. Fix \(1\le b\le8\). Condition on \(z\bmod v^e\) belonging to the \(b\) baseline roots or, when \(C(K_v)=1\), to the \(k_v\le16\) simple quartic roots. The two lists are disjoint. Impose the condition at every base. Write \(E\) for the idempotent which is one on the quartic sites and zero elsewhere. The output consists of \(E\) and \(Y=Ez\bmod n\). For \(b=1\) they give the entire word \(1-E+Y\). [Shared root test and CRT observables](shared-polynomial-root-tests-on-several-elliptic-addresses.md)

Assume \(1\le r\le J\), and let \(C\) be a supplied Boolean circuit on the **binary count**, with \(C(k)=0\) for \(k<r\). Put \(B=L+\lceil\log_2(J+1)\rceil+\operatorname{size}(C)+1\), \(A=\min(n,\lceil J/r\rceil)\), and
\[
 {\cal E}(x)=\exp\!\left(c(1+\log(2x))^{2/3}
                              (1+\log\log(3x))^{1/3}\right)
\]
with a sufficiently large absolute constant \(c\). An exact sampler for \((E,Y)\) costs \({\cal E}(A+2)\operatorname{poly}(B)\) expected bit operations. It can also return the actual \(K_v\) at each quartic site. If \(C(k)=\mathbf1_{\{k=r\}}\), the expected bound improves to
\[
                 \left(1+\frac{{\cal E}(A+2)}{\sqrt r}\right)
                    \operatorname{poly}(B).                         \tag{1}
\]
These marginal samplers take the curve and seed as input. When full ordinary address draws are available, either sampler also retains any \(s\) distinct specified population positions for \(s\) ordinary draws and additional work polynomial in \(s,B\).

## Selecting a site and its count

At a named base suppress the subscript \(v\) and set \(\alpha=1/D_v\), \(\mu=J\alpha\), \(\beta=k_v/b\) and \(h=\beta\Pr(C(K)=1)\). The quartic branch has odds \(h\) against the baseline. On this branch \(K\) has its ordinary law conditional on passing \(C\), and a quartic root is uniform independently of \(K\). On the baseline branch the address law is ordinary because the number \(b\) of choices is constant. Field point counting and polynomial gcds give \(D_v,k_v\) in polynomial bit work at a supplied prime. [Local elliptic counts and simple-root lifts](shared-polynomial-root-tests-on-several-elliptic-addresses.md#a-binary-number-of-draws-and-the-disjunction)

Put \(M=\min(1,\mu/r)\) and \(\bar h=\beta M\). First select independent candidate bases with probabilities \(\bar h/(1+\bar h)\). These rational probabilities have polynomial bit length, their complements are at least \(1/17\), and they are bounded above by \(256(J/r)/v\). The independent prime selection theorem prices the list at \({\cal E}(A+2)\operatorname{poly}(B)\). When \(J/r>n\) use the bound one on every band through \(n\). The theorem uses verified partial lists with exact correction for omissions. [Prime selection with interval occupancy coins](exact-selection-of-prime-divisors-from-interval-occupancy-coins.md) · [Lenstra, Pila and Pomerance, Corollary 1.2](https://math.dartmouth.edu/~carlp/hyperI.pdf)

At a candidate use the following trial.

- If \(M=1\), propose an ordinary \(K\) and pass when \(C(K)=1\).
- If \(M<1\), propose \(K^*=1+\operatorname{Bin}(J-1,\alpha)\). When \(C(K^*)=1\), pass with probability \(r/K^*\).

Retain the proposed count on a pass. In the second case its mass at \(k\) before testing is \(k\Pr(K=k)/\mu\). In both cases the mass of a pass carrying \(k\) is \(\mathbf1_{\{C(k)=1\}}\Pr(K=k)/M\). Denote its sum by \(q\), which is at most one by the quota and Markov's inequality. Declare a quartic site on a pass. On a failure take the baseline with probability \(1/(1+\bar h)\) and repeat otherwise. Conditional on becoming a candidate, the eventual probability of a quartic site is \(q(1+\bar h)/(1+\bar hq)\). Including candidate selection it is \(h/(1+h)\). Each candidate uses at most 17 trials on average, also when the predicate never passes. Evaluating \(C\) on sampled counts suffices.

Choose and lift the uniform quartic root at each resulting site and assemble \(E,Y\) by CRT, setting both to zero on the coprime complement. Given a retained count \(k\), the matching positions are a uniform \(k\)-subset of the \(J\) positions. Reveal just the requested positions by successive success probabilities equal to the remaining number of matches divided by the remaining population size. At quartic sites overwrite the local components of the \(s\) ordinary draws with independent reduced addresses of the indicated types, using uniform higher digits. A nonmatch can be sampled by field rejection since \(D_v-1\gg v\). The components on all baseline sites already have the required product law.

## Sampling a binary-sized binomial count

For \(K\sim\operatorname{Bin}(N,\alpha)\) with rational \(0<\alpha<1\), let \(f(k)=\Pr(K=k)\). The ratios of successive probabilities give a mode \(m=\lfloor(N+1)\alpha\rfloor\) and monotonicity on either side. Partition the sites into the singleton \(m\) and the nonempty shells on each side of \(m\) with distances \(2^i,\ldots,2^{i+1}-1\), clipped at the endpoints. Choose a shell uniformly and then a site \(k\) uniformly in it. For a shell of length \(\ell\), accept with probability \(\ell f(k)\). At least \(1+|k-m|\) sites have mass at least \(f(k)\), and \(\ell\le1+|k-m|\). Thus the coin is valid. Each proposal returns mass \(f(k)\) divided by the number of shells. Repetition gives the exact law in \(O(1+\log(N+1))\) mean trials. The degenerate \(N=0\) returns zero.

The normalized point probabilities can be evaluated to absolute precision \(2^{-t}\) with work polynomial in \(t,\log(N+1)\) and the written length of \(\alpha\). Use three log-factorials and the two terms \(k\log\alpha,(N-k)\log(1-\alpha)\), with \(O(\log(N+2)+\log(t+2))\) extra fractional bits for multiplication and rounding. To evaluate \(\log(s!)\) at precision \(2^{-u}\), take \(m'=u+4\). For \(s+1<4m'\) the factorial has polynomially many bits in \(u\). Otherwise use Stirling's expansion at \(s+1\) through index \(m'-1\). Its error is bounded by the first omitted term, whose magnitude is at most \(4(2m'-2)!/[(2\pi)^{2m'}(s+1)^{2m'-1}]\). This is below \(2^{-u-2}\). The Bernoulli coefficients through this index are computable by their rational recurrence in polynomial bit work. Large negative log probabilities may be clipped below the requested absolute precision before exponentiation. In the rejection sampler include \(\lceil\log_2(\ell+1)\rceil\) extra bits before multiplying by \(\ell\). Compare one fresh uniform binary fraction with refining enclosures for each coin. The probability of ambiguity at precision \(2^{-t}\) is \(O(2^{-t})\), giving polynomial expected precision cost. [DLMF, Stirling remainder on the positive real axis](https://dlmf.nist.gov/5.11.ii) · [DLMF, even zeta values and Bernoulli numbers](https://dlmf.nist.gov/25.6.E2)

## Exactly \(r\) matches

Here the named-prime probability \(f(r)\) itself is computable by the preceding precision bound. Apply prime selection directly to probabilities \(\beta f(r)/(1+\beta f(r))\). We show uniformly for \(1\le r\le J\) and \(\alpha\le1/2\) that
\[
                  f(r)\ll \frac{1}{\sqrt r}\min(1,J\alpha/r).
                                                                  \tag{2}
\]
First \(f(r)\ll1/\sqrt r\). If \(r\le J/2\), maximize the binomial mass over \(\alpha\) at \(r/J\) and use Stirling's factorial bounds to get \(O(\sqrt{J/[r(J-r)]})\). If \(r>J/2\), the mass increases through \(\alpha=1/2\) and there is at most the central fair-binomial mass \(O(1/\sqrt J)\). Next use \(r f(r)=J\alpha\Pr(\operatorname{Bin}(J-1,\alpha)=r-1)\). Apply the first estimate at \(r-1\) when \(r\ge2\), and bound the probability by one when \(r=1\). This proves (2).

On the dyadic prime band \((P,2P]\) the occupancy probability is at most \(CLr^{-1/2}\min(1,(J/r)/P)\), since there are at most \(L\) distinct bases and \(D_v\ge v/16\). Take a dyadic upper bound within a constant factor, capped at one, using the binary magnitude of \(r\). The prime selection cost per band is polynomial bookkeeping plus its occupancy bound times \({\cal E}(2P)\operatorname{poly}(B)\). For \(P\le(A+2)^2\) enlarge the absolute constant in \({\cal E}(A+2)\). For larger \(P\) we have \(J/r\le A\), and \({\cal E}(2P)\ll\sqrt P\), so \((J/r){\cal E}(2P)/P=O(1)\). Summation over \(O(L)\) bands proves (1). Conditional on selecting a site its match count is exactly \(r\), so the same completion applies.

For the disjunction, \(r=1\) and \(C(k)=\mathbf1_{\{k\ge1\}}\), the general sampler improves the earlier elementary bound for large \(J\). More generally, \(A\le L_n[3/8,O(1)]\) gives \(L_n[1/4,O(1)]\) sampling work for polynomial written parameters, with \(L_n[\eta,c]=\exp(c(\log n)^\eta(\log\log n)^{1-\eta})\). The probability of any quartic site in the exact-count law is \(O(L/\sqrt r)\) by (2). Also, for any quota predicate on a balanced semiprime the probability of any quartic site is \(O((J/r)/\sqrt n)\). The improvement in sampling cost therefore leaves the quarter-scale factoring question open.
