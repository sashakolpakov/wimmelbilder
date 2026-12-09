# Exact joint sampling for product congruences

Let \(b\ge2\), \(3\nmid b\), and let \(t_1,\ldots,t_k\bmod b\) be supplied, with \(k,r\ge1\). Consider \(r\) positive operands \(x_i\), each prime to three, and \(k\) residue labels \(a_j\bmod b\). Write \(X=\prod_i x_i\). Give every tuple satisfying
\[
                 a_jX=t_j\bmod b \qquad(1\le j\le k)
\]
weight \(\prod_i x_i^{-s}\), where \(s>k\) is rational and \(\delta=s-k\). The law always has positive mass, since \(X=1\) is allowed.

There is an exact sampler on the unfactored input. Put \(L=\lceil\log_2(2b)\rceil\). Up to a polynomial in \(L,r,k,s,\operatorname{bits}(s),1+1/(s-1)\), its expected bit cost is at most
\[
             1+b^{(1/2-\delta)_+/2}.
             \tag{1}
\]
In particular, \(\delta=1/2\) already permits polynomial expected work for fixed exponents and polynomially many operands and labels. The distribution can have rare outputs for which the sampler performs a long factor search. The proof counts that work with the probability of the search. It does not require an estimate of the normalizing constant.

When every \(t_j=0\), the operand marginal is proportional to \((X,b)^k\prod_i x_i^{-s}\). With two operands and \(k=1,s=2\), this is the all-numerator Fejér law at a height divisible by \(b\). The two-operand law has a separate sampler for every integer height \(H\ge b\). [Joint numerator refreshes for a symmetric Fejér law](semiprime-recovery-2026-12-01/joint-numerator-refreshes-for-a-symmetric-fejer-law.md)

## Local distributions

Put \(c=(b,t_1,\ldots,t_k)\). Given \(X\), each congruence has \(g=(X,b)\) solutions precisely when \(g\mid t_j\). Thus the operand weight acquires the factor \(g^k{\bf1}_{g\mid c}\). For a prime power \(p^a\Vert b\), put \(\ell=v_p(c)\) and let \(n=\sum_i v_p(x_i)\). Relative to \(n=0\), the resulting local mass at \(n\) is
\[
 u_n=\binom{n+r-1}{r-1}p^{-sn+k\min(n,a)}{\bf1}_{\min(n,a)\le\ell}.
 \tag{2}
\]
Indeed, every weak composition of \(n\) into \(r\) parts has the same weight. Independent geometric prime valuations for the base mass \(x^{-s}\) follow by its absolutely convergent Euler product. Formula (2) modifies each prime independently. Given \(n\), the composition is uniform. Primes outside \(b\) retain their base law.

Writing \(\theta_p=\Pr(n>0)\), the negative-binomial series gives
\[
 1+\sum_{n\ge1}u_n\ \le\ (1-p^{-\delta})^{-r},
 \qquad
 \theta_p\le 1-(1-p^{-\delta})^r\le r p^{-\delta}.
 \tag{3}
\]
If \(\ell=0\), \(\theta_p=0\). Otherwise the \(n=1\) term is \(r p^{-\delta}\). This lower bound controls precision when we condition on a nonempty prime range.

## Revealing prime divisors only on selected ranges

For \(R=2^j\) with \(2\le R\le b\), use the half-open range \([R,2R)\). Write \(w_R\) for the desired probability that the range contains a prime divisor of \(X\) and \(b\). The independent local laws and (3) give
\[
 w_R=1-\prod_{\substack{p\mid b\\R\le p<2R}}(1-\theta_p)
       \le rL R^{-\delta}.
\]
Draw an independent coin in each range with dyadic probability
\[
 h_R=\min(1,rL\,2^{-\lfloor j\delta\rfloor}).
\]
On failure assign zero valuations throughout this range. On success find all primes of \(b\) in this range and their exponents. Compute \(w_R\) from (2). With probability \(w_R/h_R\) generate the independent local incidences conditional on at least one positive incidence. With the remaining probability return the empty set. For the conditional draw, order the known primes and choose the first success with weights \(\theta_i\prod_{h<i}(1-\theta_h)\), then draw later incidences independently. A range with \(w_R=0\) is recognizable from the valuations of \(c\). The unconditional probabilities on all configurations are exactly the prescribed ones, including the empty configuration. Different ranges use independent coins.

Here is the search cost for an opened range. For \(Y\le b+1\) one can identify every prime divisor of \(b\) up to \(Y\) in \(O(\sqrt{Y}\,\operatorname{poly}(L))\) bit operations. In the factorial method of Pollard and Strassen, choose \(D=\lceil\sqrt Y\rceil\), form \(\prod_{i=1}^D(z+i)\) modulo the current cofactor, and evaluate it at \(0,D,\ldots,(D-1)D\). Subproduct and monic remainder trees with fast polynomial multiplication take \(D\operatorname{poly}(L)\) bit operations over this ring. Find the first block with nonunit product, and scan its at most \(D\) entries, stopping at \(Y\). The first nonunit positive integer is a prime divisor. Remove its entire power and restart. There are at most \(L\) restarts. Using \(Y=\min(2R-1,b)\) supplies the requested range. Alternatively, all prime factors of \(b\) are found at the cost of this procedure through \(\lfloor\sqrt b\rfloor\), followed by the remaining prime cofactor if present.

The work of opening a range is therefore at most \(\min(\sqrt R,b^{1/4})\operatorname{poly}(L)\). Its probability is at most \(2rL R^{-\delta}\). Maximizing their product below and above \(R=\sqrt b\), and summing at most \(L\) such bounds, gives (1). This accounts for every opened search, even searches that return no usable prime.

## Generating the operands and labels

For a retained prime use the finite groups \(1\le n<a\) allowed by (2). If \(\ell=a\), include a last group \(n\ge a\). For \(z=p^{-s}\), the mass of that group is
\[
  \frac{p^{-\delta a}}{(1-z)^r}
       \sum_{i=0}^{r-1}\binom{a+i-1}{i}(1-z)^i.
\]
To see this, count successes in independent Bernoulli trials of success probability \(z\) up to the \(r\)-th failure. At least \(a\) successes occur exactly when the \(a\)-th success precedes that failure. If there are \(i<r\) prior failures, the prefix ends in success and has \(\binom{a+i-1}{i}\) possible arrangements. On choosing the tail, draw \(i\) from the displayed positive summands, then uniformly draw its arrangement of \(a-1\) successes and \(i\) failures preceding the final success. Continue with ordinary geometric runs up to the \(r\)-th failure. The lengths of the resulting \(r\) runs are the required valuations. For any chosen finite \(n\), ordinary uniform stars-and-bars sampling suffices.

For each operand independently draw its part coprime to \(3b\) with mass \(v^{-s}\). On \(2^j\le v<2^{j+1}\) use constant envelope \(2^{-sj}\). Its block mass is \(2^{-(s-1)j}\). Sample the geometric block index, a uniform integer in the block, and accept with probability \((2^j/v)^s{\bf1}_{(v,3b)=1}\). The atom at one guarantees acceptance at least \(1-2^{1-s}\). Multiply these coprime parts by the generated prime powers. Compute \(g=(X,b)\) and choose each \(a_j\) independently and uniformly among the \(g\) lifts of
\[
      (t_j/g)(X/g)^{-1}\bmod(b/g),
\]
using all residues if \(g=b\). All powers and gcds can be formed at the actual operand bit lengths.

The numerical choices above use only positive finite sums or geometric draws. For explicitly known active primes the term \(u_1\) is at least \(b^{-\delta}\), the local sum is at most \(1+\sum_{n\ge1}\binom{n+r-1}{r-1}p^{-sn}p^{ka}\le b^k(1-2^{-s})^{-r}+1\), and denominators in a nonempty first-success draw have polynomial logarithmic height under the stated invoice. Binomial coefficients in the finite formulas have \(O(a+r)\) bits. Powers with rational exponents have certified enclosures from real logarithms and exponentials at polynomial cost in the charged parameters and requested bits. Positive-sum categorical choices and coins use successively refined enclosures and a fresh uniform bit stream. An ambiguity interval of length \(2^{-h}\) at each of \(d\) cumulative boundaries has probability at most \(2d\,2^{-h}\). Exact comparisons at structural zeros are handled by the integer tests above. The unbounded geometric runs and block indices have polynomial moments in the charged parameters. These facts also price the lengths of the returned integers.

## Two other work bounds

When \(\delta\ge1\), one can replace all range searches by \(r\) independent uniform integers in \([1,b]\). For each prime \(p\mid b\), the probability it divides at least one such integer is \(q_p=1-(1-1/p)^r\ge\theta_p\). These proposal events are mutually independent by the Chinese remainder theorem. List the primes in each \((U,b)\) by trial division and retain each distinct proposed prime with probability \(\theta_p/q_p\). Trial division here has expected polynomial cost. The number of tested candidates for one gcd is at most \(1+\sum_{p\mid(U,b)}p\), whose expectation is \(1+\omega(b)\). Successful repeated divisions add at most \(L\). This argument uses the full uniform residue distribution including zero.

More generally, let \(F(b)\ge1\) bound the expected cost of a verified full factorization routine. Dovetail it with the factorial search when a range opens. Its expected contribution is then at most \(\operatorname{poly}(L,r)R^{-\delta}\min(\sqrt R,F(b))\). The preceding proof replaces the extra factor in (1) by \(1+F(b)^{(1-2\delta)_+}\). The unconditional Lenstra–Pomerance algorithm provides \(F(b)=\exp((1+o(1))\sqrt{\log b\log\log b})\). [Lenstra and Pomerance, A rigorous time bound for factoring integers](https://www.cs.umd.edu/~gasarch/TOPICS/factoring/rigorous.pdf)

If every prime divisor of \(b\) is promised to be at least \(P_0\), one can instead open a single search with probability at most \(2rL P_0^{-\delta}\), capped at one and rounded upward from the necessary bound \(rL P_0^{-\delta}\). On that branch run the full factorization routine and use the same conditional correction. For a balanced semiprime \(b\), a public \(P_0\asymp\sqrt b\) makes even this algorithm polynomial in expected bit work for every fixed \(\delta>0\). On the homogeneous squarefree input with fixed \(r,k,s\), the incidence at \(p\mid b\) is asymptotic to \(r p^{-\delta}\) as \(p\) grows, by (2). The probability of a proper gcd from \(X\) is consequently small on precisely those inputs. Forcing this event, or requiring a per-draw time bound on the paths that find a factor, changes the problem.

## The tradeoff on balanced semiprimes

Take a single operand, two zero right-hand sides, and \(s=2+\delta\), for any supplied rational \(0\le\delta\le1\). Suppose \(b=pq\), \(p<q\le4p\), \(3\nmid b\). Put \(h=b^{-\delta/2}\). At each \(\ell=p,q\) the exact probability of divisibility is
\[
       t_\ell=\frac{1}{1+(1-\ell^{-s})\ell^\delta}.
\]
This follows by summing the geometric tail at \(\ell\); it also holds at \(\delta=0\). Since \(\sqrt b/2\le\ell\le2\sqrt b\), both \(t_\ell\asymp h\) and \(1-t_\ell\gg1\) hold with absolute constants throughout the closed parameter interval. Consequently a nonunit operand has probability \(w=t_p+t_q-t_pt_q\asymp h\), and a proper gcd has probability \(t_p(1-t_q)+t_q(1-t_p)\asymp h\).

* A factoring algorithm of expected work \(F(b)\) gives an exact draw in expected work \(\operatorname{poly}(L,\operatorname{bits}(\delta))+O(hF(b))\). Use a dyadic upper bound for \(w\) of order \(h\), obtainable from \(\ell\ge\sqrt b/2\) without the factors. Only on that coin's success run the factoring algorithm, then keep the nonunit branch with probability \(w\) divided by the coin's probability. Generate the nonempty prime configuration and the valuations as above. The always-available coprime sampler covers the complementary branch.
* Conversely, an exact sampler of expected work \(S(b)\) splits \(b\) in expected work \(O((S(b)+\operatorname{poly}(L,\operatorname{bits}(\delta)))/h)\). Repeat independent draws and take a gcd. The mean work of a trial can depend on its output. A trial is reached according only to earlier draws, so the expected total is its unconditional mean work divided by the split probability. Output lengths have uniformly polynomial moments here.

For the usual quarter scale \(Q_b=(\log b)^{1/4}(\log\log b)^{3/4}\), choose a short rational \(\delta_b\) within \(1/L\) of \(C Q_b/\log b\), clipping at one for small inputs. Standard real enclosures suffice for this additive accuracy. Then \(1/h=\exp(CQ_b/2+O(1))\) for large \(b\). On this promised input class, existence of an expected \(\exp(O(Q_b))\) factoring algorithm is equivalent to existence, for some fixed positive integer \(C\), of a polynomial-expected-time exact joint sampler at this choice of exponent. In the forward direction choose \(C\) larger than twice the constant in the factoring bound. The unconditional per-draw estimate at a fixed \(\delta>0\) does not establish this shrinking-exponent statement.

## Factor recovery on arbitrary composites

Keep one operand, two homogeneous equations and \(0\le\delta\le1\), and allow arbitrary prime powers in \(b\). For \(p^a\Vert b\), the unnormalized masses for \(v_p(x)=n<a\) are \(p^{-\delta n}\); the entire upper tail at \(n\ge a\) has mass \(p^{-\delta a}/(1-p^{-s})\). With \(\theta_p=\Pr(p\mid x)\), the positive mass is at least \(p^{-\delta}\), giving \(\theta_p\ge p^{-\delta}/2\). Formula (3) gives \(\theta_p\le p^{-\delta}\) for \(\delta>0\); it holds by \(\theta_p\le1\) at zero. The probability \(\sigma_p=\Pr(p^a\mid x)\) is at most \(4/7\), since the upper-tail mass is at most \(4/3\) and the zero mass is one.

Suppose at least two distinct primes divide \(b\). The event \(b\mid x\) requires an occupied prime \(p\) and a fully saturated prime \(q\ne p\). Independence gives \(\Pr(b\mid x)\le \theta_p\sigma_q\le(4/7)\Pr((x,b)>1)\). Thus, uniformly in \(b,\delta\),
\[
 \Pr(1<(x,b)<b)\ \asymp\ 1-\prod_{p\mid b}(1-\theta_p)
     \ \asymp\ \min\!\left(1,\sum_{p\mid b}p^{-\delta}\right)
     \ \gg\ b^{-\delta/2}.
\]
The last inequality uses a prime divisor no larger than \(\sqrt b\). The bounds continue to price the gcd readout when some inputs have repeated or small prime factors.

At the short rational exponent \(\delta_b\) above, an exact sampler of expected work \(\exp(O(Q_b))\) on every input consequently gives complete factorization in expected \(\exp(O(Q_b))\) bit operations. Strip factors two and three, test primality and perfect powers, and repeat independent draws until a gcd splits each remaining composite. Recurse on the verified factors using their own input sizes and exponents. There are \(O(\log b)\) nodes, and their quarter scales are bounded by the original one up to absolute small-input constants. Conversely, with the complete factorization one can use (2) directly at each known prime and finish the entire joint draw in polynomial expected work, including at \(\delta=0\). This equivalence at the quarter time bound applies to all inputs. The polynomial per-draw equivalence in the preceding section uses the balanced-semiprime promise.
