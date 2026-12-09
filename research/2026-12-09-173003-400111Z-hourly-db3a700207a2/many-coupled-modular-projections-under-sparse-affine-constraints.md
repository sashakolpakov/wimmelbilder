# Sampling many pairs of modular projections on one affine coset

Let \(n\ge2\), \(L=\lceil\log_2(2n)\rceil\), and \(k\ge1\). There are \(j\ge1\) independent pair experiments. In pair \(i\), two projections use a common \(x_i\), with the two saturated constraints \((y_{ih}P_k(x_i))^L=0\bmod n\), \(h=1,2\), where \(P_k(X)=\prod_{a=1}^k(X-a)\). The projections are \(w_{i1}=x_i+c_{i1}y_{i1}\) and \(w_{i2}=h_i(x_i)+c_{i2}y_{i2}\), with units \(c_{ih}\) and a written affine \(h_i\). Take \(b_i\) independent uniform constrained records within pair \(i\), conditioned on equality of their two-component vectors. Assume \(1\le b_i\le Ck\) for a fixed integer \(C\). Now impose a single joint restriction \(w\in a+\operatorname{im}G\) on the \(2j\) output coordinates, with \(a,G\) supplied modulo \(n\). Use a parameter \(z\in(\mathbb Z/n)^d\) and \(w=a+Gz\). A uniform parameter gives the uniform coset measure before weighting.

At \(p\mid n\) call the prime active if \(p>k\). In the parameter space modulo such a prime put
\[
 D_i(z)=w_{i2}-h_i(w_{i1}),\qquad E_i=\{D_i(z)=0,\ [w_{i1}]_p\notin[1,k]\},
 \qquad \lambda_i=(1+1/k)^{b_i}-1,\quad \lambda=\max_i\lambda_i .
\]
Here \([\,\cdot\,]_p\) denotes the least nonnegative representative. At a fixed pair the \(k\) offset choices for \(x_i\bmod p\) always work, and there is one further choice exactly on \(E_i\). Every such choice has \(p^{e-1}\) lifts at \(p^e\parallel n\), since the two \(y\)'s are then determined by the full outputs. Smaller primes contribute a constant. Consequently the conditional law relative to uniform parameters is a product across active primes with local weight
\[
                         W_p(z)=\prod_{i=1}^j(1+\lambda_i{\bf1}_{E_i}(z)).
\]
This counts independent pair systems before the common coset restriction. [Single common-coordinate fiber and sampling on an affine coset](coupled-modular-projections-on-affine-subgroups.md#sampling-graph-points-in-a-reduction-of-rank-at-least-two)

**Rank hypothesis.** Fix an integer \(c\ge1\). For every active prime and every nonempty subset \(S\subseteq\{1,\ldots,j\}\) with \(\bigcap_{i\in S}E_i\ne\varnothing\), the linear parts of the forms \(D_i,\ i\in S\), have rank at least \(\lceil |S|/c\rceil\) modulo that prime. This is a promise; the sampler does not inspect exponentially many subsets. One sufficient certificate partitions the rows into \(c\) groups, each independently certified by a maximal row minor coprime to \(n\). The largest group represented in \(S\) then supplies the required rank.

**Theorem.** Under this hypothesis the full output vector has an exact polynomial-expected-time sampler when every active \(p\) satisfies \(p\ge 2(1+\lambda j)^c\). This includes the case where \(k\) itself ensures the inequality. The degree of the cost polynomial may depend on \(c,C\), while \(j,d\), matrix sizes and the bit lengths of \(n,k,b_i\) are charged. The same polynomial conclusion holds at \(j=O(\log(2L))\) without a lower bound on active primes. Below we give the cost of the small-prime branch at general \(j\), and a verified-factor alternative on composite inputs. For \(k\ge n\) output a uniform coset point directly.

## One prime without enumerating subsets

At a supplied active \(p\) define \(t_s=\lceil s/c\rceil\) and the positive envelope
\[
                 H_p=\sum_{s=1}^j {j\choose s}\lambda^s p^{-t_s}.
\]
One trial chooses \(s\) proportionally to the displayed terms and chooses a uniform \(s\)-subset \(S\), for example by unranking one uniform integer. Solve the affine equations \(D_i(z)=0\) for \(i\in S\) modulo \(p\). Fail if they are inconsistent or if their rank \(r\) is below \(t_s\). Otherwise draw \(z\) uniformly in their solution space by field linear algebra. Require all the outside-menu predicates in \(S\), and accept with the further independent probability
\[
                       p^{t_s-r}\prod_{i\in S}\frac{\lambda_i}{\lambda}.
\]
The product equals one when all replication counts agree. The subset probability is \(\lambda^s p^{-t_s}/H_p\), and an individual solution has probability \(p^{-(d-r)}\) in its affine solution space. Thus the successful mass of \((S,z)\) is exactly
\[
               \frac{p^{-d}}{H_p}\prod_{i\in S}\lambda_i\,
                         {\bf1}_{\cap_{i\in S}E_i}(z).
\]
The rank test removes only empty event intersections. Summing this identity shows that the trial succeeds with probability \(\mu_p/H_p\), where \(\mu_p=\mathbb E_{\rm unif}(W_p-1)\).

Propose a local mark with probability \(H_p/(1+H_p)\). If proposed, run the trial. A success retains its parameter \(z\). After a failed trial cancel the mark with probability \(1/(1+H_p)\); otherwise repeat a fresh trial. Given a proposal the probability of eventual success is
\[
 \frac{\mu_p/H_p}{1-(1-\mu_p/H_p)H_p/(1+H_p)}
 =\frac{\mu_p(1+H_p)}{H_p(1+\mu_p)}.
\]
This includes \(\mu_p=0\), and the conditional number of trials has mean \((1+H_p)/(1+\mu_p)\). The unconditional retained-mark probability is \(\mu_p/(1+\mu_p)\). Its successful parameters carry density proportional to \(W_p-1\); on no retention use a uniform parameter. Combining the two parts gives precisely \(W_p/\mathbb E W_p\), without evaluating \(\mu_p\) or conditioning by repeated trials on a rare success.

## Finding an unknown prime only when needed

In the group of sizes with \(t_s=t\), each binomial factor times \(\lambda^s\) is at most \((1+j\lambda)^{ct}\), and there are at most \(c\) sizes. For \(p\ge2(1+j\lambda)^c\) the resulting geometric series gives
\[
                     H_p\le 2c(1+j\lambda)^c/p .
\]
Choose the public integers \(B=(1+3^Cj)^c\) and \(R=2cB\). Find the bases through \(2B\) by ordinary trial division of \(n\); this costs polynomial work for fixed \(c,C\). Remove their entire powers for the searches that follow. Among these known bases, ignore \(p\le k\); each remaining base can use the local law just proved. On the promised large-prime range even a known base has \(H_p\le c\).

For the remaining cofactor take \(R\) uniform residues independently and factor each gcd with the cofactor by trial division of its changing remainder. A given prime appears with probability \(\pi_p=1-(1-1/p)^R\), independently over primes by CRT. On an appearing active prime thin to a mark proposal with probability \(H_p/((1+H_p)\pi_p)\). This is at most one since \(H_p\le R/p\) and \((1-1/p)^{-R}\ge1+R/p\). Apply the preceding local trial loop on the proposed marks. One gcd has expected trial count at most \(1+\sum_{p\mid n}p/p\), up to polynomial bit factors, and repeated divisions cost at most \(L\). If a prime's mark is retained, store its parameter residue modulo \(p\). Choose every coordinate of the full \(z\) uniformly subject to the stored residues, by CRT modulo the product of the assigned primes and a uniform lift modulo \(n\). The independent local laws then multiply, and computing \(a+Gz\bmod n\) respects every higher-digit constraint of the original coset.

For known small active primes outside the large-prime promise one still has
\[
        1+H_p\le(1+\lambda p^{-1/c})^j\le \exp(j\lambda p^{-1/c}).
\]
The first inequality uses \(t_s\ge s/c\). Thus a general expected-work multiplier, up to a polynomial in the stated parameters, is \(1+\sum_{p\mid n,\,k<p\le2B}\exp(j\lambda p^{-1/c})\). A separate simple fallback at any known prime draws uniform local parameters until acceptance with probability \(\prod_{i:E_i\text{ false}}(1+\lambda_i)^{-1}\). It costs at most \(e^{Cj}\) attempts in expectation, even without any rank promise there. Sampling these known local components independently adds their expected costs. This gives the stated polynomial bound when \(j=O(\log(2L))\). On a composite modulus one may instead return any discovered small active prime as a verified proper divisor. If none is found, the large-prime procedure returns the exact vector under its rank hypothesis. The proper-divisor alternative and the full sampling cost at a small prime modulus are distinct guarantees.

Only \(j\) positive size weights are computed at any prime. At an active prime \(k<n\), \(1/k\le\lambda\le e^C-1\), \(H_p\ge j\lambda/p\ge 1/(kn)\), and \(1+H_p\le e^{Cj}\). Compute each \(\lambda_i\) from clipped binary powering of \(k/(k+1)\), whose \(b_i\)-th power is at least \(e^{-C}\). The binomial coefficients have \(O(j)\) bits, and the integer powers of \(p\) used in the size probabilities and in the rank test have polynomial bit length in \(j,d,L\). These bounds permit certified evaluation of the size cumulative probabilities, thinning ratios and cancellation probability to any absolute precision with polynomial working precision, including when a particular size is very unlikely. An inverse-CDF comparison with a fresh uniform tape at \(j\) boundaries has unresolved probability \(O(j2^{-h})\) at \(h\) absolute bits. Thus all per-trial choices cost polynomial expected bit work.

If all \(j\) differences are the same nonconstant affine form and their events have a common point, the full subset has rank one and needs \(c\ge j\). The fixed-\(c\) result requires independent equations in the stated quantitative sense. The subset expansion, rank envelope and local sampling procedure arose in joint discussion.
