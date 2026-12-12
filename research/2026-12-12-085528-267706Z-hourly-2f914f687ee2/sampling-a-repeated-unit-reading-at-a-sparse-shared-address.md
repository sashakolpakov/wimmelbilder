# Sampling a repeated unit reading at a sparse shared address

Let \(n>1\) be odd and \(L=\lceil\log_2(2n)\rceil\). A uniform monic degree-\(k\) polynomial \(f\) has \(k\ge2\) independent uniform lower coefficients modulo \(n\). Independently at each observation, with rational probability \(\lambda\) plant the ordinary integer zero as the address, and otherwise draw a uniform address modulo \(n\). One planting decision applies at every prime divisor of \(n\). At address \(t_i\) the output at each \(p^e\parallel n\) is \(f(t_i)U_i^2\) if \(p\nmid f(t_i)\), and \(V_i\) otherwise. All \(U_i,V_i\) are independent uniform units before observation. The same arguments allow any written monic degree at least \(k\), with its coefficient-vector length included in the work bound. In particular degree \(k+1\) gives the original sparse-address experiment. CRT combines these outputs. The prior can use a saturated gcd to make its prime-power branch decisions on an unfactored input.

Condition on all the resulting unit outputs equaling a prescribed unit \(b\). **Given only \(w=\omega(n)\) in addition to the input, there is an exact sampler of the polynomial, the planting decisions and all the physical addresses, in expected bit work polynomial in \(k,L\) and the bit length of \(\lambda\).** This includes a promised semiprime with two distinct prime bases. The same coefficient-and-address law holds if all prescribed targets belong to one square class of the unit group. The algorithm only needs one representative target at which to sample local values. No square roots of the ratios are needed under this promise.

Conversely, an exact sampler of just the physical addresses for this family at variable binary \(\lambda\) recovers \(w\) at high confidence with polynomial overhead. At degree \(k+1\), a single Jacobi sign of the returned polynomial suffices for the same counting reduction. A second result removes the need for \(w\) at the original fair two-address prior on \(\{0,1\}\) when \(2^k\ge n\). Both results integrate out the original square scramblers. The final section gives a two-observation factor recovery from their full joint law and a separate two-observation recovery from the coefficients for conflicting targets at a fixed repeated address. The earlier [polynomial-observation study](https://github.com/sashakolpakov/wimmelbilder/blob/038b55aa1d713ea62b898cce83bfae0361b48055/research/2026-12-12-083659-376984Z-hourly-67ed2cb9ecf7/conditioning-polynomial-observations-at-hidden-addresses.md) treats independent uniform addresses and conditioning on a range of global Jacobi sign counts. The repeated-unit observable here allows a positive calculation at the sharp sparse-atom parameters \(k\lambda^2\asymp\log n\).

## Exact local likelihood and its uniform correction

We measure likelihood relative to \(k\) independent uniform unit readings. Suppose \(h\) of the \(k\) planting decisions select zero, and put \(m=k-h\), \(a(h)=\max(h-1,0)\). The remaining \(m\) addresses are fresh. At one field prime \(p\), a location visited \(j\) times has relative weight
\[
 W_p(0)=1,\qquad W_p(j)=\frac1p+\left(1-\frac1p\right)2^{j-1}
 \quad(j\ge1).
\]
A zero field value allows all unit fill targets, and a nonzero value of the right sign contributes two square roots per reading. Distinct locations have independent uniform field evaluations by polynomial interpolation. These weights continue to describe all prime powers. Conditional on field signs, higher output digits have no effect on the likelihood since squaring on the principal units is bijective.

The local relative normalizer, integrated over the fresh addresses, is
\[
 Z_p(h)=\frac{m!}{p^m}[z^m]
 \left(\sum_{j=0}^{m} W_p(h+j)\frac{z^j}{j!}\right)
 \left(\sum_{j=0}^{m} W_p(j)\frac{z^j}{j!}\right)^{p-1}.       \tag{1}
\]
The first factor records any fresh visits to zero, including when \(h=0\). At a named prime a truncation at degree \(m\) with binary powering computes (1) in polynomial bit work. Only terms of total degree at most \(m\) use nonconstant coefficients in the \(p-1\) identical factors. Their rational denominators divide \(p^{O(k+1)}(m!)^{O(k+1)}\), their integer parts have \(O(\mathrm{poly}(k,\log p))\) bits, and the truncated intermediate powers have the same bounds. Factorial multiplication restores the distinguishable fresh visits.

Let \(D=(k+1)^2,\ H=256D(L+1)\). For \(p>H\) we have uniformly in \(h\)
\[
  1-\frac1p\ \le\ \frac{Z_p(h)}{2^{a(h)}}\ \le\ 1+\frac{D}{p}.       \tag{2}
\]
Indeed every extra visit to an occupied location multiplies its weight by a number in \([1,2]\), and a first visit to a fresh location costs one. With \(i\) fresh visits already exposed, the conditional probability of the next one hitting zero or any previous location is at most \((i+1)/p\). Thus \(W_p(h)\le Z_p(h)\le W_p(h)\prod_{i=0}^{m-1}(1+(i+1)/p)\), which implies (2) by the exponential bound. The posterior probability \(\theta_p\) of any fresh visit to zero or repetition among fresh addresses satisfies
\[
 \theta_p
  =1-\frac{(p-1)_m W_p(h)}{p^m Z_p(h)}
  \ \le\ \frac{2D}{p}\qquad(p>H).                              \tag{3}
\]
Here \((p-1)_m\) is the falling factorial. For (3), use the prior union bound \(D/(2p)\) for these coincidences and \(Z_p(h)/W_p(h)\le1+D/p\).

## Sampling the shared decisions

Trial-divide through \(H\) and record the full powers of the discovered primes. Write \(S\) for this set and \(C\) for the remaining modulus. For \(h=0,\ldots,k\) form rational weights
\[
 T_h=\binom{k}{h}\lambda^h(1-\lambda)^{k-h}
       2^{a(h)w}\prod_{p\in S}\frac{Z_p(h)}{2^{a(h)}} .          \tag{4}
\]
Use the usual point mass when \(\lambda=0\) or \(1\). The weights have polynomial bit length. Draw \(h\) proportionally to (4) and accept with probability
\[
 \prod_{p\mid C}
 \frac{Z_p(h)/2^{a(h)}}{1+D/p}.                                  \tag{5}
\]
The unknown denominator \(\prod_{p\mid C}(1+D/p)\) is the same for all \(h\). Every factor in (5) is at most one. The whole product is at least \(1-(D+1)L/H>1/2\). The resulting law of \(h\) is exactly proportional to its binomial probability times \(\prod_{p\mid n}Z_p(h)\). Given \(h\), choose its planted index set uniformly. This step uses exchangeability of the equal readings.

Here is how to flip the product coin (5). Use \(8D\) independent uniform residues modulo \(C\), take the gcd of their modular product with \(C\), and trial-factor just that gcd. A prime \(p\mid C\) enters with probability \(g_p=1-(1-1/p)^{8D}\ge4D/p\); membership is independent across primes. The number of integer trial divisors used is at most \(1+\sum_{p\ {\rm included}}p\), apart from removing powers by repeated division. Its mean is at most \(1+8D\omega(n)\). This is an unconditional work bound for the randomly generated gcd. At an included prime independently reject with probability \([1-(Z_p(h)/2^{a(h)})/(1+D/p)]/g_p\), which is in \([0,1]\) by (2). Accept when no rejection occurred. The expected work per attempt is polynomial. An expensive rare attempt still has its full probability included in this bound.

The same construction gives a relative approximation to the original normalizer for any requested relative tolerance \(\epsilon>0\) in work polynomial also in \(1/\epsilon\) and the logarithm of the reciprocal failure probability. The observed acceptance in the joint experiment (4)–(5) estimates its mean, bounded below by one half. A separate product coin with local rejection probability \(D/(p+D)\), implemented by the same tickets, estimates the reciprocal of \(\prod_{p\mid C}(1+D/p)\), again with mean above one half. Multiplication by \(\sum_hT_h\) then gives the relative likelihood. To recover the probability of the prescribed raw units, multiply by \(\varphi(n)^{-k}\). The uniform gcd-one test estimates \(\varphi(n)/n\) to relative error \(O(\epsilon/k)\) in polynomial work, using \(n/\varphi(n)\le\zeta(2)(1+\log n)\). This cost depends numerically on inverse relative tolerance.

## Returning the physical addresses and polynomial

For the accepted mask, sample the posterior coincidences from (3) by an independent run of the same tickets. At each proposed prime retain it with probability \(\theta_p/g_p\). This gives independent exact flags at each rough prime. At the small primes sample the full local law. At each retained prime sample the same law conditional on a coincidence. At a named prime the full occupancy table can be sampled from (1) without a scan over \(p\) boxes. First split off the zero box. Bisect each remaining interval of boxes and use the two truncated power series for the left and right child to sample the number in each. Given the counts, send uniformly chosen labeled visits into each child. Only nonempty intervals are descended, giving \(O(1+m\log p)\) nodes. The sampling uses rational weights of polynomial bit length. A retained prime can use the unrestricted table until an actual coincidence occurs. The cost multiplier \(1/\theta_p\) is paid with probability \(\theta_p\); this gives polynomial expected total work. An empty exceptional event generates no retained prime.

At these named primes, the local posterior at a site of multiplicity \(j>0\) sets its field value to zero with probability \(1/[1+(p-1)2^{j-1}]\), and otherwise draws a uniform element of the required nonzero quadratic sign. Interpolate uniformly on the lower coefficients of \(f\) satisfying these field constraints. Lift all coefficients and fresh addresses independently and uniformly to the full prime power. Planted addresses are the actual zero. The lifting follows from the field-only likelihood.

On the product of unretained rough prime powers there are no coincidences as defined in (3). Draw the \(m\) fresh addresses uniformly, rejecting when any address, or any difference of two fresh addresses, has a nonunit gcd. The failure probability is at most \(DL/H\). All passing vectors have equal posterior weight, since only the \(h\) planted visits may share a site. At a site visited \(j\) times we can draw its ring evaluation without factoring this remaining modulus. One uniform-residue gcd ticket per site proposes each prime with probability \(1/p\). Thin the proposed primes to zero-value flags with probability \(p/[1+(p-1)2^{j-1}]\). On flagged full powers draw a uniform multiple of \(p\). On the complementary modulus draw \(bU^2\) for a uniform unit \(U\). This gives the right local signs, zero probabilities, and higher digits. Independent draws at every site are valid. Interpolate the specified evaluations after subtracting the monic term. For \(s\) distinct sites the evaluation differences are units. If the written degree is \(d\ge k\), add the product of the \(s\) linear vanishing factors times an independent uniform polynomial of degree less than \(d-s\) to a fixed lower-coefficient solution. For \(s=d\) the additional polynomial is zero. CRT joins the local answers. The proposal tickets used to choose the mask can be discarded once it has been accepted.

## What the addresses reveal about the number of primes

Suppose an exact physical-address sampler is available on unfactored inputs at all rational planting probabilities. Trial-remove primes up to \(H'=2^{14}(k+1)^2(L+1)\), using \(k=512(L+1)\) and the original \(L\). Add their known count after handling the rough residual. If that residual is one, stop. In what follows \(w\ge1\) denotes its number of prime divisors. On the residual the product of the ratios in (2) lies between \(0.99\) and \(1.01\), uniformly in \(h\). Conditional on any \(h\), a union bound in (3) shows the number of returned physical zero addresses equals \(h\) with probability at least \(1-2DL/H'\).

Try \(j=1,\ldots,L\) with \(\lambda_j=1/(1+2^j)\). Disregarding the uniformly bounded product in (2), the mask count is a binomial \({\rm Bin}(k,q_j)\), \(q_j=2^w/(2^j+2^w)\), with its zero-count mass multiplied by \(2^w\) before renormalization. This is because \(2^{a(h)w}=2^{(h-1)w}\) for \(h>0\), but \(2^{a(0)w}=1\). At \(j=w\), \(q_j=1/2\) and the added zero mass is at most \(2^{w-k}\). At all other \(j\), \(q_j\le1/3\) or \(q_j\ge2/3\), and inflating zero mass can only lower the chance of a positive central count. Therefore the probability of a count between \(0.43k\) and \(0.57k\) is above \(0.9\) for \(j=w\) and below \(0.1\) for every other \(j\), by the binomial tail bound, (2) and (3). For example the closer of the two wrong means is at distance at least \(0.096k\) from this interval. Repeating independently \(O(\log(2L/\eta))\) times at each parameter and taking the unique majority-passing index identifies \(w\) with error at most \(\eta\). This proves a bounded-error reduction for counting distinct prime factors. In the forward direction (4) needs their count exactly. If an independently verifiable consequence is all that is required, running all \(L\) candidate counts includes one draw from the correct law.

### Reading one coefficient instead of the addresses

Take the sparse model at degree \(k+1\), with \(k=1024(L+1)^2\), and use the same threshold \(H'\) evaluated at this \(k\). After trial division, replace a nontrivial square residual by its integer square root until it is nonsquare. Its number of distinct prime divisors stays the same; continue to use the original \(k,L\). Write \(C\) for this rough nonsquare residual. Ask for the single bit \({\bf1}[(f(0)b^{-1}/C)=-1]\), where the parentheses mean the ordinary Jacobi symbol.

When \(h>0\) this bit is always zero. Each native field value is either zero or has the sign of \(b\). When \(h=0\) and all fresh sites avoid zero and are distinct at every prime, \(f(0)\) is uniform modulo \(C\), independent of the evaluations on those \(k\) sites. Indeed the Vandermonde matrix on all \(k+1\) sites including zero is invertible on their lower coefficients. Conditioning on the unit readings does not change this extra evaluation. Hence the bit has success probability \(\varphi(C)/(2C)\) on that subevent, by the nontrivial quadratic character of the nonsquare modulus. By (3), \(\sum_{p\mid C}2D/p\le 2DL/H'\), so conditional on \(h=0\) its probability lies between \(0.498\) and \(0.502\). Here \(\varphi(C)/C\ge1-L/H'\).

Write \(u=\lambda/(1-\lambda)\). After dropping the product (2), the positive-to-zero posterior odds of \(h\) are
\[
 R_w(u)=\frac{(1+2^w u)^k-1}{2^w}.
\]
The true odds lie within a multiplicative factor \(1.001\) in either direction. Indeed all the dropped products belong to \([1-L/H',\exp(DL/H')]\). For each candidate \(j=1,\ldots,L\) compute a positive dyadic \(v_j\) within \(10^{-4}\) of \(\log(1+2^j)\) (natural logarithm), and use \(u=v_j/(k2^j)\), \(\lambda=u/(1+u)\). These rationals have polynomial bit length. For \(c=1/2,1,2\),
\[
 \left|k\log(1+c\,v_j/k)-c\log(1+2^j)\right|
 \le 2\cdot10^{-4}+\frac{2v_j^2}{k}<0.003.
\]
In particular \(0.99<R_j<1.01\). At \(j+1\), \(R_{j+1}>1.95\), by substituting \(e^{-0.003}(1+2^j)^2\) as a lower bound in its numerator before subtracting one. At \(j-1\) when \(j\ge2\), \(R_{j-1}<0.75\), by using \(e^{0.003}\sqrt{1+2^j}\) before subtracting one. The odds increase with \(w\) by their binomial expansion. Thus at the correct index the observed negative probability is in \([0.24,0.26]\). Every index with \(w>j\) gives probability below \(0.18\), and every index with \(w<j\) gives probability above \(0.28\). Estimating each to additive \(0.009\) by \(O(\log(2L/\eta))\) independent bits and taking the unique estimate in \([0.23,0.27]\) recovers \(w\) with error at most \(\eta\). This strengthening uses the extra free coefficient at an unvisited address.

## Two global addresses with no count supplied

There is a different unrestricted input result when addresses are independent ordinary draws from \(\{0,1\}\). Write \(\lambda\) for the probability of zero. Given a mask with \(h\) zeros, its likelihood is \(\prod_{p\mid n}W_p(h)W_p(k-h)\). For \(j\ge1\) put
\[
 A_j=\prod_{p\mid n}\left(1-\frac{1-2^{1-j}}{p}\right).
\]
An exact \(A_j\)-coin draws a uniform residue, factors its random gcd with \(n\), and at every included prime requires an independent success of probability \(2^{1-j}\). It has mean at least \(\varphi(n)/n\). For masks required to visit both sites, the multiplier \(2^{(k-2)w}\) is common to every word and cancels. Any directly samplable prior supported on such masks therefore has an exact posterior via the \(A_h A_{k-h}\)-coin. The local field-value construction above interpolates at zero and one, whose difference is always a unit. The analogous argument works for any fixed number of supplied addresses with pairwise unit differences, all visited, by using one such coin per address.

For the original two-address prior the two constant words remain. Suppose \(\max(\lambda^k,(1-\lambda)^k)n\le1\), in particular \(\lambda=1/2,\ 2^k\ge n\). Use three equiprobable proposal branches. In the first draw the ordinary \(k\) decisions; reject either constant word and accept any other on the \(A_h A_{k-h}\)-coin. In each of the other two branches choose its designated constant word deterministically. Write \(\pi=\lambda^k\) or \((1-\lambda)^k\) for that word's mass under the original prior. On that branch independently require success of three coins of probabilities \(n\pi,\ A_k,\ \Pr[X^2=1\bmod n]\), with \(X\) a uniform residue. The last probability is exactly \(2^w/n\) over odd \(n\), by the two roots at each full prime power. The resulting weight on a constant word is \(\pi\,2^wA_k/3\), just its required likelihood on the same scale as the first branch. The first branch alone has acceptance at least \((1-2/n)(\varphi(n)/n)^2/3\). This prices the normalized posterior on all odd inputs in expected polynomial work. Running this test does not entail producing a nontrivial root of unity on demand. An accepted constant-word proposal has its true, possibly very small weight.

## Two observations that distinguish the scope

At one fixed repeated address, take two equal unit targets. Conditional on them, the local zero probability is \(\theta_p=1/(2p-1)\). On the complementary event the two original unit square scramblers have independent equiprobable signs at the field prime once its evaluation is fixed. On a zero they are independent uniform units. Their probability of equality modulo \(p\) is
\[
       (1-\theta_p)/2+\theta_p/(p-1)\ \in[2/5,1/2].
\]
The equality events are independent across primes. If \(n\) has two distinct prime factors, the gcd of the scrambler difference with \(n\) is proper with constant probability. Thus already at \(k=2\), requesting the independent scramblers as well as the coefficients changes the arithmetic consequence of this repeated-address posterior.

Alternatively prescribe \(b\) and \(bc\) at the same address, taking \(c\) as a fresh uniform unit of the input modulus. If \((c/p)=-1\) the field evaluation is forced to zero at \(p\); if \((c/p)=1\) it is zero with probability \(1/(2p-1)\). Choose any two distinct native primes. Their independent signs disagree in the order minus, plus with probability \(1/4\), and the latter prime then divides the evaluation with probability at most \(1/5\). Hence even the polynomial alone from this conditional law yields a proper gcd with probability at least \(1/5\) on every such input. Prime powers can be handled by integer roots. The statement is about one fixed, genuinely repeated site. An unknown-address mixture can assign the conflicting reading to a singleton, changing the posterior branch weights.

The exact finite check enumerated 16,321 monic coefficient vectors for small fields and two composite rings. It verified 72 field likelihood identities, 16 composite likelihood identities, eight normalized mask laws, and 12 two-target scrambler or zero-branch checks. The finite output also counts the roots of one modulo \(15,21,25,45,77\), with respective results \(4,4,2,4,4\). These checks concern the likelihood and branch arithmetic. The expected bit bounds use the random-gcd and occupancy arguments above.
