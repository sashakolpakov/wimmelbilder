# Boundary and interior projections of quaternion paths

Consider an oriented path of signed integer-coordinate quaternion pairs of norms \(n,nD\), with endpoints \(B\bar A,\bar A B\) on each edge. The first vertex of the path is fixed at \(nu\) for a supplied nonzero pure integral \(u\) of norm \(D\), with \(n\) positive odd and \((D,n)=1\). Give all complete physical assignments equal weight. Let \(T\) be the number of edges written in binary, and a vertex at distance \(s\) from the pole have measured content \(c=\gcd(n,y_1,y_2,y_3)\).

For odd \(T\) the first \(s\) physical edges have an exact sampler in expected time polynomial in the numerical prefix length \(s\), \(\log(2T)\), \(\log(2n)\), and the pole size. At a distance deep inside a sufficiently long odd path a *single content* suffices to recover a proper factor with constant probability on a random public pole, on every odd input having two or more distinct prime factors after small-prime preprocessing. For even \(T\), already the first content gives a factor with probability \(\gg1/(T+1)\) after testing primes up to \(O(T^2)\). The latter two assertions give reductions to specified sampling operations.

We use the local transfer and binary powering estimates of the [quaternion path construction](/tmp/integer-quaternion-paths-of-growing-and-binary-length-discussion.md). Briefly, for \(p^a\parallel n\) the states \(k=0,\ldots,a\) are the exponents in the measured content. The pole has state \(a\). Write \(\chi=(-D/p)\), \(E_0=1,\ E_i=p^{i-1}(p-\chi)\) for \(i>0\). At nonnegative \(j\) put \(G_j=j+1\) if \(\chi=1\), \(G_j={\bf1}_{2\mid j}\) if \(\chi=-1\), and set \(G_j=0\) at negative \(j\). The counting transfer is \(M_{ik}=E_{a-k}G_{i+k-a}\). Local paths are independent given the pole. Conditional on the proposed contents, signed quaternions on a growing prefix are realized by integral ideal descent, rational content selection and replacement of primitive image lines at the discovered primes. The local counts for the suffix depend only on the current contents. These facts include powers dividing the conductor of a quadratic order attached to the pole: only \(p\nmid 2D\) and the local characteristic polynomial of \(u'\) enter the eigenline test.

## Drawing a prefix

Keep every prime already discovered. At such primes draw a transition \(i\to k\) with its conditional suffix weight \(M_{ik}(M^{T-t}{\bf1})_k\) at edge \(t\), using positive-matrix binary powering. At an unlisted prime a preceding nondefault transition has never occurred. Before each odd-numbered edge \(t\), the state there is \(a\), and the remaining length \(T-t+1\) is odd. The probability of a next state other than zero is \(O((a+1)^3/\sqrt p)\) outside the directly tested small primes. Apply an independent rare prime-range proposal on the remaining cofactor and draw the positive states at the retained primes. Before an even-numbered edge, each unlisted state is zero, whose only permitted successor is \(a\). This proves the default-state invariant by induction.

The target conditional law depends on the previous physical point through the current contents for the prime choices and through the actual quaternion for the final edge reconstruction. The auxiliary opening and thinning coins inspect only the local weights, using independent fresh randomness at each step. One may retain discovered primes even if a proposed deviation was rejected. Conditional on the full earlier state, that past proposal history imposes no constraint on subsequent transitions. The product of the row factors and the suffix weights is exactly the physical prefix marginal. This gives the claimed expected time by summing \(s\) binary-input costs.

## Short even lengths on arbitrary prime powers

Set \(T=2b\ge2\), and put \(l_i=a-k_i\) at each free vertex, with \(l_0=0\) at the pole. For \(i=1,\dots,b\) write
\[
 r_i=l_{2i},\qquad e_i=a-l_{2i-1}-l_{2i},\qquad
 t_i=r_i+e_i-r_{i-1},\qquad r_0=0.
\]
The two edge excesses of pair \(i\) are \(t_i,e_i\). Both are nonnegative. The exponent lost from the maximum \(ba\) in the vertex factors is \(m=\sum e_i\), and \(\sum t_i=r_b+m\le a+m\). At fixed \(e_i,t_i\) all vertex states are determined. The remaining factors from positive \(l_i\)'s are \((1-\chi/p)^\Delta\) with \(0\le\Delta\le2b\). Their ratio between any two configurations is bounded above and below by absolute constants whenever \(p>C(b+1)^2\).

When \(m=0\), the \(r_i\) are nondecreasing and the \(t_i\) are their increments, of total at most \(a\). Omitting the bounded correction just described, the split-prime sum of the local edge weights is \(\binom{a+2b}{2b}\), since a factor \(t_i+1\) counts a pair of nonnegative indices summing to \(t_i\). At inert primes the sum is \(\binom{\lfloor a/2\rfloor+b}{b}\), since the increments must be even. These computations include every feasible configuration at loss zero.

For \(m>0\) relax the intermediate inequalities on the reconstructed \(r_i\). At a split prime the resulting upper bound for the weight of loss \(m\), relative to loss zero, is at most an absolute constant times
\[
 p^{-m}\binom{2b+m-1}{m}
       \binom{a+m+2b}{2b}\Big/\binom{a+2b}{2b}
       \ \le\ \big(2b(2b+1)/p\big)^m
\]
with the same constant on the final bound. The first binomial counts weak compositions into \(2b\) parts, and the ratio of the other two grows by at most \(2b+1\) per increment. At inert primes \(m\) must be even; the corresponding bound is \(O((b(b+1)/p^2)^{m/2})\), by halving all edge indices before counting. Summing the tails gives a constant lower bound for the actual probability of \(m=0\) at all sufficiently large \(p>C(b+1)^2\).

On this event \(k_1=t_1\). At a split prime the fraction of edge weight having \(t_1>0\), before the bounded vertex correction, is
\[
                1-\frac{2b(2b-1)}{(a+2b)(a+2b-1)}
                \ \ge\ \frac1{2b+1}.
\]
At an inert prime \(t_1<a\) holds with fraction at least one half. For odd \(a\) this follows from parity. For even \(a\ge2\), the one tuple with \(t_1=a\) has weight one, while the zero tuple is also present. Hence the true split-positive and inert-nonfull probabilities are \(\gg 1/(2b+1)\) and \(\gg1\), respectively.

Trial-divide up to \(C(b+1)^2\) first. For the remaining input choose the pole uniformly modulo \(n\) conditioned on its norm being a unit. At two distinct primes the first is split with probability at least one half and the second inert with probability at least one third, independently. The conditional content bits are independent across the primes. Positive first content at the first prime and less than full content at the second give a verified proper divisor. This proves the even-length claim for all multiplicities. [Random-pole law and the two-edge case](/tmp/shared-projection-graphs-of-integral-quaternion-twins-discussion.md)

## A single interior vertex of a long odd path

Take \(m=(2n)^3,\ T=4m+1,\ s=2m+1\), with these parameters written in binary. Thus their bit lengths are \(O(\log(2n))\). Directly test primes up to \(C(1+\lceil\log_2(2n)\rceil)^8\), increasing the absolute constant if necessary. Assume the remaining input has at least two distinct prime divisors. For each such prime use the normalized symmetric transfer \(K=p^{-a/2}\operatorname{diag}(d)M\operatorname{diag}(d)^{-1}\), \(d_i=\sqrt{E_{a-i}}\). Put \(v_i=K_{ai}\). As proved in the path construction, the active matrix \(V\) is \(K^2\) on all states at split primes, and its restriction to the even states at inert primes. At distance \(s\) the exact local weights are
\[
                         (V^m v)_i (V^m d)_i .
\]
Indeed \(s=2m+1\), the start state is \(a\), and \(T-s=2m\). Symmetry cancels the intermediate diagonal change of basis. The terminal vector for the transformed transfer is \(d\). Only the active entries of \(v,d\) are used; both these vectors are nonnegative and nonzero on that sector.

The path perturbation proof gives a unit top eigenvector \(w\) of \(V\) with all active entries \(\gg(a+1)^{-3/2}\). It also gives \(\lambda_2/\lambda_1\le1-c/(p(a+1)^2)\) whenever the sector has at least two states. Indeed the unscaled tridiagonal leading gap is \(\gg(a+1)^{-2}\), the scale on that gap is \(2/\sqrt p\) or \(1/p\), and the controlled perturbation is smaller than half the gap. Also \(\|V\|\) is bounded above by an absolute constant in this range. Positivity of the spectrum holds because \(V\) is a block of a symmetric square.

For a nonzero nonnegative vector \(z\), \(w^t z\ge(\min w_i)\|z\|_2\). The error in replacing \(\lambda_1^{-m}V^m z\) by \(w(w^t z)\) in any coordinate is at most \((\lambda_2/\lambda_1)^m\|z\|_2\). With the stated value of \(m\), this is at most one half of the leading term in every coordinate. One may handle an absolute initial range of \(n\) directly. The one-state sector is exact. Thus the normalized middle distribution is bounded above and below by absolute constant multiples of \(w_i^2\), for every local exponent including repeats.

At a split prime with \(a\ge1\), the mass of \(w_i^2\) off state zero has an absolute positive lower bound. The unperturbed top sine vector has symmetric boundary masses and there are at least two states, so at most half its mass is at zero. The norm perturbation can be taken below \(1/10\). At an inert prime with odd \(a\), every active \(i\) is strictly less than \(a\). With even \(a\ge2\), the active path has two identical boundary diagonals and at least two states, so the same symmetry and perturbation bound leave an absolute amount of mass away from \(a\).

Choose a random pole as above. At two distinct primes require a split type with positive middle exponent and an inert type with nonfull middle exponent. The independence and the preceding bounds give constant success probability. Only the gcd of one middle vertex with \(n\) is used. The computation of the reduced parameters and sampling of poles use polynomial expected bit work. Consequently a sampler for this single interior marginal in expected time polynomial in the binary data would give expected polynomial-time factorization, by verified splits and recursion. The acquired prefix sampler has a cost proportional to the number of edges actually generated. These two results concern different accessible coordinates of the same odd-length ensemble.

## A pole with known eigenvalues at every input prime

For both factor readouts there is a pole supplier with prescribed split type everywhere. After recognizing prime powers, draw a primitive integer four-square quaternion of norm \(n\); move any nonzero coordinate into the scalar slot \(r\), calling its pure part \(u\). Either the gcd of \(r\) with \(n\) is a proper divisor, or it is one since \(0<|r|<n\). Also \(D=n-r^2>0\). Thus \(-D\equiv r^2\bmod n\), with the distinct eigenvalues \(r,-r\) already specified at every odd prime power of \(n\). Writing \(\theta^2=-D\), the two principal ideals of \(r+\theta,r-\theta\) have product \((n)\) and are coprime over \(n\). This furnishes a single consistent orientation at all its primes without identifying them.

Use two distinct split primes in the readouts. In the short even calculation the proportion with \(t_1=a\) at loss zero is \((a+1)/\binom{a+2b}{2b}\le2/(a+2)\le2/3\) before the bounded correction. The deep split distribution has constant mass away from either specified endpoint by symmetry of the leading sine vector and the perturbation estimate. The resulting successes are again \(\gg1/(T+1)\) and \(\gg1\), respectively. The preprocessing search for a prime up to \(C(T+1)^2\) can use consecutive monic factorial blocks in \(O((T+1)\operatorname{poly}(\log(2n),\log(2T)))\) bit work. This sharpens the numerical cost charged in the short even reduction. [Primitive quaternion sampler](</Users/sasha/rumor/semiprime-recovery-2026-12-01/primitive-seeds-and-uniform-four-square-conditionals.md>) [Factorial blocks](</Users/sasha/rumor/sampling-product-congruences-by-prime-size.md>)

## Monotonicity and the exact cost of an even-length first edge

Let \(F_t=M^t{\bf1}\) at one input prime and \(\theta_{p,T}\) be the probability of positive first state. The following bounds hold with one absolute effective constant \(C\) on all odd prime powers:
\[
 \theta_{p,T}\le
 \begin{cases}
 C(a+1)/\sqrt p,&T\ \mathrm{odd},\\[2mm]
 C(a+1)(1/\sqrt p+1/T),&T\ \mathrm{even}.
 \end{cases}
\]
In particular the odd first-edge upper bound also has an elementary proof.

For two strictly positive vectors \(f,g\), if \(f_j/g_j\) is increasing in \(j\), then \((Mf)_i/(Mg)_i\) is decreasing in \(i\). At an inert prime interpret each monotonicity on each separate parity class. To see this, the ratio is an average of \(f_j/g_j\) with weights \(M_{ij}g_j\). Increasing \(i\) by one at a split prime adds possible successors below the old support, and multiplies the weights on the common support by \((v+2)/(v+1)\), decreasing in \(j\), with \(v=i+j-a\). At an inert prime increase \(i\) by two. This adds low successors of the same parity and leaves common weights unchanged. The average of an increasing function decreases in either case, as follows by cross multiplying the two weighted means or by the covariance identity. A decreasing input ratio gives an increasing output ratio by interchanging the vectors.

Here \(F_1(i)=S_i\), and
\[
             F_2(i)=\sum_{\ell=0}^{i} E_\ell G_{i-\ell}S_{a-\ell}
\]
is increasing in \(i\) (in steps of two at inert primes). Apply the reversal rule to \(F_2/F_0\) and iterate. For even \(T\), the ratio \(F_{T+1}/F_{T-1}\) is decreasing, and for odd \(T\) it is increasing. The first-state law has weights \(M_{aj}F_{T-1}(j)\), so the law is stochastically decreasing along even lengths and increasing along odd lengths. Applying the same argument to \(F_1/F_0\) shows that every odd law is stochastically dominated by the next even law. At inert primes the first states are all even, so the parity version of these comparisons suffices.

When \(T=2b\) and \(p>C_0(T+1)^2\), use the loss computation above, now retaining \(k_1>0\). At every loss, \(k_1=t_1\). In the relaxed increment count of total at most \(a+m\), the fraction weighted with \(t_1>0\) is at most \(C_1(a+m)/T\). This follows from the displayed binomial ratio with \(a+m\) in place of \(a\). At inert primes the corresponding ratio for positivity is \(A/(A+b)\), where \(A=\lfloor(a+m)/2\rfloor\). Thus even after relaxing the constraints the positive weight of loss \(m\) relative to the total zero-loss weight is at most \(C_2\,2^{-m}(a+m)/T\) by increasing \(C_0\), including the inert even-loss case. Sum over \(m\) to get \(\theta_{p,T}\le C_3(a+1)/T\) in this range. For arbitrary large \(p\), apply monotonicity at an even length comparable to \(\min(T,\sqrt{p/C_0}/4)\) and no greater than \(T\). Bounded primes are covered by enlarging \(C\). This proves the claimed even bound. For odd \(T\), compare to arbitrarily large even lengths by increasing along the odd subsequence first. This proves the odd bound.

There is a priced sampler also for the full **even** first-edge law at intermediate lengths. Let \(L=\lceil\log_2(2n)\rceil\). Directly handle \(p\le C_4(L+1)^2\) by the positive matrix algorithm. For the remaining primes cap the inclusion probability at \(b_p=\min(\theta_{p,T},C_5(L+1)/\sqrt p)\) with a constant large enough for the even bound. Take \(C_4\) large enough that \(b_p\le1/2\) on those primes. The capped independent support is acquired by the dyadic prime-range sampler. Independently add a support with incidences \(\delta_p=(\theta_{p,T}-b_p)/(1-b_p)\). Their union has the exact target law, and \(0\le\delta_p\le C_6(a+1)/T\) after choosing the cap constant. Therefore the probability of any addition is bounded by \(\min(1,C_7(1+L)^2/T)\).

Open a second, global gate at that upper probability. If opened, factor the full input, compute the true probability of nonempty additions, thin, and on retention sample the additions conditional on nonemptiness. For exact comparisons one can also sample by drawing a uniform real on the gate interval and partitioning it into successive first-success intervals, followed by independent later coins. This latter implementation never divides by the nonempty mass. The cap, the nonnegative part and the surplus probabilities are Lipschitz functions of the enclosed inputs here, with \(1-b_p\ge1/2\). Their absolute precision can be refined in polynomial work without deciding whether a zero surplus is exactly equal to zero. Gate division loses at most \(O(\log(2T))\) comparison bits. Positive exponents given selection may be generated from their nonnegative matrix weights using relative enclosures. All selected primes are factored and the preceding line-replacement sampler draws the physical quaternion.

If \(F(n)\) bounds the expected bit work of a verified full factorization routine, the resulting cost is at most \(\operatorname{poly}(L,\log(2T),\log(2D))(1+F(n)/T)\). Its costly branch has deliberately small activation probability. As a concrete unconditional choice, all prime divisors at most \(\sqrt n\) can be found by factorial blocks with restarts after removing a prime power, and the remaining cofactor is one or prime. This gives \(F(n)\le n^{1/4}\operatorname{poly}(L)\). In particular \(T\ge n^{1/4}\) already suffices for a polynomial expected bit cost, for every odd \(n\). Conversely the even first-edge reduction above spends \(O(T+1)\) calls and \(O((T+1)\operatorname{poly}(L,\log(2T)))\) small-prime work for a verified split. Recursively applying the reduction to the resulting factors yields complete factorization with the costs charged at their actual input sizes. These are reductions between computational tasks; the numerical factor-search invoice is an upper bound. The squarefree likelihood calculation gives a distinct explicit statistic on odd-path randomness. [Odd-path likelihood](</tmp/even-path-likelihoods-on-paid-odd-path-randomness-discussion.md>)
