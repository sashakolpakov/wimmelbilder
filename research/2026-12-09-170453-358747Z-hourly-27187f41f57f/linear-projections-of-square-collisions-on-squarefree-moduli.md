# Linear projections of square collisions on squarefree moduli

At power \(m=1\) in the globally normalized all-low law, the root low is uniform modulo every odd \(n\). In the finite Fourier expansion of its local row sum on a whole power \(D\), only indices divisible by \(D\) survive, and only zero qualifies in \([-1,1]\). Two fresh square-low records therefore arise as \(x^2,y^2\bmod n\) for independent uniform \(x,y\). Condition on \(x^2=y^2\bmod n\). The invertible change \(a=x-y,\ b=x+y\) makes the conditional pair uniform on \(ab=0\bmod n\). [Finite row expansion](sampling-the-globally-tilted-common-low-at-binary-power.md#correcting-a-uniform-low-on-the-remaining-cofactor)

**Projection theorem.** Suppose \(n>1\) is odd and squarefree, and \(A,B\) are written units modulo \(n\). The full word \(w=Aa+Bb\bmod n\) has an exact sampler of polynomial expected bit cost. For \(n=pq\) with distinct primes, the same holds after any further nonnegative weighting of \(w\) whose normalized law on the uniform residue grid can itself be sampled in polynomial expected time. In particular one can condition on arbitrarily short nonempty intervals in any unit stride. Taking \(A=B=1/2\bmod n\) gives the first root \(x\), and squaring it returns the common physical square.

## Exact weights and gcd costs

At a prime \(p\mid n\), the locus consists of two axes meeting at the origin. Each nonzero value of \(w\bmod p\) has one preimage on each axis, and zero has only their shared origin. By CRT the exact number of preimages of a residue \(w\bmod n\) is \(2^{r-\omega(\gcd(w,n))}\), where \(r=\omega(n)\). Thus \(\rho(w)=2^{-\omega(\gcd(w,n))}\) suffices for rejection from a public prior proportional to the desired further weight. For \(n=pq\), this is \(1,1/2,1/4\) according as the gcd is one, proper, or \(n\); at most four proposals are needed in expectation even on a singleton support. On general squarefree \(n\), if the relevant prime counts are supplied or cheaply computable, an upper bound \(s\) on \(\omega(\gcd(w,n))\) over the support gives at most \(2^s\) expected proposals. An exact supplied \(r\le4\) suffices on arbitrary supports. Use \(r\) for gcd \(n\), and test both complementary proper factors for primality. If either is prime its count is one and determines the other. If both are composite then \(r=4\) and both counts are two.

For the unrestricted uniform proposal, factor only \(g=\gcd(w,n)\) by trial division. There are at most \(1+\sum_{p\mid g}p\) loop candidates and \(O(\log n)\) divisions by actual factors. Since \(\Pr[p\mid g]=1/p\), the expected candidate count is at most \(1+r\). Flip \(\omega(g)\) independent fair coins and accept if all are heads. The acceptance probability is \(\prod_{p\mid n}(1-1/(2p))\), at least an inverse polynomial in \(L=\lceil\log_2(2n)\rceil\). Indeed Jensen gives \(E[\rho(w)]\ge2^{-\sum_{p\mid n}1/p}\), and the sum is at most \(1+\log(1+r)\) by ordering the distinct primes. The expected cost to acceptance is the unconditional expected cost of one attempt divided by its acceptance probability, including the searches on rare large composite gcds.

## Every fixed stride and an interval of indices

On any squarefree \(n\), condition \(w\) on the set \(\{a_0+s j\bmod n:0\le j<H\}\) for binary integers \(a_0,s,H\), with \(H\ge1\). Write \(b_0=\gcd(s,n)\), \(Q=n/b_0\), and \(h=\min(H,Q)\). The \(h\) distinct reachable words are proposed uniformly by \(0\le j<h\). At every prime of \(b_0\), \(w=a_0\bmod p\), so its fixed contribution cancels from the normalized restriction. If \(Q=1\) the answer is deterministic. Otherwise \((s,Q)=1\). Use the acceptance weight \(2^{-\omega(g)}\) with \(g=\gcd(a_0+s j,Q)\). Then
\[
 \Pr[p\mid g]\le 1/p+1/h\quad(p\mid Q),\qquad
 E[2^{-\omega(g)}]\ge
 2^{-\sum_{p\mid Q}1/p-\omega(Q)/h}.
\]
This lower bound is inverse polynomial in \(L\) for \(h\ge\log_2 Q\).

To charge the search on a proposal, test the remaining cofactor of \(g\) for primality. If composite, find its smallest prime \(p\) by factorial-block search with a doubling upper bound, divide it out and repeat. This costs \(\sqrt p\,\operatorname{poly}(L)\) for each such \(p\), which is at most \(\sqrt Q\) in value. A final prime cofactor is recognized directly. Thus the expected work per proposal is at most
\[
 \operatorname{poly}(L)\left(1+\sum_{p\mid Q}
  \min(\sqrt p,Q^{1/4})(1/p+1/h)\right)
 \le \operatorname{poly}(L)(1+Q^{1/4}/h).
\]
This bound therefore also holds for the entire conditional sampler when \(h\ge\log_2 Q\), absorbing an additional polynomial. It gives polynomial work for \(h\ge Q^{1/4}\), including bounded \(Q\) by direct enumeration. Neither the unrestricted gcd trial nor the interval bound requires the value of \(\omega(n)\). [Factorial-block search and bit costs](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

## The CRT choices after projection

Given a unit \(w\), each prime independently chooses one of the axes with equal probability. Thus \(e=Aa/w\bmod n\) is uniform on the idempotents \(e^2=e\), with \((Aa,Bb)=(we,w(1-e))\). At primes dividing a nonunit \(w\) both operands are zero; the remaining orientation bits are independent and fair. The complete marginal \(w\) has the paid sampler above, while revealing \(e\) at a unit \(w\) gives a proper gcd with probability \(1-2^{1-r}\) for \(r\ge2\).

For \(n=pq\), one more addressed bit on the fixed slice \(a+b=1\) already gives a reduction. Suppose a call at threshold \(z\) returns \({\bf1}_{a\le z}\) for a fresh conditional pair, using the canonical representative. The four equally likely values of \(a\) are \(0,1,e,n+1-e\), with the last two the mixed idempotents. For \(1\le z<n\), the bit mean equals \(1/2\) below the smaller mixed idempotent and is at least \(3/4\) from that point onward. Binary search locates this transition with \(O(L\log(2L))\) calls and constant success probability: at each of \(O(L)\) thresholds use \(O(\log(2L))\) independent bits to estimate the mean within \(1/16\) with failure probability at most \(1/(8L)\). Verify the idempotent and its proper gcd and restart if needed.

For a vector of written linear projections, a nonzero nonunit entry or two-row minor supplies a proper gcd immediately. If none does, a unit two-row minor recovers both operands. With all two-row minors zero and both columns nonzero, a unit pivot makes the columns unit multiples of each other. Then one projection of the theorem determines the entire vector. A single nonzero column reveals a pure operand, whose zero residue at each prime has probability \(p/(2p-1)\) independently. These cases describe information in the full vector of projection values.

Repeated powers change the counts. Already modulo \(p^2\) the fiber \(a+b=0,\ ab=0\) contains \(p\) points because \(a\) ranges over all multiples of \(p\). The squarefree promise is used both in the local formula and in removing fixed components of a stride. The projection, interval conditioning and orientation test were developed in joint discussion.
