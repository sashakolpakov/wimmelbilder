# Factoring from a single failure of reflected binomial product divisibility

For odd \(n>1\) put \(C_u=\binom{2u}{u}\) and
\[
                S_n=\{1\le u<n:n\nmid C_u C_{n-u}\}.
\]
Every odd composite has a nonempty \(S_n\), and each member gives a proper factor by \(\gcd(u,n)\). Conversely the factorization of \(n\) supplies exact uniform sampling from \(S_n\) in expected polynomial bit time, including its intersection with any supplied integer interval when nonempty. The algorithm detects an empty intersection. This gives a two-way reduction, with polynomial expected overhead, between complete factorization and exact uniform sampling on the full sets of odd composite inputs. In the sampling-to-factoring direction even a constant probability of an actual member suffices, by gcd, verification and recursion. The cost of obtaining such a sample on unfactored inputs remains open. [Comparison with agreement of the individual divisibility decisions](factoring-from-reflected-binomial-equality-distances.md)

## Support and nonemptiness

For \(p^a\parallel n\) and \(i\le a\), the residues of \(u,n-u\) modulo \(p^i\) are negatives of each other. When nonzero exactly one lies in the upper half; at zero neither does. Counting outgoing carries yields
\[
 v_p(C_u C_{n-u})\ \ge\ \sum_{i=1}^a[p^i\nmid u]
                         =a-\min(a,v_p(u)).
\]
Thus \(n/\gcd(u,n)\mid C_u C_{n-u}\). A failed divisibility forces \(1<\gcd(u,n)<n\) at every interior index. A supplied index admits a polynomial-time test with either a correct negative answer or a verified split. On an unfactored semiprime this gives an exact decision at every index by using the two primes when a split occurs. [Carry interpretation of the factorial valuation](https://www.cecm.sfu.ca/organics/papers/granville/paper/binomial/html/node3.html)

Write \(n=p^a m\). If \(m>1\), its digit sum in base \(p\) is at least two, since \(m>1\) and \(p\nmid m\). Split each digit \(m_i\) into two digits in \([0,(p-1)/2]\). This is possible since \(m_i\le p-1\). One can make both resulting integers \(v,w\) positive. A digit exceeding the half bound forces both sides positive; otherwise allocate two digit units to opposite sides and complete the split within the bounds. Then \(v+w=m\) and neither doubling \(v\) nor doubling \(w\) has a carry. The indices \(u=p^a v,\ n-u=p^a w\) satisfy \(p\nmid C_u C_{n-u}\). This gives a witness for every chosen prime of a mixed input.

If \(n=p^a\) the displayed valuation bound is an equality throughout \(1\le u<n\): no carry out of a position above \(a\) is possible for odd \(p\). Thus \(S_{p^a}\) consists of the positive multiples of \(p\) below \(p^a\), and is empty exactly for \(a=1\).

## The known-factor conditional law

For each supplied \(p^a\parallel n\) count the indices in the requested interval for which the sum of the two valuations is below \(a\). Denote the count by \(M_p\). It suffices to count \(0\le u\le T\) at two bounds and subtract, intersecting the original interval with \([1,n-1]\). For \(0\le T\le n\), use a digit dynamic program with cost polynomial in \(\log n\), also when \(p\) is numerically large.

Read base-\(p\) digits from least to most significant through the last digit of \(n\), padding \(T\) by zeros. Store the carry in \(u+v=n\), the borrow in \(T-u\), the two carries in doubling \(u\) and \(v\), and the accumulated number of outgoing doubling carries capped at \(a\). Start all at zero. At digit \(n_i\) with incoming addition carry \(c\), guess the outgoing \(c'\in\{0,1\}\). The two digits \(b,d\) must satisfy \(b+d=n_i+p c'-c\), so \(d\) is determined by \(b\). Impose \(0\le b,d<p\). For each outgoing pair of doubling carries impose the corresponding linear inequalities on \(2b\) and \(2d\) plus their individual incoming carries, testing whether each is at least \(p\). A borrow out of \(T_i-b-\text{incoming borrow}\) occurs exactly when it is negative. Each complete transition therefore permits an integer interval of \(b\)'s, whose length is computed by integer division and clipping. Add the old count times this length to the chosen next state, increasing the capped total by the two outgoing doubling bits.

At the end require zero addition carry and zero comparison borrow, with total strictly below \(a\). The terminal doubling carries were already counted; none propagates on doubling a further zero digit in an odd base. These paths count exactly the desired pairs \(u+v=n\), with unique \(v=n-u\). Partial counts have polynomial bit length, since a path with its chosen digits is determined by the two processed integers of that many digits. There are \(O(a)\) states per position, a bounded number of transition types, and \(O(\log n)\) positions. Exact component sampling uses binary search on prefix counts at a uniform rank between one and \(M_p\).

If all \(M_p=0\), the requested set is empty. Otherwise choose a prime with probability \(M_p/\sum_r M_r\) and draw uniformly from its component. For the proposed site compute its number \(k\) of failed prime powers by factorial valuations on the supplied factors. Accept with probability \(1/k\). Before acceptance its probability is \(k/\sum_r M_r\), so each union member has equal accepted weight. At least \(1/\omega(n)\) of proposals are accepted. All integer and rational choices admit exact random-bit draws in expected polynomial time.

## An actual joint draw on an unfactored input

One can draw a uniform site \(U\) together with the exact bit \([U\in S_n]\) on an interior interval of \(H\) sites in expected \(O((1+n^{1/4}/H)\operatorname{poly}(L))\) bit operations, for \(L=\lceil\log_2(n+1)\rceil\). The same bound holds on a written arithmetic progression of \(H\) interior sites whose step is coprime to \(n\). This is polynomial for \(H\ge n^{1/4}\). Conditioning this sampler by rejection costs the reciprocal of the event probability in trials.

Strip and record all prime factors through \((L+2)^8\) by trial division, leaving \(N\). Draw \(U\) exactly and put \(g=\gcd(U,N)\). Factor only \(g\), at cost \(O(g^{1/4}\operatorname{poly}(L))\) by the factorial-block search through \(\sqrt g\). Recover the full valuation in \(n\) of each discovered prime by division. These primes and the previously recorded small ones include every prime at which divisibility might fail. Test them by the two factorial valuations. [Factorial-block search and bit cost](sampling-product-congruences-by-prime-size.md)

For \(d\mid N\) one has \(\Pr(d\mid U)\le1/d+1/H\), including on the progression since precisely one position in each period of length \(d\) is divisible. With \(\alpha=1/4\), summing \(g^\alpha\le\sum_{d\mid g}d^\alpha\) gives
\[
 {\mathbb E}g^\alpha\le\sum_{d\mid N}d^{-(1-\alpha)}
           +\frac{N^\alpha}{H}\sum_{d\mid N}d^{-\alpha}.
\]
Both divisor sums are bounded by an absolute constant. For either exponent \(\beta\ge1/4\) they are at most \(\prod_{p\mid N}(1-p^{-\beta})^{-1}\le(1-(L+2)^{-2})^{-L}\). This accounts for every branch, including draws with large \(g\).

## One global count on comparable semiprimes

Let \(n=pq\), with distinct odd primes \(p<q\le Rp\), and let \(R\ge1\) be a supplied ratio bound. A single reading of the integer \(|S_n|\) to absolute error \(E\) recovers the factors in \(O((1+R)(1+E/n^{1/4})\operatorname{poly}(L,\text{input bits}))\) bit operations, for rational input bounds and reading. For fixed \(R\), error \(n^{1/4}\operatorname{poly}(L)\) suffices.

Trial divide through \(2\lceil R\rceil+3\), stopping early on a factor. Write \(q=ap+s\), \(0<s<p\); now \(1\le a\le R\) and \(a<(p-1)/2\). The two failure components are disjoint because an interior index cannot be a multiple of both primes. For the component at \(q\), put \(u=qv\). The base-\(q\) summands \(v,p-v\) must both be all-low, meaning every digit is at most \((q-1)/2\). They are single digits and positive, giving \(q-p\) possibilities when \(q<2p\) and \(p-1\) when \(q>2p\). For failure at \(p\), write \(u=pv\). Both \(v,q-v\) must be all-low base \(p\); their addition has no carry since two low digits sum to at most \(p-1\). There are \(a+1\) splits of the high digit and \(1+\min(s,p-1-s)\) splits of the low digit. Remove both endpoints exactly when \(s\le(p-1)/2\).

For \(q<2p\), with \(s=q-p\), the total is \(3(q-p)\) on the low-\(s\) branch and \(3p-q\) on the high branch. For \(q>2p\) the totals in the same order are
\[
 (1-a(a+1))p+(a+1)q+a-2,\qquad
 (1+(a+1)^2)p-(a+1)q-1.
\]
For each trial \(a\) and branch replace \(p\) by \(n/q\). The resulting function on \(q\ge\sqrt n\) is strictly monotone with derivative of absolute value at least one. This also holds for both \(q<2p\) functions. Intersect its inverse image of the reading interval with \([\lceil\sqrt n\rceil,n]\) by integer binary search. Even without enforcing the branch boundaries, this interval has length at most \(2E+1\). Cover it with approximate-divisor tiles of radius \(\lfloor n^{1/4}/32\rfloor\) and test the listed candidates by division. The correct branch includes \(q\); bounded small inputs admit direct trial division. [Linear divisor listing on one tile](semiprime-factorization-from-constant-accuracy-long-window-densities.md)
