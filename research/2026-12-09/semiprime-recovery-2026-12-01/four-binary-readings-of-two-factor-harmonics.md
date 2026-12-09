# Four binary readings of two factor harmonics

Let \(N=pq\) with distinct odd primes \(p<q<2p\), let \(n\) be the bit length of \(N\), and choose a public integer \(R\ge4\). If \(\sqrt N<32R\), trial division through \(\lfloor\sqrt N\rfloor\) costs \(O(R)\) divisor tests. Otherwise let \(D\) be the largest power of two at most \(\sqrt N/R\). Integer comparisons of \(D^2R^2\) with \(N\) determine \(D\), and
\[
              32\le D,\qquad \frac{\sqrt N}{2R}<D\le\frac{\sqrt N}{R}.
\]

A call to the proposed reading procedure accepts four public binary masks. Its reference experiment draws one uniform odd \(j\) in \(1,\ldots,p-1\) and forms \(X=[pj]_D,\ Y=[qj]_D\), where brackets denote the representative from 0 to \(D-1\). The first two masks read \(X\), the other two read \(Y\). Each mask reports \(s_D(uz+a)\), where \(u\) is odd and \(s_D(z)\) is \(+1\) on \([0,D/2)\) modulo \(D\), and \(-1\) on its complement. All four masks are specified before the ordinal is drawn. Every new call uses fresh randomness. Only the four binary outputs are needed.

If these joint outputs are available within total variation \(1/64\) of the reference law for each requested quartet, a classical randomized algorithm finds a verified factor with \(O(n\log n)\) calls and \(O((R+1)\operatorname{poly}(n))\) additional bit operations in expectation. The proof also gives a weaker sufficient promise on a single signed mean.

## An exact dyadic lift

The hidden unit \(\tau=[q p^{-1}]_D\) satisfies \(Y=\tau X\bmod D\). Every odd square is 1 modulo 8, so \(\tau=N\bmod8\). Suppose \(\tau\bmod (M/2)\) is known, with \(M=16,32,\ldots,D/2\). Choose either odd lift \(\tau_0\bmod M\) and compute \(c=\tau_0^{-1}\bmod M\). Draw independent uniform public offsets \(\alpha,\beta\bmod D\). Request
\[
\begin{split}
 s_D(X+\alpha),\quad &s_D((1+D/M)X+\alpha),\\
 s_D(Y+\beta),\quad &s_D((1+cD/M)Y+\beta).
\end{split}
\]
The two masks on each coordinate use the same offset. Both new strides are odd because \(M\mid D/2\). Write \(Z\) for the product of the four outputs.

For any integer displacement \(h\), opposite signs at \(z\) and \(z+h\) occur at exactly \(2\|h\|_D\) of the \(D\) positions, where \(\|h\|_D\) is the distance to the nearest multiple of \(D\). Thus, at fixed \(X,Y\), averaging the two independent offsets gives
\[
 \mathbb E[Z\mid X,Y]=f_M(X) f_M(cY),\qquad
 f_M(a)=1-\frac{4\|a\|_M}{M}.
\]
If \(\tau=\tau_0\bmod M\), then \(cY=X\bmod M\). At the other lift \(cY=X+M/2\bmod M\), since \(c\) and \(X\) are odd. Translation by \(M/2\) negates \(f_M\). The sign of the reference mean therefore identifies the lift, with absolute mean \(\mathbb E_j f_M(X)^2\).

For a uniform odd \(a\bmod M\), direct summation gives
\[
 \mathbb E_a f_M(a)^2
   =\frac4M\sum_{i=0}^{M/4-1}
       \left(1-\frac{4(2i+1)}{M}\right)^2
   =\frac13-\frac{16}{3M^2}\ \ge\ \frac5{16}.
\]
The ordinal population has \((p-1)/2\) elements, and every full block of \(M/2\) successive odd ordinals traverses every odd residue modulo \(M\) after multiplication by \(p\). Since \(M\le D/2<p\), at least one full block fits, and full blocks cover at least half the population. The remaining contributions are nonnegative. Hence
\[
                         |\mathbb E Z|\ge5/32 .
\]

## Accuracy, cost and access

A \(1/64\) total variation error at fixed masks changes the mean of their sign product by at most \(1/32\). Averaging over offsets preserves that bound. It suffices, more generally, to have fresh bounded outputs in \([-1,1]\) whose offset-averaged signed mean is within \(1/32\) of the displayed reference mean on every correct-prefix test. On such a test the observed mean has the correct sign and absolute value at least \(1/8\).

For a desired failure probability \(\epsilon\in(0,1)\), use \(\lceil128\log(2n/\epsilon)\rceil\) independent quartets at each stage and take the sign of the empirical mean, breaking a tie either way. Hoeffding's inequality bounds the error conditional on prior correct stages by \(\epsilon/(2n)\). A union bound over at most \(n\) stages gives the correct \(\tau\bmod M_*\), \(M_*=D/2\), with probability at least \(1-\epsilon\). All later choices depend only on the recorded bits, the public input and fresh public coins.

Solve \(z^2=N\tau^{-1}\bmod M_*\) with this candidate residue. There are at most four odd roots for a power of two at least 8. They can be listed by starting modulo 8 and retaining the passing lifts at each doubling. Indeed, for two odd roots \(u,v\), one of \(u-v,u+v\) has 2-adic valuation exactly one, so divisibility of their product by \(M_*\) forces \(v=\pm u\bmod(M_*/2)\). For each root, try its positive integer representatives up to \(\lceil\sqrt{2N}\rceil\) by gcd with \(N\). This takes \(O(R)\) tests since \(M_*>\sqrt N/(4R)\). A correct lift includes \(p\). If the two coordinate names were exchanged once for the whole experiment, the same proof gives \(q\) among the tested representatives. The theorem assumes that this orientation is fixed across calls.

Only a verified proper gcd ends the algorithm. With fixed \(\epsilon=1/4\), restarting an unsuccessful attempt gives the stated expected cost. A uniform expected cost \(C\) per call, including calls following a wrong prefix, adds \(O(Cn\log n)\) to the expected work. Costs \(R,C\le\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) would therefore suffice on this balanced input class. The reduction requires the four outputs, or their signed product mean, to come from a shared ordinal within a call. The ability to sample the individual interval readings with fresh independent ordinals does not establish that joint measurement.
