# Hidden-width mixture means on semiprimes

Let \(n=pq\) be a semiprime, \(L=\lceil\log_2(2n)\rceil\), \(J=2L+1\), and \(r_i=1-2^{-i}\) for \(0\le i<J\). To generate the hidden-width zero bit on \(n\), choose \(i\) uniformly, draw the common-coordinate pair with menu, replication and kernel power all one from its law normalized after marking its difference by \(P_{r_i}\), and report whether the difference is zero. Write \(\mu_n\) for the mean of this bit. [Definition and zero odds](exact-marked-pairs-from-one-hidden-mixture-of-zero-bits.md)

**One scalar suffices.** Given a number within \(1/n\) of \(\mu_n\), one can factor \(n\) deterministically in polynomial bit time. The same width mixture is used for every ratio \(q/p\). More generally, an absolute error \(\varepsilon\le c/(L\sqrt n)\), for a sufficiently small absolute \(c>0\), gives two candidate intervals of \(O(L(1+n\varepsilon))\) integers. Either the first contains \(p\) or the second contains \(p+q\). Perfect squares and even inputs are tested directly. Assume odd \(p<q\) below.

## The public curve

At width \(i\) write \(R_i(h)=P_{r_i}(h/n)/P_{r_i}(0)\), \(D_i=\sum_{h=1}^{n-1}R_i(h)\), and \(D_{i,\ell}=\sum_{1\le h<n,\,\ell\mid h}R_i(h)\). Set
\[
 Z=(2-1/p)(2-1/q)=4+\tfrac1n-2(1/p+p/n),\qquad
 A(z)=\frac1J\sum_{i=0}^{J-1}\frac{z}{z+D_i},\quad 2\le z\le4.
\]
The true zero probability at width \(i\) is
\[
 \frac{Z}{Z+D_i+(1-1/p)D_{i,p}+(1-1/q)D_{i,q}}.
\]
Each prime gives a multiplier \(2-1/p\) or \(2-1/q\) on its multiples, and zero is their only common multiple modulo \(n\). The unknown punctured sums affect the mean by
\[
                   0\le A(Z)-\mu_n\le 8(p^{-2}+q^{-2}).                    \tag{1}
\]
Put \(W=n2^{-i}\). For \(i\ge1\) use signed distances \(1\le h\le n/2\), with at most two sites per distance. The chord bound on \(\sin(\pi h/n)\) gives
\[
 R_i(h)=\left(1+\frac{4r_i\sin^2(\pi h/n)}{(1-r_i)^2}\right)^{-1}
       \le\frac{W^2}{8h^2}.
\]
Hence \(D_{i,p}\le W^2/(2p^2)\), and likewise for \(q\). At all widths the Poisson grid identity gives
\[
              1+D_i=\frac{W(1+r_i^n)}{(1+r_i)(1-r_i^n)}\ge W/2.
\]
The error in a width probability is at most \(4(D_{i,p}+D_{i,q})/(Z+D_i)^2\), proving (1) for \(i\ge1\). At \(i=0\) the weights are uniform, \(D_0=n-1\), \(D_{0,p}=n/p-1\), and the same error estimate suffices. [Poisson grid sums](counting-prime-bases-from-poisson-marked-zero-differences.md#zero-odds-on-the-original-modulus)

Uniformly on \([2,4]\) we have
\[
                   \frac1{4000J}\le A'(z)\le\frac{6}{J}.                    \tag{2}
\]
For the lower bound take \(i=\lceil\log_2 n\rceil\), so \(1/2<W\le1\). The distance-one term gives \(D_i\ge1/(1+16\pi^2)\), and the chord estimate gives \(D_i\le W^2/2\). Its derivative contribution before averaging is \(D_i/(z+D_i)^2>1/4000\). For the upper bound each term contributes at most \(2/W\) for \(W\ge1\), or \(W^2/2\) for \(W<1\). Summing the two geometric series gives (2).

The grid identity evaluates \(A(z)\) to \(h\) absolute bits in \(\operatorname{poly}(h,L)\) bit operations on rational \(z\) of polynomial bit length. In particular \(1-r_i^n\ge2^{-2L}\), so clipped binary powering and \(O(L+\log J)\) guard bits suffice.

## Two verified candidate lists

Fit a rational \(\widehat z\in[2,4]\) to the supplied mean using monotone bisection, allowing either endpoint. It suffices to attain the minimum absolute fitting error to within \(O(1/n)\). Evaluate the curve to \(1/(10n)\), stop if the observed residual is within \(1/n\), and otherwise bisect toward the crossing or endpoint until the bracket has length \(1/n\). The elementary bound \(D_i/(z+D_i)^2\le1/(4z)\) controls the final rounding error. By (1), (2) and the triangle inequality,
\[
                 |\widehat z-Z|\ll L(\varepsilon+1/n+p^{-2}).
\]
Choose the integer \(x\in[2,\lfloor\sqrt n\rfloor]\) for which \(g(x)=1/x+x/n\) is nearest to \((4+1/n-\widehat z)/2\). The function is decreasing, so exact rational comparisons find \(x\) by binary search. Since \(p\) was eligible,
\[
                    |g(x)-g(p)|\le C_1 L(\varepsilon+p^{-2})               \tag{3}
\]
for an absolute effective \(C_1\).

If \(q\ge2p\), the left side of (3) is \(|1/x-1/p|(1-xp/n)\ge (1-1/\sqrt2)|1/x-1/p|\). Trial-divide through a sufficiently large constant times \(L\). For the remaining inputs, (3) and \(\varepsilon\le c/(L\sqrt n)\) imply \(p|1/x-1/p|\le1/2\) after reducing \(c\) if necessary. Thus \(x\le2p\), and \(|x-p|\ll L(1+p^2\varepsilon)\). If \(q<2p\), multiply (3) by \(n\). Since \(n/p^2<2\), this gives \(|x+n/x-(p+q)|\ll L(1+n\varepsilon)\).

Run both lists at the public radius \(C_2 L(1+n\varepsilon)\) with a sufficiently large absolute \(C_2\) from the foregoing bounds. Test divisibility near \(x\), and test \(s^2-4n\) for a square near \(x+n/x\), verifying the resulting integer factors. At \(\varepsilon=1/n\) there are only \(O(L)\) candidates. The bounded range of \(n\) before \(1/n\le c/(L\sqrt n)\) can be handled directly. An independent-bit estimate to this fine accuracy with fixed confidence costs \(O(n^2)\) draws by Hoeffding's inequality. Verifying all outputs and repeating an unsuccessful estimate gives an exact factorization at this sampling cost in expectation.

For larger intervals of length \(D\), the two searches together admit an \(O((1+\sqrt D)\operatorname{poly}(L))\) expected bit bound given the promised scalar accuracy. Clip the first interval to \([2,\lfloor\sqrt n\rfloor]\). A shifted factorial product modulo \(n\), using blocks of length \(\lceil\sqrt D\rceil\) and multipoint evaluation, finds a proper gcd if the interval contains a multiple of \(p\), since no member is a multiple of \(q\). For the second interval consider the positive exponents \(e=n+1-s\), one of which is \(\varphi(n)\) when the sum lies in the list. Pick a uniform \(g\bmod n\), first testing its gcd. For a unit find any \(e\) in the interval with \(g^e=1\) by baby steps and giant steps. In an interval starting at \(a\), match \(g^i=g^{-a-jh}\), \(0\le i<h=\lceil\sqrt D\rceil\), with \(j\) covering the blocks. Keep the smallest matching \(i\) for an incomplete final block. From such an \(e\), remove its power of two and take successive modular squares of the odd-part power of \(g\), testing gcds of the residues minus one. This splits \(n\) whenever the two local orders of \(g\) have different 2-adic valuations. For a uniform unit those valuations are independent and each has maximal atom at most \(1/2\), by cyclicity at each odd prime. Whenever the second list is needed, \(\varphi(n)\) guarantees a match for every unit, so fresh trials give a verified split at constant success probability. A trial with \(g=0\) can be restarted. [Shifted-product arithmetic](full-projected-words-at-square-root-replication.md)

## What independent bits can distinguish

On the promise \(q/p\le R\) for fixed \(R\), compare the supplied Bernoulli law to the public Bernoulli law of mean \(A(4)\). Equations (1) and (2) and \(4-Z=2(p+q)/n-1/n\) give
\[
                       A(4)-\mu_n=\Theta_R(1/(J\sqrt n)).
\]
The two differences \(A(4)-A(Z)\) and \(A(Z)-\mu_n\) have the same sign. Both means stay in a fixed interior interval for large \(n\). A positive fraction of the widths have \(W\ge\sqrt n\), where \(D_i\gg\sqrt n\) and both zero probabilities tend to zero. Another positive fraction have \(W\le1/8\), where \(D_i\le W^2/2\) and the true additional punctured terms are each at most \(D_i\).

The relative entropy of one true bit against this public alternative is \(O_R(1/(J^2 n))\) by the Bernoulli chi-square bound. Independence and Pinsker's inequality give total variation \(O_R(\sqrt T/(J\sqrt n))\) for \(T\) bits. Conversely their empirical mean distinguishes the two laws with fixed advantage in \(O_R(J^2 n)\) draws using the displayed gap and the computable public mean. These bounds concern the specified pair of observation laws. They give no lower bound on factoring the known integer \(n\) by other arithmetic operations.
