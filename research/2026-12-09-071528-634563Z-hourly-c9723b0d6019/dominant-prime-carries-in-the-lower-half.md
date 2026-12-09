# Central binomial divisibility for an integer with a dominant prime

Let \(n\) be an odd composite with a prime factor \(q\ge\sqrt n\), and write \(C_u=\binom{2u}{u}\). There is an absolute \(\delta>0\) with the following property. From polynomial-bit query access to a fixed real approximation to \([n\mid C_u]\) on \(0\le u<n\) with uniform mean absolute error at most \(\delta\), one can find a verified proper divisor in expected polynomial bit work outside the queries. After the trial divisions and perfect-power tests below, the algorithm recovers \(q\) itself. Only this original modulus is queried. A factorization of the remaining cofactor requires an additional argument or the same promise at later inputs.

Take \(L=\lceil\log_2(n+1)\rceil\). Trial division through \(\max(1000,L^2)\) costs polynomially many bit operations and immediately returns a proper factor if it finds one. Primality and exact integer-root tests handle primes and perfect powers directly for this splitting problem. We may therefore assume that \(n=qM\), \(1000<M\le q\), \(q\nmid M\), and that all primes dividing \(n\) exceed both \(1000\) and \(L^2\). Put \(I=\{0,\ldots,(n-1)/2\}\) and \(T=|I|\). On \(I\), \(2u<n\le q^2\), so \(q\mid C_u\) exactly when \(u\bmod q>q/2\). In general, every strictly high digit (greater than \((p-1)/2\)) of \(u\) in base \(p\) forces one carry in \(u+u\). The factorial valuation formula counts every outgoing carry once in \(v_p(C_u)\). We prove
\[
 \Pr_{u\in I}(n\mid C_u)\ \ge\ c,\qquad
 c=\frac{(.49)^{128}}{4\cdot 80000^8}.
\tag{1}
\]
All prime-dependent choices below are for counting. The recovery algorithm needs none of them.

## A common block for the cofactor

For \(p^a\parallel M\) let \(d=\log_p n\). We have \(\sum_{p\mid M}a/d=\log_n M\le1/2\). Call \(p\) short if \(d\le256\). Among the other primes call \(p\) light if \(a\le d/16\), and heavy otherwise. The short exponents total at most \(128\), and there are at most eight heavy primes.

First suppose that some cofactor prime is not short. Form \(V\) as the product of all short and heavy prime powers. If there is no light prime, remove a single factor \(p\) from one heavy prime power in this product. Thus \(V\le M/1000\le q/1000\). Every short \(p\) has \(p^a\mid V\), and every heavy \(p\) has \(p^{a-1}\mid V\).

Take full blocks \([hV,(h+1)V)\) of integers in \(I\). More than \(.49T\) sites belong to such blocks entirely inside the strictly high half of a \(q\)-period. Indeed the full \(q\)-periods cover a fraction at least \(1-q/T\ge1-2/M\), and within each period the available fraction after losing endpoint blocks is at least \((q-1)/(2q)-2V/q\).

For each light or heavy \(p\) put
\[
 b=\lceil\log_p V\rceil+1,\qquad k=\lfloor\log_p(n/2)\rfloor-b\ge d/2-4.
\]
The \(k\) digits beginning at position \(b\) exceed all the positions reserved by \(p^{v_p(V)}\mid V\), where positions start at zero. Discard full blocks on which \(\lfloor u/p^b\rfloor\) varies. Their mass as a fraction of \(T\) is at most \(V/p^b\le1/p\), by counting positive multiples of \(p^b\) in \(I\). The sum over primes is at most \(L/\max(1000,L^2)<.032\). On the surviving blocks the indicated upper digits are fixed. Under the original uniform law on \(I\) their distribution is bounded pointwise by twice uniform, since \(p^{b+k}\le T\). We bound the total mass of further discarded blocks with this unconditional estimate.

For a light prime these upper digits alone suffice except on a set of mass at most \(2e^{-k/4}\). Under the uniform digit law the strict-high count has binomial distribution with success probability \(\beta=(p-1)/(2p)>.499\), and \(a/k<.13\) for \(d>256\). Hoeffding's inequality gives the bound. The sum of the discarded fractions is at most \(2e\sup_{d>256}d e^{-d/8}\sum_{p\mid M}1/d<.001\).

For a heavy prime use \(m=a-4\) of the upper digits, which exist since \(a\le d/2\). We have \(m\ge13\). Write \(Y\sim\operatorname{Bin}(m,\beta)\) and let \(\ell\) be the smallest integer with \(\Pr(Y\le\ell)\ge1/128\). Discard blocks with fewer than \(\ell\) highs in these positions. The discarded fraction per prime is at most \(2/128\); this step over all heavy primes costs at most \(1/8\). The remaining full blocks therefore occupy more than \(T/4\) sites.

Within any one remaining block the bottom \(v_p(V)\) digits are jointly uniform and independent across the primes dividing \(V\), by the Chinese remainder theorem. At the short primes the probability that all reserved digits are strictly high is at least \((.49)^{128}\). For each heavy \(p\), we show that its bottom digits alone supply the remaining \(a-\ell\) highs with probability at least \(1/80000\).

In fact \(\ell\ge m/60\). For \(13\le m\le60\) we have \(\Pr(Y=0)<1/128\). For \(m>60\), Hoeffding's inequality gives \(\Pr(Y\le m/4)\le e^{-2m(.499-.25)^2}<1/128\). The ratio of binomial probabilities at \(\ell\) and \(\ell-1\) is at most \(m/\ell\le60\), so \(\Pr(Y\le\ell-1)\ge1/(61\cdot128)\). Reflection of the binomial distribution gives
\[
 \Pr(Y\ge m-\ell+1)
 \ \ge\ \left(\frac{p-1}{p+1}\right)^m\Pr(Y\le\ell-1)
 \ \ge\ \frac{.9}{61\cdot128}.
\]
Here \(m\le L\), and \(2L/(p-1)<.07\). Use \(m\) of the bottom digits for this event and demand three additional strictly high digits. There are enough positions since \(v_p(V)\ge a-1=m+3\). They give at least \(m-\ell+1+3=a-\ell\) highs, with probability at least \(.49^3\cdot .9/(61\cdot128)>1/80000\). Multiplying the bottom-digit probabilities inside each already retained block proves (1), including the cases \(V=1\) and an empty set of heavy primes.

## When every cofactor prime is short

Under the uniform law on all \(n\) residues, require all \(a\) low digits for every \(p^a\parallel M\) to be strictly high, along with the low \(q\)-digit. To enforce \(u\in I\) simultaneously, leave the highest one of the \(a\) digits at a single \(p\mid M\) and the \(q\)-digit free. The exposed conditions succeed with probability at least \((.49)^{128}\). Given their values, \(u/n\bmod1\) is a fixed translate of \(x+y\), where the two free digits range independently over uniform grids of orders \(p,q\). Varying either free digit by one adds a unit multiple of \(1/p\) or \(1/q\), respectively. Strict-high requirements select subsets \(A,B\) of the two grids with densities at least \(.49\).

For any translated semicircle let \(g(x)\) be the number of \(y\in B\) sending \(x+y\) into the semicircle, divided by \(q\). If \(g(x),g(x')\le1/16\), the union of their two semicircles has length \(1/2+\operatorname{dist}(x,x')\). Its complement has at most \(q(1/2-\operatorname{dist}(x,x'))+2\) grid points. Thus \(\operatorname{dist}(x,x')\le1/2-.49+1/8+2/q<.16\). All bad \(x\)'s lie within distance \(.16\) of any one of them. At least \(.49p-.32p-2\ge.15p\) points of \(A\) are good. The joint probability of \(x\in A,y\in B,u/n\in[0,1/2)\) exceeds \(.15/16>1/128\). Conditioning the resulting joint lower bound on \(u\in I\) proves (1). This is the two-grid argument for fixed-modulus midpoint decisions. [Fixed-modulus proof](fixed-modulus-midpoint-divisibility.md)

## A Fourier coefficient with a proper gcd

Set \(f(u)={\bf1}_I(u)[n\mid C_u]\) on \(\mathbb Z/n\). Its uniform mass is \(\alpha\ge c/2\). Throughout its support the phase \(u/q\bmod1\) belongs to \((1/2,1)\), so the imaginary part of the normalized Fourier coefficient at \(n/q\) has one sign. In fact its magnitude is at least \(\alpha^2/4\). If \(q\le8/\alpha\), the absolute sine at every supported grid point is at least \(2/q\ge\alpha/4\). Otherwise discard the two interior edge intervals of width \(\alpha/8\) in this semicircle; their total uniform mass is at most \(\alpha/4+2/q\le\alpha/2\). The sine on what remains is at least \(4(\alpha/8)\). Both estimates use \(\sin(2\pi x)\ge4x\) for \(0\le x\le1/4\).

One may take \(\delta=c^2/32\). Clip the supplied real approximation to \([0,1]\) and set it to zero outside \(I\). Its normalized mean absolute error still bounds the error in each Fourier coefficient, so the coefficient at \(n/q\) has magnitude at least \(c^2/32\). The bounded-function heavy-frequency search lists that index with constant probability in polynomial bit work. Verify candidate divisors by gcd, division and primality testing, and repeat until the unique prime \(q\ge\sqrt n\) is certified. All probability constants are absolute and serve asymptotic bounds. The mean-error hypothesis concerns one fixed queryable function of this \(n\). [Heavy-frequency search and noise model](approximate-binomial-divisibility-and-hidden-prime-frequencies.md)
