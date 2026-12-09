# Interval Gauss readings and the first divisor

The average power of **complete** quadratic Gauss sums over a frequency prefix has a constant gap at the least prime factor of every odd integer. An additive approximation to this average suffices to factor. A single **incomplete** quadratic sum, with the interval in its summation variable, is efficiently available. Its mean power measures a different set of congruences.

## The complete-power prefix

For odd \(N>1\), write \(e_N(z)=\exp(2\pi i z/N)\), \(G_N(k)=\sum_{u\bmod N}e_N(ku^2)\), and let \(p\) be the least prime factor of \(N\). The invertible change of variables \((u,v)\mapsto(u-v,u+v)\) gives
\[
 |G_N(k)|^2=\sum_{a,b\bmod N}e_N(kab)=N\gcd(k,N).
\]
This also holds for \(k=0\) and for nonsquarefree \(N\). The sum over \(b\) contributes \(N\) exactly when \(ka=0\bmod N\). [Earlier complete Gauss calculation](unrestricted-square-fourier-power-all-inputs-2026-12-05.md)

For \(1\le x\le N\), define
\[
 A_N(x)=\frac1{Nx}\sum_{k=1}^x |G_N(k)|^2
 =\frac1x\sum_{d\mid N}\varphi(d)\lfloor x/d\rfloor .
\]
The divisor formula follows by expanding \(\gcd(k,N)=\sum_{d\mid\gcd(k,N)}\varphi(d)\). At \(x=N\) the numerator of the average of the gcds is the classical Pillai gcd sum. [Tóth, *A Survey of Gcd-Sum Functions*](https://www.kurims.kyoto-u.ac.jp/EMIS/journals/JIS/VOL13/Toth/toth10.pdf)

For \(x<p\), \(A_N(x)=1\). For \(x\ge p\), write \(m=\lfloor x/p\rfloor\ge1\). Keeping just the terms \(d=1,p\) gives
\[
 A_N(x)-1\ \ge\ \frac{m(p-1)}x
 \ \ge\ \frac{m(p-1)}{(m+1)p-1}
 \ \ge\ \frac{p-1}{2p-1}\ \ge\ \frac25 .
\]
The last inequality uses \(p\ge3\). The bound is sharp even within \(x\le\sqrt N\), since \(A_{63}(5)=7/5\). Thresholding at \(6/5\) tolerates additive error \(1/10\) on either side. The predicate \(x\ge p\) is monotone, although the averages can decrease between multiples of \(p\).

## Cost of the noisy comparison

Suppose each fresh call at any odd composite \(M\le N\) and \(1\le x\le\lfloor\sqrt M\rfloor\) estimates \(A_M(x)\) to additive error \(1/10\) with probability at least \(3/4\). Assume a known uniform upper bound \(T(n)\) on its expected bit cost for \(n=\lceil\log_2(N+1)\rceil\), also on adaptively chosen inputs conditional on the past. Run independent fresh calls for at most \(\lceil 8T(n)\rceil\) steps each, treating a timeout as an arbitrary answer. Markov's inequality leaves comparison success at least \(5/8\). An odd number \(K\ge32\log(4(n+1))\) of such calls, with natural logarithm, makes a majority wrong with probability at most \(\exp(-K/32)\le1/[4(n+1)]\).

After an exact polynomial-time primality test, binary-search the bracket \([2,\lfloor\sqrt M\rfloor]\) for the first true predicate. At most \(n\) comparisons give the correct divisor with probability at least \(3/4\) by a conditional union bound. Accept any returned proper divisor verified by division. On failed verification restart that search with fresh coins. The expected number of searches per split is at most \(4/3\). Recursively splitting both factors requires at most \(n-1\) splits, counting repetitions of prime factors. This gives verified full factorization in expected \(O(n^2\log(n+2)(1+T(n)))+\mathrm{poly}(n)\) bit operations. Even inputs first shed their powers of two. An \(L_N[1/4]\) prefix estimator uniform over these queries would transfer its exponent. Its construction is open here.

## What the accessible readings average

Let \(I\) be an interval of \(H\) consecutive representatives in \([1,N-1]\), and
\[
 S_I(a)=\sum_{u\in I}c_u e_N(au^2),\qquad
 D_t=\sum_{\substack{u,v\in I\\u^2-v^2=t\bmod N}}c_u\overline{c_v}.
\]
For uniform \(a\bmod N\), orthogonality and Parseval give the exact identities
\[
 \mathbb E_a |S_I(a)|^2=D_0,\qquad
 \operatorname{Var}_a(|S_I(a)|^2)=\sum_{t\ne0}|D_t|^2.
\]
Indeed \(|S_I(a)|^2=\sum_t D_t e_N(at)\). Individual readings with \(c_u=1\) or a linear phase admit a polylogarithmic truncated-theta evaluation at fixed absolute precision. The identities also allow arbitrary fixed weights without assigning them this evaluation cost. [Hiary, Theorem 1.1](https://annals.math.princeton.edu/2011/174-2/p03) · [Earlier incomplete-chirp measurement](hidden-root-moments-and-quadratic-phase-readings.md)

If \(H\le p\), every nonzero difference \(u-v\) is a unit. Thus \(D_0\) consists exactly of the public pairs \(u=v\) or \(u=-v\bmod N\), each counted once, even when \(I\) contains a multiple of \(p\). For distinct primes \(N=pq\) with \(p,q\in[U,2U]\) and \(H\le C U\), every remaining pair satisfies \(u-v=ip,\ u+v=jq\), or the same equations with \(p,q\) interchanged. Each variable on the left runs through an interval of length at most \(2H\), so there are \(O_C(1)\) possible integer pairs \((i,j)\), each fixing \(u,v\). With \(|c_u|\le1\) their contribution to \(D_0/H\) is \(O_C(1/H)\). This controls the uniform-frequency mean of powers of the short sum.

For comparison, keep \(G_N(k)\) complete and average its power over \(k\in I\). For \(N=pq\) with distinct primes, put \(m_\ell=\#\{k\in I:\ell\mid k\}\). The excess above one is now
\[
 \mu=\frac{(p-1)m_p+(q-1)m_q}{H}.
\]
A uniform \(y\bmod N\) gives an actual unbiased estimator of this excess,
\[
 Z(y)=\frac NH\,{\bf1}_{y\ne0}\#\{k\in I: ky=0\bmod N\}.
\]
One gcd and two endpoint floors evaluate the count, using the modulus \(N/\gcd(y,N)\). Removing \(y=0\) subtracts its known mean contribution of one. There are \(p-1\) residues \(y\) of additive order \(p\), and \(q-1\) of order \(q\). All other nonzero residues contribute zero. Consequently
\[
 \mathbb E Z^2=\frac{N}{H^2}\big((p-1)m_p^2+(q-1)m_q^2\big),
 \qquad \operatorname{Var}Z=\mathbb E Z^2-\mu^2 .
\]
For balanced \(p,q,H\asymp U\) and a marked interval, \(\mu\asymp1\), \(\operatorname{Var}Z\asymp U\), and each draw is zero with probability \(1-O(1/U)\). The ordinary sample average therefore needs \(\Theta(U)\) draws for fixed relative mean-square accuracy. This calculation concerns the stated estimator.

At \(N=77,\ I=[6,12]\), the short unweighted chirp has mean power \(7\) and power variance \(50\), obtained by tallying the 49 ordered square differences. The complete-power mean over these frequencies is \(23/7\), and the variance of its excess estimator is \(976/49\).

## A deterministic interval baseline

On \(I\subset[1,N-1]\), split \(H\) consecutive indices into blocks of \(b=\lceil\sqrt H\rceil\). Form the monic polynomial \(P(Z)=\prod_{j=1}^b(Z+j)\) modulo \(N\), evaluate it at all full block starts minus one by a monic remainder tree, and handle the last partial block directly. If every block gcd is one, the complete-power average on \(I\) is exactly one. Otherwise scanning at most \(b\) entries in an affected block produces a proper divisor, including when its block gcd was \(N\). Product and multipoint evaluation cost \(\widetilde O(\sqrt H\,\mathrm{poly}(\log N))\) bit operations. At \(H\asymp\sqrt N\) this baseline has an \(N^{1/4}\) factor. [Costa and Harvey on the Pollard–Strassen method](https://arxiv.org/abs/1201.2116)
