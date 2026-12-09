# Density-one coverage for an early factor-sum congruence

Consider distinct primes \(X\le p<q<2X\), with \(X=2^t\), and put \(N=pq\). The public value \(t=\lfloor(\log_2 N)/2\rfloor\) recovers this dyad. With natural logarithms put
\[
 u=\log\log X,\qquad Z_0=\exp((\log X)/u^3),\qquad Z_1=\exp((\log X)/u^2).
\]
For a fraction \(1-O(1/\log\log\log X)\) of these pairs, \(q-p\) has a prime divisor \(\ell\equiv3\bmod4\) in \([Z_0,Z_1]\). The same relative density holds among pairs with \(q-p\ge cX\) for each fixed \(0<c<1\), allowing a constant depending on \(c\). On each qualifying input, one public prime proposal gives a verified-hit probability at least \(Z_0^{1-o(1)}\) times the original probability of either trace procedure in the preceding note. [Early prime-power routing and the two trace procedures](early-critical-prime-routes-for-the-factor-sum.md)

## Counting prime pairs

Let \(\mathcal E\) be the primes in the specified progression and window. Partial summation of the prime number theorem in the fixed progression \(3\bmod4\) gives
\[
 \mu=\sum_{\ell\in\mathcal E}\frac1{\ell-1}
 \sim\tfrac12\log(\log Z_1/\log Z_0)=\tfrac12\log u .
\]
Fix **any** prime \(p\in[X,2X)\), and draw \(q\) uniformly from the \(P\) primes in an interval \(I\subset[X,2X)\) of length at least \(\eta X\), for fixed \(\eta>0\). Write \(\pi_I(d,a)\) for its count in the class \(a\bmod d\). The prime-counting form of Bombieri–Vinogradov, applied at both endpoints, gives for each fixed \(A>0\)
\[
 \sum_{d\le Z_1^2}\max_{(a,d)=1}
       \left|\pi_I(d,a)-P/\varphi(d)\right|\ll_A X(\log X)^{-A}.
\]
The bound is uniform in the endpoints, since both are of order \(X\) and \(Z_1^2=X^{o(1)}\). The prime number theorem gives \(P\gg_\eta X/\log X\) uniformly. All moduli considered are coprime to \(p\). [Prime-counting statement, equation (1.1)](https://doi.org/10.1112/S0010437X2500747X) · [Vaughan, Bombieri–Vinogradov theorem and maximal-endpoint form](https://personal.science.psu.edu/rcv4/Bombieri.pdf)

Set \(K=\sum_{\ell\in\mathcal E}\mathbf1_{q\equiv p\bmod\ell}\). Single-prime moduli give its mean. Products of two distinct primes give the second factorial moment, with each product counted twice. Thus for fixed \(\eta\), taking \(A=5\),
\[
 \mathbb E K=\mu+O_\eta((\log X)^{-4}),\qquad
 \mathbb E[K(K-1)]=\mu^2-\sum_{\ell\in\mathcal E}(\ell-1)^{-2}
                          +O_\eta((\log X)^{-4}).
\]
In particular \(\operatorname{Var} K\le\mu+o(1)\) and \(\Pr(K=0)=O_\eta(1/\mu)\) by Chebyshev, uniformly in the fixed \(p\). Taking \(I=[X,2X)\), excluding the diagonal of mass \(1/P\), and forgetting order proves the first density assertion. For the second, the far-gap population has a positive share of all unordered pairs. For example, take \(p\) and \(q\) in the leftmost and rightmost subintervals of length \((1-c)X/3\) and use the prime number theorem in both. Dividing the total exceptional count by this positive share gives the stated conditional proportion, even though the allowed interval for a particular \(p\) can be short.

## Drawing the modulus and pricing a verified hit

The algorithm uses a dyadic range containing the analytic window. For example, put \(b=\lfloor\log_2(2t)\rfloor\), and use integer shell indices from \(\lfloor t/b^4\rfloor\) through \(\lceil4t/b^2\rceil\). At large \(X\) these cover \([Z_0,Z_1]\), since \(u\sim b\log 2\). There are \(J=O(\log X)\) shells. Draw one uniform shell, then one uniform integer in that shell. A single \(\lceil\log_2 J\rceil\)-bit shell index with abandonment on overflow also suffices. Every \(\ell\in\mathcal E\) then has proposal probability at least \(1/(2J\ell)\). The sampled integer has \(O(t)\) bits. One deterministic primality test and a residue test implement the proposal in polynomial bit time.

For a proposed prime \(\ell\equiv3\bmod4\), run the earlier procedure with \(D=\ell^2\). On \(\ell\mid q-p\) the sum \(s_*=p+q\) belongs to exactly one of the two classes \(\pm2\sqrt N\bmod D\). Taking its sign costs \(1/2\). The verified-hit comparison in that class applies uniformly here. Indeed all proposed \(\ell\) exceed every sieve prime, \(\log\ell=o(\log X)\), and the shortened interval has \(L'=L/\ell^2+O(1)\), with \(L=3\lceil\sqrt N\rceil\). At the old and shortened primorial cutoffs the sieve primes have size \((1+o(1))\log L\). The loss from omitted local densities is at most \(\exp(O(\log\ell/\log\log X))\). The ordinary trial and the group-labeled tree thus each gain at least \(\ell^{2-o(1)}\) conditional on the correct branch. Their affine local tables, group exponents and final integer range tests have the bit costs proved in the earlier note. After paying for the proposal and sign, each input with the divisor gains at least \(\ell^{1-o(1)}\ge Z_0^{1-o(1)}\) relative to its own original trial. An equal mixture with the original procedure preserves half its hit probability also on inputs without the divisor.

The density describes which inputs enjoy this relative improvement. Since every proposed \(\ell\) is \(X^{o(1)}\), the absolute verified-hit probability of each modified trial on the dyad is still at most \(N^{-1/2+o(1)}\). A uniform guess of a balanced factor block of length comparable to \(N^{1/4}\), followed by the existing polynomial-time approximate-divisor test, already gives \(\Omega(N^{-1/4})\) per trial on every input in the dyad. [Coarse factor-block verification](correlation-in-coarse-factor-addresses.md)
