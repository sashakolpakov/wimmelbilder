# Saturated modular lines and recorded prime thresholds

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), \(c\) a unit modulo \(n\), and \(k\ge1\) an integer supplied in binary. Put \(P_k(X)=\prod_{j=1}^k(X-j)\). Take a uniform pair \((x,y)\bmod n\) satisfying
\[
                         (yP_k(x))^L=0\bmod n
\]
and record only \(w=x+cy\bmod n\). Denote its distribution by \(\pi_k\). For \(b\ge1\) independent pairs conditioned on all their projected words being equal, the common word has distribution proportional to \(\pi_k(w)^b\). A further restriction \(w\in\{0,1\}\) normalizes these two weights. Here \(L\) controls the congruence and \(b\) counts independent records.

**Theorem.** A single unrestricted projection has an exact sampler of polynomial expected bit cost in \(L,\log(2k)\) for every such \(n\). With \(b=k\) and the two-point restriction, the probability of zero is \(1/2\) if every prime of \(n\) is at most \(k\), and at least \(2/3\) otherwise. Access to that bit at prescribed thresholds recovers the largest prime divisor. There is also an unconditional polynomial-expected-time sampler returning a uniform threshold \(k\in[1,n]\) jointly with its exact two-point bit. At this random threshold one can instead return the entire unrestricted common word for any prescribed binary \(b\), with polynomial dependence on its bit length.

## Removing the higher prime-power digits

At \(p^e\parallel n\) we have \(L\ge e\). The local relation is exactly \(p\mid yP_k(x)\). Given \(w\bmod p\), a permissible \(x\bmod p\) is either an offset residue or \(w\) itself, with \(y=c^{-1}(w-x)\). For \(p\le k\) all \(p\) choices work. For \(p>k\), the number of choices is \(k\) at \(w\bmod p\in[1,k]\) and \(k+1\) otherwise. At a fixed full \(w\bmod p^e\), each such \(x\bmod p\) contributes exactly \(p^{e-1}\) lifts; the value of \(y\bmod p^e\) is fixed by \(x,w\). Consequently the projected higher digits are conditionally uniform and CRT-independent over the local factors. Put
\[
   d_k(w)=\#\{p\mid n:p>k,\ [w]_p\in[1,k]\},\qquad
   f_k(w)=\big(k/(k+1)\big)^{d_k(w)}.
\]
Here \([w]_p\) is the least nonnegative representative. Relative to uniform \(w\bmod n\), the projected density is \(f_k/Ef_k\). Conditioning on equality of \(b\) projections replaces \(f_k\) by \(f_k^b\). This field count uses the squarefree modular-lines formula on each residue field. [Original lines and the binary-offset sampler](counts-and-projections-of-several-modular-lines.md#consecutive-offsets-with-binary-multiplicity)

For the single-projection sampler, propose uniform \(w\bmod n\). Generate a Poisson(\(L\)) number of independent probes. A probe draws uniform \(J\in[1,k]\), factors only \(\gcd(w-J,n)\), and counts its distinct prime bases \(p>k\), say \(s_J\). Reject at that probe with probability \(k\log(1+1/k)s_J/L\). The probability lies in \([0,1]\), and \(kE_J s_J=d_k(w)\) because each qualifying prime matches a unique offset. Keeping the proposal when all probes pass has probability exactly \(f_k(w)\). The mean acceptance by CRT is
\[
       Ef_k=\prod_{\substack{p\mid n\\p>k}}\left(1-\frac{k}{(k+1)p}\right)
       \ \ge\ \varphi(n)/n\ \ge\ 1/(1+\omega(n)).
\]
Under the uniform proposal each potential probe has \(\Pr(p\mid w-J)=1/p\). Trial division of its gcd to exhaustion uses at most \(1+\sum_{p\mid\gcd(w-J,n)}p\) loop candidates, and at most \(L\) successful divisions including repeats. The expected search is polynomial, charging the entire list of probes even when rejection stops it early. Poisson(\(L\)) is a sum of \(L\) Poisson(1) draws; lazy comparisons to its factorial-series probabilities and to the certified logarithm in a rejection coin cost polynomial expected bit work. The extra precision before scaling the logarithm is \(O(\log(2k)+\log(2L))\). This is the binary-offset probe of the cited source, now counting distinct bases of a possibly nonsquarefree gcd. Neither \(P_k\) nor a length-\(k\) list is formed.

## Two tests for a prime above a prescribed threshold

Write \(r_{>k}=\#\{p\mid n:p>k\}\). Since \(d_k(0)=0\) and \(d_k(1)=r_{>k}\), the odds of zero against one after conditioning \(b=k\) equal projections on the two-point set are
\[
                         (1+1/k)^{k r_{>k}}.
\]
For \(r_{>k}=0\) these odds are one; for \(r_{>k}\ge1\) they are at least two by the binomial theorem. Binary search for the first \(k\in[1,n]\) with \(r_{>k}=0\); it is precisely the largest prime divisor. At each of \(O(L)\) addresses, \(O(\log(2L))\) independent bits distinguish the two means with failure probability at most \(1/(8L)\), using the midpoint \(7/12\). Check the proposed prime by primality and division. With constant probability the entire search was correct, so the candidate is the largest prime with bounded error. For factoring, any verified prime divisor suffices; retry after an unsuccessful check and recurse on the remaining cofactor. This reduction requires calls at thresholds chosen by the search.

Alternatively a scalar reading at one spatial point of the **single-replica** distribution satisfies
\[
       n\pi_k(0)=1/Ef_k
        =\prod_{\substack{p\mid n\\p>k}}\left(1-\frac{k}{(k+1)p}\right)^{-1}.
\]
It equals one if \(r_{>k}=0\) and is at least \(1+1/(2n)\) otherwise, since \(k/((k+1)p)\ge1/(2n)\) for any participating prime. Thus absolute error at most \(1/(8n^2)\) in \(\pi_k(0)\) suffices at each written threshold. The positive single-record sampler supplies draws; this scalar test asks for fine absolute accuracy.

## Exact sampling at a uniform recorded threshold

For a supplied \(1\le k\le n\) with \(k^2\ge n\), there is at most one prime \(P>k\) dividing \(n\), and it has exponent one. Find and strip all prime factors through \(Y=\lfloor n/k\rfloor\), keeping the residual. If such \(P\) exists then \(n/P<n/k\), so its entire cofactor has been stripped. Thus the residual is prime and greater than \(k\) exactly when \(P\) exists, in which case it is \(P\). A composite residual certifies that no prime exceeds the threshold. Use the factorial-block search and a polynomial-time primality test for a cost of \(O((1+\sqrt{n/k})\operatorname{poly}(L))\). For \(k^2<n\), complete factorization through \(\sqrt n\) instead costs \(O(n^{1/4}\operatorname{poly}(L))\). [Bounded prime-factor search](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

Given all qualifying primes, the two-point bit follows directly from its odds. For the unrestricted common word at any supplied \(b\), set \(t=(k/(k+1))^b\). At each \(p>k\) choose between \([1,k]\) and its complement modulo \(p\) with masses \(kt\) and \(p-k\), then draw uniformly on the selected part. The complement is \(\{0\}\cup[k+1,p-1]\). Combine those residues with uniform higher digits and uniform residues on the remaining cofactor, using CRT. In the large-\(k\) branch, \(P\) is absent or has exponent one, so a full factorization of the remaining cofactor is unnecessary. In the small-\(k\) branch all exponents are known. Clipped binary powering on \([0,1]\) computes \(t\) to \(d\) absolute bits with \(O(d+\log(2b)+L)\) working bits: the elementary rounding error grows by at most \(O(b)\). The interval-choice denominator is at least \(p-k\ge1\). For the two-point coin one can work with \(1/(1+(k/(k+1))^{k r_{>k}})\), whose denominator is also at least one. Fresh uniform comparison tapes therefore give polynomial expected bit work, including when \(t\) is tiny.

Finally draw \(k\) uniformly in \([1,n]\) before running these algorithms. The small-\(k\) branch has probability at most \(1/\sqrt n\), and \(n^{-1}\sum_{k=1}^n\sqrt{n/k}\le2\). The joint experiment with the recorded random threshold consequently has polynomial expected total cost. The conditional distribution given each returned \(k\) is exact. Prescribing that \(k\) in advance incurs its own displayed search cost.

The saturation, two-point amplification and recorded-threshold constructions were developed in joint discussion.

## Exact two-point bits at prescribed powers up to the square root

Suppose the number \(r=\omega(n)\) of distinct prime bases is supplied. For \(1\le b\le\sqrt k\), let \(q_{k,b}\) be the probability of the zero word after equality of \(b\) projections and restriction to \(\{0,1\}\). Its odds give
\[
 q_{k,b}=\frac{1}{1+(k/(k+1))^{b r_{>k}}},\qquad
 0\le q_{k,b}-\tfrac12\le\frac{rb}{4k}\le\frac{r}{4\sqrt k}.
\]
Indeed the derivative of \(z\mapsto(1+e^{-z})^{-1}\) is at most \(1/4\), and \(\log(1+1/k)\le1/k\). Draw a uniform \(U\in[0,1]\) and return the bit \({\bf1}_{U<q_{k,b}}\), where one denotes the zero word. Only \(1/2<U\le\min(1,1/2+rb/(4k))\) requires a search. Find the prime divisors through \(k\), switching to complete factorization when \(k^2\ge n\), and subtract their count from \(r\) to get \(r_{>k}\). The search costs \(O((1+\min(\sqrt k,n^{1/4}))\operatorname{poly}(L))\) when opened. Its expected contribution is polynomial since the opening probability is at most \(r/(4\sqrt k)\). For \(k\ge n\) the bit is already fair.

One can generate a compact representation of **all** these bits with the same \(U\), including for subsequent adaptive queries. If \(U<1/2\) the function is identically one. Otherwise put \(d=U-1/2>0\) and read binary digits to locate a dyadic \(v\le d\le2v\). Use the integer cutoff
\[
                      K=\min(n,\lceil(r/(4v))^2\rceil).
\]
The null endpoints of the uniform tape can be assigned arbitrarily. The dyadic search can stop early with \(K=n\) once this cap is certain. For \(1\le k\le K\) store the distinct primes through \(K\) found by one bounded search (or factor completely if \(K^2\ge n\)). Each query now obtains \(r_{>k}\) by subtracting its prefix count from \(r\). For \(k>K\) the comparison bit is zero because \(q_{k,b}<U\), or because \(k>n\) gives \(q_{k,b}=1/2\).

For each dyadic \(2\le P\le n\), the unconditional probability of opening this search with \(K\ge P\) is at most \(O(r/\sqrt P)\): before the cap, \(K\ge P\) implies \(d\le2v<r/(2\sqrt{P-1})\), and the same implication holds when the uncapped value reaches \(n\). On \(P\le K<2P\) the arithmetic charge is \(O((1+\sqrt P)\operatorname{poly}(L))\). Summing over \(O(L)\) ranges gives polynomial expected setup work. The stored prime list has at most \(L\) entries. Comparisons with \(U\) use lazy precision and the binary powering bound above. Even if addresses depend on earlier answers, there are at most \(n^2(L+1)+1\) candidate values of \(q_{k,b}\), allowing all \(k\le n\), \(b\le\sqrt k\), trial counts \(0,\ldots,r\), and the fair value at larger \(k\). A union bound puts the probability that \(U\) lies within \(2^{-d_0}\) of any such value at \(O(n^2(L+1)2^{-d_0})\). Thus all comparisons need only \(O(L+t)\) precision bits except with probability \(O(2^{-t})\), and polynomially many adaptive queries have polynomial total expected work including setup and their input lengths. This law uses one shared threshold tape. Fresh independent bits at prescribed addresses use fresh tapes.

## A semiprime threshold close to the geometric mean

For a promised \(n=pq\) with distinct primes \(p<q\), the exact integer \(r_{>k}\) can be found for any \(1\le k\le n\) in
\[
              O\!\left(\left[1+(k-\sqrt n)^2/k\right]\operatorname{poly}(L)\right)
\]
bit work. First test \(\gcd(k,n)\), using a proper gcd to read both factors directly. Test each integer \(s\) from \(\lceil\sqrt n\rceil\) through \(\lfloor(k+n/k)/2\rfloor\) for a perfect square \(s^2-n\). The first hit is \((p+q)/2\), since a square yields a factor pair and the other positive pair is \((1,n)\). If none occurs, \(k+n/k<p+q\), equivalently \((k-p)(k-q)<0\), so \(r_{>k}=1\). Endpoint equality is included in the scan. Its length bound follows from \((k+n/k)/2-\sqrt n=(k-\sqrt n)^2/(2k)\). Thus this cost plus polynomial arithmetic in the written bit lengths prices the exact two-point bit at **any** binary amplification \(b\), even when the factors themselves were unnecessary in the interior case.
