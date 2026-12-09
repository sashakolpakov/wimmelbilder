# Finding the first abundant integer above a prime cutoff

Let \(R\ge2\) be an integer. Call \(n\) *\(R\)-rough* if every prime dividing it is at least \(R\), with \(1\) admitted. Write \(I_F(n)=F(n)/n\), where \(F=\sigma\) is the sum of divisors or \(F=\psi\) is the Dedekind function, \(\psi(n)=n\prod_{p\mid n}(1+1/p)\). Set \(M_F=M_F(R)=\min\{n:\ n\text{ is }R\text{-rough},\ I_F(n)>2\}\). All logarithms are natural.

The structure of the minima gives two algorithms and an asymptotic comparison.

* Both minima and their factorizations can be computed in deterministic bit time polynomial in the **numerical** cutoff \(R\). For a budget \(X\) with \(\log X\le R^K\), \(K\) fixed, one can also list all records of \(I_F(n)\) through \(X\), taking the smallest integer at each new record.
* On a **supplied** \(R\)-rough integer \(n\le M_F R^D\) with \(D\) fixed, one can decide strict abundance in deterministic polynomial time in \(R\) and \(\log(2n)\). Each positive input in this range comes with a recovered factorization.
* For either function the first \(k\) qualifying integers can be listed with their factorizations in time polynomial in \(R+k\). With separate exponent restrictions at each prime, the least qualifying integer through \(T M_F\) can also be found in time polynomial in \(R+T\) and the written restriction size.
* The two exact minima satisfy
  \[
   \log(M_\psi/M_\sigma)
    =(3-2\sqrt2)R
      -2\left(1-\frac{1+\log\sqrt2}{\sqrt2}\right)\frac{R}{\log R}
      +O\!\left(\frac{R}{(\log R)^2}\right).
  \]

Erdős studied the least integer at a prescribed least prime and proved eventual cubefreeness at the weak threshold \(\sigma(n)\ge2n\). His Theorem 2 locates the last prime at scale \(R^2\) and the last squared prime at scale \(\sqrt2 R\). Eventually this leaves two odd primes of exponent one. Then \(4\mid\sigma(n)\) and \(2n\equiv2\bmod4\), so the weak minimizer is also strict. Iannucci gave a search for the strict abundance minimum and computed explicit values. The finite exchange bound below gives a running time and applies to a whole budget range. The comparison of minima uses a fractional optimization to evaluate their difference. [Erdős, *On abundant-like numbers*, p. 600](https://www.renyi.hu/~p_erdos/1974-12.pdf#page=2) · [Iannucci, *On the smallest abundant number not divisible by the first \(k\) primes*](https://doi.org/10.36045/bbms/1113318127)

## An exact search using prime prefixes

Write \(r\) for the first prime at least \(R\). Starting there, multiply consecutive primes until their squarefree product \(U\) first has \(\prod_{p\mid U}(1+1/p)>2\). Write \(P\) for its final prime and \(q\) for the prime after \(P\). For either function \(U\) is feasible. For \(\psi\), removing repeated exponents preserves the ratio, and replacing a prime by a smaller unused prime raises it. Thus \(M_\psi=U\).

For \(\sigma\) define the log benefit of the \(j\)-th copy of a prime by
\[
 v_{pj}=\log\frac{I_\sigma(p^j)}{I_\sigma(p^{j-1})}
        =\log\!\left(1+\frac1{p+p^2+\cdots+p^j}\right).
\]
It is positive and decreases in both \(p\) and \(j\). A missing smaller prime can replace a used larger one with its whole exponent. If a smaller prime has the smaller exponent, moving the difference in exponents to it raises the ratio. Both operations strictly decrease the integer. Hence a minimizer uses a consecutive prefix and its exponents decrease weakly. Its terminal prime is at most \(P\), since the entire prefix through \(q\) exceeds \(U\).

Compute the least \(h\ge1\) with \(r^h>2q\). If the exponent \(a\) of a used prime \(p\) were at least \(2h-1\), replace \(p^h\) by the unused \(q\). The integer decreases. The ratio lost is at most
\[
 \frac{I_\sigma(p^a)}{I_\sigma(p^{a-h})}
 \le 1+\sum_{i=a-h+1}^{a}p^{-i}
 \le 1+2p^{-h}<1+1/q .
\]
The new integer has strictly greater abundancy. Thus \(2h-2\) prefix lengths encode every possible minimizing exponent profile, one prefix at each exponent level. Enumerate their nested lengths, evaluate the integer products and the strict threshold by integer arithmetic, and retain the least feasible product. For fixed higher prefixes the abundance test increases with the length of the first prefix, so a binary search there suffices.

The quantitative prime number theorem gives \(P\sim R^2,\ q\sim R^2,\ r\sim R\). Indeed, partial summation gives \(\sum_{R\le p\le t}\log(1+1/p)=\log(\log t/\log R)+O_A((\log R)^{-A})\) uniformly for \(t\) between fixed positive multiples of \(R^2\), for each fixed \(A\). At \(t=(1\pm\epsilon)R^2\) the main term offsets \(\log2\) by order \(1/\log R\). The same prime estimate supplies a next prime at relative distance \(o(1)\). In particular \(h\le3\) eventually. For the finite remaining cutoffs the very same algorithm computes its own \(h\). The sieve range, number of tuples, and bit lengths of the products are polynomial in \(R\). The algorithm can double its sieve range until the two stopping primes are found. The strict minima begin \(12,945,5391411025\) for \(R=2,3,5\), respectively, for \(\sigma\). [Johnston and Yang, quantitative prime number theorem](https://arxiv.org/abs/2204.01980)

One exact shortcut applies whenever \(r^3>3(q+1)\). Three copies in exponent levels three and above can be removed, each taken from the top of its current prime power. Their total log benefit is at most \(3/r^3\). The fresh \(q\) costs less than the three removed factors, and \(\log(1+1/q)>1/(q+1)>3/r^3\). Hence there are at most two such copies altogether. One need only consider an empty tail, one cube, two cubes, or a fourth power, in the order prescribed by the prime prefixes.

For the record list through \(X\), take \(P_X\) to be the last prime of the longest consecutive prefix whose product is at most \(X\). If \(X<r\), the list consists only of \(1\). Otherwise every record has a consecutive support ending at or before \(P_X\), and the exponent swap with the next prime \(q_X\) still rules out \(a\ge2h_X-1\), where \(r^{h_X}>2q_X\) first holds. Apply these tests to every candidate record using comparisons of rational ratios and retain the strict running records in increasing numerical order. For \(\psi\) the record list consists of the squarefree prefixes. If \(\log X\le R^K\), the prime number theorem for sums of \(\log p\) gives \(P_X,q_X=O_K(R+R^K)\) for large \(R\), so \(h_X=O_K(1)\). The list and the entire computation have polynomial size in \(R\). Likewise the minimum at any supplied rational threshold \(1<T\le T_0\), for fixed \(T_0\), is found by the first algorithm with \(T\) in place of 2. The first qualifying prime is at most \(R^{T_0+1}\) for all large \(R\) by the same prime sum. The cost includes the written bit length of \(T\).

## A cofactor certificate for a supplied integer

Give each prime occurrence cost \(c_p=\log p\) and log benefit \(v_{pj}\). For \(\psi\) put \(v_{p1}=\log(1+1/p)\) and \(v_{pj}=0\) for \(j>1\). Allow a fraction in \([0,1]\) of each occurrence. The minimum cost \(C_F\) to reach benefit \(\log2\) is obtained by taking positive-benefit items in increasing order of \(c_p/v_{pj}\) up to that target. Let \(s_F\) be the price of its last item. Every first occurrence through \(P\) has price at most \(\log P/\log(1+1/P)\). Those first occurrences together exceed the target, so \(s_F\le(P+1)\log P\). The sorted prefix through the target is finite. Occurrences priced at or below the pivot have \(p\le P\), and for each \(p\) the positive-benefit prices increase with \(j\). Ties between primes may be broken in either order. These statements also prove optimality by the identity
\[
 C_F=s_F\log2-\sum_{p\ge R,j\ge1}(s_Fv_{pj}-c_p)_+ .
 \tag{1}
\]
Indeed, subtract the right side from the cost of any feasible fractional choice. The result is the sum of its priced excess benefit, its cost excess on selected fractions above the pivot, and its foregone gain on unselected fractions below the pivot. Each is nonnegative and the sorted fractional choice makes them all zero.

The sorted solution uses at most one partial occurrence. Rounding it up crosses the strict threshold for extra cost at most \(\log P\). If it was already integral and hit equality, add an unused first occurrence at or below \(P\), which exists because the whole squarefree prefix strictly crosses the target. Thus
\[
 C_F\le\log M_F\le C_F+\log P .
 \tag{2}
\]

Given \(n\), test roughness and strip all primes up to \(4(P+1)\), leaving \(w\). For \(p>4(P+1)\) each selected occurrence has \(s_Fv_{pj}\le(P+1)\log(P)/p<\tfrac12\log p\). In the nonnegative cost decomposition following (1), their cost excess is at least \(\tfrac12\log w\). Hence every rough \(n\) with \(I_F(n)\ge2\) satisfies the exact integer inequality
\[
                       w M_F^2\le(Pn)^2.                       \tag{3}
\]
If (3) fails, return deficiency. Otherwise factor \(w\) by trial division and compare \(F(n)\) with \(2n\) exactly. In the stated range \(n/M_F\le R^D\), the passing cofactor is at most \(P^2R^{2D}\). More generally the additional trial work is \(O(1+Pn/M_F)\) times a polynomial in the input bit lengths. Inputs below \(M_F\) immediately fail the strict test by minimality. In particular the dyadic shell containing \(M_F\) admits a polynomial-time test on *each* input when \(R\) is polynomial in its bit length.

## The difference between the exact minima

Write \(L=\log R,\ y=R^2,\ s_0=y\log y\). For every fixed \(A>0\), the two pivots have
\[
                        s_F=s_0(1+O_A(L^{-A})).                \tag{4}
\]
To see this, choose \(s=s_0(1\pm L^{-A})\). The first-occurrence price \(\log x/\log(1+1/x)=x\log x(1+O(1/x))\) is increasing, with derivative asymptotic to \(\log x\). Its cutoff occurs at \(x=y(1\pm(1+o(1))L^{-A})\). By partial summation with arbitrarily many powers of \(L\) in the error term, the benefit below that cutoff misses or exceeds \(\log2\) by order \(L^{-A-1}\). The inclusion of an endpoint can change this by only \(O(1/y)\). All higher occurrences together contribute at most \(\sum_{p\ge R}\sum_{j\ge2}p^{-j}=O(1/R)\). The sorted fractional target therefore lies between those two prices.

Let \(D_F(s)=s\log2-\sum(sv_{pj}-c_p)_+\). Equation (1) and the lower bound used in its proof imply \(C_F=\max_s D_F(s)\) for \(s\ge0\). The difference \(C_\psi-C_\sigma\) lies between the minimum and maximum, at the two maximizing prices, of the same function
\[
       E(s)=D_\psi(s)-D_\sigma(s)=\sum_{p\ge R,\ j\ge2}(sv_{pj}-\log p)_+ .
\]
At both prices the terms of levels three and higher vanish since \(s/R^3=O(L/R)\). The level-two terms vanish for \(p\ge2R\) since \(s/p^2\le(1+o(1))L/2\). The positive part is 1-Lipschitz, and \(\sum_{p\ge R}v_{p2}=O(1/R)\). Thus replacing either price by \(s_0\) costs \(O_A(R/L^A)\) for every fixed \(A\), using (4) with a larger exponent. Replacing \(v_{p2}\) by \(p^{-2}\) costs only \(O(s_0\sum_{k\ge R}k^{-3})=O(L)\).

The remaining hinge \((s_0/x^2-\log x)_+\) decreases on \([R,2R]\), with height and total variation \(O(L)\). Partial summation using the quantitative prime number theorem, and the two rounding errors in (2), give for every fixed \(A\)
\[
 \log\frac{M_\psi}{M_\sigma}
     =\int_R^{2R}\frac{(s_0/x^2-\log x)_+}{\log x}\,dx
       +O_A(R/L^A).                                             \tag{5}
\]
On writing \(x=Ru\), the integrand becomes \((2u^{-2}(1+\log u/L)^{-1}-1)_+\). Its positive endpoint is \(\sqrt2+O(1/L)\). Replacing that endpoint by \(\sqrt2\) in the integral of the untruncated expression costs \(O(R/L^2)\) because the leading integrand vanishes there. Integration of \(2u^{-2}-1\) and \(-2u^{-2}\log u/L\) gives the displayed two-term result. The coefficient \(3-2\sqrt2\) also occurs in the log ratio of the two rough abundance *counts* in subcritical shells. Here it measures a shift in the first positive integer. [Comparison of the counts](effect-of-prime-squares-on-rough-abundance-counts.md)

## The first \(k\) positive integers

For either function one can output the first \(k\ge1\) rough abundant integers, in order and with complete factorizations, in deterministic time polynomial in the numerical \(R\) and \(k\). This includes integers whose prime support has gaps or whose exponents are out of order.

For any prime factor \(p\) of a positive \(n\), its first occurrence gives \(\log p-s_F/p\le\log n-C_F\le\log(Pn/M_F)\). Since \(p-s_F\le p\exp(-s_F/p)\), each such \(p\) is at most \(Pn/M_F+s_F\). To bound the whole cofactor, sieve up to \(H=(P+1)\operatorname{bitlen}(n)\). The number of prime factors above \(H\), including repetitions, is at most \(\log n/\log H\). Their total priced benefit is at most \(s_F\log n/(H\log H)<\log2\). Thus the remaining cofactor \(w_H\) satisfies \(w_H M_F\le2Pn\), by (1) and (2). After this sieve the passing branch uses \(O(1+\sqrt{Pn/M_F})\) trial divisions.

Let \(t\) be the \(k\)-th prime at least \(R\), and put \(X=M_F t\). Multiplying \(M_F\) by any of those \(k\) primes preserves strict abundance even if the prime already divides it. Thus the \(k\)-th answer is at most \(X\). The prime number theorem bounds \(t\) by a polynomial in \(R+k\), and the sieve can find it by doubling. The single-prime bound shows that all positive \(n\le X\) factor over the eligible primes through \(Y=Pt+(P+1)\operatorname{bitlen}(P)\).

For an integer budget \(B\le X\), fix exponents, including zeros, on an initial segment of this prime list. Let \(a\) be their product. Reject if \(a>B\). At a leaf test \(I_F(a)>2\). Otherwise let \(r'\) be the next eligible prime. A completion is \(am\) with \(m\) supported on primes at least \(r'\), coprime to \(a\). When \(I_F(a)>2\) the least multiplier is \(1\). At equality it is \(r'\). In the remaining case compute the exact rough minimum at cutoff \(r'\) and rational threshold \(2/I_F(a)\in(1,2]\). Keep the prefix exactly when \(a\) times this least multiplier is at most \(B\). A passing completion is strictly abundant and at most \(X\), hence automatically uses only primes through \(Y\).

Each test takes polynomial bit time in \(R+k\). The known factors of \(a\le X\) give its rational threshold with polynomial bit length. The tree has depth at most \(Y\) and branching at most \(1+\lfloor\log_2 X\rfloor\). Every retained node has a descendant output. Depth-first search therefore needs at most a constant times depth times branching in prefix tests between consecutive leaves, also before the first leaf and after the last. Count only up to \(k\), binary-search the least \(B\) reaching that count, enumerate its \(k\) distinct positive integers and sort them.

## Checking a known-factor approximation

The critical padding construction tests an integer threshold \(K\) on the divisor value of a supplied cofactor \(b\). On its completed coprime padding \(A\), all factors of \(A\) are known and \(\tau=2b/I_F(A)\) belongs to \([K+1/4,K+3/4]\). The centered reading is exactly \(F(A)(F(b)-\tau)\). [Construction and spreader bounds](census-and-critical-padding-for-rough-abundance.md)

Take a distinct balanced semiprime \(b=pq\) with both primes outside the preliminary sieve. At the prescribed comparison \(K=F(b)-1\), the centered reading is positive. Replacing the unknown \(I_F(b)\) by \(1\) gives a negative reading on every completed padding and relative error
\[
              \frac{|F(b)-b|}{|F(b)-\tau|}
               \ge \tfrac43(p+q+1)\ge\tfrac83\sqrt b .
\]
This choice of label witnesses the approximation error. More generally, for any \(K=F(b)-u\) with \(b^{1/3}\le u\le2b^{1/3}\), the same relative error is of order \(b^{1/6}\). Thus even comparisons separated from \(F(b)\) by a growing margin can exhibit the error. A relative estimate for the full count of rough abundant sites addresses a different quantity. [Sampler and count estimate](exact-rough-abundance-sampling-at-the-product-size-boundary.md)

## Separate exponent restrictions at arbitrary primes

One can find the least rough, strictly abundant \(n\le X=M_F T\) meeting a supplied set of allowed exponents at each prime, in deterministic time polynomial in numerical \(R+T\) and the written mask size. Here \(T\ge1\), and an allowed exponent can be tested with its written cost. For a finite list, check that every listed prime outside the possible support allows zero. For a rule supplied by an evaluation procedure, this outside-support condition is an input promise. Unmentioned primes may be unrestricted. The task uses a single upper budget.

Use the prime cap \(Y=\lceil PT\rceil+(P+1)\operatorname{bitlen}(P)\). Put \(e=\prod_{p\mid n}p^{(v_p(n)-2)_+}\). The sum of the cost excesses \(\log p-s_Fv_{pj}\) over selected occurrences \(j\ge3\) is at most \(\log n-C_F\), by (1). Discarding any negative raw excess in an upper bound is valid. For either function,
\[
 \sum_{p\ge R,j\ge3}v_{pj}\le\sum_{m\ge R}\frac1{m^2(m-1)}
 \le \frac1R\sum_{m\ge R}\frac1{m(m-1)}=\frac1{R(R-1)} .
\]
Consequently (2) gives \(e\le P^{1+\lceil(P+1)/(R(R-1))\rceil}\lceil T\rceil\), polynomial in \(R+T\) since \(P\sim R^2\). For \(\psi\), \(e\le T\) follows directly because \(\operatorname{rad}(n)\) is also strictly abundant. For \(\sigma\), the [absolute rounding bound](fractional-rounding-at-the-first-rough-abundant-integer.md) and \(\sum_{p\ge R,j\ge3}p^{-j}\sim 1/(2R^2\log R)\) give \(e\le(2\exp(1)+o(1))T\). The prime sum follows by partial summation, and \(s_F\sim2R^2\log R\).

Enumerate and factor the integers \(e\) through the bound by a sieve. Each prime \(p\mid e\) must lie in \([R,Y]\), and its exponent in \(n\) is fixed at \(v_p(e)+2\). Check these against their masks. For each remaining eligible prime through \(Y\), intersect its allowed exponents with \(\{0,1,2\}\). An empty intersection rules out this \(e\). Within each group of primes having the same allowed subset, swapping an inverted exponent pair lowers the integer and weakly increases \(I_F\). Thus a least feasible integer must have nonincreasing exponents within each group. Across the seven nonempty groups there are only five cuts to enumerate. The three two-element sets need one cut each, the full three-element set needs two, and singletons force their exponents. Each of at most \((1+\pi(Y))^5\) choices per \(e\) is checked by integer arithmetic.

As finite checks, the first ten outputs of the ordered search agreed with direct divisor sieving for each of \(R=2,3\) and \(F=\sigma,\psi\). At \(R=3\) the ten ordinary outputs run from \(945\) to \(5985\), and the ten Dedekind outputs from \(15015\) to \(35805\).
