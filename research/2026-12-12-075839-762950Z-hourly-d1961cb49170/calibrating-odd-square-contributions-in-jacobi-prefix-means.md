# Calibrating odd-square contributions in Jacobi prefix means

An odd square contributes a positive background to a Jacobi-symbol sum even before the first prime divisor of the input. The zero of the symbol on nonunits makes that background depend on the square root. For a uniform arithmetic-progression row source we compute a universal correction, to fixed absolute error in expected polynomial bit time. After subtraction, every prefix before the least prime has ensemble mean within \(1/32\) of zero, and every prefix at or beyond it has mean at least \(31/32\). The correction also admits bounded periodic weights. The remaining numerical input to the threshold test is an accurate signed ensemble prefix mean.

## The row law and the threshold

Let \(N\ge9\) be an odd composite, \(p\) its least prime divisor, \(X=\lfloor\sqrt N\rfloor\), \(Q=8N\), and \(J=32N\). Sample \(R\) uniformly in \([1,JQ]\) with its factorization. Reject unless \((R,Q)=1\) and \(s=Q+[R^{-1}]_Q\) is prime, where the bracket is the canonical remainder. Set \(H=Rs\). Each prime \(Q<s<2Q\) occurs with exactly \(J\) preimages, so the raw acceptance probability is \((\pi(2Q)-\pi(Q))/Q\). The prime number theorem and exact factored-integer sampling give expected polynomial cost in \(\log N\). Conditional on \(s\), the accepted \(R\) equals \(r_s+Qj\), with \(r_s=[s^{-1}]_Q\) and \(j\) uniform on \(0,\ldots,J-1\). We keep every such lift. This is the unfiltered variant of the source in the companion manuscript *A single factored Jacobi numerator in the identity class*. Its other variant rejects lifts divisible by the field prime to force the complete Fourier mean to vanish. Thus \(H\equiv1\bmod Q\) and \(s>X\). For the exact integer sampler see [Kalai, Generating Random Factored Numbers, Easily](https://link.springer.com/article/10.1007/s00145-003-0051-5).

For \(1\le y\le X\) write
\[
 M_N(y)=\mathbb E_H\sum_{\substack{1\le x\le y\\x\ {\rm odd}}}
                \left(\frac Hx\right),\qquad
 B(A)=\sum_{\substack{1\le a\le A\\a\ {\rm odd}}}\frac{\varphi(a)}a ,
 \qquad A=\lfloor\sqrt y\rfloor .
\]
The Jacobi symbol at denominator \(1\) is \(1\). Then
\[
 \begin{array}{ll}
 |M_N(y)-B(A)|\le 1/32,&y<p,\\
 M_N(y)-B(A)\ge31/32,&p\le y\le X.
 \end{array} \tag{1}
\]
No restriction on the multiplicities or relative sizes of the prime divisors of \(N\) is necessary.

For the proof, let \(d=\prod_{\ell\mid x,\,\ell\nmid N}\ell\) for each odd \(x\). Native prime factors of \(x\) see the numerator \(1\) modulo each such prime. At fixed \(s\), the map \(j\mapsto H\bmod d\) permutes the residue system as \(j\) traverses a complete period of length \(d\). Its mean symbol is
\[
 m_N(x)=
 \begin{cases}
 0,&\text{some }\ell\nmid N\text{ occurs in }x\text{ to odd exponent},\\
 \prod_{\ell\mid x,\,\ell\nmid N}(1-1/\ell),&\text{otherwise}.
 \end{cases} \tag{2}
\]
Indeed the coordinates at distinct external primes are independent under the uniform period, and an even positive exponent retains the zero at a multiple of that prime. Each residue receives either \(\lfloor J/d\rfloor\) or \(\lceil J/d\rceil\) tickets. Its probability error is at most \(1/J\), so the absolute per-word mean error is at most \(d/J\le x/J\). Summing over odd \(x\le y\) costs at most \(\lceil y/2\rceil^2/J\le1/32\). This bound is uniform in the field prime \(s\), in \(y\), and for any weight of modulus at most one on the physical words.

At \(x=a^2\), (2) is at least \(\varphi(a)/a\). If \(y<p\), every prime occurring in any word is external, and the only nonzero complete means are exactly those square terms. For \(y\ge p\), the word \(x=p\) contributes \(1\); every further nonsquare mean and every square surplus is nonnegative. This proves (1). For example, additive errors \(1/8\) on each of \(M_N(y)\) and \(B(A)\) suffice with threshold \(1/2\). Binary search with a union bound over its queries recovers the first crossing. The input supplying \(M_N(y)\) would have to price its signed sum or its ensemble mean to this absolute accuracy.

## Computing the endpoint correction

Define \(C(v)=\lfloor(\lfloor v\rfloor+1)/2\rfloor\), the number of positive odd integers at most \(v\). It satisfies \(|C(v)-v/2|\le1/2\) for real \(v\ge0\). Möbius inversion and the absolutely convergent odd Euler product give the exact identity
\[
 B(A)=\frac{4A}{\pi^2}+
 \sum_{\substack{d\ge1\\d\ {\rm odd}}}\frac{\mu(d)}d
             \left(C(A/d)-\frac{A}{2d}\right).                    \tag{3}
\]
The first term comes from \(\sum_{d\ {\rm odd}}\mu(d)/d^2=8/\pi^2\). The correction is an endpoint effect. For \(M\ge A\) its discarded absolute tail is at most \(A/(2M)\), since \(C(A/d)=0\) on that tail.

Return zero if \(A=0\). For \(0<\varepsilon\le1\) take the smallest \(K\) such that \(M=2^K-1\ge8A/\varepsilon\). Choose \(j\) uniformly from \(0,\ldots,K-1\), put \(D=2^j\), and draw a uniform factored \(d\in[D,2D)\). Exact sampling on \([1,2D-1]\) followed by rejecting the lower part succeeds with probability at least \(1/2\). Return the rational ticket
\[
 Z=KD\,{\bf1}_{d\ {\rm odd}}\frac{\mu(d)}d
                 \left(C(A/d)-\frac{A}{2d}\right).
\]
Its mean is exactly the truncated correction and \(|Z|\le K/2\). For confidence \(1-\xi\), Hoeffding's inequality gives \(O(K^2\varepsilon^{-2}\log(2/\xi))\) independent tickets for sampling error at most \(\varepsilon/2\). Evaluate the main term and round each ticket to absolute error at most \(\varepsilon/8\) before summation; using fixed-point sums avoids a product of rational denominators. Computing \(\pi\) to \(O(\log(2+A)+\log(1/\varepsilon))\) bits suffices. Including the omitted tail gives total error at most \(\varepsilon\). Thus fixed absolute precision requires expected polynomial work in the binary length of \(A\) and in \(\log(2/\xi)\). For increasing precision the displayed sample count charges the numerical \(\varepsilon^{-2}\).

There is also an exact correction **for a supplied row**. Its physical square total is the count of odd \(a\le A\) coprime to the known \(H\), obtainable by inclusion–exclusion over its distinct prime factors in \(O(2^{\omega(H)}\operatorname{poly}(\log N))\) work. Under the stated row law that work is polynomial in expectation: \(2^{\omega(H)}\le2\tau(R)\), the raw uniform mean of \(\tau(R)\) on \([1,JQ]\) is at most \(1+\log(JQ)\), and conditioning increases the upper bound by at most the reciprocal of the row acceptance probability. This operation computes a row's square contribution; (3) computes the input-independent background of the ensemble without drawing that row. Neither operation requires the prime divisors of \(N\).

## Periodic weights on the physical words

For an explicitly evaluable \(h\)-periodic real function \(|F|\le1\), define
\(B_F(A)=\sum_{a\le A,\ a\ {\rm odd}}(\varphi(a)/a)F(a^2)\).
Let \(h_o\) be the product of the distinct odd prime divisors of \(h\), and put
\[
 m_d^F=\frac{1}{2h}\sum_{\substack{1\le k\le 2h\\ k\ {\rm odd}}}F((dk)^2).
\]
For odd squarefree \(d\), write \(d=ge\) with \(g=(d,h_o)\). As \(e\) is a unit modulo \(2h\), it permutes the odd \(k\) and \(m_d^F=m_g^F\). The main term in the weighted analogue of (3) is therefore
\[
 A\sum_{d\ {\rm odd}}\frac{\mu(d)m_d^F}{d^2}
 =\frac{A}{\zeta(2)}\prod_{\ell\mid2h}(1-\ell^{-2})^{-1}
               \sum_{g\mid h_o}\frac{\mu(g)m_g^F}{g^2}.              \tag{4}
\]
For its correction, substitute
\[
 E_d(A)=\sum_{\substack{k\le A/d\\ k\ {\rm odd}}}F((dk)^2)
                                -(A/d)m_d^F
\]
for the parenthesized expression in the ticket. Whole periods of \(2h\) cancel. The remaining incomplete period and its centering give \(|E_d(A)|\le4h\). It can be computed using at most \(2h\) evaluations plus arithmetic in \(\log A\); in particular one can subtract the mean on just the incomplete period to avoid cancellation between large numbers. As \(|m_d^F|\le1/2\), the same cutoff tail \(A/(2M)\) works. The sample count becomes \(O(h^2K^2\varepsilon^{-2}\log(2/\xi))\). Factoring \(h\) by trial division, listing divisors of \(h_o\), and evaluating the finite main coefficient are all charged polynomial in numerical \(h\). Uniform evaluation of the supplied bounded table to \(O(\log(2+A)+\log(2hK/\varepsilon))\) fractional bits with a sufficiently large absolute constant suffices. This includes a normalized real sine or cosine table at small modulus.

For \(F\ge0\), each complete square surplus remains nonnegative and the native word \(p\) contributes \(F(p)\). More precisely, suppose \(Y<p\le2Y\), and restrict to \(Y<x\le\min(2Y,X)\). Every composite \(x\) in this band has only external prime factors, as a nonprime multiple of a native prime is at least \(2p>2Y\). The square roots in the band are \(<p\). Thus subtracting the corresponding difference of weighted square baselines from the complete-model reading leaves exactly
\(\sum_{Y<q\le\min(2Y,X),\ q\mid N,\ q\ {\rm prime}}F(q)\), even for signed \(F\). The finite-\(J\) error of the actual weighted ensemble reading on the same band is bounded by \(\sum_{x\ {\rm odd\ in\ band}}x/J\). This identifies the harmonic prime-list statistic on the first band. The inexpensive computation here supplies its square correction.

## Finite checks

The fixed protocol used \(N=25,625,655,3127\), covering a prime square, a fourth power, \(5\cdot131\), and \(53\cdot59\). For the respective \(32,560,585,2372\) field primes, the program summed every \(R\) lift by complete cycles and the exact final partial cycle. It also summed the original \(J\) terms directly at \(N=25\). Across all 110 prefixes the largest absolute error against (2) was below \(8.73\cdot10^{-6}\); the largest pre-prime absolute calibrated mean was \(1.25\cdot10^{-6}\), and the smallest post-prime one was \(0.99999127\ldots\). At \(N=625\) and \(655\) the square \(25\) has surplus \(1/5\), showing why the proof uses a one-sided bound after the first prime.

At \(A=257,4096,10007\), respectively, the physical sums minus \(4A/\pi^2\) were \(+0.403600,-0.199972,+0.400974\) to six decimals. Direct enumeration of the centered sum with \(M=2^K-1\ge64A\) agreed with direct physical summation to within \(1.85\cdot10^{-6}\) in all three cases, with rational error enclosures. In the prespecified \(A=10007\) sampling demonstration, 8,192 factored tickets from 208,984 raw proposal chains gave observed absolute error \(0.002985\) rounded upward. The distribution-free 95% budget for that run was \(0.304873\) rounded upward; the theorem charges additional samples for a smaller guaranteed budget.

A separately specified supplemental test used every singleton residue modulo \(6,8,15\) at \(A=1,17,257\). All 87 marked physical baselines agreed with the truncated ticket mean to within \(0.000119\) using rational enclosures. Across all 116 first-band residue counts for the four inputs and those three moduli, the corrected complete-model sums agreed exactly with the native prime counts. These checks cover nonunit residues and extend to linear combinations of the tested residues; they concern the unfiltered row model and the square calibration.
