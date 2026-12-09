# Factor interval selection from short product summaries

The short-interval factor test costs polynomial work in the binary length of the exact input. Choosing which intervals to test can be treated separately. On a balanced prime-pair population, a selector using a product prefix, a product suffix, and at most \(k\) further bits can hit the larger prime in at most a fraction \(O(2^k sW/\sqrt Y)\) of inputs when it tests \(s\) intervals of width at most \(W\). This includes adaptive selection in which a failed test discloses only failure. The test itself may use the complete integer.

## Prime pairs in a product slab

Fix \(1<a<b\le2\), put \(X=\sqrt Y\), and take the uniform distribution on pairs of primes satisfying

\[
 Y\le pq < (1+\eta)Y,\qquad a\le q/p\le b,
 \qquad pq\equiv c\pmod M,
\]

where \(0<\eta\le1\), \(M=2^u\), and \(c\) is odd. One may also fix the sign class of \(p\) modulo a power of two dividing \(M\). Write \(\mathcal A\) for the set of allowed unit residues for \(p\) modulo \(M\), and \(A=|\mathcal A|\). Without a side condition take all unit residues. The allowed set for \(q\) is \(\mathcal B=\{c\bar v:v\in\mathcal A\}\), also of size \(A\). Suppose \(\log(M/\eta)=o(\sqrt{\log Y})\).

For each permitted class pair the dyadic prime-pair estimate gives \(\asymp_{a,b}\eta X^2/(\varphi(M)^2\log^2Y)\) pairs, uniformly. Its proof uses the same bounded-variation argument with the two ratio bounds changed. For example, the region's area is now \((\eta Y/2)\log(b/a)\), and at fixed first coordinate \(p\) the second lies between \(\max(ap,Y/p)\) and \(\min(bp,(1+\eta)Y/p)\). Thus the population size is \(\asymp_{a,b}A\eta X^2/(\varphi(M)^2\log^2Y)\). [Dyadic prime-pair estimate](dyadic-information-in-a-balanced-fourier-reading.md#counting-the-two-factor-residues)

Fix a possible prime \(q\). Its partner lies in exactly one class modulo \(M\) and in an interval of width \(O(\eta X)\) at height \(\asymp X\). The same uniform prime number theorem bounds the partner count by \(O(\eta X/(\varphi(M)\log Y))\), including the endpoint error, since \(\varphi(M)\log Y\exp(-c_0\sqrt{\log Y})/\eta=o(1)\). This gives the single-prime bound

\[
 \max_r \Pr(q=r)\ll_{a,b}\frac{\varphi(M)\log Y}{A X}.
 \tag{1}
\]

For intervals this gives a stronger aggregate estimate using Brun–Titchmarsh. Fix any constant \(\gamma>0\) and a width cap \(Y^\gamma\le W\le X\). Contain any proposed interval of width at most \(W\) in an interval of length \(W+2\) at positive height when it meets the factor band. For each class in \(\mathcal B\), Brun–Titchmarsh bounds its prime count by \(2(W+2)/(\varphi(M)\log((W+2)/M))=O_\gamma(W/(\varphi(M)\log Y))\). Summing these bounds and using (1) gives

\[
 \sup_{|I|\le W}\Pr(q\in I)\ll_{a,b,\gamma} W/X .
 \tag{2}
\]

The factors \(A\) and \(\varphi(M)\) cancel. A fixed ratio band such as \([3/2,2]\), an odd product residue with \((2/c)=-1\) when \(8\mid M\), and product prefixes and suffixes of target-scale lengths all meet these assumptions. [Brun–Titchmarsh bound, Montgomery and Vaughan, Theorem 2](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3)

## Extra bits and adaptive tests

Let a selector see the fixed population parameters, an arbitrary tag \(Z\) with at most \(2^k\) values, and independent random coins. The tag may be computed from the entire input and may itself be randomized. A query supplies an interval and returns hit when it contains \(q\). The hit is terminal for this analysis. At width at most a sufficiently small constant times \(Y^{1/4}\), the exact short-interval factor test implements this oracle in polynomial bit work using the full \(N\) and checking that the larger factor lies in the requested interval. Any timing, intermediate candidates, or additional output of that implementation is excluded from the selector's view. [Short-interval test](factor-recovery-from-one-unmodulated-window-mass.md#converting-the-interval-to-exact-factors)

Freeze the independent coins and run the selector down its all-failure path for every tag value. The first actual hit is necessarily in the first \(s\) intervals on the matching path. Even if \(Z\) assigns inputs as favorably as possible, the success event is contained in the union of the first \(s\) intervals over all \(2^k\) paths. Averaging over the frozen coins and using (2) proves

\[
 \Pr(\text{hit within }s\text{ tests})\le
 \min\{1,C 2^k sW/X\}.
 \tag{3}
\]

The same reasoning holds for arbitrary sets with at most \(D\) integer candidates per test, with \(W/X\) replaced by \(D\varphi(M)\log Y/(AX)\) from (1). In particular this version permits disconnected sets fixed by the view. For a polynomial method, this applies when the candidate sets are fixed by the view, even if the input is used inside a test on that fixed set. A size bound on a coverage set that is itself computed from the complete input does not justify this inference. [Separated polynomial coverage bound](how-many-separated-divisor-candidates-one-polynomial-can-cover.md)

For a procedure with eventual constant hit probability, (3) also yields an average test-count lower bound \(\Omega(X/(2^k W))\) when this quantity tends to infinity. Choose \(s\) a sufficiently small fixed multiple of it. With constant probability the procedure must run beyond the cap to hit. Equivalently, a claim of constant success under an expected budget can be capped at a sufficiently large constant multiple of that budget by Markov's inequality before applying (3).

For \(W\asymp Y^{1/4}\), \(k=O((\log Y)^{1/4}(\log\log Y)^{3/4})\) and \(s=L_Y[1/4,O(1)]\), the success bound is \(Y^{-1/4+o(1)}\). Constant success in this model therefore requires at least \(\tfrac14\log_2Y-\log_2 s-O(1)\) additional bits. The scale is attainable as a statement about advice length: the index of the interval containing \(q\) in a fixed width-\(W\) cover uses \(\log_2(X/W)+O(1)\) bits. Obtaining such an index at the required cost is a separate calculation.

The bound is on this information restriction over a population. An algorithm can inspect all bits of a fixed \(N\) when constructing candidate intervals, or get more from failed evaluations than a failure flag. Either ability leaves the model analyzed here. The requested factoring bound remains open.
