# Coprime congruence witnesses in balanced-divisor windows

Let \(n\) be coprime to 6 and let \(4\le b\le4\sqrt n\) be an integer. Given distinct primes \(P,Q>4n\) with \(U=2\sqrt{nQ/P}\in(b,b+1)\), put \(M=nPQ\). A coprime factorization of \(M\) with larger factor at most four times its smaller factor exists exactly when \(n\) has a unitary divisor in \((b/4,b]\). The factor containing \(P\) then has the form \(Pe\), and the factor containing \(Q\) has the form \(Qf\), with \(ef=n\). Consider the relaxation that keeps both factors in the original interval \([\sqrt M/2,2\sqrt M]\), enforces their coprimality and tests their product modulo a supplied list of integers. The following construction produces a witness for this relaxation even on empty divisor windows. [Exact padded interval test](balanced-divisor-decisions-and-noisy-minimum-heights.md)

## Two lifts of a residue suffice

For positive product moduli \(s_i\), define
\[
 K=\operatorname{lcm}_i\frac{s_i}{\gcd(s_i,PQ)},\qquad R=\operatorname{lcm}(6,K).
\]
Take the empty least common multiple as one. Additional tests \(ef\equiv n\bmod t\) can be included by adjoining their moduli to \(K\) before forming \(R\). Indeed \(PQef\equiv PQn\bmod s_i\) is equivalent to \(ef\equiv n\bmod (s_i/\gcd(s_i,PQ))\).

Suppose \(R\le n/(8b)\), \(\log R\le b/100\) with natural logarithms, and \(b\) is sufficiently large. Choose a prime \(e\in[b/2,2b/3]\) coprime to \(R\). The prime number theorem gives \((1/6+o(1))b/\log b\) primes here. At most \(\log R/\log(b/2)\) of them divide \(R\). Hence uniform integer draws, deterministic primality tests and a gcd find \(e\) in \(O(\log b)\) expected trials. When \(\log R>b/100\), testing every integer in the original divisor window takes polynomial work in the written modulus lengths. Bounded \(b\) can also be handled directly. A single algorithm can cap prime trials at \(\lceil\log_2(2b)\rceil^3\) and answer the original interval question by direct testing on exhaustion. Its expected bit work is polynomial under the size condition on \(R\), including this fallback.

Take the first \(f\ge n/e\) congruent to \(ne^{-1}\bmod R\). If \(e\mid f\), take the next lift \(f+R\). The prime \(e\) cannot divide both. The result satisfies
\[
 (e,f)=1,\qquad ef\equiv n\bmod R,\qquad 0\le ef-n<2eR\le4bR/3.
\]
Both entries are coprime to 6. The original side intervals after dividing out the pads are \([U/4,U]\) for \(e\) and \([n/U,4n/U]\) for \(f\). Our \(e\) belongs to the first, and \(3n/(2b)\le f<2n/b+2R\le9n/(4b)\) puts \(f\) in the second. Both entries are less than \(P,Q\), hence \((Pe,Qf)=1\). This gives one joint witness for all the tests. Filters permitting a separate witness per modulus already pass if the hypotheses hold for each effective modulus separately.

Put \(n'=ef\). If the divisor window of \(n\) is empty, \(n'>n\), since equality would exhibit the unitary divisor \(e\) in that window. Now \(M'=PQn'\) has an actual balanced coprime factorization with precisely the residues of \(M\) at the specified moduli. The bounds even keep its factors inside the box computed from \(M\). For example take distinct primes \(p,q\in(X,2X]\), set \(n=pq\) and take \(b=\lfloor X/2\rfloor\). The original window is empty. Here \(b\) is of order \(\sqrt n\), and the construction allows an effective modulus as large as a sufficiently small constant times \(\sqrt n\).

## Observing the full pads and one residue of the input

Fix \(K\) before drawing the pads and use \(R=\operatorname{lcm}(6,K)\). An observer receives \(b\), \(n\bmod K\), and both primes in full. Use a broad first interval. Fix an integer \(a\ge4\), put \(S=n^a,\ t=4n/(b+1/2)^2,\ \eta=1/(100b)\), draw \(Q\) uniformly among the primes in \([S,2S]\), then draw \(P\ne Q\) uniformly among the primes in \([tQ,(1+\eta)tQ]\). For each output the balanced-factor bit equals the interval bit of the underlying residual. [Prime sampling and interval densities](sparse-errors-in-balanced-divisor-decisions.md)

Suppose the original window is empty, \(b^2R=o(n)\), and the preceding construction supplies \(n'\) using just \(n,b,R\). Write \(\Delta=n'-n\), so \(1\le\Delta<4bR/3\). The positive residual \(n'\) is coprime to 6, and its prime divisor \(e\) has exponent one. The observation laws at \(n\) and at \(n'\), using the same \(a,b,K\), have total variation distance
\[
                            O_a(b\Delta/n)=O_a(b^2R/n).
\]

To see this, write \(h=\Delta/n\). For the first prime, the interval endpoints change by at most \(O_a(Sh)\), with both displacements at least \(Sh\). The two endpoint slivers contain \(O_a(Sh/\log n)\) primes by Brun–Titchmarsh with modulus one, since \(Sh\ge n^{a-1}\). Each full interval contains \(\gg_a S/\log n\) primes. For uniform laws on finite sets \(E,F\), total variation is \(1-|E\cap F|/\max(|E|,|F|)\). The first primes can therefore agree in a coupling except with probability \(O_a(h)\).

For a common \(Q\), write \(x=tQ\). The second interval changes from \([x,(1+\eta)x]\) to \([(1+h)x,(1+h)(1+\eta)x]\). The total prime count in the endpoint slivers is \(O_a(hx/\log n)\), since \(hx\gg n^{a-1}\). Both intervals contain \(\gg_a\eta x/\log n\) primes by the short-interval estimate in the linked proof. Excluding the same \(Q\) preserves the bounds. Thus the conditional failure to couple the second primes is \(O_a(h/\eta)\). Combining the bounds proves the estimate without constructing a coupling. [Montgomery and Vaughan, Theorem 2, equation (1.10)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf)

For a concrete sequence choose \(0<\varepsilon<1\), distinct primes \(p,q\in(X,2X]\), \(n=pq\) and the common public pivot \(b=\lfloor X^{1-\varepsilon}\rfloor\). Choose \(K\) with \(R=o(X^{2\varepsilon})\). The original bit is zero, and the constructed residual has bit one. Any classifier of the stated observations, including one with independent random coins, has average success on these two equiprobable inputs at most \(1/2+O_a(b^2R/n)\). A procedure with access to \(n\) or to the exact product \(M\) has additional information. The conclusion concerns this single-pivot observation law and the earlier congruence feasibility tests.
