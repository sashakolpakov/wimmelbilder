# Decoding noisy prime-grid ratios as an integer

Let \(N\) be odd with at least two distinct prime factors. On a good two-tag table, fix the two distinct squarefree conductors \(s,t>1\) dividing \(N\). Put \(a/b=\min(s/t,t/s)\) in lowest terms. The integer
\[
                 x=N a/b=(N/b)a,\qquad 0<x<N,
                 \qquad \gcd(x,N)=N/b
\]
turns a local ratio list into an ordinary integer CRT list. Indeed \(b\mid N\), \(b>1\), and \(b<N\). If \(b=N\), the larger conductor would be \(N\) and would be coprime to the smaller nontrivial conductor, which also divides \(N\). Thus the displayed gcd is a proper factor. Common primes in \(s\) and \(t\) have already canceled in \(a/b\). The public procedure never needs their values. [Two-tag source](padding-two-character-spectra-and-reading-their-ratio.md)

## The required local concentration

Write \(n=\lceil\log_2(2N)\rceil\). Fix known \(0<\eta,\theta\le1\). For \(P=2^w\), \(w\ge2\), take the \(k\) primes \(\ell\in[P,2P)\) and put \(S=kw\). Use the first such dyadic band for which
\[
                         S\ \ge\ \frac{256n}{\eta\theta^2}.
\]
Sieve the bands and check their primes against \(N\), returning any proper gcd immediately. On the continuing composite each chosen \(\ell\) is coprime to \(N\). The prime number theorem gives \(kw\asymp P\) on dyadic bands, so the stopping choice has \(P=O(1+n/(\eta\theta^2))\). The finite stopping test uses the observed \(k\).

The following is sufficient on every good table. At **at least \(\theta k\) primes** there is a fixed joint law of \((X,Y)\in\mathbb F_\ell^2\), common to the requested masks at that prime. For at least one \(v\in\{s/t,t/s\}\bmod\ell\), assume
\[
              P_\ell(v)=\Pr(X\ne0,\ Y=vX)\ \ge\ \eta .
\]
These laws may differ across primes, and the heavy orientation can switch. If only their unordered union has mass \(\eta\), use \(\eta/2\) in the procedure. The reading at a requested pair of binary masks returns a sign at each coordinate on one fresh pair. Independent repeated calls at an informative prime have joint output within total variation \(\eta/32\) of the two reference signs and have uniform mean cost at most \(C\). The program is given bounds for these parameters. The other primes and the bad tables may give arbitrary replies. The earlier exact-grid test considers a single synchronized slope at every prime. [Exact-grid reading](two-labeled-readings-on-small-prime-grids.md)

## Estimating a list with two signs

At a candidate \(v\ne0\bmod\ell\), write independent fair signs \(h(z)\) for every nonzero \(z\in\mathbb F_\ell\). For nonzero sites the two masks are \(h(X)\) and \(h(v^{-1}Y)\). At their respective zero sites use two further **independent** fair signs, independent also of \(h\). Choose all entries before asking for the reading and refresh them each trial. The mean of the product over the masks and the reference pair is exactly \(P_\ell(v)\). Equal nonzero arguments contribute one, unequal arguments have mean zero, and the record \((0,0)\) contributes zero. Thus \(\sum_{v\ne0}P_\ell(v)=\Pr(XY\ne0)\le1\), including for laws with an atom at the origin.

Cap every call at \(\lceil32(C+1)/\eta\rceil\) steps and use a fixed pair of signs on timeout. At an informative prime, Markov's inequality and coupling give capped total variation error at most \(\eta/16\), hence signed-product bias at most \(\eta/8\). There are \(T=\sum_\ell(\ell-1)\le2Pk\) candidate tests. For a desired failure probability \(0<\epsilon<1/2\), average \(\lceil128\eta^{-2}\log(2T/\epsilon)\rceil\) independent products per test, where \(\log\) is natural. Hoeffding's inequality and a union bound give error at most \(\eta/4\) from the reference means simultaneously over all candidates on the informative primes, with probability at least \(1-\epsilon\).

Keep estimates at least \(\eta/2\). If more than \(\lfloor4/\eta\rfloor\) survive at one prime, replace its entire list by the empty list. On simultaneous accuracy, every genuine mass at least \(\eta\) survives and each survivor on an informative grid has mass at least \(\eta/4\), so every such grid stays within the cap. From every surviving \(v\) include both \(Nv\bmod\ell\) and \(Nv^{-1}\bmod\ell\) in the integer list \(L_\ell\), deleting duplicates. Every list, even on an uninformative prime, has size at most \(8/\eta\). At each informative prime the list contains \(x\bmod\ell\). Writing each pair of masks costs \(O(\ell\operatorname{poly}(\log\ell))\) bit work.

## Integer recovery and its cost

Skip batches whose lists are all empty. For the remaining batches put \(J_{\rm bits}=(w+1)\sum_\ell |L_\ell|\). Then \(J_{\rm bits}\le 12S/\eta\) since \(w\ge2\). Use \(d=\max(1,\lceil\sqrt{J_{\rm bits}/n}\rceil)\) and impose \(G(z)=0\bmod\ell\) for each \(z\in L_\ell\) on the integer coefficients of a degree-at-most-\(d\) polynomial. The full-rank lattice has index at most \(2^{J_{\rm bits}}\). Hermite normal form and LLL give a nonzero \(G\) with coefficient norm at most \(2^{d/4+J_{\rm bits}/(d+1)}\). For \(0<x<N\), if \(G(x)\ne0\), Cauchy–Schwarz and \(\sqrt{d+1}\,2^{d/4}\le2^d\) give
\[
     \log_2|G(x)|\le nd+\frac{J_{\rm bits}}{d+1}
                     \le 2\sqrt{nJ_{\rm bits}}+n .
\]
Every agreeing prime divides this same integer. On simultaneous accuracy their distinct product has logarithm at least \(\theta S\), whereas
\[
   \frac{2\sqrt{nJ_{\rm bits}}+n}{S}
      \le 2\sqrt{\frac{12n}{\eta S}}+\frac nS
      \le \left(2\sqrt{12/256}+1/256\right)\theta<\theta .
\]
Hence \(G(x)=0\) over the integers. Factor \(G\) over \(\mathbb Q\) by polynomial-time rational polynomial factorization, retain its positive integer roots below \(N\), and compute their gcds with \(N\). There are at most \(d\) candidates. One of them gives \(N/b\). The lattice contains \((\prod_\ell\ell)\mathbb Z^{d+1}\), so the dimensions, Hermite basis bit lengths, LLL output, and polynomial factorization cost are all polynomial in \(P,n,1/\eta\). This is the existing integer-list interpolation. The projective version also lists reduced rational directions directly. [Integer CRT decoder](small-ordinates-on-scaled-conics-and-prime-residue-lists.md#integer-crt-decoding-with-varying-list-sizes) · [Homogeneous precedent](short-ray-training-law-and-noisy-residue-masks.md#a-sufficient-contrast-for-a-public-mask)

With \(\epsilon=1/4\), the expected number of fresh table attempts is \(O(n)\) since a good setup has probability at least \(9/(32n)\). The call and list caps bound work on every failed attempt. If \(C,1/\eta,1/\theta\le\exp(O(Q_N))\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), the band size, number of calls, and total expected bit work are also \(\exp(O(Q_N))\). Under the same uniform hypothesis on residual composites, prime tests, removal of powers of two, perfect-power handling and verified recursive splits give the conditional all-input bound.

Two public controls illustrate the remaining acquisition condition. Independent uniform \(X,Y\) give \(P_\ell(v)=(\ell-1)/\ell^2\) at every nonzero slope. Setting \(Y=cX\) for uniform \(X\) and a chosen public unit \(c\) gives mass \(1-1/\ell\) at that one slope. The second control would supply agreement only on primes where \(c\) matches the same conductor ratio in one of its two orientations. Obtaining joint readings with that concentration across prime grids from the available spatial records remains open.
