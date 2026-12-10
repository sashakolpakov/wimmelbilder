# Returned first residues in broad parity windows

Let \(n\ge3\) be odd, \(B=\varphi(n)\), \(L=\lceil\log_2(2n)\rceil\), and \(t=1-1/B\). For a positive geometric wait \(G\) of mean \(B\), put \(X=G-B\), \(U=[X]_n\), and \(Y=[X-B]_2\), with least nonnegative residues. An interval query specifies any \(w\) consecutive first residues and returns a fresh **pair** \((U,Y)\) from its conditional law. The receiver may fix the same numerical width \(1\le w\le n\) on every query and use only nonwrapping intervals. At \(w=n\) this is the ordinary joint law. Earlier work gives a receiver for a raw parity on a window of three sites, with the first residue inside that window hidden. [Prescribed parity and the three-site result](factoring-from-parity-conditioned-on-a-first-residue.md#conditioning-on-three-consecutive-residues)

**Receiver.** For each \(1\le v\le w\), verified complete factorization takes expected \(O((w/v)\operatorname{poly}(L))\) width-\(w\) records and \(O((w/v+\sqrt v)\operatorname{poly}(L))\) additional bit operations. Taking \(v=\lceil w^{2/3}\rceil\) bounds their sum by \(O(w^{1/3}\operatorname{poly}(L))\). The receiver permits both parities of \(w\).

**Supplier.** From \(n\) alone, an exact joint record on any written width-\(w\) window costs
\[
 O\!\left(\left[1+\min\{n^{1/4},\sqrt{n/w}\}\right]\operatorname{poly}(L)\right)
\]
expected bit operations. The same construction works for a cyclic window. Both invoices concern the original modulus.

## The distribution within a window

Set \(\tau=n-B\) and \(q(u)={\bf1}_{\{u>\tau\}}\). The least positive wait above residue \(u+B\bmod n\) is \(u+B-nq(u)\). All later ones differ by \(n\), so the weights of \(U=u\) are proportional to \(t^{u+B-1-nq(u)}\). The exponents permute \(0,\ldots,n-1\). At every \(u\) the signed observation satisfies
\[
 \mathbb E[(-1)^{Y-U}\mid U=u]=(-1)^{q(u)}\frac{1-t^n}{1+t^n},
 \qquad \frac{1-t^n}{1+t^n}\ge\tanh(1/2).
\]
This last gap persists after averaging on any interval on one side of the threshold.

The ratio of the greatest to the least first-residue weight is polynomial in \(L\), also for arbitrarily many prime bases. Here are elementary quantitative bounds. For the integer \(y=L\ge3\), comparison of \(\log(y!)\) with \(\sum_{p\le y}\lfloor y/p\rfloor\log p\) gives \(\sum_{p\le y}(\log p)/(p-1)\le4\log y\). Put \(\delta=1/\log y\). The log ratio of the Euler products at \(1\) and \(1+\delta\), both cut off at \(y\), is at most \(\delta\sum_{p\le y}(\log p)/(p-1)\le4\), by expanding their logarithms and using \(1-p^{-j\delta}\le j\delta\log p\). The product at \(1+\delta\) is at most \(\sum_{k\ge1}k^{-1-\delta}\le1+1/\delta\). The remaining prime divisors of \(n\) add at most \(L/y\) to the log product. Consequently \(n/B\le e^5(1+\log L)\), and \(t^{-2n}\le\exp(4n/B)\le(2L)^{O(1)}\). On any \(w\)-site window, a specified \(v\)-site subwindow therefore has probability at least \(t^{n-1}v/w\).

## Searching with a returned coordinate

To implement any shorter nonwrapping interval \(J\) of length \(v\), extend it to a legal interval of length \(w\), then discard records whose returned \(U\) is outside \(J\). The accepted pairs have the exact \(J\)-conditional law in at most \((w/v)\operatorname{poly}(L)\) expected queries per result. A legal extension exists even against an endpoint of the full grid.

Keep an inclusive bracket for \(\tau\), initially \([0,n-1]\). While its length exceeds \(4v\), place \(J=[a,a+v-1]\) in the middle. Estimate the sign of \((-1)^{Y-U}\) by a majority of \(O(\log(2L))\) accepted records. For a positive majority keep the part of the bracket starting at \(a\), and for a negative majority keep the part ending at \(a+v-2\). If \(J\) crosses the threshold both updates retain it. Otherwise the correct sign retains it, with failure probability at most \(1/(20L)\) after fixing the sample constant. Each update removes a fixed fraction, and a union bound with adjusted constants keeps the actual totient among the final \(O(v)\) candidates with probability at least \(9/10\). Intersect its candidate interval with \([1,n-1]\).

An interval \([A,A+H-1]\) of \(H=O(v)\) positive possible totients admits a square-root-cost completion. Choose four independent uniform units modulo \(n\), and write \(g\) for their tuple. For \(b=\lceil\sqrt H\rceil\), match the list \(g^{-i}\), \(0\le i<b\), with \(g^{A+jb}\), \(0\le j<\lceil H/b\rceil\). A match gives \(E=A+jb+i>0\) with \(g^E=1\). One may keep the padded last block. If \(B\) belongs to the interval there is a match. With probability greater than \(0.89\) the four orders have least common multiple \(\lambda(n)\), since their simultaneous failure on a prime \(\ell\mid\lambda(n)\) has probability at most \(\ell^{-4}\). On this event any matching exponent is a multiple of \(\lambda(n)\). The ordinary capped squaring-chain test with fresh bases completes and verifies all prime factors with constant probability. There are \(O(\sqrt v)\) keys of polynomial bit size. Restart on an empty interval, no match, or failed verification, and use fresh randomness. Each attempt has constant probability of verified completion, including the search success. All costs above hold on incorrect search transcripts too. [Four-unit exponent test and verification](certifying-short-relations-between-two-native-pilot-scales.md#turning-a-match-into-complete-factors)

## Exact acquisition on a written window

Propose \(u\) uniformly on the window. Classify it by comparing it to \(n-B\). At a dyadic cutoff \(X_0\ge2\), determine all prime divisors through \(X_0\) and compute the integer \(x_0=n\prod_{p\mid n,\,p\le X_0}(1-1/p)\). Then \(x_0-nL/X_0\le B\le x_0\). Resolve \(q(u)\) whenever all integers in this bracket give the same threshold bit, respecting the strict inequality. For the held uniform proposal, the probability of going beyond \(X_0\) is at most
\[
 \min\{1,(1+nL/X_0)/w\}.
\]
Indeed the unresolved integer sites are in a single public bracket of that length, regardless of the proposed window. Stop at \(\lceil\sqrt n\rceil\), where the remaining unfactored part is prime or one.

For completeness, determining all dividing primes through \(X_0\) takes \(O(\sqrt{X_0}\operatorname{poly}(L))\) bit work at these cutoffs. Put \(k=\lceil\sqrt{X_0}\rceil\). Fast polynomial multiplication and multipoint evaluation of \(\prod_{i=1}^{k}(z+i)\) give all consecutive complete block products modulo the current cofactor with this bound. Scan the gcds in order, and scan one nonunit block individually to find the smallest dividing prime. Handle any partial last block individually. Remove the entire prime power and repeat, at most \(L\) removals. A smallest integer greater than one sharing a divisor with the cofactor is itself prime. Block polynomial arithmetic needs only monic divisors in its product and remainder trees. The dyadic costs up to \(nL/w\) form an increasing geometric sum. Above it, weighting by the displayed reach bound gives a decreasing square-root sum, with the \(1/w\) contribution absorbed since \(X_0\le n\). Capping at the last cutoff proves the claimed minimum for each proposal.

It remains to account for normalization and the correlated parity. From independent exactly sampled centered waits, retain their difference \(D\) when it is nonnegative. Then \(\Pr(D\ge d)=t^d\) for \(d\ge0\), at expected polynomial bit cost. Accept the proposed \(u\) if a fresh \(D\ge u+n(1-q(u))\). Its acceptance weight differs from the required first-residue weight by the same factor \(t^{n-B+1}\) at every \(u\), and is at least \(t^{2n}\ge (2L)^{-O(1)}\). At the accepted \(u\), take an independent fresh \(D'\), put \(T=\lfloor D'/n\rfloor\), and return \(U=u\) and \(Y=[u+nT-q(u)]_2\). This parity uses the same classified site. The factor \(B\) vanishes modulo two and \(n\) is odd. Independent outer proposals give the stated expected cost by the per-proposal bound divided by the overall acceptance probability. [Exact geometric excess from centered waits](factoring-from-parity-conditioned-on-a-first-residue.md#an-exact-translation-of-a-geometric-draw)

The two estimates describe separate operations. If a call costs \(S\) units of work, their direct composition costs \(O(((w/v)S+\sqrt v)\operatorname{poly}(L))\). For example \(w\asymp\sqrt n\) and \(v=w\) give the numerical fourth-root scale. The fixed-width receiver alone prices its requests as individual conditional records.
