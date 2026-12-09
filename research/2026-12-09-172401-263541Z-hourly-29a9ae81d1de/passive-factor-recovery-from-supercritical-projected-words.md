# Passive factor recovery from supercritical projected words

Let \(n\) be the product of two distinct odd primes. At a public threshold \(k\ge1\) and replication count \(b\ge1\), each record is a fresh **full common word** from the saturated modular-line experiment. Equivalently, for each prime \(d\mid n\) independently, its residue has weight \(t=(k/(k+1))^b\) on \([1,k]\) and weight one on the complement when \(d>k\). It is uniform when \(d\le k\). The record is the canonical CRT combination \(w\in[0,n)\). The receiver sees only \(w\). [Derivation of the full-word law](saturated-modular-lines-and-recorded-prime-thresholds.md#removing-the-higher-prime-power-digits)

**Fixed-threshold result.** Write \(n=pq\) with \(p<q\), and fix a rational \(0<\varepsilon<1\). Suppose \(p\le k<q\) and \((q-k)/k\le (n/k)^{-\varepsilon}\). At any supplied \(b\ge (k+1)\lceil\log_2(20Mk)\rceil\), a batch of \(M=\lceil3/\varepsilon\rceil+2\) independent records yields a verified proper factor with constant probability after a fixed trial-division range. The additional bit work is polynomial in \(\log n,\log(2b)\). In particular \(k=\lfloor\sqrt n\rfloor\) works whenever the displayed gap promise holds there. Independent batches give an expected \(O_\varepsilon(1)\) observations per split. All work bounds below charge production of the observations separately.

## A simultaneous approximation from the recorded words

More generally designate one prime \(\lambda>k\), write \(d=\lambda-k,\ r=n/\lambda,\ P=n/k\), and take a public rational \(0<\delta\le1\) with \(d/k\le\delta\). Then \(r<P\le2r\). At \(\lambda\) the residue lies in the complement of \([1,k]\) with probability \(d/(d+kt)\). Conditional on this event the record has the form
\[
                w=\lambda j-s\bmod n,\qquad 0\le s<d,\quad j\bmod r .
\]
Indeed \(s=[-w]_\lambda\) is uniform in the stated interval. At fixed \(s\), \(j\) is an affine permutation of \(w\bmod r\), with unit slope modulo \(r\). The other prime's law is unaffected by the conditioning. Thus every atom of \(j\mid s\) is at most \(1/H\), where \(H=r\) for \(r\le k\) and \(H=r-k\) for \(r>k\). In the first case \(j\) is uniform. The records remain independent after conditioning separately in each record.

Apply LLL in dimension \(M+1\) to the rational lattice
\[
 \left\{\left(\frac{u}{P},
         \left(\frac{u w_i/n-z_i}{\delta}\right)_{i=1}^{M}\right):
                 u,z_1,\ldots,z_M\in\mathbb Z\right\}.
\]
Its basis is read off from the displayed linear map. A common denominator gives an integer basis with polynomial bit length in the inputs. If every record lies in the indicated complement, \(u=r\) gives a vector of length at most \(\sqrt{M+1}\), since \(r w_i/n=w_i/\lambda\) is within \(s_i/\lambda\le\delta\) of an integer. Write \(K_M=2^{M/2}\sqrt{M+1}\). The first reduced vector has length at most \(K_M\). When \(K_M\delta<1\), its \(u\) is nonzero since a purely vertical nonzero vector has length at least \(1/\delta\). Also \(|u|\le K_M P\le 2K_M r\), which is less than \(n\) for \(\lambda>2K_M\).

For this short vector, writing \(\|\cdot\|_{\mathbb R/\mathbb Z}\) for distance to the nearest integer, necessarily
\[
 \left\|\frac{u j_i}{r}\right\|_{\mathbb R/\mathbb Z}
       \le K_M\delta+\frac{|u|s_i}{n}
       \le 2K_M\delta \qquad (1\le i\le M).
\]
For any fixed nonzero \(u\bmod r\), multiplication permutes the \(r\) residues. At most \(1+4K_M r\delta\) values of \(j_i\) satisfy this inequality. Given the \(s_i\), the probability for all \(M\) tests is therefore at most \(((1+4K_M r\delta)/H)^M\). A union bound uses just the \(r-1\) nonzero residues of \(u\), independent of its written size. Except on conditional probability at most
\[
                    r\left(\frac{1+4K_M r\delta}{H}\right)^M,             \tag{1}
\]
the short vector has \(r\mid u\). Under the size guards above, \(\gcd(u,n)\) is then proper. The algorithm tests this gcd and keeps only verified factors, including on batches outside the conditioning event. [Earlier use of simultaneous multiples and the LLL length bound](passive-carry-counts-and-simultaneous-noisy-multiples.md#recovering-the-common-prime-by-lattice-reduction)

The probability that every record is in the complement is \((d/(d+kt))^M\). At the displayed power of the theorem, \(\log(1+1/k)\ge1/(k+1)\) gives \(kt\le1/(20M)\), so that probability is at least \(19/20\). More generally \(kt\le C d\) suffices for a constant lower bound at fixed \(C,M\). For the fixed-threshold theorem take \(\lambda=q\), so \(H=r=p\), and choose a dyadic \(\delta\) between \(P^{-\varepsilon}\) and \(2P^{-\varepsilon}\), capped at one. Integer powers and comparisons suffice at fixed rational \(\varepsilon\). Bound (1) is \(O_M(p^{1-\varepsilon M})\), and the two size guards hold after fixed trial division. This proves the result. The same proof applies when \(k<p\le k(1+P^{-\varepsilon})\) and \(q\ge2k\), with \(\lambda=p,\ r=q\), since \(H\ge q/2\). Equation (1) gives the dependence on the other prime's spread when both unsaturated primes are closer to the threshold.

## A public menu without a gap promise

For completeness, one can select thresholds without knowing the primes, at an explicit cost in the number of observations. Write \(L=\lceil\log_2(2n)\rceil\), \(M=\lceil\sqrt L\rceil+2\), and set
\[
 \delta=2^{-(2M+4+\lceil 2L/M\rceil)},\qquad
 b=(n+1)\bigl(L+\lceil\log_2(20M)\rceil\bigr).
\]
Start at \(\lfloor\sqrt n\rfloor\), repeatedly increasing \(k\) by \(\max(1,\lfloor\delta k\rfloor)\) through \(n\). The number of entries is \(O((1+L)/\delta)=2^{O(\sqrt L)}\), by geometric growth after \(k\ge2/\delta\). For sufficiently large \(n\) that lower threshold already holds at the start. The last grid point strictly below \(q\) then has \(p\le k<q\) and \(q-k\le\delta k\). Small inputs may be trial divided. Use the same \(b\) at every address and \(M\) fresh records per batch.

At this useful threshold \(K_M\le 2^{2M}\), \(K_M\delta<1\), and \(q\ge\sqrt n>2K_M\) for large \(n\). With \(H=r=p\), (1) is at most the larger of \(p(8K_M\delta)^M\) and \(p(2/p)^M\). The first tends to zero uniformly since \(p\le2^L\) and \(8K_M\delta\le 2^{-1-2L/M}\). The second is at most \(3(2/3)^M\) for \(p\ge3\). Each sweep therefore succeeds with constant probability. LLL and the verification have polynomial bit cost per batch, including at the unsuccessful addresses. This gives an all-semiprime receiver with \(2^{O(\sqrt{\log n})}\) expected observations and additional bit work. Its power \(b\) has \(O(L)\) bits. This is a receiver for supplied full-word samples at that power.

## What subset selection retains at critical replication

At \(b=k\), \(t\ge e^{-1}\), so a given raw word reaches the short complement modulo \(\lambda\) with probability at most \(e d/k\). Any procedure choosing an \(M\)-element subset after seeing \(B\) independent raw words has probability at most
\[
                         \binom BM (e d/k)^M
\]
of finding a subset whose **every** record reaches the complement. This is a union bound over all subsets, even when the selection rule uses the observed words.

For a public nonempty set \(E\) of uniform mass \(\beta\), the full critical law gives \(E\) mass at least \(e^{-2}\beta\): its unnormalized density \(t^{d_k(w)}\) lies in \([e^{-2},1]\) on a semiprime. A fresh draw restricted to \(E\) consequently has complement probability at most \(\min(1,e^3d/(k\beta))\). This includes canonical intervals. For a new independent draw the same bound applies conditional on an interval chosen from past observations. Thus a large known window or a small pool of unlabelled words need not supply the \(M\) short errors used in (1). These estimates concern the specified complement event. They impose no lower bound on using other information in critical words.

The full-word recovery, the other-prime spread bound and the scope of subset selection were developed in the root discussion.
