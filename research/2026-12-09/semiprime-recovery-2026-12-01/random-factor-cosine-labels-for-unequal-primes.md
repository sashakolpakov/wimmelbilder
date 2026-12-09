# Recovering an unequal factor from random cosine labels

Let \(N=pq\) with distinct odd primes \(p<q\). Put \(n=\log N\), \(Q_N=n^{1/4}(\log n)^{3/4}\), and \(A=q/\sqrt N=\sqrt N/p\). Choose a prime \(\ell\asymp N^{1/4}\), testing its gcd with \(N\) first. The following is a conditional readout result. A record consists of an independent uniform label \(v\bmod\ell\) and a numerical estimate with absolute error at most one of
\[
          m(v)= A\cos(2\pi qv/\ell)+A^{-1}\cos(2\pi pv/\ell).
\]
An extra reference reading at zero suffices. Alternatively one random calibration label \(u\) and readings at both \(u,2u\) suffice. The remaining record labels can all be independent uniform draws. If
\[
                p\le\sqrt N\,\exp(-c n/Q_N)
\]
for a fixed \(c>0\), then \(O_c(Q_N)\) records give a verified factor with constant success in \(\exp(O_c(Q_N))\) additional bit operations. The result also admits a constant probability of reading errors at the cost of independent restarts, specified below.

### Calibration and folded phases

A reading at zero estimates \(A\) to absolute error at most two. For the alternative calibration, write \(t=\cos(2\pi q u/\ell)\). The noiseless leading parts at \(u,2u\) are \(x=At\) and \(y=A(2t^2-1)\), so
\[
                  A=\frac{\sqrt{y^2+8x^2}-y}{2}.
\]
The actual two observations are each within two of \(x,y\). The Euclidean norm is Lipschitz, hence this formula estimates \(A\) within four, uniformly in \(u\). It follows that clipping the ratio of each observed \(m(v)\) to the estimated \(A\) into \([-1,1]\) gives a value within \(O(1/A)\) of \(\cos(2\pi qv/\ell)\) for large \(A\).

On \([0,\frac12]\) the inverse of \(t\mapsto\cos(2\pi t)\) has modulus of continuity \(O(\sqrt\epsilon)\) for value error \(\epsilon\). Indeed the difference of two cosines at folded phases separated by \(d\) has magnitude at least \(2\sin^2(\pi d)\). Taking the inverse and rounding \(\ell\) times the result to an integer gives \(b_i\) within
\[
               D=O(1+\ell A^{-1/2})
\]
of the absolute least residue of \(q v_i\bmod\ell\). Bisection or elementary series to \(O(\log N)\) bits suffice with the rounding slack in \(D\).

### Decoding

Take \(k=\lceil K Q_N\rceil\) independent labels for a sufficiently large constant \(K=K(c)\). With \(v=(v_1,\ldots,v_k)\) form the integer lattice
\[
                     \mathcal L=\ell\mathbb Z^k+\mathbb Z v.
\]
It has a polynomial-bit basis by Hermite normal form. For each of the \(2^k\) signs on \((b_1,\ldots,b_k)\), find a closest lattice point in Euclidean distance. Recover its residue multiplier using any nonzero \(v_i\bmod\ell\), and test both signs of that multiplier with the factor-residue verifier. If all labels vanish, restart. The single-exponential exact closest-vector algorithm and the \(\ell\asymp N^{1/4}\) verifier price the whole attempt. The modular lattice is the classical hidden-number construction applied to folded numerical measurements. [Micciancio and Voulgaris, exact closest vector](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi_full.pdf) · [Boneh and Venkatesan, hidden numbers](https://crypto.stanford.edu/~dabo/pubs/abstracts/dhmsb.html) · [Divisor verification](paired-factor-cosines-on-public-prime-grids.md)

For the true signs, a lattice point with multiplier \(q\) lies within \(\sqrt k D\) of the target. If the closest point on that branch has another multiplier \(s\not\equiv q\bmod\ell\), the centered least residues of \((s-q)v_i\bmod\ell\) have Euclidean norm at most \(2\sqrt k D\). For fixed \(s\), these are independent uniform residues. The probability is at most \([C(D+1)/\ell]^k\). To count the integer vectors, place disjoint unit cubes around them in a ball of radius \(\sqrt k(2D+1)\), whose volume is at most \([C(D+1)]^k\). The union bound over \(s\) is at most
\[
                  \ell [C'(A^{-1/2}+1/\ell)]^k .
\]
Under the displayed factor-size hypothesis this tends to zero for sufficiently large \(K(c)\). The estimate depends only on the labels. Arbitrary reading errors within their tolerance are permitted, including readout-dependent choices of signs. Only the true sign branch must contain a correct closest point. Every attempted factor is verified by integer division.

If each attempted reading is good with conditional probability at least \(2/3\) given the requested labels and the preceding correct readings, an attempt with \(k+2\) readings is good with probability at least \((2/3)^{k+2}\) on each of the good label tuples. The total per-attempt success is then \(\exp(-O_c(Q_N))\), enough for expected quarter cost when the supplied records also cost expected quarter time per attempt. One can cap malformed numerical inputs or calibration failures and restart. Alternatively, a source with a simultaneous high-probability error guarantee retains constant success. This prices decoding passive numerical readings; acquisition of such full coefficient readings from \(N\) remains open. A signed sample whose expectation is \(m(v)\) has a different error guarantee. [Cost of individual series evaluations and coefficient extraction](elliptic-addresses-for-the-two-factor-cosines.md)
