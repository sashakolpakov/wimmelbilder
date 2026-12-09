# MAX-CUT in even-modulus selection with coprime Gaussian cusp rows

Consider the complete Gaussian row score on \(U<N\le2U\),
\[
 F_{\rm cop}(q)=\frac{2e^{2\pi VN/q}}{q\sqrt U}
   \sum_{\substack{c\le\sqrt{q/m},\ (c,Nq)=1\\ d(c)\le Y}}w_c Z_c(q),
 \qquad m=\lceil\log_2 q\rceil,\quad W=8\sqrt m,\quad V=9m .
\]
Here \(Z_c(q)\) is the sum over all unit cusp numerators and odd addresses defined in the [full Gaussian row sampling theorem](sampling-full-gaussian-cusp-rows-with-small-first-power-part.md), and \(d(c)=\prod_{p\parallel c}p\). All nonzero weights below are rational, belong to \([0,1]\), and are supplied in a list independent of \(q\). Each listed denominator is a product of two or three distinct known odd primes.

**A polynomial-time procedure returning an even \(q\) within additive \(1/4\) of the maximum of \(\Re F_{\rm cop}\) on a supplied interval would recover a maximum cut of any unweighted simple graph.** The interval has one bit length and satisfies \(64mN\le q\le8192mU\). The reduction is deterministic. With bounded-error randomized optimization in expected polynomial time it gives an RP algorithm for the NP-complete decision problem, hence \({\rm NP}={\rm RP}\). The change to the [free-modulus Gaussian selector](selecting-an-even-modulus-for-sampled-gaussian-cusp-rows.md) is the additional gate \((c,q)=1\). The reduction uses the central squarefree Ramanujan term of the full score.

## Making every cut available

Let the graph have \(n\) vertices and edge set \(E\). The case \(E=\varnothing\) is immediate. Let \(p_0=5\), and take the next \(n\) primes \(p_1,\ldots,p_n\). Set \(P=\prod_{i=0}^n p_i\). Sieving these primes takes polynomial time since \(p_n=O((n+1)\log(n+2))\). Put
\[
 N=3^{8\,{\rm bitlen}(P)},\quad U=N-1,\quad L={\rm bitlen}(N),\quad
 D=\lceil\log_2 L\rceil,\quad Q=3\cdot2^{L+D+8}.
\]
Supply the even candidates \(Q,Q+2,\ldots,Q+2(P-1)\). They all have \(m=L+D+10\), because \(2P<2^{L+D+8}\). For sufficiently large \(n\), \(m\le2L\), \(768NL\le Q\le3072NL\), and \(Q+2P\le8192mU\). These imply both required band bounds. The integers and the two interval endpoints have \(O(n\log(n+2))\) bits. The complete factorization of \(N\) is public.

For a candidate \(q\), let \(h_i={\bf1}_{p_i\nmid q}\), including \(h_0\). The \(P\) consecutive values of \(q/2\) give every residue modulo \(P\). By the Chinese remainder theorem, setting each local residue of \(q/2\) to zero or one realizes every Boolean vector. In particular \(h_0=1\) can accompany any coloring \(h_1,\ldots,h_n\).

For each vertex use \(c=p_0p_i,\ a_c=\deg(i)\). For each edge \(ij\) use \(c=p_0p_ip_j,\ a_c=-2\). All these \(c\)'s are distinct and coprime to \(N\). Take \(Y=\max c\), \(H=\max(1,\max_c |a_c|c^2)\), and
\[
               w_c=a_c\mu(c)c^2/H .
\]
At every other denominator take weight zero. The Möbius sign is \(+1\) on vertices and \(-1\) on edges, so these weights are nonnegative. Both \(H\) and \(Y\) are polynomial in \(n\); every listed \(c=d(c)\) lies below \(\sqrt{q/m}\) for all sufficiently large \(n\). The remaining gcd gate gives the exact identity
\[
 \sum_{c:\ (c,q)=1}a_c
  =h_0\left(\sum_i\deg(i)h_i-2\sum_{ij\in E}h_i h_j\right)
  =h_0\,{\rm cut}(h).
 \tag{1}
\]
An entry with \(h_0=0\) has score zero since the common prime \(p_0\) excludes every supported row.

## The polar scale and its variation

Write \(G(s)=e^{-s^2/(2W^2)}\), \(e(x)=\exp(2\pi ix)\), and \(\xi=N/q\). For a squarefree listed \(c\), the normalized \(j=0\) Ramanujan term of its full row is exactly
\[
 \mu(c)\,[A(q)+B(q)/c^2],\quad
 A(q)=\frac{e^{2\pi V\xi}}{24q\sqrt U}
 \int_\mathbb R G(s)\left(1-\frac{6iq}{\pi(s+iV)}\right)e(-\xi s)\,ds ,
\]
\[
 B(q)=\frac{q e^{2\pi V\xi}}{24\sqrt U V^2}
 \int_\mathbb R G(s)(1-is/V)^{-2} e(-\xi s)\,ds .                  \tag{2}
\]
The sign in \(B\) follows from \(-1/(s+iV)^2=V^{-2}(1-is/V)^{-2}\). These are the central terms of the actual odd-address Poisson formula. The polar split uses \(c_c(N)=\mu(c)\). [Gaussian Poisson formula and normalization](gaussian-cusp-rows-with-prime-square-denominators.md#poisson-summation-on-the-odd-numerators)

Uniformly for real \(q\in[Q,Q+2P]\), one has \(|A(q)|\ll1/\sqrt{Um}\). Indeed \(e^{2\pi V\xi}=O(1)\), \(|s+iV|\ge V\) and \(\int G=\sqrt{2\pi}W\). For real \(x\), \(|(1-ix)^{-2}|\le1\) and \(|(1-ix)^{-2}-1|\le2|x|\) by integration of its derivative. The integral in \(B\) thus differs from \(\sqrt{2\pi}W\) in magnitude of the error by at most
\[
 (2/V+2\pi\xi)\int_\mathbb R |s|G(s)\,ds=O(W^2/m)=O(1).
\]
Consequently \(\Re B(Q)\asymp\sqrt{U/m}>0\) for large \(n\). Differentiating the real-\(q\) integral gives \(|q B'(q)|\ll\sqrt{U/m}\). The derivative of the prefactor with respect to \(\log q\) multiplies it by \(1-2\pi V\xi=O(1)\), and that of \(e(-\xi s)\) inserts \(2\pi i\xi s\), whose absolute integral against \(G\) is \(O(\xi W^2)\). The common Gaussian majorant justifies differentiation. It follows that \(|B(q)-B(Q)|/\Re B(Q)\ll P/Q\) over the supplied interval.

The other terms of the full rows are uniformly small. With \(X=\sqrt{q/m}\), the normalized remainder at each supported squarefree \(c\) is bounded by
\[
 C\frac{X}{\sqrt m\,c}\exp(-\kappa X^2/c^2)+Cq^{-8}.
\]
This includes the central positive modes, all other aliases, and the Gaussian tails. Here \(X^2\asymp N\), while \(c\le Y=\operatorname{poly}(n)\) and \(N>P^8\) grows at least exponentially in \(n\). Summing over the polynomial list with \(w_c\le1\) leaves an absolute \(o(1)\) error uniformly in \(q\). [Complete-row remainder estimate (2)](sampling-full-gaussian-cusp-rows-with-small-first-power-part.md#a-bound-on-a-single-samples-row)

## Recovering the discrete optimum

Let \(G_0=\Re B(Q)/H\); this positive real tends to infinity. Substituting the rational weights into (2) and using (1) gives
\[
 \left|\frac{\Re F_{\rm cop}(q)}{G_0}-h_0{\rm cut}(h)\right|
 \ll |E|\frac P Q+
      \frac{\sum_c |a_c|c^2}{U}+o(1)/G_0 .
\]
The right side tends uniformly to zero. The middle term follows from \(|A(q)|/\Re B(Q)\ll1/U\); both its numerator and \(|E|\) are polynomial in \(n\). In particular the error is at most \(1/8\) for all sufficiently large graphs. For an integer maximum cut \(k_{\max}\ge1\), some candidate with \(h_0=1\) attains scaled score at least \(k_{\max}-1/8\). Any candidate with \(h_0{\rm cut}(h)\le k_{\max}-1\) has scaled score at most \(k_{\max}-7/8\). The gap in the original score exceeds \(1/4\). Therefore every \(1/4\)-optimal returned candidate decodes a maximum cut by the \(n\) divisibility tests. The real number \(G_0\) is used only to prove the gap. Bounded small graph sizes can be solved by exhaustive search.

Given a decision threshold \(k\), verify directly that the decoded cut crosses at least \(k\) edges before accepting. A NO instance always rejects; a YES instance accepts on a successful optimizer call. An expected-polynomial optimizer with success probability at least \(3/4\) can be stopped after eight times its polynomial expected-work bound; Markov's inequality leaves acceptance probability above \(1/2\). Independent repetition handles any fixed positive success probability with the corresponding fixed timeout. The implication concerns candidate-returning optimization with the specified gcd gate. It supplies neither a corresponding reduction for the polar-subtracted score nor an obstruction to factoring. [Garey, Johnson and Stockmeyer, *Some simplified NP-complete graph problems*](https://doi.org/10.1016/0304-3975(76)90059-1)
