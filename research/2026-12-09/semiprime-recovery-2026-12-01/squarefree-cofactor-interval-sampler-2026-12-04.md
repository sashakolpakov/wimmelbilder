# Exact sampling of square completions of smooth cofactors

Let \(X,H,S,B\) be positive integers, with \(S,B\ge2\). Put \(m=\operatorname{bitlength}(S)\) and \(h=\operatorname{bitlength}(m)\), and suppose
\[
  H\le X,\qquad H^2\ge256XS,\qquad m^4\le B,\qquad B^h\le S.
\]
There is an exact uniform sampler for the integers \(t\in(X,X+H]\) whose squarefree part \(s\) lies in \((S,2S]\) and is \(B\)-smooth. The sampler returns the prime list of \(s\) and the integer \(v\) in \(t=sv^2\). Its expected bit work is polynomial in \(\log X\). The factorization of \(v\) is outside the output specification.

## Squarefree smooth cofactors

Use the existing [exact tilted smooth-shell sampler](../wimmelbilder/notes/tilted-smooth-shell-source.md) with parameters \((S,B)\). It outputs each smooth integer in \((S,2S]\) with equal probability and with its factorization. Restart if any exponent exceeds one. This gives the exact squarefree law whenever the shell is nonempty. The following estimates price the restarts.

Write \(\Psi(x,B)\) and \(\Psi_{\rm sf}(x,B)\) for the cumulative smooth and squarefree smooth counts. For \(S\le x\le 2S\), let \(\alpha_x\) solve
\[
  \sum_{p\le B}\frac{\log p}{p^{\alpha_x}-1}=\log x.
\]
Uniformly for sufficiently large \(m\), \(2/3<\alpha_x<1\). The mean on the left at \(2/3\) is \(\gg B^{1/3}\), using the prime number theorem on \([B/2,B]\). This exceeds \(\log(2S)\) because \(B\ge m^4\). At one the mean is \(\log B+O(1)<\log S\) by the usual prime Mertens estimate and \(B^h\le S\).

Put \(f_B(a)=\prod_{p\le B}(1-p^{-2a})\). De la Bretèche and Tenenbaum give
\[
  \Psi_{\rm sf}(x,B)=\Psi(x,B)\{f_B(\alpha_x)+o(1)\}
\]
uniformly here, since the error in Corollary 2.6 is \(O(\log\log(2B)/\log B)\). The derivative of \(f_B\) is bounded uniformly for \(a\ge2/3\), by convergence of \(\sum_{j\ge2}(\log j)j^{-4/3}\) and the bound \(1-p^{-2a}\ge1-2^{-4/3}\). [De la Bretèche and Tenenbaum, Corollary 2.6, p. 7](https://tenenb.perso.math.cnrs.fr/PPP/PropStatFriables.pdf#page=7)

The negative derivative of the saddle mean at \(\alpha_x\) is
\[
  \sum_{p\le B}\frac{(\log p)^2p^{\alpha_x}}{(p^{\alpha_x}-1)^2}
  \ \ge\ (\log 2)\log x.
\]
Consequently \(|\alpha_{2S}-\alpha_S|\le1/\log S\). The two cumulative squarefree proportions differ by \(o(1)\), uniformly. The Hildebrand–Tenenbaum dilation formula gives \(\Psi(2S,B)/\Psi(S,B)=2^{\alpha_S}(1+o(1))\) because \(\log S/\log B\ge h\to\infty\). In particular the smooth shell count is a fixed positive fraction of \(\Psi(2S,B)\) eventually. Subtract the two cumulative formulas to obtain
\[
  \frac{\Psi_{\rm sf}(2S,B)-\Psi_{\rm sf}(S,B)}{\Psi(2S,B)-\Psi(S,B)}
   = f_B(\alpha_S)+o(1)\ \ge\ \frac{1}{2\zeta(4/3)}
\]
for all sufficiently large \(m\) in the stated range. The last inequality uses the full convergent Euler product at \(4/3\). [Hildebrand and Tenenbaum, Theorem 3](https://tenenb.perso.math.cnrs.fr/PPP/Psi%2B.pdf)

The feasible finite sizes also have nonempty squarefree support. The guards imply \(m>256\), since \(4(\log_2 m)^2\ge m\) on \([2,256]\), whereas \(4h\log_2 m<m\). Thus \(B>2^{32}\). Write \(\theta(B)=\sum_{p\le B}\log p\) and \(\psi(B)=\sum_{p^j\le B}\log p\). The central binomial coefficient at \(2\lfloor B/2\rfloor\) divides \(\operatorname{lcm}(1,\ldots,B)\), since its \(p\)-valuation is at most \(\lfloor\log_p B\rfloor\) by the factorial valuation formula. The largest-term bound for that coefficient and a count of the prime powers with \(j\ge2\) give
\[
  \theta(B)\ge (B-1)\log 2-\log(B+1)-\sqrt B(\log B)^2/\log 2
       >(B/2)\log 2>\log S.
\]
For the middle inequality one can use \((\log_2 B)^2/\sqrt B\le1/64\) when \(B\ge2^{32}\). The product of all primes through \(B\) therefore exceeds \(S\). Its divisors have consecutive ratios at most two. Indeed, start with the divisors \(1,2\), and when a new prime \(p\) is adjoined merge the old divisor list with its \(p\)-multiple. Both lists have the ratio bound, and the joining gap, if present, is at most two because Bertrand's postulate gives \(p<2p_{\rm prev}\le2\) times the old product. The first divisor above \(S\) is consequently at most \(2S\). This argument proves support without asking the sampler to list any prime base. The finitely many possible \((S,B)\) below the analytic threshold now have positive acceptance and their costs are absorbed into the same polynomial bound.

## Completion in the specified interval

For a returned cofactor \(s\), compute the integers
\[
  A_s=\left\lfloor\sqrt{\lfloor X/s\rfloor}\right\rfloor,
  \qquad D_s=\left\lfloor\sqrt{\lfloor (X+H)/s\rfloor}\right\rfloor,
  \qquad L_s=D_s-A_s.
\]
The compatible multipliers are precisely \(A_s+1,\ldots,D_s\). Put \(w=H/\sqrt{XS}\) for the proof and compute \(K=2+\lfloor\sqrt{\lfloor H^2/(XS)\rfloor}\rfloor\) by integer arithmetic. Before taking floors the width of the multiplier interval is
\[
  \frac{H}{\sqrt{s}(\sqrt{X+H}+\sqrt X)}\in[w/4,w/2].
\]
Thus \(L_s\) lies between \(w/4-1\) and \(w/2+1\). Since \(w\ge16\), we have \(w/8\le L_s\le K\) and \(L_s/K\ge1/16\).

Accept the cofactor with probability \(L_s/K\) using an exact uniform integer in \([1,K]\), then draw \(v\) uniformly among the \(L_s\) possibilities. On rejection restart with a fresh cofactor. If there are \(M\) eligible cofactors, every eligible pair \((s,v)\) has unconditional mass \(1/(MK)\) in one such trial. Unique factorization makes the representation with squarefree \(s\) unique. The retained \(t\) is therefore exactly uniform. The support size is between \(Mw/8\) and \(M(w/2+1)\). All new arithmetic is on \(O(\log X)\)-bit integers, and both rejection steps have the expected work just proved. The procedure needs no evaluation of the analytic formulas.

The construction addresses an ordinary integer interval. It supplies neither a modular condition on \(v\) or \(t\) nor an algebraic ideal-square statement. In particular, an explicit square multiplier in an integer value has no automatic implication for the valuations of an ideal above that value. The \(L_N[1/4]\) factoring objective remains open.
