# Contracting a compact cyclic family of cusp-mode intervals

A specified Fourier-weighted family of translated intervals can be contracted without enumerating its shifts or the low inverse residues. The common completed-row source is [Completed cusp-mode rows at supplied prime-square moduli](completed-cusp-mode-rows-at-prime-square-moduli.md). This result concerns a compact generator with explicit coefficients. It does not acquire one shifted window or an arbitrary interval list. The [exact-cutoff interval source](interval-cusp-mode-rows-at-prime-square-moduli.md) retains its numerical chart invoice.

Keep the completed-row hypotheses: \(q=2^m\), \(m\ge3\), \(0<N<q/2\) odd, \(0<\rho\le1\) rational, \(k=p^2\) for a supplied odd prime \(p>n\ge1\). Put \(P=2k\), and let \(g(c)\) and \(\chi(c)\) be that source's analytic weight and odd-unit character, with \(\chi(c)=0\) off odd units. In particular
\[
 g(c)=\frac{q^2}{(k+i\rho c)^2}
  \exp\left[-\frac{2\pi nq\rho}{k(k+i\rho c)}\right]
  e\left(\frac{Nc}{qk}\right),\qquad
 \chi(c)=e_k(-Nq^{-1}c-nqc^{-1})
\]
on odd units. The real-line bound \(|g(c)|\le q^2/(k^2+\rho^2c^2)\) will control the physical endpoints.

## Exact family and its contraction

The input supplies integers \(0\le a<b\le P\), \(C\ge2\), and an explicitly written Fourier list
\[
 \omega(t)=\sum_{\nu=1}^{d}\lambda_\nu e_P(r_\nu t),
 \qquad 0\le t<P,
 \tag{1}
\]
with rational-complex \(\lambda_\nu\) and binary integers \(r_\nu\). Reduce the latter modulo \(P\). Empty coefficient lists give zero. Set
\(A_\lambda=1+\sum_\nu(|\Re\lambda_\nu|+|\Im\lambda_\nu|)\).
The generated intervals and requested scalar are
\[
 I_{\ell,t}=[P\ell+t+a,P\ell+t+b),\quad -C\le\ell\le C,
 \qquad
 F_C=\frac1P\sum_{t=0}^{P-1}\omega(t)
       \sum_{\ell=-C}^{C}\sum_{c\in I_{\ell,t}\cap\mathbb Z}\chi(c)g(c).
 \tag{2}
\]
All endpoints are exact integers and all intervals are half-open. For each fixed \(t\), the intervals are disjoint, including when \(b-a=P\). Overlap between different shifts is the stated weighted multiplicity, not an ownership ambiguity. The input is the generator (1)--(2), whose description is polynomial in the bit lengths of its parameters and the written list size \(d\). If a different list of intervals or independent shift weights is supplied, its full written size is charged; no unprovided compression is assumed.

Let \(F_\infty\) denote (2) with \(\ell\in\mathbb Z\). Its series converges absolutely. Define
\[
 D_r=\sum_{c\in\mathbb Z}\chi(c)g(c)e_P(rc),\qquad
 B_r=\frac1P\sum_{u=a}^{b-1}e_P(-ru).
 \tag{3}
\]
Then the exact joint identity is
\[
 F_\infty=\sum_{\nu=1}^{d}\lambda_\nu B_{r_\nu}D_{r_\nu}.
 \tag{4}
\]
For any integer \(c\), membership in the infinite interval family at shift \(t\) is exactly \([c-t]_P\in[a,b)\). As \(t\) runs through a full period, substitute \(u=[c-t]_P\):
\[
 \frac1P\sum_{t=0}^{P-1}e_P(rt)
          {\bf1}_{[c-t]_P\in[a,b)}
       =e_P(rc)B_r.
\]
Absolute summability of \(g(c)\) justifies the exchange with the finite shift sum. This proves (4) without enumerating the \(P\) shifts.

## Every modulated completed row is paid

Put \(M_j=N+jq/2\). The same Fourier convention and Poisson calculation as in the completed-row source give
\[
 D_r=\frac{2\pi^2q}{\rho^2k^2}
  \sum_{j\ge0}(-1)^{j+r}M_j e^{-2\pi M_j/(q\rho)}
       \mathrm{Kl}_k\!\left(M_j-rq/2,n\right)
       \psi\!\left(\frac{4\pi^2nM_j}{k^2}\right).
 \tag{5}
\]
Indeed the finite Fourier coefficient of \(\chi(c)e_P(rc)\) at frequency \(h\) is the old coefficient at \(h+r\). The analytic transform of \(g\) still vanishes unless \(h=-j\), \(j\ge0\); hence its damping and radial argument retain the positive \(M_j\). The first Kloosterman label alone is shifted by \(-rq/2\), and the parity factor is \((-1)^{j+r}\). This also shows invariance under \(r\mapsto r+P\).

The first label in (5) may be negative or divisible by \(p\). The prime-square evaluator still applies: its roots satisfy \((M_j-rq/2)z^2\equiv n\pmod p\). There are no roots when the first label vanishes modulo \(p\), and otherwise zero or two. The signed label is reduced exactly modulo \(p^2\). Thus no numerical \(r\), \(p\), or \(P\) inventory is introduced. The alias tail is uniformly
\[
 C_0q^2\rho^{-2}(J+1)e^{-\pi J/\rho}
 \tag{6}
\]
after \(j<J\), independent of \(r\). Each \(D_r\) is therefore acquired to absolute error \(2^{-s}\) in expected polynomial bit work in \(s\) and the written input, with \(O(1+s/m)\) aliases at \(\rho=1/(16m)\). The only randomness is verified modular square-root extraction as in the cited source. The raw magnitude bound \(|D_r|\le C_1q^2\rho^{-2}\) follows from the same absolute coefficient estimate.

The geometric coefficient \(B_r\) also has a polynomial-bit evaluator and \(|B_r|\le1\). At \(r=0\pmod P\), it is exactly \((b-a)/P\). Otherwise use the finite geometric sum, or binary concatenation; the possible small denominator \(1-e_P(-r)\) costs only \(O(\log P)\) guard bits. These operations price (4), with the written \(d\) and \(\log A_\lambda\) in its precision and work.

## Finite physical endpoints and the complete invoice

The passage from (2) to (4) has a quantitative finite error. If \(|c|\le P(C-1)\), then for every \(0\le t<P\) the unique period index of \(c-t\), when its residue belongs to \([a,b)\), lies in \([-C,C]\). Thus the finite and infinite ownership rules agree there. Their normalized weighted difference at any other integer \(c\) is at most \(A_\lambda\), since \(|\omega(t)|\le A_\lambda\) and the outer factor is \(1/P\). Consequently
\[
 |F_C-F_\infty|
 \le A_\lambda\sum_{|c|>P(C-1)}\frac{q^2}{\rho^2c^2}
 \le\frac{4A_\lambda q^2}{\rho^2P(C-1)}.
 \tag{7}
\]
The last inequality uses \(P(C-1)\ge2\); discarding parity and unit restrictions only increases the bound.

For an accuracy integer \(b_{\rm out}\ge1\), a supplied \(C\) satisfying
\[
 C-1\ \ge\ \frac{2^{b_{\rm out}+6}A_\lambda q^2}{\rho^2P}
 \tag{8}
\]
makes the endpoint error less than \(2^{-b_{\rm out}-4}\). This is checked by rational arithmetic. Such a \(C\) has polynomial binary length; its numerical value and the \(P(2C+1)\) generated windows are not enumerated. If a prescribed \(C\) fails (8), formula (7) remains a certified error bound, but this argument does not assert the requested fine accuracy for that finite family.

Acquire the \(d\) needed \(D_r\)'s and geometric coefficients with \(b_{\rm out}+O(m+\lceil\log_2(1/\rho)\rceil+\log(d+2)+\log A_\lambda)\) guarded output bits, using the absolute bound following (6) for multiplication by approximate \(B_r\). Coefficient and phase-input guards are those of the completed-row theorem; exact rational \(\lambda_\nu\)'s add only their written bit lengths. Allocate less than \(2^{-b_{\rm out}-3}\) to this finite computation and the remaining budget to (7). This yields \(F_C\) within \(2^{-b_{\rm out}}\) in expected work polynomial in \(b_{\rm out}\), the complete generator description, and its written Fourier list size, independently of numerical \(p,P,C\).

This is a positive contraction of an explicitly generated family, not an individual-window oracle. Isolating one shift by a full inverse Fourier expansion would require its explicitly written frequencies and coefficient norm; the theorem does not silently supply that list. An arbitrary hard step in the shift address is likewise not assumed to have a short Fourier description. The common analytic weight and odd-unit mask are retained exactly, while the only approximation of interval ownership is the explicit far-endpoint budget (7). The result makes no assertion that a native cusp ellipse or its unique-owner mask is such a family, and does not license completion of the full transformed Fourier-mode series. Multiplication by an actual mode coefficient \(\sigma_1(n)\) remains separately charged.
