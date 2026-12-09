# Correlated Gaussian modes over divisors

A genuine correlated family of nonconstant cusp modes has a common analytic kernel and a factored arithmetic coefficient. Its divisor inventory can be removed. The all-divisor local formula and the plain-binary normalization below extend the earlier unitary-divisor observation, with companion credit. The local finite-character operation is the [small-base complete Kloosterman evaluator](full-gaussian-cusp-rows-at-factored-small-base-moduli.md). We do not invoke its full Gaussian-row theorem outside its denominator range.

Let \(q\) be a positive even integer, \(m=\lceil\log_2q\rceil\ge12\), and \(N\) an integer with \(0<N\le q/(64m)\). Take \(8m\le V\le16m\), and \(W=8\sqrt m\). Take \(V\) rational or \(2\pi m/\log2\). Write
\[
 e(z)=\exp(2\pi iz),\quad t=2\pi V/q,\quad
 A(\tau)=\sum_{n\ge1}\sigma_1(n)e(n\tau).
\]
Supply odd \(M\ge1\) coprime to \(q\), its complete prime-power factorization, and a bound \(P\ge2\) on its prime bases. Supply also a positive **binary integer** \(B\). No factorization of \(B\) or \(q\) is assumed for the normalized source.

For every \(d\mid M\) with \(d^2\mid B\), set
\[
 c=M/d,\qquad \ell=B/d^2\ge1.
 \tag{1}
\]
For \(h\bmod c\) a unit and \(a\) odd, put \(s=a-qh/c\). The unnormalized analytic contribution is
\[
 \begin{aligned}
 \mathcal Z_{M,B}
 =\sum_{\substack{d\mid M\\d^2\mid B}}
  \sum_{h\bmod c}^{*}\sum_{\substack{a\in\mathbb Z\\a\ \mathrm{odd}}}
 &e(-Na/q)e^{-s^2/(2W^2)}
       \sigma_1(\ell)e(-\ell\bar h/c)\\
 &{}\times\frac{q^2}{c^2(s+iV)^2}
       e\!\left(-\frac{\ell q}{c^2(s+iV)}\right).
 \end{aligned}
 \tag{2}
\]
At \(c=1\) the residue sum has its single trivial term and the finite character is one. Each term is the actual \(\ell\)-th nonconstant modular term of \(A((a+iV)/q)\), with its original projector and Gaussian. These are analytic row contributions with their stated multiplicities, not a unique-owner partition. There is no assumption \(c\le\sqrt{q/m}\).

**Finite source.** For every integer \(b\ge0\), the normalized value
\[
 \widetilde{\mathcal Z}_{M,B}=\mathcal Z_{M,B}/\sigma_1(B)
 \tag{3}
\]
is computable to certified absolute error \(2^{-b}\) in deterministic work polynomial in \(m,b+1,\log(M+1),\log(B+1),P\) and the written input lengths. This computation does not acquire or divide by a separately evaluated \(\sigma_1(B)\). To obtain the unnormalized value, it suffices additionally to supply \(\sigma_1(B_0)\), where \(B_0\) is the part of \(B\) coprime to \(M\); a complete factorization of \(B\) is one sufficient input. No denominator or numerical mode list is enumerated. Restricting to unitary divisors \(d\parallel M\), meaning \(\gcd(d,M/d)=1\), has the same contract; denote that version by a superscript \({\rm u}\).

## Common kernel and the all-divisor product

Put \(\Lambda=Bq/M^2>0\), and define
\[
 H_B(s)=\frac{e^{-s^2/(2W^2)}}{(s+iV)^2}
             e\!\left(-\frac{\Lambda}{s+iV}\right),\qquad
 \widehat H_B(v)=\int_{\mathbb R}H_B(s)e(-vs)\,ds.
 \tag{4}
\]
The equalities \(\ell q/c^2=Bq/M^2\) and \(q^2/c^2=q^2d^2/M^2\) make this kernel common. With
\(\mathrm{Kl}_c(A,D)=\sum_{x\bmod c}^{*}e((Ax+D\bar x)/c)\) and \(\mathrm{Kl}_1=1\), odd-grid Poisson summation gives
\[
 \mathcal Z_{M,B}
 =\frac{q^2}{2M^2}\sum_{j\in\mathbb Z}(-1)^j
       \mathcal C_{M,B}(n_j)\widehat H_B(v_j),
 \quad n_j=N+jq/2,\quad v_j=N/q+j/2,
 \tag{5}
\]
where
\[
 \mathcal C_{M,B}(A)=
 \sum_{\substack{d\mid M\\d^2\mid B}}
 d^2\sigma_1(B/d^2)\mathrm{Kl}_{M/d}(A,B/d^2).
 \tag{6}
\]
The sign is the odd-grid sign. Combining the projector and grid translation gives the first character argument \(-n_j\); simultaneous negation of both arguments yields the displayed convention. The alias sum over \(j\) remains part of the operation.

Write
\[
 M=\prod_p p^{e_p},\qquad
 B=B_0\prod_{p\mid M}p^{\beta_p},\quad \gcd(B_0,M)=1,\qquad
 u_p=(M/p^{e_p})^{-1}\pmod{p^{e_p}}.
\]
The exact coefficient product is
\[
 \boxed{\displaystyle
 \mathcal C_{M,B}(A)=\sigma_1(B_0)
 \prod_{p^e\parallel M}
 \left[
 \sum_{k=0}^{\min(e,\lfloor\beta/2\rfloor)}
 p^{2k}\sigma_1(p^{\beta-2k})
 \mathrm{Kl}_{p^{e-k}}
       \bigl(Au_p,(B/p^{2k})u_p\bigr)
 \right].}
 \tag{7}
\]
The unitary restriction uses only the eligible \(k\in\{0,e\}\) in each bracket.

For the proof, fix \(d=p^kD\), with \(p\nmid D\), and \(c=M/d\). At the retained factor \(p^{e-k}\) of \(c\), the CRT inverse of its complement is \(D u_p\) modulo \(p^{e-k}\). The two local arguments of the original Kloosterman sum are therefore
\[
 A D u_p,\qquad (B/p^{2k})D^{-1}u_p .
\]
The substitution \(x=D^{-1}z\) leaves
\(Au_p,(B/p^{2k})u_p\). Thus every other prime's choice has disappeared from this local sum. The weight \(d^2\sigma_1(B/d^2)\) factors as the local weights in (7), times \(\sigma_1(B_0)\). Distributing the product proves the formula. The total number of local levels is at most \(\sum_{p^e\parallel M}(e+1)=O(1+\log M)\), not the number of divisors.

When all local exponents are removed, \(c=1\); this occurs exactly if \(M^2\mid B\), and its contribution is \(M^2\sigma_1(B/M^2)\), as in (6). At \(M=1\) the empty product is \(\sigma_1(B)\). These conventions also cover the unitary restriction.

## Normalization without factoring \(B\)

The valuations \(\beta_p\) are obtained by division by the known primes of \(M\). No factorization of \(B_0\) is required. Since
\(\sigma_1(B)=\sigma_1(B_0)\prod_{p\mid M}\sigma_1(p^{\beta_p})\), dividing (7) formally by \(\sigma_1(B)\) cancels its unknown factor:
\[
 \boxed{\displaystyle
 \widetilde{\mathcal C}_{M,B}(A)=
 \prod_{p^e\parallel M}
 \left[
 \sum_{k=0}^{\min(e,\lfloor\beta/2\rfloor)}
 \frac{p^{2k}\sigma_1(p^{\beta-2k})}{\sigma_1(p^\beta)}
 \mathrm{Kl}_{p^{e-k}}
       \bigl(Au_p,(B/p^{2k})u_p\bigr)
 \right].}
 \tag{8}
\]
All displayed ratios are exact rationals of polynomial bit length. They are at most one, because their numerator is a terminal segment of
\(1+p+\cdots+p^\beta\). Thus each normalized local bracket has magnitude at most
\[
 \sum_{k\ge0}p^{e-k}\le\tfrac32p^e.
\]
Using the exact integer normalizer \(2p^e\) for each bracket and telescoping the product prices absolute cancellation with guard bits \(O(\log M)\) plus the requested bits: the product of these normalizers is \(2^{\omega(M)}M\le M^2\). The local complete sums are paid by the linked source, including common valuations, exponent-one enumeration at numerical cost \(O(p)\), and at most two or \(2p\) stationary labels at larger even or odd exponents. Their arguments are reduced modulo their prime powers. The total local-level inventory is polynomial.

The exact normalized expansion also has the useful uniform bound
\[
 \begin{aligned}
 \sum_{\substack{d\mid M\\d^2\mid B}}
 \frac{d^2\sigma_1(B/d^2)}{\sigma_1(B)}
       |\mathrm{Kl}_{M/d}(A,B/d^2)|
 &\le\sum_{d\mid M}M/d\\
 &\le M(1+\log M).
 \end{aligned}
 \tag{9}
\]
It applies to every integer \(A\), including negative or zero aliases. No relative precision for a cancelling sum is asserted.

If \(\sigma_1(B_0)\) is supplied, all geometric-series factors at known primes give \(\sigma_1(B)\) exactly, and one multiplies the normalized answer with \(O(\log B)\) additional accuracy bits. A full factorization of \(B\) supplies this input in polynomial bit work. For an unnormalized direct majorant one may also use
\[
 \sum_{\substack{d\mid M\\d^2\mid B}}
 d^2\sigma_1(B/d^2)|\mathrm{Kl}_{M/d}(A,B/d^2)|
 \le MB^2\sum_{d\ge1}d^{-3}<2MB^2.
 \tag{10}
\]

## Finite analytic invoice

On \(|\operatorname{Im}s|\le V/2\), writing \(s=x+i y_0\), the inverse exponential in (4) has modulus
\[
 \exp\!\left[-\frac{2\pi\Lambda(V+y_0)}
                       {x^2+(V+y_0)^2}\right]\le1.
\]
Gaussian decay allows a Fourier-contour shift by
\(-\operatorname{sign}(v)iV/2\), without crossing the pole. Consequently
\[
 |\widehat H_B(v)|
 \le C W V^{-2}\exp[V^2/(8W^2)-\pi V|v|].
 \tag{11}
\]
At \(v=0\) the real line gives the same bound. This upper bound is independent of the numerical \(B,M,\Lambda\).

Put \(S=b+m+\log(M+1)+10\) for the normalized source. For the unnormalized source, increase \(S\) by \(2\log(B+1)\). Bounds (9)--(11), the prefactor in (5), and \(V^2/(8W^2)\le m/2\) give a finite alias cutoff
\[
 |j|\le J=O(1+S/m).
\]
The real bound \(|H_B(s)|\le V^{-2}e^{-s^2/(2W^2)}\) then permits
\[
 |s|\le T=O\!\left(W\sqrt{S+\log(J+2)}\right).
 \tag{12}
\]
Choose the absolute constants to allocate at most \(2^{-b-3}\) to each tail, including all retained coefficients and the prefactor. The alias series is absolutely convergent after each analytic row is formed, so the finite divisor sum can be interchanged with it.

There is no inner mode sum or numerical mode truncation. On real panels of length at most \(1/4\), fixed enlarged disks stay above the pole and keep the inverse exponential bounded by one. The Gaussian/rational factors are polynomially bounded, and the Fourier exponential grows by at most \(e^{O(1+J)}\) on these disks. Real-node polynomial interpolation followed by polynomial integration therefore evaluates each retained \(\widehat H_B(v_j)\) in polynomial degree and bit precision. The rational \(\Lambda\) has \(O(\log B+\log M+m)\) bits. At real nodes, binary phase reduction or certified underflow handles a large \(\Lambda\); it introduces no numerical-\(B\) panel inventory. Dividing the remaining error among the polynomially many local levels, aliases and quadrature calls proves the finite source. The optional native factor \(2e^{tN}/q\) is also paid, since \(e^{tN}\le e^{\pi/2}\).

This contracts genuine modes \(\ell(M/c)^2=B\), across all eligible divisors, or their unitary restriction. It does not acquire a hard ownership mask or the full sum over \(B\). In particular the normalized source does not supply the \(\sigma_1(B)\)-weighted aggregate of its outputs.

## A receiver for the missing full-mode aggregate

A companion periodization observation makes the missing all-\(B\) operation concrete. Here take \(q=2^m\), \(m\ge12\), \(N\) odd with the standing size guard, and choose the power \(M=3^e\) in \([q,3q)\). This \(M\) has known factorization and is coprime to \(q\). Define the **full** Gaussian row \(Z_c\) by (1) of the linked Gaussian source, with \(A((a+iV)/q)\) itself, rather than a selected transformed mode. Write \(G(s)=e^{-s^2/(2W^2)}\) and
\[
 B_c(s)=\frac1{24}\left(1-\frac{q^2}{c^2(s+iV)^2}
                         -\frac{6iq}{\pi(s+iV)}\right)
\]
for its elementary modular term.

For \(c=M\), periodicity of the projector and \(A\) folds the odd grid exactly:
\[
 Z_M=\sum_{\substack{1\le a<q\\a\ \mathrm{odd}}}
 e(-Na/q)A((a+iV)/q)\,J_M(a),\qquad
 J_M(a)=\sum_{\substack{k\in\mathbb Z\\3\nmid k}}
        \exp[-(a-qk/M)^2/(2W^2)].
 \tag{13}
\]
Put \(\delta=q/M\) and
\(C_0=(2/(3\delta))\sqrt{2\pi}\,W\). Gaussian Poisson summation on the grids of step \(\delta\) and \(3\delta\) gives, with
\(\kappa=2\pi^2W^2/(9\delta^2)>140m\),
\[
 \frac{J_M(a)}{C_0}-1
 =\frac32\sum_{r\ne0}e^{-9\kappa r^2}e(ra/\delta)
  -\frac12\sum_{r\ne0}e^{-\kappa r^2}e(ra/(3\delta)).
\]
Thus the relative error is at most \(2e^{-\kappa}<e^{-130m}\), uniformly in \(a\).

The ordinary native odd-grid identity, requiring only even \(q>2N\), is
\[
 \frac{2e^{tN}}q
 \sum_{\substack{1\le a<q\\a\ \mathrm{odd}}}
 e(-Na/q)A((a+iV)/q)
 =\sum_{j\ge0}(-1)^j\sigma_1(N+jq/2)e^{-\pi Vj}.
 \tag{14}
\]
The alias tail is at most \(4q^2e^{-8\pi m}\). Moreover
\(\sup_{x\in\mathbb R}|A(x+iV/q)|
 \le q^3/m^3\), by \(\sigma_1(n)\le n^2\) and the geometric-series bound. Since \(e^{tN}<5\), (13)--(14) show
\[
 \left|\frac{2e^{tN}}{qC_0}Z_M-\sigma_1(N)\right|
 \le 5q^3m^{-3}e^{-130m}+4q^2e^{-8\pi m}<1/64.
 \tag{15}
\]
Therefore a raw approximation to this single full row with error at most \(qW/4096\), together with polynomial-bit evaluation of the normalizing scale, recovers \(\sigma_1(N)\) by nearest-integer rounding. The normalized oracle error is below \(1/128\), since \(C_0\ge(2/3)\sqrt{2\pi}W\). Scale precision also costs only \(O(m)\) guard bits: (13) bounds \(|Z_M|\) by \(40q^4\), which suffices. This is a receiver, not a supplied full-row algorithm. The large denominator \(M\ge q\) is outside the earlier efficient full-row range \(c\le\sqrt{q/m}\).

To express the receiver using the present modes, use the **unitary** restriction. Its only denominators are \(1,M\), and exact reindexing gives
\[
 \sum_{B\ge1}\mathcal Z^{\rm u}_{M,B}
       =Z_M^{+}+Z_1^{+}.
 \tag{16}
\]
The superscript \(+\) denotes the full nonconstant modular part of that row. For each fixed \(c\in\{1,M\}\) the entire mode series is absolutely summable on the physical Gaussian grid: with
\(h_c(s)=qV/[c^2(s^2+V^2)]>0\), its absolute mode sum is bounded by
\(C(1+h_c(s)^{-1})^3\), times the Gaussian and rational prefactor. This is Gaussian decay times a polynomial in \(s\). Thus (16) is an absolutely convergent mathematical identity; it is not a finite complexity estimate for the left side.

The correction operations are paid. The full row \(Z_1\) lies in the published efficient Gaussian range. The polar rows \(Z_1^{\rm pol}\) and \(Z_M^{\rm pol}\) are independently acquired by the short alias formula with exact Ramanujan coefficients and the analytic function \(G(s)B_c(s)\); their strip bounds require no transformed mode truncation, and here \(\log M=O(m)\). Hence
\[
 Z_M=\sum_{B\ge1}\mathcal Z^{\rm u}_{M,B}
             -Z_1+Z_1^{\rm pol}+Z_M^{\rm pol}.
 \tag{17}
\]
An all-\(B\) contraction to raw accuracy \(qW/16384\), with each of the three corrections to the same accuracy, would give the tolerance in (15). If only normalized finite-mode readings are used, this is the aggregate
\(\sum_B\sigma_1(B)\widetilde{\mathcal Z}^{\rm u}_{M,B}\), not their unweighted sum. The finite source does not acquire it.

For contrast, the companion also noted exact dyadic periodizations **outside the odd-\(M\) premise of the finite source**. At \(c=q\),
\(J_c(a)=C_q=\sum_{r\in\mathbb Z}G(2r)\) for every odd \(a\). At \(c=q/2\),
\(J_c(a)=C_{q/2}=\sum_{r\in\mathbb Z}G(4r+1)\); evenness of \(G\) equates the two odd residue classes. These constants are polynomially computable Gaussian sums and \(C_{q/2}\ge W/2\). Thus their full rows are exact multiples of the native reading in (14), and the same conservative raw tolerance \(qW/4096\) suffices. For odd \(N\) and \(q\ge8\), every alias \(n_j=N+jq/2\) is odd, so the Ramanujan multipliers of both dyadic polar rows vanish identically. None of these identities extends the finite correlated-mode theorem to a full row or supplies a hard-window or all-input factoring algorithm.
