# Projected heat traces and correlated divisor modes

This note identifies an exact bridge between an arithmetic heat projection and the all-divisor coefficient in [correlated Gaussian modes](correlated-gaussian-modes-over-divisors.md). It then records a conditional single-child divisor-sum recurrence from [complete inverse-class packets](complete-inverse-class-packets-and-cusp-cylinder-contrasts.md). The finite normalized coefficient supplier is already proved; the full weighted trace and the coarse packet needed by the recurrence remain unacquired. No new all-input factoring algorithm or external source assumption is made.

## The exact projected trace

Let \(J>1\) be a supplied fully factored odd integer, \(N\) an integer, and \(\operatorname{Re}w>0\). Write
\[
 T_{J,N}(w)=\sum_{\substack{n\ge1\\n\equiv N\ (J)}}\sigma(n)e^{-wn}
 =\sum_{\substack{x,y\ge1\\xy\equiv N\ (J)}}x e^{-wxy},
 \qquad A(\tau)=\sum_{n\ge1}\sigma(n)e^{2\pi in\tau}.
\]
Use \(e_J(t)=e^{2\pi it/J}\), \(\mathrm{Kl}_c(A,B)=\sum_{a\bmod c}^{*}e_c(Aa+B a^{-1})\), and \(\mathrm{Kl}_1=1\). The all-divisor coefficient of the linked source is
\[
 \mathcal C_{J,B}(N)=
 \sum_{\substack{d\mid J\\d^2\mid B}}
 d^2\sigma(B/d^2)\mathrm{Kl}_{J/d}(N,B/d^2),\qquad B\ge1.
 \tag{1}
\]
Then
\[
 \boxed{\displaystyle
 J T_{J,N}(w)=E_J(N,w)
 -{4\pi^2\over J^2w^2}\sum_{B\ge1}
 \mathcal C_{J,B}(N)\exp\!\left[-{4\pi^2B\over J^2w}\right],}
 \tag{2}
\]
where
\[
 E_J(N,w)=\sum_{c\mid J}c_c(N)
 \left({1\over24}-{1\over2w}+{\pi^2\over6c^2w^2}\right)
 \tag{3}
\]
and \(c_c(N)\) is the Ramanujan sum. In particular, if \(\gcd(N,J)=1\),
\[
 E_J(N,w)={\pi^2\over6w^2}\prod_{p\mid J}(1-p^{-2}).
 \tag{4}
\]

To prove (2), start with the full additive projection
\(JT_{J,N}(w)=\sum_{a\bmod J}e_J(-Na)A(a/J+iw/(2\pi))\).
Split the addresses by \(c=J/\gcd(a,J)\). The class \(a=0\) has \(c=1\) and is retained. On the unit addresses modulo \(c\), the reduced-cusp Eisenstein formula gives the elementary term in (3) and
\[
 -{4\pi^2\over c^2w^2}\sum_{n\ge1}
 \sigma(n)\mathrm{Kl}_c(-N,-n)e^{-4\pi^2n/(c^2w)}.
\]
Simultaneous negation preserves the complete Kloosterman sum. Put \(d=J/c\) and \(B=d^2n\). The prefactor contributes \(d^2/J^2\), giving exactly (1)--(2), with no discarded conductor. The classical formula for positive real \(w\) extends to \(\operatorname{Re}w>0\) by holomorphy. For convergence, \(|\mathrm{Kl}_{J/d}|\le J/d\) and \(\sigma(n)\le n^2\) give \(|\mathcal C_{J,B}(N)|\le2JB^2\); also \(\operatorname{Re}(1/w)>0\). Thus the reindexing is absolutely convergent.

The elementary sum has a short exact product description:
\[
 E_J=J\mathbf1_{J\mid N}\left({1\over24}-{1\over2w}\right)
 +{\pi^2\over6w^2}
 \prod_{p^e\parallel J}\left(\sum_{f=0}^{e}{c_{p^f}(N)\over p^{2f}}\right).
 \tag{5}
\]
This uses \(\sum_{c\mid J}c_c(N)=J\mathbf1_{J\mid N}\); when \(N\) is a unit, each local bracket is \(1-p^{-2}\). The product takes only \(O(\log J)\) local levels. For a rational complex \(w\), its absolute numerical precision costs polynomial work in the written data and requested bits.

The linked local product also acquires \(\widetilde{\mathcal C}_{J,B}=\mathcal C_{J,B}/\sigma(B)\) for a positive binary \(B\), without factoring \(B\). Its cost is polynomial in the written lengths, requested bits, and the **numerical maximum prime base** of \(J\). The unknown factor \(\sigma(B_0)\), where \(B_0\) is the part of \(B\) coprime to \(J\), cancels in that normalized formula. An unnormalized coefficient additionally needs that divisor value or another supplied way to obtain it. These are algebraic/local parts of the published source, independent of its Gaussian size hypotheses.

Consequently the unacquired operation in (2) is precisely
\(\sum_B\sigma(B)\widetilde{\mathcal C}_{J,B}(N)e^{-4\pi^2B/(J^2w)}\).
Finite normalized readings do not supply these weights or the whole trace. Known CRT factorization describes \(xy\equiv N\pmod J\); it does not sum the displayed operand heat mass. Direct truncation retains a numerical inverse-heat inventory when \(\operatorname{Re}(4\pi^2/(J^2w))\) is small. Formula (2) is an exact bridge, not an evaluation theorem for that aggregate.

## A conditional single-child calibration

Let \(N>1\) with \(3\nmid N\), let \(M=9^h\) be the first power of nine strictly exceeding \(N\), and set
\[
 H=3^h,\quad D=M/3,\quad q=2M,\quad
 m=\lceil\log_2q\rceil,\quad V=8m,\quad
 z={4\pi\over MV},\quad \theta={\pi V\over M}.
\]
Thus \(N<M\le9N\), and \(m=O(\log N)\). The finitely small inputs may be handled directly; take \(m\ge12\) for the source comparison. Only the exact packet identity is used here: its small-packet bound required \(N\le M/(32m)\), which is **not** assumed in this section.

Let \(\mathcal P_1^{(3)},\mathcal P_2^{(3)}\) be the actual packets of the linked packet theorem at the above \(z\). Put
\[
 \omega=e^{2\pi i/3},\quad
 w_1={1\over1-\omega},\quad w_2={-\omega\over1-\omega},\qquad
 \mathcal R_N=w_1\mathcal P_1^{(3)}+w_2\mathcal P_2^{(3)}.
\]
\[
 a_j=w_1\omega^j+w_2\omega^{2j}
 =\begin{cases}1&j\equiv0\ (3),\\-1&j\equiv1\ (3),\\0&j\equiv2\ (3).\end{cases}
\]
The weights have bounded modulus and fixed algebraic degree. The packets and weights are conjugate in pairs at real \(z\), so \(\mathcal R_N\) is real. Their exact alias formula gives
\[
 -{12e^{\theta N}\over MV^2}\mathcal R_N
 =\sigma(N)-\mathbf1_{N>2D}e^{2D\theta}\sigma(N-2D)+E_+,
 \quad E_+=\sum_{j\ge1}a_j\sigma(N+jD)e^{-\theta Dj}.
 \tag{6}
\]
Indeed \(N<3D\) permits only \(j=-1,-2\) below zero: the filter kills \(-1\), and its value at \(-2\) is \(-1\). When present, the sole child satisfies \(0<N-2D<N/3\).

The positive-index tail is signed. With \(r=e^{-\theta D}=e^{-8\pi m/3}\), \(N+jD\le4jD\) for \(j\ge1\) gives
\[
 |E_+|\le16D^2{r(1+r)\over(1-r)^3}
 \le {32M^2\over9}e^{-8m}<1/32.
 \tag{7}
\]
For the final bound use \(M\le2^m\), \(e^{-8m}\le2^{-11m}\), and \(32/9<4\). Therefore a supplied approximation to \(\mathcal R_N\) with raw absolute error \(2^{-64m}\), and an exact value of the child divisor sum, suffice to round
\[
 -{12e^{\theta N}\over MV^2}\widehat{\mathcal R}_N
 +\mathbf1_{N>2D}e^{2\pi V/3}\sigma(N-2D)
 \tag{8}
\]
to \(\sigma(N)\).

All normalization and arithmetic guards are \(O(m)\) bits. In particular \(\theta N<8\pi m\) and \(12e^{\theta N}/(MV^2)<2^{48m}\), so the raw oracle error contributes at most \(2^{-16m}\). The inverse-table bound, with \(0<z<1\), gives \(|\mathcal R_N|\le16M/z^3=O(M^4V^3)\). Also \(\sigma(N-2D)\le M^2\), and \(e^{2\pi V/3}\) has \(O(m)\) magnitude bits. Standard certified evaluation of the fixed algebraic weights, \(\pi\), and exponentials therefore makes the remaining arithmetic error at most \(1/32\) in polynomial bit work. Together with (7), the total is strictly below \(1/2\).

Put \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). If the coarse reading \(\mathcal R_N\) were acquired in \(\exp(O(Q_N))\) bit work, (8) would give a single-child divisor-sum recursion of depth \(O(\log N)\); that depth preserves the same asymptotic cost. This conditional recursion does not acquire that reading. Its named missing operation is the coarse trace
\[
 \mathcal R_N=
 \sum_{a\in(\mathbb Z/H\mathbb Z)^\times}
 w_{a\bmod3}\,\mathcal P_a^{(H)}.
 \tag{9}
\]
One paid singleton does not supply this sum or its missing child contrasts. Equivalently, exact packet inversion gives
\[
 \mathcal P_a^{(3)}(z)=
 -{4\pi^2\over3Mz^2}e_M(-Na)
 T_{D,N}\!\left(\theta-{2\pi ia\over M}\right).
 \tag{10}
\]
The factored-modulus bridge (2) applies to these two projected heats, but still demands its entire \(\sigma(B)\)-weighted correlated-mode aggregate. Neither the local coefficient product, root-of-unity filter, nor the conditional recursion silently supplies that final operation.
