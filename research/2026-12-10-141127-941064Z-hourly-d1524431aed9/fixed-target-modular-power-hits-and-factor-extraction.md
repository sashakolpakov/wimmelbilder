# Fixed-target modular power hits and factor extraction

A sufficiently frequent global power match against targets fixed before a uniform Gaussian norm-one draw supplies an explicit order multiple. The targets may be inhomogeneous and no target logarithm is computed. The resulting factoring procedure uses the written exponents and a promised probability bound; it need not run the matching experiment or acquire any Gaussian primes. This is a reduction of a proposed source contract, not an acquisition of its probability promise.

## 1. Fixed equations and the probability contract

Let \(A>1\) be odd, and define
\[
 T_A=\{z\in(\mathbb Z/A\mathbb Z)[i]:z\bar z=1\},\qquad i^2=-1.
\]
Supply a positive binary integer \(E\), a list of nonzero signed binary integers \(j_1,\ldots,j_k\), and targets \(b_1,\ldots,b_k\in T_A\), with \(k\ge1\). All this data is fixed before drawing \(a\) uniformly from \(T_A\). Consider the event
\[
 \mathcal H=\{a^{E j_t}=b_t\text{ or }-b_t\text{ in }T_A
                    \text{ for some }1\le t\le k\}.             \tag{1}
\]
The sign in (1) is one global scalar sign. Allowing separate local signs would be a different event with a different counting factor. Negative exponents use the inverse \(\bar a\).

Assume a supplied positive rational \(\rho\le1\) satisfies
\[
                         \Pr(\mathcal H)\ge\rho.              \tag{2}
\]
Set
\[
 Z=E\prod_{t=1}^k|j_t|,\qquad
 B=\left\lceil\frac{2k}{\rho}\right\rceil,\qquad
                         M=Z B!.                             \tag{3}
\]
Then, for every prime divisor \(p\mid A\),
\[
                         p-\left(\frac{-1}{p}\right)\mid M.  \tag{4}
\]
Thus (2) gives a known multiple of all the residue-field norm-one group orders, rather than only a multiple at one unknown prime. Neither the prime divisors of \(A\) nor the targets' orders enter the computation of (3).

## 2. Local counting proves the multiple

For odd \(p\), the group \(T_p\) is cyclic of order
\[
                            n_p=p-\left(\frac{-1}{p}\right).
\]
In the split case it consists of \((u,u^{-1})\) in \(\mathbb F_p^\times\times\mathbb F_p^\times\); in the inert case it is the norm kernel in \(\mathbb F_{p^2}^\times\). Reduction of \(T_{p^e}\) onto \(T_p\) is surjective. For example a norm-one lift can be corrected one digit at a time: the next norm correction is the trace of its multiplicative correction, and the trace is surjective because two is invertible. CRT therefore makes the reductions of a uniform \(a\in T_A\) independent and uniform over \(T_p\), including when \(A\) is not squarefree.

A fixed power equation \(x^r=b\) in a cyclic group of order \(n\) has either zero solutions or exactly \(\gcd(r,n)\) solutions. Consequently each choice of \(t\) and global sign in (1) has probability at most
\[
 \prod_{p\mid A}\frac{\gcd(Ej_t,n_p)}{n_p}
 \ \le\ \prod_{p\mid A}\frac{\gcd(Z,n_p)}{n_p}.
\]
The inequality uses divisibility \(Ej_t\mid Z\), with signs ignored. Let
\[
                        I_p=\frac{n_p}{\gcd(Z,n_p)}.
\]
A union bound gives the exact useful estimate
\[
               \Pr(\mathcal H)\le\frac{2k}{\prod_{p\mid A}I_p}.
                                                                  \tag{5}
\]
From (2), every positive integer \(I_p\) is at most \(2k/\rho\), and hence divides \(B!\). Since \(\gcd(Z,n_p)\mid Z\), this proves (4). This proof does not infer that any one listed equation has high probability, and does not require independence between the listed equations.

## 3. Verified factoring from the written multiple

The multiple (4) gives a randomized factoring algorithm using polynomial work in \(\log A\) and the written bit length of \(M\). First apply primality and perfect-power tests. A prime can be returned; an exact power can be reduced recursively. Otherwise the current composite has at least two distinct prime divisors.

Uniform norm-one residues are acquired without factoring: draw a Gaussian residue \(u\) uniformly modulo the current integer, reject unless its norm is a unit, and return \(u/\bar u\). The ratio map onto the norm-one group is surjective for every odd prime power and has equal fibers. Its local surjectivity follows in the split case directly, and in the inert case from the norm-one identity followed by lifting; alternatively the two local candidates \(1+z\) and \(i(1-z)\) for a target \(z\) show that a unit fixed-line lift always exists. CRT is used to prove this assertion, not by the sampler. Unit rejection has expected polynomial cost: its acceptance probability is at least \((\varphi(A)/A)^2\ge(1+\log_2 A)^{-2}\). Any proper norm gcd encountered can also be returned immediately.

Write \(M=2^v m\) with \(m\) odd. For a uniform norm-one \(a\), test
\[
          \gcd(A,\operatorname{Re}(a^{m2^r}-1),
                         \operatorname{Im}(a^{m2^r}-1)),
                  \qquad 0\le r\le v.                       \tag{6}
\]
Fix one prime \(p\mid A\), and write \(n_p=2^s w\), \(w\) odd. Here \(s\ge1\) and \(s\le v\), while \(w\mid m\). At \(r=s-1\), the equality \(a^{m2^r}=1\) modulo \(p\) has probability exactly one half. For a distinct prime \(q\mid A\), its equality bit at that same step is independent, regardless of its own probability. The two bits therefore differ with probability exactly one half. When they differ, (6) is a proper divisor: it contains at least one of \(p,q\) and omits the other. This remains valid with repeated prime factors; full prime-power divisibility in (6) is unnecessary for a split.

Repeated draws thus split with expected at most two attempts. Recurse on the verified factors, reusing \(M\), since (4) still covers their prime divisors. Standard deterministic primality tests, integer root tests, Gaussian modular arithmetic and gcds complete the algorithm. There are only polynomially many recursive calls in \(\log A\).

The binary length of (3) is
\[
 O\!\left(\log(2E)+\sum_t\log(2+|j_t|)+B\log(2B)\right).  \tag{7}
\]
In particular, the factorial is charged at its numerical argument \(B\), not merely at \(\log B\). If the written data size, \(k\), and \(\rho^{-1}\) are \(\exp(O(Q_A))\), with
\(Q_A=(\log A)^{1/4}(\log\log A)^{3/4}\), all these costs remain \(\exp(O(Q_A))\). No assertion of (2) for every input has been made.

## 4. Completed-source bias and zero exponents

Suppose a source first makes a uniform draw and then completes with probability at least \(\alpha>0\), using any further randomness. If a useful completed output has probability at least \(\rho\) under the conditional completed law, and usefulness implies (1), then
\[
        \Pr(\mathcal H)\ge
        \Pr(\text{completion and useful})\ge\alpha\rho.
\]
Use \(B=\lceil2k/(\alpha\rho)\rceil\) in (3). Independent outer restarts give exactly this completed-attempt law, so the same argument handles a capped Las Vegas source. The domination argument requires a uniform initial draw; no uniformity of its accepted carrier is asserted.

Zero exponents must be treated separately. An equation \(a^0=b\) is independent of \(a\) and gives no order information. In an orientation application, a mixed square root already present in such a fixed probe is a direct gcd exit. An identity or global-sign baseline is not a useful event and cannot be counted toward \(\rho\). This is why (1) explicitly excludes \(j_t=0\).

The targets and exponent list must be fixed before the fresh carrier. If a target is chosen as \(b=a^{Ej}\), the event is certain for every group and the inference would be invalid. A menu fixed after seeing the input \(A\), but before the fresh carrier, is allowed. Independent random menus can be handled by conditioning when they come with the required per-menu bound; an unconditional average bound alone needs an additional selection argument.

## 5. Application to a constructed direct axis

The reduction applies to the [direct-axis prime source](direct-axis-prime-slates-at-a-square-gaussian-conductor.md). In \(T_{A^2}/\{\pm1\}\), write \(g=[1+iA]\), let \(F(y)=A^2y\), and draw a uniform raw \(a_0\). Supply fixed \(h_0,t\), set \(a=F(a_0)+g\), and \(h'=F(h_0)+tg+\varepsilon a\), where the source may report either \(\varepsilon\in\{0,1\}\). The horizontal image of \(F\) has zero intersection with \(\langle g\rangle\): locally the power kills the wild prime-primary kernel, whereas the axis belongs to that kernel. This argument works for all odd \(A\).

For odd \(0<T<A\), a feasible word of positive flipped weight \(k_0\in[0,T]\), closing bit \(c\), and probe difference \(\delta\in\{-1,0,1\}\) satisfies
\[
 k_0\equiv cT-\delta(t+\varepsilon)\pmod A,
 \qquad
 a_0^{2A^2j}=\pm F(h_0)^{-2\delta},
 \qquad j=k_0-cT+\delta\varepsilon.                         \tag{8}
\]
The vertical congruence gives at most one \(k_0\) for each tuple. Hence all nonzero \(j\)'s and targets in (8) are a constant-size list fixed before \(a_0\), even though their numerical exponents can be comparable to \(A\). The equation can be reduced modulo \(A\) for (1), using \(E=2A^2\). Reducing the initially uniform raw draw modulo \(A\) preserves uniformity. Repeated cases do not matter.

The exponent support has a simpler form. Let \(r\in[0,A-1]\) be the residue of \(t\). Since \(A,T\) are odd and \(T<A\), every nonzero \(j\) in (8) has \(|j|\le T+1\le A-1\). If \(\delta=0\), the vertical congruence forces \(j=0\). Otherwise \(j\equiv-\delta r\pmod A\), and therefore \(|j|\in\{r,A-r\}\). For \(r=0\) there are no nonzero cases. For \(r\ne0\), the proof of (5) may use the single common multiple \(Z_0=2A^2r(A-r)\) in place of the product in (3). There are at most eight nonzero tuples \((c,\delta,\varepsilon)\), so a completed useful rate \(\rho\) after the zero-exponent precheck yields the simultaneous local-order multiple
\[
           Z_0\left\lceil\frac{16}{\alpha\rho}\right\rceil!.
                                                                  \tag{9}
\]
This depends on the vertical tag, the modulus and the promised rate, not on the horizontal probe. It still gives no way to choose a tag with that rate on every input.

If the completed prime slate has a factor-producing two-torsion word with promised probability \(\rho\), remove the fixed zero-exponent exits as above. The established acquisition bound \(\alpha\ge3/8\) then makes (3)--(7) a factoring procedure at polynomial cost in the inverse promised rate. It uses neither the acquired primes nor conditional orientation samples. This isolates the remaining obligation: construct an input-dependent fixed tag/exponent list with the required yield, or exploit an adaptive mechanism outside this contract. The existence of an exact source for its conditional word law does not supply that yield.

The homogeneous local-hit conversion in [Local order multiples and polynomial exponent coverage](local-order-multiples-and-polynomial-exponent-coverage.md) treats a related interface. Here the matches are global and can have arbitrary fixed right-hand sides; this gives the product bound (5) and the simultaneous multiples (4). No polynomial-menu impossibility or general factoring lower bound is claimed.
