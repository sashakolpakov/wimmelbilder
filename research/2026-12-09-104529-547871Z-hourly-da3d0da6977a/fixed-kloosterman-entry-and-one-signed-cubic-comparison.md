# Factoring from one signed comparison at a fixed Kloosterman entry

Write \(e_d(t)=\exp(2\pi i t/d)\) and define, for \(m>1\) coprime to 6,
\[
 H(m)=\frac{1}{m}\mathrm{Kl}_{m^2}(1,1)
 =\frac1m\sum_{x\bmod m^2}^{*}e_{m^2}(x+x^{-1})
 =\frac1m\sum_{x\bmod m^2}e_{m^2}(3x-x^3).
\]
The star restricts to units. Both complete sums are real. The only input to the comparison \([H(m)\ge1]\) is the integer \(m\).

**Theorem.** There is an effective absolute additive margin \(\gamma>0\) with the following property. Suppose that at each queried modulus with \(|H(m)-1|>\gamma\) a binary reply agrees with the comparison with probability at least \(2/3\), using fresh independent randomness for each call. Arbitrary binary replies are allowed inside the margin. Full integer factorization reduces to these calls with polynomial expected overhead and call count in the input bit length. The moduli have bit length \(O(\log(2n))\) on input \(n\). In particular a uniform expected comparison cost of \(\exp(O((\log m)^{1/4}(\log\log m)^{3/4}))\) gives the same factoring bound. In the reverse direction, supplied factors of \(m\) suffice for the comparison at any fixed positive additive margin.

The construction supplies a pointwise calibration for each requested residue. It uses powers of the fixed primes 5 and 7, a terminal prime, and sometimes one further prime. The prime searches use the effective progression estimate of Thorner and Zaman and the blind one- or two-prime construction of the earlier record sampler. [Thorner–Zaman, Corollary 1.4 and Remark 1.5](https://arxiv.org/pdf/2108.10878#page=3) · [Earlier two-prime construction](https://github.com/sashakolpakov/wimmelbilder/blob/eb86c071a0248262d45a1d7d7ae0d5dd10b3243b/notes/two-prime-target-record-source.md)

## The target residue and the signed multiplier

For odd \(d>1\) write \(F_d(a)=\sum_{z^2=1\bmod d^2} e_{d^2}(az)\), with \(z\) running through residues modulo \(d^2\). Summing first over the high digit in \(x=x_0+dj\) keeps only \(x_0^2=1\bmod d\) in the fixed Kloosterman sum. Each surviving class has a unique root lift \(z\bmod d^2\) and gives \(d e_{d^2}(2z)\). The integer cubic has derivative \(3(1-x^2)\) and value \(2z\) at the same lifts, proving the displayed identities for \((d,6)=1\). In particular \(H(d)=F_d(2)\). [Univariate cubic and stationary classes](a-univariate-cubic-for-square-modulus-kloosterman-sums.md)

Let \(n>1\) be coprime to 210, \(W\) a supplied unit modulo \(n^2\), \(a=2W^{-2}\bmod n^2\), and \(\sigma\in\{-1,1\}\). Given \(\epsilon=2^{-b}\), \(b\ge1\), we construct a multiple \(m\) of \(n\) and a computable real multiplier \(B\) such that
\[
 H(m)=F_n(a)B,\qquad |B-\sigma|\le\epsilon.
 \tag{1}
\]
Every output satisfies (1). The expected bit cost is polynomial in \(\log n,b\) with \(W\) reduced, and \(\log m=O(\log n+b)\) on every output.

Choose \(R_i\) to be the least power of \(i\) with \(R_i^2\ge10^6/\epsilon\), for \(i=5,7\). Write \(R=R_5R_7\), \(Q_0=(nR)^2\). Set \(U=1\) or take \(U=T\), a prime exceeding \(Q_0\). The terminal prime \(P\) will exceed \(Q=(nRU)^2\) and satisfy \(P\equiv W/(RU)\bmod n^2\). Put \(m=nRUP\). For each prime-power pad \(d\in\{R_5,R_7,P\}\), also including \(T\) when present, let \(\theta_d\in\mathbb R/\mathbb Z\) be the residue of \(2(m/d)^{-2}\bmod d^2\) divided by \(d^2\). The two local roots of unity are \(+1,-1\). CRT gives
\[
 B=\prod_d 2\cos(2\pi\theta_d),\qquad x+\sum_d\theta_d=2/m^2\bmod1,\qquad x=a/n^2.
 \tag{2}
\]
The last identity uses the CRT decomposition of the additive character at the simultaneous root \(+1\).

Prescribe arbitrary unit low residues of \(P\) modulo 5, 7 and, when present, \(T\). They will provide randomness for the prime searches. For \(d=R_i\), the numerator of \(\theta_d\) runs through an entire coset modulo \(i\) as \(P\) ranges over lifts to \(d^2\) of its prescribed low residue. Indeed the map is \(P\mapsto cP^{-2}\) for a known unit \(c\), with unit derivative modulo \(i\). One can choose a numerator nearest a desired angle from its mesh \(i/d^2\), then solve for the unique \(P\bmod d^2\) in the prescribed low class by linear Hensel lifts. The construction at \(T^2\) has mesh \(1/T\). There choose \(\theta_T\) within \(1/T\) of \(1/6\), so \(2\cos(2\pi\theta_T)=1+O(1/T)>0\). No scan of a mesh is needed. All these congruences concern disjoint prime powers.

For the remaining three angles take their target total \(C=-x-\theta_T\bmod1\), omitting \(\theta_T\) when absent. Let \(\delta=0\) for \(\sigma=1\), and \(\delta=1/2\) for \(\sigma=-1\). Write \(c\in[-1/2,1/2]\) for a centered representative of \(C-\delta\). At the three angles
\[
 (\delta+c/3,\ c/3,\ c/3)
\]
the product of doubled cosines is \(\sigma(2\cos(2\pi c/3))^3\) with magnitude at least one. Move the first angle continuously to \(1/4\), keeping the second fixed and enforcing total \(C\) with the third. The product ends at zero. Bisection gives target product \(\sigma\) within \(\epsilon/8\) in \(O(\log(2/\epsilon))\) steps. To handle equality or tangency, evaluate to error \(\epsilon/64\) and accept whenever the computed value is within \(\epsilon/16\) of the target. Otherwise the sign of the difference is certified. The absolute derivative along the segment is at most \(32\pi\) per turn of the first angle, which bounds the needed number of steps.

Round the first two angles to the available \(\theta_{R_i}\) meshes and impose the resulting CRT class of \(P\bmod Q\). In (2) the last angle absorbs both rounding errors and the shift \(2/m^2\). With total enforced, the product of three doubled cosines changes by at most \(32\pi\) times the sum of the errors in the first two angles, plus \(16\pi\) times the shift. Rounding to within one mesh suffices, including numerical rounding. The extra doubled cosine differs from 1 by at most \(4\pi/T\) when present. These bounds and \(T>Q_0\) give (1) with the chosen \(10^6\) guard. All steps take polynomial time in the bit lengths and \(b\), for every choice of the low residues.

## A pointwise expected polynomial prime search

Call a unit class modulo \(Q\) favorable if there is no exceptional character for \(Q\), or its value on the class is \(-1\). For some effective absolute integer \(A_0\) and all integers \(A\ge A_0\), one uniform candidate in any favorable progression in \((Q,Q^A]\) is prime with probability \(\gg1/\log(Q^A)\). In fact Corollary 1.4 gives a weighted prime count up to \(X=Q^A\) of order at least \(X/\varphi(Q)\). Remark 1.5 gives main-term multiplier \(1\) without an exceptional zero and at least \(1\) in a favorable exceptional class. Choose \(A_0\ge12\) so the effective relative error is at most \(1/2\) uniformly. Removing the at most one candidate up to \(Q\), dividing by \(\log X\), and bounding the progression length by \(2X/Q\) proves the probability bound. Use polynomial-bit primality testing on each sampled candidate. [Thorner–Zaman, pp. 1–3](https://arxiv.org/pdf/2108.10878)

Independently at each attempt choose either branch with probability \(1/2\). Initially use exponent \(A_0\) for all prime searches.

* In the first branch set \(U=1\). Choose uniform independent low unit residues at 5 and 7, tune their lifts as above, and try one candidate \(P\) in the resulting progression modulo \(Q_0\).
* In the second branch choose a uniform unit class modulo \(Q_0\) and try one candidate \(T\) in its progression in \((Q_0,Q_0^{A_0}]\). If prime, set \(U=T\), draw fresh independent low units at 5, 7 and \(T\), tune the lifts, and try one candidate \(P\) in its progression modulo \(Q_1=Q_0T^2\).

Return the pads on success and restart from a new branch choice on failure. Uniform units modulo \(Q_0\) are obtained by gcd rejection. If it has \(k\) distinct primes then \(\varphi(Q_0)/Q_0\ge1/(k+1)\), by ordering those primes increasingly. No exceptional character is computed.

Every real character on an odd prime power factors through its reduction modulo the prime, since the kernel has odd order. Thus if the exceptional character \(\chi_0\) at \(Q_0\) has a nontrivial component at 5 or 7, the uniform lows make the terminal class favorable with probability \(1/2\). If there is no exceptional character, or if it is induced from the \(n\) part and evaluates to \(-1\) on \(W/R\), the first branch is favorable throughout. This leaves the case of \(\chi_0\) induced from the \(n\) part with \(\chi_0(W/R)=+1\).

In this case the first trial in the second branch produces a prime \(T\) with \(\chi_0(T)=-1\) with probability \(\gg1/\log Q_0\). Indeed half the uniform classes have this sign, and the bound applies in each. Condition on such a \(T\). If the exceptional character at \(Q_1\) has a component at 5, 7 or \(T\), the fresh lows again give probability \(1/2\) of a favorable terminal class. If it is induced from the \(n\) part, its underlying primitive real zero also occurs at \(Q_0\). The McCurley region used at \(Q_1\) lies inside the one at \(Q_0\), and the removed Euler factors do not vanish there at that real zero. Uniqueness for \(Q_0\) therefore identifies the primitive character with the one inducing \(\chi_0\). The prescribed \(n^2\)-class \(W/(RT)\) now has sign \(-1\). Absence of a \(Q_1\)-exception also makes the class favorable. [Exceptional region and uniqueness, Thorner–Zaman, p. 1](https://arxiv.org/pdf/2108.10878#page=1)

With terminal exponent \(A\ge A_0\), success per attempt is \(\gg1/[A(\log Q_0)^2]\), since \(\log Q_1\le(1+2A_0)\log Q_0\). Attempt cost is polynomial in \(\log n,b\) for fixed \(A\), in expectation including unit draws. Trying one candidate in each chosen progression keeps unfavorable classes within that budget. The deterministic bounds on \(T,P\) prove the asserted modulus length.

## Recovering a factor

Strip 2, 3, 5 and 7, test primality, and handle perfect powers by exact roots. For a remaining composite \(n\) with \(r=\omega(n)\ge2\), the prescribed-low-digit reduction uses \(a=2+nj\) with \(j\bmod n\). Compute \(4t=-j\bmod n\) and \(W=1+nt\bmod n^2\). Then \(aW^2=2\bmod n^2\). The normalized variable entry in that reduction is \(n^{-1}\mathrm{Kl}_{n^2}(1,(a/2)^2)=F_n(a)\), since its surviving classes have lifts \((a/2)z\) of phase \(az\). Construct separate pads for the two signs in (1). Let \(\tau,\eta>0\) be the effective constants in the comparison promise of the low-digit reduction. Fix an absolute \(\epsilon=2^{-b}\) and \(\gamma>0\) small enough that
\[
    (1-\epsilon)e^\tau>1+2\gamma,\qquad
    (1+\epsilon)e^{-\tau}<1-2\gamma,\qquad \gamma<1/2 .
\]
When \(\log|F_n(a)|>\tau\sqrt r\), the pad with sign matching \(F_n(a)\) has \(H(m)>1+2\gamma\), while the other has negative \(H(m)\). When \(\log|F_n(a)|<-\tau\sqrt r\), both padded readings are below \(1-2\gamma\). Taking the OR of the two signed comparisons therefore recovers the required magnitude comparison outside its margin. Repeat each modulus call independently and use majority to reduce each error probability below \(\eta/4\) there. This takes an absolute constant number of calls, including when the padded moduli are fixed throughout the repetitions. Use fresh pad and reply randomness for each simulated query. [Prescribed-low-digit factoring theorem and verified recursive splits](factoring-from-kloosterman-comparisons-at-one-prescribed-low-digit.md)

The cited theorem now gives a verified split in polynomial expected cost outside the scalar calls. Recursing gives the full factorization reduction, and the constant choice of \(b\) preserves the input length bound. Conversely, given the factors of \(m\), CRT computes \(H(m)\) as a product of at most \(\log_2 m\) known doubled cosines. Approximating each within \(\gamma/(10r'3^{r'})\), for \(r'=\omega(m)\ge1\), suffices by the product difference bound and costs polynomially many bit operations for fixed \(\gamma\). This proves the gap converse.

For any one terminal class with all earlier pads fixed, (2) also applies to every terminal prime in that class. Replace the terminal angle by \(-x-\sum_{d\ne P}\theta_d\) to obtain a known \(B_\infty\), independent of the prime. Any normalized positive-weight average of \(H(m)\) over a nonempty family of such primes equals \(F_n(a)(B_\infty+O(m_{\min}^{-2}))\), with \(m_{\min}\) the least resulting modulus. This follows pointwise from the terminal shift and bounded cosine derivatives, so the estimate is independent of the number of primes and their weights.

## A sparse set of exceptional moduli

The theorem also holds if the reply may be arbitrary on a fixed set \(E\) satisfying \(\#(E\cap[1,Y])\le C Y^{1-\delta}\) for every \(Y\ge1\), for fixed \(C\ge1\) and \(0<\delta\le1\). Assume the stated scalar runtime bound on every modulus, including \(E\). Use \(A_0\) as before for \(T\), and increase the terminal exponent \(A\) by a fixed amount depending on \(C,\delta\) and the desired error tolerance.

Condition on the full history before a terminal candidate is drawn. Its progression class is now fixed modulo \(Q\in\{Q_0,Q_1\}\). Put \(X=Q^A\). There are at least \(X/(2Q)\) candidates in the progression in \((Q,X]\). The map \(P\mapsto m=\sqrt Q\,P\) is injective, and \(m\le\sqrt Q\,X\), even before checking primality. Hence
\[
 \Pr(m\in E\mid\text{history})
 \le 2C(\sqrt Q\,X)^{1-\delta}Q/X
 =2C Q^{(3-\delta)/2-A\delta}.
\]
For a negative exponent this is bounded by its value at \(Q_0\). The probability the *accepted* pad is exceptional is at most that bound times the expected number \(O(A(\log Q_0)^2)\) of attempts. This follows by summing the conditional bound over reached attempts, at most one terminal draw per attempt. Taking \(A\) sufficiently large makes the product less than \(\eta/4\) uniformly in \(Q_0\ge2\), for every witness and polarity. The union bound over the two polarities and the majority errors on good moduli gives the same \(\eta\) error guarantee outside the low-digit margin. The larger constant \(A\) preserves the stated expected complexity and linear modulus bit length for fixed \(C,\delta\).
