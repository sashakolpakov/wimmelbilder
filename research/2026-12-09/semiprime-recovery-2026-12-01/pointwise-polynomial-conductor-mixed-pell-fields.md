# A pointwise source of mixed Pell fields at polynomial discriminant

**Theorem.** For every \(N=pq\) with distinct odd primes there is a randomized algorithm using \(N\) alone that gives a list of at most three positive squarefree integers \(D\), each divisible by \(N\) and bounded by \(N^{O(1)}\). In expected polynomial bit work it specifies all three fields. With probability bounded below by an absolute constant, at least one of these fields has no unit of norm \(-1\), and its fundamental positive norm-one unit has residue \(+1\) above one input prime and \(-1\) above the other. The signs refer to the residue field at the ramified prime of \(\mathbb Q(\sqrt D)\).

In a field with these properties, the explicit integer trace of **any** positive unit larger than one of norm one suffices for factoring \(N\), in time polynomial in the bit length of that trace and \(\log N\). The theorem supplies the field. The resource still needed from the field is a nontrivial unit trace at the requested cost.

The [earlier helper construction](prime-power-mixed-pell-witnesses.md) proves the ordinary two-\(3\bmod4\) and single-prime sign mechanisms, with smaller numerical helpers for almost all balanced inputs. Here the new point is an unconditional constant probability for **each** input at polynomial numerical discriminant. The additional \(5\bmod8\) cases and their inter-prime symbol allow the exceptional character to be retained.

## Public sampler and prime distribution

Take \(m=8N\), \(X=\max(m,m_0)^C\) for sufficiently large fixed, effective integers \(m_0,C\). Draw \(r,s\) independently and uniformly from the primes in \((X,2X]\) by uniform integer proposals and deterministic primality testing. Restart if they coincide. The public list is \(N,Nr,Nrs\). The analysis uses different members according to the input congruences. Both helper primes exceed \(N\). Their bit lengths are \(O(\log N)\), and the expected number of primality tests is \(O(\log N)\). Even inputs and prime squares have direct factors from parity and integer square testing.

Write \(w(l)=((l/p),(l/q))\) in bit notation, using \(0\) for \(+1\). The proof uses the 16 cells
\[
 (l\bmod 8,\ w(l))\in(\mathbb Z/8)^\times\times\mathbb F_2^2 .
\]
For any prescribed small constant \(\delta>0\), the single-prime mass in each cell is within \(\delta\) of
\[
 \frac{1-b\chi_*(t,w)}{16},\qquad 0\le b\le1.                    \tag{1}
\]
The correction is omitted when the possible exceptional real character at modulus \(8N\) lies outside the four-character span defining the cells. In (1) the same \(b,\chi_*\) apply to both independent draws.

Indeed the effective prime number theorem of Thorner and Zaman holds for all \(x\ge m^{12}\). Its error, divided by \(x/\varphi(m)\), can be made uniformly as small as desired throughout \([X,2X]\) by increasing the fixed \(C,m_0\). The exceptional main term is signed and has magnitude \(x^\beta/\beta\) before taking differences. Difference at the endpoints and partial summation convert the principal and exceptional terms into \(\int_X^{2X}dt/\log t\) and \(\int_X^{2X}t^{\beta-1}dt/\log t\), respectively. The ratio of the integrals lies in \([0,1]\). Summing over the equal-sized cells and normalizing by the ordinary prime count proves (1). For fixed \(C\) we use a small fixed tolerance, with no limiting equidistribution assertion. [Thorner and Zaman, Corollary 1.4 and Remark 1.5](https://arxiv.org/pdf/2108.10878v2#page=3)

Call a cell available if its mass is at least \(1/32\). Choose \(\delta<1/32\). All cells are available in the absence of a contributing exceptional character. Otherwise every cell with \(\chi_*=-1\) is available.

If \(\mathcal R,\mathcal S\) are two available sets of primes in the interval, then a prescribed value of \((r/s)\) has conditional probability \(1/2+o(1)\) on \(\mathcal R\times\mathcal S\) when the sets are disjoint. This applies even to sets defined using the unknown \(p,q\). In fact the quadratic large sieve, followed by Cauchy–Schwarz, gives for any fixed \(0<\epsilon<1/2\)
\[
 \left|\sum_{r\in\mathcal R,\ s\in\mathcal S}(r/s)\right|
 \ll_\epsilon (|\mathcal R||\mathcal S|)^{1/2}X^{1/2+\epsilon}.
\]
Both cardinalities are \(\gg X/\log X\), so we may ensure conditional mass at least \(1/3\) for either value by increasing the fixed lower threshold. Only disjoint classes \(3\bmod8\) and \(5\bmod8\) will need this estimate. The sampler does not condition on hidden signs. [Heath-Brown, *A mean value estimate for real character sums*, Theorem 1](https://matwbn.icm.edu.pl/ksiazki/aa/aa72/aa7234.pdf#page=3)

## Ramified signs of a positive unit

Every successful \(D\) below has a prime divisor \(3\bmod4\), precluding a unit of norm \(-1\) even in the maximal order, by reducing its norm equation modulo that prime. Let \(\epsilon_D>1\) be the positive generator. In the written order \(\mathbb Z[\sqrt D]\), take its smallest positive unit \(x+y\sqrt D>1\) of norm one. This is an odd power of \(\epsilon_D\). For \(D=3\bmod4\) the orders coincide. For \(D=1\bmod4\) the written order has conductor 2. The unit group of the maximal order modulo 2 is trivial for \(D=1\bmod8\) and has order 3 for \(D=5\bmod8\). Thus the positive unit index is 1 or 3. The written generator is a nonsquare in the maximal-order unit group, and it has the same ramified signs as \(\epsilon_D\).

Suppose first that \(x\) is odd. Then \(y\) is even, and \((x-1)/2,(x+1)/2\) are coprime positive consecutive integers with squarefree parts whose product is \(D\). Each of the two parts is nontrivial. If \((x+1)/2=a^2\), then \((x-1)/2=Db^2\), and \((a+b\sqrt D)^2=x+y\sqrt D\). If \((x-1)/2=a^2\), the same argument with the two parts reversed supplies a norm-minus-one unit. Both are impossible. For \(D=1\bmod4\), \(x\) must be odd by the Pell equation modulo 4.

If the signs at \(p,q\) agree, both input primes divide the same one of these consecutive integers. Let \(E\) be the squarefree part of the other. Then \(1<E\mid D/N\), and for the same choice of sign at both input primes we have \((\pm E/p)=(\pm E/q)=+1\). This follows by subtracting the consecutive integers and reducing at \(p,q\).

If \(x\) is even, \(D=3\bmod4\) in the cases under consideration. The odd integers \(x-1,x+1\) are coprime and have product \(D y^2\). Agreement of the signs now yields
\[
 E a^2-(D/E)b^2=\pm2,\qquad E\mid D/N,                          \tag{2}
\]
where \(a,b\) are odd and \(E\) is the squarefree part of the side containing neither input prime. Here \(E=1\) is allowed. The difference of two in (2) is essential.

## Covering all input congruences

**Two input primes \(3\bmod4\).** Use \(D=N\). It is \(1\bmod4\). The odd-\(x\) condition \(1<E\mid D/N\) is impossible, so the fundamental unit is mixed for every such input.

**Exactly one input prime \(1\bmod4\).** Label it \(p\). First seek \(r=3\bmod4,\ (r/p)=-1\), and use \(D=Nr\). This makes \(D=1\bmod4\) and excludes \(E=r\) at \(p\) in the odd-\(x\) condition. Some cell in this event is available unless the exceptional character is \(\chi_{-4}\chi_p\), with \(\chi_p(l)=(l/p)\). Indeed the event sets both \(\chi_{-4}\) and \(\chi_p\) equal to \(-1\), leaving the other two independent signs free. Of the nontrivial characters constant on the event only their product is \(+1\).

For that exceptional character take \(r=5\bmod8,\ (r/p)=(r/q)=-1\). This cell is available. Now \(D=Nr\) is \(3\bmod4\) and the odd-\(x\) argument at \(p\) still applies. In (2), \(E=1\) fails modulo \(r\), since \((\pm2/r)=-1\). For \(E=r\), (2) requires \((N/r)=-1\), whereas quadratic reciprocity gives \((N/r)=(r/p)(r/q)=+1\). This exhausts (2).

**Two input primes \(1\bmod4\).** If possible, choose both helper primes \(3\bmod4\) with linearly independent vectors \(R=w(r)\), \(S=w(s)\). Then \(D=Nrs\) is \(1\bmod4\), and every nontrivial \(E\mid rs\) has a negative sign somewhere, excluding the odd-\(x\) condition. Two such available cells exist except possibly for an exceptional character \(\chi_{-4}\chi_v\), where \(\chi_v(w)=(-1)^{v\cdot w}\) with \(v\ne0\). To verify this, a modulo-eight component distinguishing 3 and 7 allows either hidden vector by choosing the available residue. With no modulo-eight component a nontrivial hidden character favors an affine line of two independent nonzero vectors. The character \(\chi_{-4}\) alone favors all \(3\bmod4\) draws. The remaining possibility is exactly the stated twist.

For that twist choose \(r=3\bmod8\) with \(R\) the nonzero vector in \(\ker v\), and \(s=5\bmod8\) with \(v\cdot S=1\). Put \(t=w(2)\). There are two choices of \(S\); choose one such that \(R+S\ne t\). Both prime cells are available, \(R,S\) are independent, and \(D=Nrs=3\bmod4\). The odd-\(x\) case is excluded as before. In (2), reduction at the input primes, where \(-1\) is a square, requires \(w(E)=t\). Thus at most one \(E\in\{1,r,s,rs\}\) can work, and it cannot be \(rs\). The alternatives are settled at \(s\):

| Possible \(E\) | Necessary condition in (2) | How the event excludes it |
| --- | --- | --- |
| \(1\) | \((\pm2/s)=+1\) | \(s=5\bmod8\) gives \(-1\) |
| \(r\) | \((r/s)=-1\) | Prescribe \((r/s)=+1\) |
| \(s\) | \((N/s)(r/s)=-1\) | Prescribe \((r/s)=(N/s)\) |

Here \((N/s)\) is fixed on the selected cell, since \(s=1\bmod4\). At most one cross-symbol prescription is needed. The quadratic large-sieve estimate pays for it. The more restrictive ordered event therefore occurs with probability at least \(1/(3\cdot32^2)\). The other branches have bounds at least this large as well. Conditioning away an equal draw preserves the lower bound for branches requiring distinct cells.

## Exact trace reduction and cost

Suppose \(U>1\) is any integral unit of norm one in the successful real quadratic field. Let \(a=\mathrm{Tr}(U)>2\). While \(a+2=b^2\) for a positive integer \(b\), replace \(a\) by \(b\). A totally positive unit square has this trace identity. Conversely the identity gives \(V=(U+1)/b\in\mathbb Q(\sqrt D)\) with \(V^2=U\), \(V>1\), \(N(V)=1\), and \(V+V^{-1}=b\). Its monic integral equation makes it a unit. The test takes precisely the available norm-one square roots. At termination the trace is that of an odd power of \(\epsilon_D\). It is \(+2\) at one input prime and \(-2\) at the other, so \(\gcd(a-2,N)\) is proper. Repeated integer square roots and the final gcd cost polynomial work in the written input and trace sizes. The test does not use an uncomputed regulator or the exponent of the given unit.

More generally a trace provider can return a candidate integer \(a>2\); membership is checkable by testing whether \((a^2-4)/D\) is an integer square, since \(D\) is squarefree. A valid candidate then defines \((a+\sqrt{a^2-4})/2\). Checking all candidates and restarting on failure prevents an incorrect factor output.

The missing estimate for an explicit trace can be stated entirely in terms of the regulator. Write \(R_D=\log\epsilon_D\) on a successful field. A trace \(a=\epsilon_D^j+\epsilon_D^{-j}\), \(j\ge1\), satisfies
\[
 jR_D<\log a\le jR_D+\log2.
\]
In particular a nontrivial \(B\)-bit trace requires \(R_D<B\log2\). Conversely, if \(R_D\le B\log2\), the written fundamental unit has height at most \(2^{3B}\) by the order-index calculation. The [existing capped continued-fraction search](bounded-pell-multipliers-and-balanced-inputs.md) finds it in polynomial work in \(B+\log D\). Indeed every positive integer Pell solution \(x/y\) satisfies \(|x/y-\sqrt D|<1/(2y^2)\), so it is a convergent. Denominator growth bounds the number of convergents through the cap by \(O(B+1)\); partial quotients at most \(2\lfloor\sqrt D\rfloor\) bound the last overshoot. The search stops at the same cap on unsuccessful field draws.

For \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), set \(B=\lceil\exp(AQ_N)\rceil\) for fixed \(A>0\). Let \(J_N(B)\) be the probability that the sampled list contains a field with the proved sign property **and** \(R_D\le B\log2\). Independent fresh lists and the capped search give expected cost at most \(\operatorname{poly}(B,\log N)/J_N(B)\) whenever \(J_N(B)>0\). Thus \(J_N(B)\ge\exp(-O(Q_N))\) uniformly would suffice. The constant lower bound proved here controls only the sign property. The [prior regulator estimates](low-regulator-prevalence-2026-12-03/README.md) give no lower bound on this joint event. Large-regulator fields would require a different source of evaluable units, for example compact representations together with paid square-root and modular operations.
