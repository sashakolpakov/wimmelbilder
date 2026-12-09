# Paired Jacobi signs at a squared midpoint

Let \(N=pq\) for distinct odd primes, \(S=\mathbb Z/N\), and \(J(x)=(x/N)\). Use the usual value zero at a prime dividing the argument. Fix a public \(h\in S\) and the mixed Jacobi signal \(G(k)=\chi_p(k+h)\chi_q(k)\). This is the translate \(J(k+a)\) with \(a=(h\bmod p,0\bmod q)\) in CRT coordinates. The following measurement keeps the **modular square of a numerical address** along with the sign product. All products at symmetric offsets can share one draw. [Mixed Jacobi modulations](four-hidden-modulations-power-sampling.md)

## All symmetric products from one draw

Draw \(x\) uniformly in \(S\) and return \(Z=(2x+h)^2\bmod N\). For any requested \(t\in S\) return \(J(x^2-t^2)\). The joint output has the exact law
\[
 \left((2M+h)^2,\ \bigl(G(M-t)G(M+t)\bigr)_t\right),
 \qquad M\text{ uniform in }S.
\]
To check it, couple \(M_p=-h-x_p\), \(M_q=x_q\). This reflection permutes \(S\). At \(p\), \(2M+h=-(2x+h)\), and at \(q\) the two linear expressions agree. Their modular squares coincide. The two local factors of the sign product are \(\chi_p((M+h)^2-t^2)\) and \(\chi_q(M^2-t^2)\). Their product equals \(J(x^2-t^2)\) for every \(t\), including repeated sites and zeros. Since the identity holds for every \(t\) on the same draw, a later offset may depend on earlier readings. One draw and one Jacobi evaluation per requested offset cost polynomial bit work in \(\log N\). The signal is known on this family of products without a helper setup.

For endpoints \(K,K+\ell\), take \(M=K+\ell/2\), where division by two uses its inverse in \(S\). The returned address is \(Z=(2K+h+\ell)^2\). Thus any bounded computable weight of \(Z\), including an additive character of this square, can accompany the actual product. A linear phase at \(K\) is a different reading.

## Keeping the two individual signs

For a unit \(\ell\) write \(c=h+\ell\). In endpoint coordinates take a uniform public anchor \(k\) and couple \(K_p=-c-k_p\), \(K_q=k_q\). Again \(Z=(2k+c)^2=(2K+c)^2\). On the regular set \(k,k+\ell\in S^\times\), put \(T=-(k+\ell)/k\). Then
\[
 (G(K),G(K+\ell))=\chi_p(T)\,(J(k),J(k+\ell)).
\]
For example, the first component is \(\chi_p(-k-\ell)\chi_q(k)\). The second follows from \(\chi_p(-k)\chi_q(k+\ell)\). The regular set is exactly where both target signs are nonzero.

Choose a uniform unit \(d\) of Jacobi symbol \(-1\) and name \(p\) by \(\chi_p(d)=1\). Choose an independent uniform unit \(g\) of Jacobi symbol \(+1\). With probability \(1/2\) it is a nonsquare at both primes. This event is common to every lag used with that setup. The following sampler uses the labelled multiplicative classes from the [four-term power sampler](four-hidden-modulations-power-sampling.md#four-taps-on-one-random-setup).

Choose one of two equiprobable arms on every trial.

1. Draw independent fair bits \(b,e\) and uniform \(r\in S\). Form \(T=d^b g^e r^2\). Require \(T,T+1\) to be units and set \(k=-\ell/(T+1)\). Return \(Z=(2k+c)^2\) with the two Jacobi signs above multiplied by \((-1)^e\).
2. Draw a uniform \(k\) and retain it only outside the regular set. For \(k=0,-\ell\), return \(Z\) with the two zero signs. Every other retained \(k\) gives a proper divisor via one of the separate gcds of \(k,k+\ell\) with \(N\). The factors allow direct computation of the reflected signs.

Restart failed gates. On the good setup the four masks run through all local squareclass pairs. Summing root multiplicities gives uniform \(T\) on all of \(S\), including zeros, and every unit \(T\) has the stated label. The map \(T\mapsto-\ell/(T+1)\) bijects its accepted domain with the regular anchors. Each anchor consequently has mass \(1/(2N)\) per trial in the reference sampler. A verified factor can supersede an output. The exact distribution refers to continuing through any optional gcd exit.

Work is bounded on either setup. On the bad setup, conditional on \(T\) being a unit, its local coordinates are independent and uniform on the \(p\)-squares and the \(q\)-units. At least half of each set avoids \(-1\), including the singleton square class at \(p=3\). Since \(\Pr(T\text{ unit})=\varphi(N)/N\ge8/15\), the first arm alone gives per-trial acceptance at least \(1/15\), including the arm-selection probability. The sampler takes expected polynomial bit work. Independent resets on a good setup give fresh records. The mode remains unobserved.

A nonzero nonunit \(\ell\) gives a proper divisor directly. When \(\ell=0\) the first construction still gives the squared sign, including zero. To retain the individual sign twice for unit \(h\), use the same two arms with \(T=(K+h)/K\) and inverse \(K=h/(T-1)\). On regular \(K\) take \(G(K)=J(K)\chi_p(T)\). At the global endpoints \(K=0,-h\), \(G(K)=0\). Other nonregular positions expose a proper factor. On the bad setup at \(p=3\), at least two thirds of raw anchors are nonregular, so this variant also terminates in constant expected trials. At \(p\ge5\) at least half the local squares avoid \(1\). Return \((2K+h)^2\) as the address. If \(h=0\), \(G=J\) directly, and a nonzero nonunit \(h\) itself gives a divisor.

## A bounded expectation without the helper

For unit \(\ell\) and any computable real score \(|F(Z,s_1,s_2)|\le1\), the mean of the folded pair also has an unbiased estimator of magnitude at most two using \(d\) alone. On a regular public \(k\) write \(F_\pm(k)=F((2k+c)^2,\pm J(k),\pm J(k+\ell))\). Use two independent draws.

- A raw uniform \(k\) scores \(F_-(k)\) on the regular set. At other anchors use the actual reflected labels as in the second arm above.
- Draw \(T=d^b r^2\) with a fair bit and uniform unrestricted \(r\). When \(T,T+1\) are units, set \(k=-\ell/(T+1)\) and score \((F_+(k)-F_-(k))/2\). Otherwise score zero.

Add the scores. The second draw has raw mass \((1+\chi_p(T))/N\) at \(T\). Thus on every regular \(k\) the two contributions have mean mass \(F_{\chi_p(T)}(k)/N\). The first draw covers the exceptional positions. This proves the expectation statement, with ordinary bounded-sample concentration for independent repetitions. [Unrestricted-square sampling identity](fixed-bin-factor-bit-readings.md#an-exact-arithmetic-signal)

## What lifting the same record would disclose

For the endpoint coupling used above, \(K-k\equiv0\bmod q\) and \(K-k\equiv-(2k+h+\ell)\bmod p\). Returning the corresponding numerical \(K\) alongside its generation anchor \(k\) would give \(\gcd(K-k,N)=q\) unless \(p\mid2k+h+\ell\), in which case the gcd is \(N\). For a uniform anchor these probabilities are exactly \(1-1/p\) and \(1/p\). This calculation applies to lifting this particular record. A separately acquired indexed sample would have its own coupling and cost. The modular-square address supplies the stated phase tests; the quarter-cost indexed-bin measurement remains open.
