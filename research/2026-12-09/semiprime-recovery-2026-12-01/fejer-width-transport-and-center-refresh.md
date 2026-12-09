# Fejér width transport and center refresh

A public transition transports the Fejér jitter exactly from width \(J\) to \(2J\). It gives an approximate transport for the full power at sharp widths and never changes the cell label. Given one active center, a different rejection sampler refreshes the full power exactly with few proposals. The work for the first active center still has to be paid. [Periodized power and its center law](periodized-quadratic-power-and-fejer-sampling.md)

Let \(N\) be odd and squarefree with \(k=\omega(N)\ge2\). Fix a good \(k\)-column naming table, so its square matrix of local signs is invertible. The fixed nonzero tag selects a proper conductor \(s\), and \(Q=N/s\). Write \(F=F_N\) for the signed unreduced sum and let \(D<N^3\) bound its degree. With
\[
 D_J(t)=J^{-1}\sum_{j=0}^{J-1}e(jt),\quad
 \kappa_J(t)=J|D_J(t)|^2,\quad
 Z_J=\int_0^1|F(\xi)D_J(N\xi)|^2\,d\xi,\quad
 A=\varphi(s)/s,
\]
write \(P_J\) for the circle law with density \(|F(\xi)D_J(N\xi)|^2/Z_J\). In coordinates \(\xi=(K+t)/N\bmod1\), \(0\le K<N\) and \(|t|\le1/2\), the ideal law \(\nu_J\) uses \(K=Qv\) with \(v\) uniform in \((\mathbb Z/s)^\times\), independently of the \(\kappa_J\) jitter. Call these centers active. The circle endpoints and cell boundaries have zero measure. The center comparison gives
\[
 \|P_J-\nu_J\|_{\rm TV}\le
 \epsilon_J:=\min\left(1,\frac{\pi D(1+2\log J)}{JA}\right).
\]
The table's \(2^k\) arms are charged whenever the algorithm evaluates \(F\).

## Exact public jitter transport

For \(-1/2\le t\le1/2\) the sine quotient gives
\[
              \tfrac12\kappa_{2J}(t/2)
                  =\kappa_J(t)\cos^2(\pi t/2).                  \tag{1}
\]
Draw the cosine coin and use \(t/2\) when it succeeds. Otherwise draw a fresh \(\kappa_{2J}\) jitter conditioned on \(1/4\le |w|\le1/2\). The retained part is precisely the inner part of the target density by (1), and the rejected probability is precisely the target outer mass.

The outer draw has a public constant-cost rejection in proposal count. Propose uniform \(w\) on that symmetric shell and accept with probability
\[
 \frac{\sin^2(2\pi Jw)}{2\sin^2(\pi w)}.
\]
The denominator is between one and two, and \(\sin^2(2\pi Jw)\) averages \(1/2\) on each outer interval for every integer \(J\ge1\). Acceptance is at least \(1/4\). Comparison uses lazy fair bits and polynomial expected work in \(\log J\), since the denominator stays bounded away from zero and the derivative of the ratio is \(O(J)\). Given readable lazy bits of the input jitter, decide the cosine coin by refining its coordinate and an independent uniform comparison variate. The expected number of bits read is bounded by the geometric tail from that comparison.

Apply this transition to the jitter alone. It maps \(\nu_J\) exactly to \(\nu_{2J}\). Along any fixed sequence of doublings from \(J_0\) to \(J_m\), total variation contraction therefore bounds the error of the transported \(P_{J_0}\) relative to \(P_{J_m}\) by \(\epsilon_{J_0}+\epsilon_{J_m}\). The cost is \(m\) public jitter transitions, conditional on the supplied starting draw. If the coin and outer draw are omitted, deterministic compression incurs \(O(1/J)\) additional ideal error per doubling. Indeed the missing mass from (1) is at most \((\pi^2/4)\mathbb E_{\kappa_J}t^2=O(1/J)\), by \(\kappa_J(t)\le1/(4Jt^2)\), and the geometric sum of these errors is \(O(1/J_0)\).

## Norms, thinning, and initial diversity

At every integer width \(J\ge1\),
\[
              \frac{A}{2^kNJ}\ \le\ Z_J\ \le\ \frac1{NJ}.       \tag{2}
\]
Group the raw exponents \(u_b y^2\) by residue \(r\bmod N\). Before canceling the zero term, each residue has exactly \(2^k\) pairs \((b,y\bmod N)\). At a prime where \(r\) is nonzero, the sign of \(u_b\) is forced and \(y\) has two local choices. At a prime where \(r\) is zero, \(y\) has one choice and the corresponding sign of \(u_b\) is free. The constraints on \(b\) are independent by invertibility. The zero term cancels because all its \(y=0\) phases are equal and the tag is nonzero.

In each residue, convolution by the normalized length-\(J\) constant sequence accounts for the \(D_J(N\xi)\) shift. The coefficient one-norm before convolution is at most \(1/N\) there. Its squared two-norm after convolution is at most \(1/(N^2J)\), by the triangle inequality for shifted copies of the normalized sequence. Summing over residues proves the upper bound. If \(\gcd(r,s)=1\), every word contributing to that residue has \(\sigma_b=\chi_s(r)\), since its factors \(y^2\) are nonzero squares at the primes of \(s\). All convolution cross terms in this residue are nonnegative. Keeping only the \(2^k\) diagonal terms at each of the \(NA\) such residues gives the lower bound.

The other width-doubling transition keeps the circle point and accepts with probability \(\cos^2(\pi Jt)\). This follows from \(D_{2J}(t)=D_J(t)(1+e(Jt))/2\), so the acceptance is \(Z_{2J}/Z_J\). Beginning each full ladder with a fresh \(P_{J_0}\) draw and restarting after a rejection gives success \(Z_{J_m}/Z_{J_0}\). The same product counts expected initial draws if each level recursively acquires fresh draws from its predecessor. For balanced semiprimes (2) makes this product \(\Theta(J_0/J_m)\). On these inputs single-step acceptance is bounded away from zero, while the cumulative acquisition cost is of order \(J_m/J_0\).

Changing only jitter, thinning, copying records, and multiplying \(K\bmod N\) by units preserve the set of gcd classes represented in an initial population, or discard some of them. A fresh uniform unit multiplier yields a uniform new label in the same class since the action is transitive by CRT. Uniform units can be sampled by gcd rejection in at most \(k+1\) expected trials, since \(\varphi(N)/N\ge1/(k+1)\). For a balanced semiprime, the raw circle law \(P_1\) has probability \(O(N^{-1/2})\) of landing at any proper-gcd center. Apply the unreduced resolving-band bound to the \(p\)- and \(q\)-grids with radius \(1/(2N)\). Its proof uses the full table rank and applies to either squarefree denominator, regardless of the selected one. Since the tilt \(|D_J|^2\) is at most one, (2) then gives proper-gcd-center probability \(O(J/\sqrt N)\) under \(P_J\). Thus with \(T\) initial draws at widths bounded by \(J_*\), the probability of obtaining a proper-gcd center by these class-preserving operations is at most \(O(TJ_*/\sqrt N)\). The same union bound holds for adaptive refreshes whose conditional input laws are the corresponding \(P_J\)'s. It supplies no bound for center moves outside this class of operations. [Band power for unreduced squares](unreduced-square-peaks-and-resolving-band-power.md#total-energy-in-resolving-bands)

## Exact refresh given one active center

One supplied active center exposes \(Q=\gcd(K,N)\) and \(s=N/Q\). A uniform unit multiplier on that center with fresh independent public jitter already gives an ideal draw. The following refinement gives an exact independent draw from \(P_J\) once \(Q\) is supplied. It works at \(J\ge N^4\).

Use the probability measure \(N^{-1}\sum_{K=0}^{N-1}\delta_K\) on the center and Lebesgue measure on \(t\). Put \(L=7N^2\). The center values and the derivative bound on \(F\) give the unnormalized inequality
\[
 \kappa_J(t)|F((K+t)/N)|^2
 \le \frac2s\mathbf1_{\{Q\mid K\}}\,h_0(t)+h_1(t),               \tag{3}
\]
where \(h_0\ge\kappa_J\), \(h_1\ge 2\kappa_J(t)\min(2,L|t|)^2\) are public rational step envelopes. Indeed the center power is \(1/s\) on the active centers and zero elsewhere, and the change in \(F\) is at most \(\min(2,L|t|)\).

Take \(h_0=J\) on \(|t|\le1/J\) and \(h_0=1/(4Ja^2)\) on each dyadic shell \(a<|t|\le b\), with \(a=2^i/J\), \(b=\min(2a,1/2)\). Multiply these heights by \(2\min(2,Lb)^2\) for \(h_1\), using \(b=1/J\) centrally. Then \(\int h_0=O(1)\) and \(\int h_1=O(L/J)\). The latter follows by summing \(O(\min(1,(La)^2)/(Ja))\) on either side of \(a=1/L\), together with \(O((L/J)^2)\) centrally.

The first part of (3) has total mass \((2/N)\int h_0\). Draw it by choosing a uniform multiple of \(Q\), including zero, and a jitter under \(h_0\). The second has mass \(\int h_1\) and uses a uniform \(K\) and a jitter under \(h_1\). Both mixture masses are public rationals. Accept by the ratio of the left to the right of (3). The acceptance probability is \(JZ_J\) divided by the total envelope mass. At \(J\ge N^4\), the exact norm estimate gives \(JZ_J\ge A/(2N)\), since \(A\ge1/(k+1)\) and \(N\ge2(k+1)\). The envelope mass is \(O(1/N)\). Thus the expected proposal count is \(O(1/A)\le O(k+1)\), and the accepted state has the actual power law, including its small mass on nonactive cells. This method makes no call to an oracle for \(\varphi(s)\).

The step masses and their rational coins have polynomial bit length in \(\log(NJ)\). The denominator in the acceptance ratio is at least \(h_1(t)\ge1/(2J)\) on every shell, including the central interval. Derivative bounds for \(F,D_J\) are polynomial in the numerical sizes \(N,J\). Therefore a ratio enclosure of error \(2^{-l}\) can be obtained in \(2^k\operatorname{poly}(\log(NJ)+l)\) bit work, using truncated theta evaluation. The independent comparison variate leaves an undecided comparison with probability \(O(2^{-l})\); summing this tail gives polynomial expected work per arm and proposal. A requested \(b\)-bit output adds polynomial expected work in \(b+\log(NJ)\). In the underlying uniform proposal real, the probability of proximity within \(2^{-l}\) to a bin boundary is \(O((2^b+1)2^{-l})\), averaged over the mixture before conditioning on acceptance. Conditioning costs at most the inverse acceptance probability \(O(1/A)\). [Direct rejection and bit accounting](periodized-quadratic-power-and-fejer-sampling.md#exact-rejection-on-balanced-semiprimes)

This exact refresh allows access to new active labels and to the full continuous law after one active label is supplied. The initialization already provides a proper divisor, and neither the transport nor the refresh supplies that initialization at quarter cost.
