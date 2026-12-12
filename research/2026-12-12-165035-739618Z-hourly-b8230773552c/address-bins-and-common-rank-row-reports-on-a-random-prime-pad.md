# Address bins and common-rank row reports on a random prime pad

Alexander Kolpakov — Thanksgiving 2026

Let \(n\ge25\) be composite and coprime to 6, \(p\) its least prime, and \(q=n/p\). Generate and disclose a uniform prime \(C\in[n^3,2n^3]\). A caller can now prescribe any full residue \(r\bmod C\), or take it from its native uniform law. The following algorithm returns a bin of the original address \(v\), jointly with any written bank of coarse observations of the same two physical sites. It is exact on every input and has polynomial expected bit cost over the pad and the sampling tickets. The choice of \(r\), cuts and binary row multipliers may depend on the disclosed pad, subject to the stated size bounds. No uniform polynomial time bound is claimed conditional on an adversarial pad.

## Native variables and the conditional address

Set \(m=nC\). At the same uniform rank on the two native gaps at address \(m-1\) for \(m,3m\), let \(x,y\) be the floor sites. Put \(A=[3x-y]_m\), \(B=[n(x-y)]_m\), \(r=[A]_C\) and \(v=B/n\). The triangular representation gives \(s=(p-1)/2\), \(W=I-J\) for independent uniforms on \(0\le I<s-1,0\le J<s\), and \(A=[pT+2W]_m\) with independent uniform \(T\bmod qC\), \(v=[T]_C\). Since \(p\) is a unit modulo \(C\), \(r\) is uniform independently of \(W\). Conditional on \(r\),
\[
 v=[p^{-1}(r-2W)]_C,\quad
 A=[p(v+Cj)+2W]_m,\quad j\sim\mathrm{Unif}\{0,\ldots,q-1\}
\]
with \(j\) independent of \(W\). The bank consists of bins of \([(1+n b_i)A]_m/m\) for any written signed integers \(b_i\). Its angles equal \(A/m+b_i r/C\) modulo one. The cost below charges the total number of interval boundaries. [Common-rank probabilities and factoring receiver](https://github.com/sashakolpakov/wimmelbilder/blob/1f4aae3c42b8ce78497a709e948263b3d288360b/research/2026-12-12-163637-386030Z-hourly-d29f5dcba31c/two-broad-probabilities-of-common-rank-divisor-gap-sites.md).

Define \(j_0=[(2W-r)C^{-1}]_p\). The circular distance from \(v/C\) to \(j_0/p\) is at most \(2/p\), since
\[
 v/C\equiv j_0/p+(r-2W)/(pC)\pmod1,\qquad |r-2W|<2C .
\]
For each nonzero signed frequency \(|h|\le(p-1)/2\), let \(z\) be the centered representative of \(2hC^{-1}\bmod p\). The Fourier coefficient of \(j_0\) has modulus at most \(4/|z|^2\). This follows by multiplying the geometric-series bounds \(p/(2(s-1)|z|)\) and \(p/(2s|z|)\). A normalized interval coefficient on the same group has modulus at most \(1/(2|h|)\).

## An executable certificate

At dyadic height \(H\), test divisors through \(H\) in increasing order, stopping at \(\lfloor\sqrt n\rfloor\) if reached. Also test \(\gcd(n,Cz-2h)\) for all nonzero signed \(h,z\) with \(|hz|\le H\). If a trial finds \(p\), or a gcd exceeds one, switch to the exact repair below. On clearance \(p>H\) and no such pair is on the Fourier graph modulo \(p\).

For clarity, in one sign quadrant group the centered graph in dyadic boxes \(D\le|h|<2D,\ E\le|z|<2E\). An occupied box satisfies \(4DE>H\). At most \(\max(1,DE/H)\) points can lie in it. Indeed, split its dyadic sides into subboxes of area at most \(H\), using sides of length at least one. Two distinct points in one subbox would have a difference on the same modular graph with coordinate product of absolute values at most \(H\). Neither difference coordinate can vanish, since the graph permutes the residues. The box contributes at most \(8/(HE)\) to the interval Fourier error. Sum over signs, then \(E\), then the at most \(1+\operatorname{bitlength}(n)\) choices of \(D\). The zero Fourier coefficient is the regular-grid mass, within \(2/p\) of interval length. Expand the tested circular interval at both ends by \(2/p\), or contract it, to pass from \(j_0/p\) to \(v/C\). A valid public bound on the discrepancy of every interval is
\[
               \Delta_H=128(1+\operatorname{bitlength}(n))/H .       \tag{1}
\]
Its constants allow empty, wrapped and full intervals. The proof is uniform in \(r\).

Use two independent uniform binary tickets \(V,\Psi\). Mathematically, select \(v\) by inverse CDF on \(\Psi\) in increasing canonical order and recover the unique \(W\) with \(2W\equiv r-pv\pmod C\) in its signed support. Then set
\[
 \theta=\frac{\lfloor qV\rfloor+[pv+2W]_{pC}/(pC)}{q}.
\]
Return the address bin and all bank bins from \(\theta+b_i r/C\). This representation specifies one joint output on the two original tickets.

Operationally, if \(V\) comes within \(1/\lfloor\sqrt n\rfloor\) of any of the bank's translated cuts, repair immediately. Otherwise the bank bins at \(V+b_i r/C\) already agree with the true bins. Starting at \(H=1\), perform the certificate and double \(H\) until either repair is required or \(\Psi\) is more than \(\Delta_H\) from all address cutoffs, when the address bin is its uniform-reference bin. A repair finds the least prime by increasing trial division through \(p\), even if the triggering gcd was only a proper composite divisor. Enumerate the fewer than \(p\) offsets with their triangular multiplicities, sort their exact \(v\)'s, and finish on the retained tickets. Use initial ticket enclosures of length at most \((32n(K+1))^{-1}\), with \(K\) the total number of boundaries. Any overlap opens the corresponding gate. Further binary comparisons with exact rational endpoints have geometric unconditional tail, also after accounting for all \(O(p+K)\) potential endpoints by a union bound.

## Expected work on each native input

Write \(L=1+\operatorname{bitlength}(n)\). Independent uniform integer proposals followed by proven primality testing produce the specified uniform prime. The prime number theorem gives acceptance \(\gg1/L\) in this dyadic interval. Thus each event concerning the uniform prime has probability at most \(O(L)\) times its probability for an ambient uniform integer. [Prime number theorem, NIST DLMF](https://dlmf.nist.gov/27.2) · [Agrawal, Kayal and Saxena, *PRIMES is in P*](https://annals.math.princeton.edu/2004/160-2/p12).

A height costs \(O(H(1+\log H))\) divisions and gcds. At \(H>1\), reaching it requires that the address ticket at the preceding height was within \(O(\Delta_{H/2})\) of one of its reference cuts. This probability is \(O(K L/H)\), uniformly for every fixed pad and chosen cuts. The independent bank gate costs polynomial mean work because it opens with probability \(O(K/\sqrt n)\), and a repair costs \(O((p+K)\operatorname{poly}(L,\text{written bits}))\).

At a height \(H<p\), any prime divisor \(\ell\mid n\) exceeds \(H\). For a tested pair, \(z\) is therefore a unit modulo \(\ell\); the congruence \(Cz\equiv2h\pmod\ell\) selects one residue class of candidate pads. Its probability among the primes is \(O(L/\ell)\), by the ambient integer bound, since \(\ell\le n\ll n^3\). The union probability over tested pairs and native primes is \(O(L^2 H(1+\log H)/p)\). Multiply this by the preceding ticket bound, which is uniform conditional on \(C\), and by the \(O(p)\)-times-polynomial repair cost. Each height costs polynomial expected work. When trial division first reaches \(p\), the preceding ticket bound also pays for this final repair. There are \(O(L)\) heights. Sorting and ticket arithmetic add polynomial factors. This accounting includes a selected pad on which a large repair is common; the selection probability itself pays for that cost.

One may sample an arbitrary finite canonical partition of \(v/C\) by this method, along with the exact \(r\) and the entire written bank. Reporting the full \(v\) on every draw would resolve its native dependence on \(r\). In fact the one-report factoring receiver applies at these pads too: for full \(v,r\), test \(2\le d\le\sqrt n\) with circular distance \(|dv-r|_C\le\sqrt n\) by Euclidean floor sums. With *unconditioned* \(r,v\) the true \(p\) always passes and each competing \(d\) passes with probability at most \((4\sqrt n+1)/C\), since \(v\) is uniform and \(C\) is prime. That full numerical address remains outside the written-boundary cost.


## Finite controls

The implementation generated each disclosed prime by uniform integer proposals and FLINT's proven primality test. On eleven native inputs it checked 111 complete joint sampler calls against an independent exact conditional CDF evaluated by weighted Euclidean floor sums. Ninety-three calls opened the bank gate and fifteen opened a gcd repair. The other three cleared the public certificate, two on a 40-bit native composite and one on the 239-bit semiprime from the companion experiments. Each of these three checked 1,473,948 signed pairs after eliminating common sign symmetry. The 239-bit output agreed with exact inverse-CDF grading on both original tickets. Grading used known factors, whereas the production branch only used public divisions and gcds. The suite also checked 6,024 conditional windings, 312 offset weights and 400 signed floor-moment recurrences. These experiments test exact outputs and branch behavior; the input-by-input expected-work bound comes from the pad and ticket calculation above.
