# Factored progressions and positive quadratic readings at a prescribed cutoff

Alexander Kolpakov — Thanksgiving 2026

Given an interval and a unit residue class, one can generate an exactly uniform member with its complete prime factorization in polynomial expected bit time over the range in Theorem 1. This permits a second conditioning operation. With the cutoff of the alternating quadratic reading already fixed, one can generate an exactly uniform positive modulus in a supplied interval and a supplied unit class, together with its factors and a uniformly chosen witness. The same construction estimates the size of this positive population to prescribed relative error. Throughout, logarithms are natural and interval endpoints are included.

## A uniform factored integer from a short progression

**Theorem 1.** Let integers \(A,H,M,c\) satisfy \(1\le H\le A\), \(M\ge1\), and \(\gcd(c,M)=1\). There is an absolute \(c_0>0\) such that, for sufficiently large \(A\), the algorithm below has polynomial expected bit cost whenever
\[
 \log(2MA/H)\le c_0 (\log A)^{2/3}(\log\log A)^{1/3}.                    \tag{1}
\]
It outputs an exactly uniform integer \(x\in[A,A+H]\) with \(x\equiv c\pmod M\) and its complete prime factorization. Finite bounded inputs can be handled by enumeration and emptiness is decidable directly from the input endpoints. In particular the modulus may be composite and supplied without its factorization.

The representation adapts the unconditioned interval construction in *Sampling factored integers in short intervals and positive quadratic readings*. Put \(T=H/M\) and \(Z=\lceil4(A+H)/T\rceil\). If \(A\le2Z^2\), draw directly from the progression and factor the result. This branch has bounded \(A\) under (1). Otherwise, for a target \(x>Z\) having a prime factor larger than \(Z\), let \(r\) be its largest prime factor. Otherwise, in the sorted list of all its prime factors with repetitions, take the shortest initial product reaching \(Z\) for \(r\). Set \(m=x/r\). Then \(m\le T/4\), and in the second case \(Z\le r\le Z^2\). Equal factors across the cut specify the same pair of integers. Under (1), \(Z=A^{o(1)}\) and \(T=A^{1-o(1)}\).

Choose uniformly among the powers of two \(D\le T\), and sample a uniform fully factored \(m\in[D,2D-1]\). For example, generate a uniform factored integer through \(2D-1\) and reject integers below \(D\). This has polynomial expected bit cost with certified primality tests. Reject if \(m>T\) or \(\gcd(m,M)>1\). Let \(r_0\) be the first integer at least \(\lceil A/m\rceil\) congruent to \(c/m\pmod M\), interpreting the modulus-one condition as unrestricted. Set
\[
 C_D=1+\lceil T/D\rceil,\qquad K_0=\lceil4(T+1)\rceil .
\]
Draw \(r=r_0+Mi\) with \(i\) uniform on \(0,\ldots,C_D-1\). Thin independently with probability \(D C_D/K_0\), which is at most one. The offset range covers every eligible \(r\), since its physical interval has length \(H/m\). Reject unless \(x=mr\in[A,A+H]\) and \(r\ge Z\). [Shoup, Sections 9.5–9.6 and 21](https://www.shoup.net/ntb/ntb-v2.pdf).

If \(r>Z\) is prime, accept precisely when every prime factor of \(m\) is at most \(r\). For the remaining candidates first reject if \(r>Z^2\) or \(m\) has a prime factor exceeding \(Z\). Factor the surviving \(r\) completely and test the sorted-prefix rule on the combined factors, including the requirement that every factor is at most \(Z\). Each target integer has exactly one accepted representation. With \(I=1+\lfloor\log_2 T\rfloor\) bands each representation has mass \(1/(I K_0)\) per attempt. There are at least \(\lfloor T\rfloor\) targets, so the mean number of attempts is \(O(\log A)\).

The more expensive branch factors a number of size at most \(Z^2\). Lenstra and Pomerance's unconditional expected complete-factorization bound on each such input is at most \(\exp(C_1\sqrt{z\log(2z)})\) times a polynomial in the written length, where \(z=\log Z\). The randomness of that algorithm is fresh. Put \(L=\log A\). A dyadic band where this branch can occur satisfies \(D\ge A/(2Z^2)\). Before any other rejection, a uniform \(m\) on that band has probability of being \(Z\)-smooth at most
\[
 2 D^{-\sigma}\prod_{p\le Z}(1-p^{-1+\sigma})^{-1},\qquad 0<\sigma\le1/4.       \tag{2}
\]
Indeed, multiply each smooth-integer term in the Dirichlet series at \(1-\sigma\) by \((2D)^{1-\sigma}\) to bound the count. The logarithm of the Euler product is \(O(e^{\sigma z}\log(2z))\), by the sum of the reciprocals of primes and the uniform bound \(p^{-1+\sigma}\le2^{-3/4}\). [Lenstra and Pomerance, Theorem 10.5](https://math.dartmouth.edu/~carlp/PDF/paper85.pdf), [Shoup, Section 5.3](https://www.shoup.net/ntb/ntb-v2.pdf).

For \(z\le\sqrt L\), use trial division through \(Z\), choosing \(\sigma=4/z\) when \(z\ge16\). Since \(\log D\ge L-2z-\log 2\), (2) pays for this cost. For bounded \(z\) trial division costs a constant number of binary divisions. For \(z>\sqrt L\), set \(\sigma=(\log L)/(10z)\). The positive logarithmic cost of the Euler product is \(O(L^{1/10}\log(2z))\), whereas the negative term is at most \(-L\log L/(11z)\) for sufficiently large \(A\). Under (1), after choosing \(c_0\) sufficiently small to account for the fixed rounding in \(Z\), we have
\[
 C_1\sqrt{z\log(2z)}\le L\log L/(30z),\qquad
 L^{1/10}\log(2z)=o(L\log L/z).
\]
This pays for the entire fallback on the unconditional dyadic proposal. No estimate about the distribution of primes or smooth integers within the requested residue class enters the argument. Multiplying the mean work of one trial by the inverse success probability proves Theorem 1 even when the cost of a trial depends on its outcome.

## Fixing the index of the quadratic reading

For an odd nonsquare \(w\), let \(C_w(t)\) count factorizations \(de=w\) with \(1\le d<e\) and \(d+e\le2t\). In the range \(w\le t^2<2w\), the mean
\[
 \frac1w\sum_{s\bmod w}\left|\sum_{j=-t}^t(-1)^j e^{2\pi i s j^2/w}\right|^2
 =1+4t-8 C_w(t).
\]
Indeed the unequal squared magnitudes can differ only by \(w\), and writing their difference as a product gives the stated factor pairs. Nonsquareness excludes a zero smaller magnitude in that count. Each pair contributes eight signed terms of weight minus one. Below, a positive modulus means one satisfying \(C_w(t)>0\).

**Theorem 2.** Supply positive integers \(W,B,t,M\) and a unit class \(a\bmod M\), with \(h=t^2-W\) and \(1\le B\le h\le W/64\). Suppose
\[
 \log(2MW/B)\le c_1(\log W)^{2/3}(\log\log W)^{1/3}                         \tag{3}
\]
for a sufficiently small absolute constant \(c_1>0\). For large \(W\) there is an exact uniform sampler over all odd nonsquare positive moduli \(w\in[W,W+B]\) in the supplied class at this one index \(t\). It returns the full factorization and a witness chosen uniformly among the witnesses for \(w\). Expected bit cost is polynomial in the input length. The cardinality of this same population can be estimated to relative error \(\epsilon\) and failure probability \(\delta\) in expected work polynomial in the input length, \(1/\epsilon\) and \(\log(1/\delta)\), for \(0<\epsilon,\delta<1/2\).

Let \(P=\sqrt W\), \(G=\sqrt h\) and \(M'=\mathrm{lcm}(2,M)\). Parity and the supplied congruence give one unit class \(a'\bmod M'\). Sample \(d\) uniformly with its factors on \([t-\lfloor G\rfloor,t]\). Reject nonunits modulo \(M'\). Every smaller operand of a witness is present because \(d\le t\) and \(d(2t-d)\ge W\). For each remaining \(d\), take \(e_0\) first in class \(a'/d\bmod M'\) at least \(\max(d+1,\lceil W/d\rceil)\). Draw a uniform **factored** member of
\[
 e=e_0+iM',\quad 0\le i<F,\qquad F=\left\lceil\frac{4B}{M'\lfloor P\rfloor}\right\rceil+2 .
\]
Theorem 1 gives this draw on the inclusive interval with endpoints \(e_0,e_0+(F-1)M'\). All starts are comparable to \(P\). Condition (3) gives \(B/M'=W^{1-o(1)}\), \(G=W^{1/2-o(1)}\), and the logarithmic resolution in (1) for the \(e\) draw is \(\log(M'W/B)+O(1)\). For the \(d\) draw it is at most \(\frac12\log(W/B)+O(1)\). Taking \(c_1\) small accounts for \(\log P=\frac12\log W\). The two physical interval widths are at most their starts for large \(W\), since \(B,h\le W/64\).

Reject unless \(w=de\in[W,W+B]\), \(d+e\le2t\), and \(w\) is nonsquare. Every witness occurs in the proposal. Indeed \(d\ge t-G\ge7P/8\), and the allowed \(e\) interval has width at most \(B/d\). Each witness has the same absolute proposal mass \(1/[(1+\lfloor G\rfloor)F]\). From the factors of \(d,e\), enumerate divisors of \(w\) and compute \(C_w(t)\). Accept independently with probability \(1/C_w(t)\). Thus every positive modulus has the same absolute mass per attempt, including those with several different witnesses.

To bound the work, take integers \(t-G/2\le d\le t-G/3\). They form a constant fraction of the initial interval and are smaller than \(P\) since \(t-P=h/(t+P)\le G/16\). Here \(G\gg M'\log W\), so whole periods give a fraction \(\gg 1/\log(2M')\) of units, using \(\varphi(M')/M'\gg1/\log(2M')\). The interval \([W/d,(W+B/4)/d]\) contains \(\gg B/(M'P)\) congruent candidates per such \(d\). Each passes the sum cutoff because \(d(2t-d)-W=h-(t-d)^2\ge3h/4\). At most \(O(\sqrt P)\) candidates can give a square, since the squarefree kernel of \(e\) would have to equal that of \(d\). This is negligible compared to \(B/(M'P)=P^{1-o(1)}\). The pre-thinning legality probability is therefore \(\gg1/\log(2W)\).

On a unit class modulo \(k\) in \([S,S+U]\) with \(S+U=O(P)\), every divisor pair has a member at most \(\sqrt{S+U}\). Each such divisor \(r\) is coprime to \(k\) and contributes at most \(1+U/(kr)\) multiples in the class. Consequently the mean of the divisor count \(\tau\) on this interval is \(O(\log(2P))\) whenever \(U/k\gg\sqrt P\). This applies to the initial draw of \(d\) and uniformly to every conditional draw of \(e\). Since \(C_{de}(t)\le\tau(de)\le\tau(d)\tau(e)\), the expected divisor work of an attempt is polynomial. Cauchy–Schwarz gives
\[
 \Pr(\mathrm{accept})=\mathbb E[\mathbf1_{\mathrm{legal}}/C_w(t)]
 \ge \Pr(\mathrm{legal})^2/\mathbb E[\mathbf1_{\mathrm{legal}} C_w(t)]
 \gg (\log(2W))^{-4},
\]
with both variables zero on illegal attempts. The exact acceptance probability is the desired population size divided by \((1+\lfloor G\rfloor)F\). For the count, run independent attempts until \(O(\epsilon^{-2}\log(1/\delta))\) successes, using a sufficiently large absolute constant, and multiply the observed success fraction by that denominator. The multiplicative Chernoff bounds at the two fixed trial counts on either side of the true mean stopping time imply the claimed guarantee. The lower bound on success pays for the expected work.

This applies, for example, when \(h/W\) and \(B/W\) are comparable to \(\exp(-C\sqrt{\log W})\) and \(M\) is polynomial in \(\log W\). Prescribing a singleton modulus would require \(B\) of constant size, well outside (3). The construction supplies labeled data and relative population counts for these local boxes. The all-input factoring reduction still needs the bit for an incoming modulus, or a new way to extract it from those counts.

## Two ways to specify a boundary

There are two different finite differences of interest. For an odd nonsquare input \(x\) with \(x\le t^2\le1.005x\), put \(W=x-\lfloor x/256\rfloor\). The difference between the positive counts on \([W,x]\) and \([W,x-1]\), at the same cutoff and in the same unit class containing \(x\), equals \(\mathbf1_{C_x(t)>0}\). Both intervals satisfy the geometric hypotheses. Absolute count errors below \(1/4\) suffice by rounding. In a macroscopic interval of this form the guaranteed population is \(\gg x/(M\log^4 x)\) when (3) holds, by the acceptance bound above. Converting the relative guarantee directly into a subunit error therefore calls for inverse accuracy numerical in \(x/M\), up to logarithmic factors. This diagnoses subtraction of separately estimated counts. A shared-randomness computation of the difference would need its own analysis.

There is an exact arithmetic test for a difference in the other variable. For odd nonsquare \(w\) in the common domain,
\[
 C_w(t)-C_w(t-1)=\mathbf1\{w=t^2-k^2,\quad 0<k<t,\quad t-k\text{ odd}\}.
\]
Each newly admitted witness has even operand sum exactly \(2t\) and is uniquely \((t-k,t+k)\). This is a difference of witness counts. A previously admitted witness can keep the positivity bit equal to one on both sides.

For a concrete family take an odd input \(b\) having at least two distinct prime factors, \(L_b\) its bit length, \(t=2b\,2^{L_b^2}\), \(h=\lfloor t^2/128\rfloor\), \(W=t^2-h\) and \(B=\lfloor h/2\rfloor\). Use the single unit class \(-1\bmod b\). Both \(t\) and \(t-1\) satisfy Theorem 2 for large \(b\). The just-admitted moduli correspond bijectively to the odd integers \(k\) in \([\lceil\sqrt{h-B}\rceil,\lfloor\sqrt h\rfloor]\) with \(k^2\equiv1\pmod b\). Their moduli are \(3\bmod4\), which already excludes all squares. Each of the \(2^{\omega(b)}\) roots, where \(\omega\) counts distinct prime divisors, has one odd lift modulo \(2b\), and its number of occurrences differs from that of every other root by at most one. The interval length is comparable to \(t\). Thus a uniform sample from the just-admitted moduli gives a proper factor by \(\gcd(k-1,b)\) with probability at least \(1/2-O(b/t)\). A sampler can return \(w\) alone since \(k=\sqrt{t^2-w}\). Primes and perfect powers can be tested separately.

Conversely, given the factorization of \(b\), choose a sign at each odd prime power and combine the signs by the Chinese remainder theorem, imposing odd parity as well. In that residue choose uniformly from a fixed number of progression offsets that covers the interval, rejecting any overshoot. This yields the exact uniform boundary sample and its two operands with constant expected proposals. The construction uses parameters of polynomial bit length in \(L_b\). It does not assert that a subexponential bound measured in \(\log t\) preserves its exponent in \(\log b\).

The positive population at \(t\) has size \(\gg t^2/(b\log^4 t)\) by Theorem 2. Only \(O(2^{\omega(b)}t/b)\) of those moduli are in the boundary. Consequently rejection from the uniform positive modulus at \(t\) needs \(\gg t/(2^{\omega(b)}\log^4 t)\) draws on this family. The two marginal samplers are available here, and exactly coupling their witness counts to sample this boundary would recover a factor.

## Finite checks

The exact-law checker compared every accepted representation with independent enumeration. Its main progression branch covered 42,767 target instances in 18 classes, including 163 tied largest primes and 4,103 smooth-prefix cases. A further 20 classes used the direct branch, including four empty classes. At the fixed cutoff, 738 witness instances yielded 728 positive modulus instances across 1,474 windows and residue classes. All proposal masses, reciprocal corrections and conditional witness probabilities agreed exactly. The initial test set had no positive modulus with two witnesses. Three prespecified additional products exercised that case in ten class instances. The archive retains both runs and the coverage amendment.

A separate executable used certified primality and the trial-division version of the sampler. In a fixed-seed run, all 64 factored progression draws and 24 fixed-cutoff positive draws passed independent division and witness checks. Four finite unit-class examples also agreed exactly with the square-root boundary formula. These programs test the finite laws and implement actual draws. The larger range in (1) uses the Lenstra–Pomerance bound on rare inputs in the proof.
