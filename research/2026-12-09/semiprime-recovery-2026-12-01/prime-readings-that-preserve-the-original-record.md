# Preserving the original record with one fresh prime

Fix an odd semiprime \(N=pq\) with distinct primes and a dyadic modulus \(M=2^b,\ b\ge3\). On a good two-tag table, two reusable labeled primes suffice to lift **each supplied unit \(x\bmod N\)** to an explicitly factored integer with specified high and low bits. The output is \(cW\) with a single new prime \(W\) and \(c\) either 1 or one of the shared primes. It represents the very same \(x\bmod N\), even when the bit requests depend on \(x\). If the input record comes with labels, the fresh prime itself has known labels. Retrying internally for the same \(x\) preserves the input distribution.

The earlier blind one-or-two-prime sampler already produced a factored representative of a prescribed unit class in polynomial expected work. Here the shared primes are labeled and reused across requests, and the output can be restricted to a thin binary prefix interval. The argument also gives a way to retain the entire candidate-sign vector of a supplied product while modifying its high bits. [Earlier blind sampler, §2](../wimmelbilder/notes/two-prime-target-record-source.md) · [Prime readings at prescribed binary digits](labeled-primes-with-prescribed-binary-digits.md)

## The uniform conditional cost

Let \(H\ge N\) be a candidate bound. Generate labeled primes \(c_i>H\), all \(1\bmod M\), by the preceding prime sampler until their two observed tag vectors span \(\mathbb F_2^2\). Keep two pivot primes. On the good table the two tags are independent quadratic characters on \(U_N\) and span its real character group. Each of the three nonzero combinations is negative with probability at least \(1/3\) on a fresh neutral prime. Thus each proper span increases with probability at least \(1/3\), and at most six neutral primes are needed in expectation. Write \(B\) for an upper bound on the bit lengths of the pivots, available directly from the bank construction.

For a supplied \(x\in U_N\) and an odd suffix \(a\bmod M\), put \(Q=NM\) and let \(r\bmod Q\) have components \(x,a\). An output prefix \(j\) of length \(g\) after its leading one specifies \([A,A+D)\), where
\[
             A=2^F+j2^{F-g},\qquad D=2^{F-g}.
\]
For example use \(F=4(B+1)+C(\lceil\log_2(2QH)\rceil+g+1)^3\) with a sufficiently large absolute constant \(C\). Choose \(c\) uniformly from \(1,c_1,c_2\). Draw **one** uniform integer \(W\equiv r/c\bmod Q\) in \([A/c,(A+D)/c)\). Return \(c,W\) if \(W\) is prime. Otherwise redraw the pivot choice and the candidate, retaining \(x,a,j\). All interval endpoints and the sampling of the progression use integer arithmetic.

For a fixed pivot the prime theorem used in the preceding note applies with modulus \(Q\), throughout this smaller interval. It has relative width comparable to \(2^{-g}\), and its left endpoint has logarithm comparable to \(F\). The absolute error relative to the ordinary prime main term is \(O(Q\,2^g F e^{-c_0\sqrt F})\), bounded by \(1/4\) by construction. Possible rounding or an endpoint prime costs \(O(1)\) in a count and is absorbed by the same choice of \(F\). All proposed integers exceed \(H\). If there is no exceptional character, every choice of \(c\) gives prime probability \(\gg1/F\). This follows by dividing the lower prime count \(\gg D/(c\varphi(Q) F)\) by the progression length, at most \(D/(cQ)+1\).

If there is an exceptional character modulo \(Q\), its odd component is nonprincipal: real dyadic characters alone have no exceptional real zero. The two pivots span the odd squareclass group and their dyadic residues are 1. For any \(r\), at least one of \(1,c_1,c_2\) therefore gives \(\chi_*(r/c)=-1\). For that choice the exceptional term adds to the ordinary prime main term. Each new trial has success probability \(\gg1/F\) uniformly in the supplied \(x\), including targets chosen after seeing the pivot bank. Neither \(\chi_*\) nor the favorable pivot needs to be identified. The accepted pivot and representative can be success-biased. The source of \(x\) is unchanged, since expected work is bounded conditional on every \(x\) and the same \(x\) is held through all trials. The prime label is \((W/s)=(x/s)(c/s)\) for each observed tag. If \(x\) has no supplied label, this formula requires that additional information. [Montgomery and Vaughan, Corollary 11.20](https://ndl.ethernet.edu.et/bitstream/123456789/23715/1/Hugh%20L.%20Montgomery.pdf#page=400)

All setup and per-request work is polynomial in the written parameters on good tables. The ordinary unknown-table scheduling can cap setup and requests on *all* tables and count truncations as failed attempts. A fixed time cap can change the law of successful \(x\)'s. For retaining the exact good-table input law the statement above uses its conditional expected-time version.

## Preserving all candidate readings at once

There is a different application for a known positive product \(V\) of address primes exceeding \(H\), with an existing suffix \(a\bmod M\). To give \(V\) the desired prefix while retaining its original residue and all its candidate signs, use the same pivot choices to find \(z=cW\equiv1\bmod Q\). Restrict \(W\) to
\[
          \left[\frac{\sqrt{A/V}}c,\frac{\sqrt{(A+D)/V}}c\right).
\]
Use \(F=2\operatorname{bitlength}(V)+6(B+1)+C(\lceil\log_2(2QH)\rceil+g+1)^3\). The logarithm of the left endpoint is \(\asymp F\), every candidate exceeds \(H\), and the relative interval length is \(\asymp2^{-g}\) by the difference-of-squares formula. Integer comparisons after squaring give both endpoint cutoffs exactly. The same favorable-class proof gives \(O(F)\) expected trials. Output \(V'=Vz^2\) with its known factorization. Then
\[
  A\le V'<A+D,\qquad V'\equiv V\bmod NM,\qquad
  (V'/h)=(V/h)\quad\text{for every positive odd }h\le H .
\]
The final identity uses \(\gcd(z,h)=1\). This simultaneously restores the prefix of a product word in the preceding construction and preserves its exact conditional sign law. It can be applied after the random subset and the base prime are fixed. Every word gets its own successful completion, so their relative probabilities are preserved. The prime added as a square contributes no new sign information.

## When a prime density gives a chosen sign

Fix a separate common prime interval and suffix \(1\bmod M\) as in the preceding note, using fresh good-table \(x\)'s on each proposal. For every supplied unit \(T\), use \(Tx\bmod N\) in the CRT proposal while keeping the observed tags of \(x\). Write \(v\) for any nonzero word of the two tags and \(\mu_v\) for its mean on accepted proposals at \(T=1\). Translation of uniform \(x\) gives the exact identity
\[
    \mathbb E[\chi_v(x)\mid \text{accepted at }T]=\chi_v(T)\mu_v .
\]
Acceptance has the same probability for every \(T\). The fixed-multiplier correlation test already used this translation. The prime-density formula identifies a specific source of bias here. At the common modulus \(Q\), if an exceptional character is present with odd component \(\chi_{v_*}\), put \(\theta=I_\beta/I\). Orthogonality in the odd residue gives \(\mu_{v_*}=-\theta+O(\varepsilon)\), with both other nontrivial means \(O(\varepsilon)\). Without an exceptional character all three means are \(O(\varepsilon)\). Here \(\varepsilon\) may be taken as an absolute constant times \(Q2^g L e^{-c_1\sqrt L}\) with the common interval length parameters of the preceding note.

If \(\theta\ge\gamma>0\) and those errors are at most \(\gamma/8\), calibration at \(T=1\) identifies \(v_*\) with arbitrarily high confidence. Calibration and one shifted test take \(O(L\gamma^{-2}\log(1/\delta))\) expected proposals for error probability at most \(\delta\), by concentration of the signed means. The comparison recovers \(\chi_{v_*}(T)\). More generally a sufficiently biased neutral mean, independently certified on fresh records, suffices by the translation identity. On a good semiprime table the public Jacobi character has known coordinates: evaluate it on the two pivot primes and solve the two binary equations. If \(v_*\) is independent of Jacobi, these two evaluations give both hidden tag values at \(T\). If \(v_*\) is Jacobi, its value is already public. A reciprocal bias and precision costs within the quarter budget keep this conditional measurement within that budget. The prevalence of a strong proper exceptional component has no lower bound here, and sign evaluation on a supplied integer still leaves conductor decoding open. [Earlier fixed-multiplier test](linear-bit-prime-addresses-and-fixed-multipliers.md)
