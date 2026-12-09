# Coarse observable digits of independent modal lifts

Let \(n=pq\) with distinct odd primes \(p<q\le Bp\), where \(B\) is a fixed public bound, and put \(L=\lceil\log_2(2n)\rceil\). A passive record returns an independent uniform unit \(u\bmod n\) and an estimate of the modal observable high digit at the square low \(u^2\bmod n\), with circular error at most \(W\). There is a verified factor receiver with a constant expected number of seven-record batches and additional expected work
\[
                    (1+W/\sqrt n)^7\operatorname{poly}_B(L).
\]
In particular an error of \(\sqrt n\operatorname{poly}(L)\) costs polynomial additional work. For sufficiently small \(c_B>0\), at \(W\le c_B\sqrt n\) it suffices to look for two candidate lifts per record. Errors may be chosen adversarially within the stated radius. A reported bin with known endpoints gives such an estimate by taking its midpoint and rounding the radius up.

The same bounds apply to estimates of a sampled common high digit at the low, using \(m=n^3 L\) independent observations of the centered square conditioned to have equal high digits. Draw the uniform unit first and take the conditional experiment at its square low. The cost above is in addition to acquiring the records. [Concentration at a specified low](factoring-from-doubled-lows-of-a-concentrated-centered-norm.md)

## A short integer in one modular interval

The record decoder itself applies to arbitrary odd \(n\). Write \(D\) for each whole prime power exactly dividing \(n\), and let \(r_D\) be the least signed residue of \(2(n/D)^{-2}u\bmod D\). Use \([u]_n=u\in[0,n)\). For the stationary modal word \(U_*\equiv u\bmod n\) the local congruence gives
\[
    2U_*\equiv\sum_D (n/D)^2 r_D\pmod{n^2}.
\]
If \(\sum_D 1/D<1\), the sum lies strictly inside \((-n^2/2,n^2/2)\). Thus it is the signed representative \(h\) of \(2U_*\bmod n^2\). There is an integer \(x=(h-2u)/n\) with
\[
  |x|\le K_0=\left\lceil\frac n2\sum_D\frac1D\right\rceil+2,\qquad
  y_*-\lfloor u^2/n\rfloor\equiv ux\pmod n.                                  \tag{1}
\]
Indeed if \(U_*=u+nj\), then \(x\equiv 2j\bmod n\), and \(y_*\) is the high digit of \(U_*^2\bmod n^2\). This uses the actual low representative \(u\). Take a public integer upper bound \(K\ge K_0\) with \(2K<n\). For \(n=pq\) the sum in (1) gives \(K_0=\lceil(p+q)/2\rceil+2\). One may use \(K=(1+\lceil\sqrt B\rceil)\lceil\sqrt n\rceil+2\), with bounded small exceptions handled by trial division. [Local mode congruences for whole prime powers](passive-modal-lifts-with-bounded-prime-support.md)

Suppose an integer estimate \(\widehat y\) has circular error at most integer \(0\le W<n/2\), and put \(a=\widehat y-\lfloor u^2/n\rfloor-W,\ b=a+2W\). List the integers \(x'\in[-K,K]\) for which some \(z\in\mathbb Z\) satisfies \(a\le ux'-nz\le b\). This interval in the integers handles wrapping directly. Since \(b-a<n\), each \(x'\) occurs at most once. Its indicator is
\[
         \left\lfloor(ux'-a)/n\right\rfloor-
         \left\lfloor(ux'-b-1)/n\right\rfloor .
\]
A prefix count is a difference of two floor sums, computable in polynomial bit time by the Euclidean algorithm. Explicitly, shift the indices to \(0\le i<d\), then reduce the slope and offset in \(\sum_i\lfloor(si+t)/n\rfloor\) by quotient and remainder. For \(0<s<n,\ 0\le t<n\), put \(J=\lfloor(s(d-1)+t)/n\rfloor\). Counting each positive height from \(1\) to \(J\) gives the sum as \(dJ-\sum_{j=1}^J\lfloor(nj-t+s-1)/s\rfloor\). The next reduced divisor is the Euclidean remainder, and a zero slope terminates. Find the first requested number of candidates by binary searches on prefix counts. Convert a candidate to a word by \(U'=(2u+nx')2^{-1}\bmod n^2\).

## Collision probability and lists

Write \(\|v\|_n=\min_z|v-nz|\). Differences of two distinct candidates satisfy \(1\le|t|\le2K\) and \(\|ut\|_n\le2W\). Every nonunit difference supplies a proper factor by \(\gcd(t,n)\), since \(2K<n\). Let \(N_u\) count all unit integers \(t\) in that signed range satisfying the distance test. Multiplication by each such \(t\) permutes the units. There are at most \(4W+1\) residues within the indicated distance, so
\[
                      \mathbb E N_u\le \frac{4K(4W+1)}{\varphi(n)}.             \tag{2}
\]
This estimate concerns the low alone and holds simultaneously for every allowed estimation error.

First request at most two candidates. An empty list abandons the batch. With a unique candidate and a valid modal estimate, (1) recovers the exact word. If there are two, test the gcd of their difference and abandon the batch on a unit difference. When \(N_u=0\), a record at the true modal digit always succeeds by a split or an exact lift. For balanced semiprimes, \(K=O_B(\sqrt n)\) and \(\varphi(n)>n/2\). The exact-lift algorithm on seven records has a fixed positive batch success probability \(\delta\) for all sufficiently large balanced inputs. A union bound using (2) makes the loss smaller than \(\delta/2\) for sufficiently small fixed \(c_B\) and \(W\le c_B\sqrt n\). [The seven-record lattice receiver](factoring-a-semiprime-from-independent-modal-lifts.md)

For the wider-error result take \(H=\lceil L(1+8K(4W+1)/n)\rceil\). Request at most \(H+1\) candidates. Test each difference from the first candidate for a proper gcd. If there are more than \(H\) candidates and those tests fail, \(N_u\ge H\), since the other \(H\) candidates gave distinct unit differences from the first. Abandon that batch. The loss per record is at most \(1/L\) by (2) and Markov's inequality. Otherwise retain the full list of at most \(H\) words, or end successfully with a factor. On every completed batch try the at most \(H^7\) tuples in the original lattice receiver, which has polynomial work on every tuple. Verify every factor. The unconditional probability of losing a favorable modal batch to a cap is at most \(7/L\). Every surviving favorable modal batch includes its correct tuple or has already produced a factor. This proves the stated work bound, with bounded small inputs handled directly. If \(W\ge n/2\), trial division also fits the stated bound.

For the sampled common high digit, the chance that any of seven words is nonmodal is at most \(7(n-1)e^{-\pi^2 L}\). Subtract this probability as well, then restart with fresh independent records after any miss. The bound in (2) also quantifies ordinary record decoding beyond the balanced case when a suitable public \(K\) is available. A factoring conclusion there requires a receiver for the resulting batch of exact lifts and its own list-size bound.
