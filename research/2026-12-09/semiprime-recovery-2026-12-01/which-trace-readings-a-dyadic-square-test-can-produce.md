# Which trace readings a dyadic square test can produce

There is a classical, polynomial-time way to generate the output of a three-bin Fourier measurement for every requested binary mask at the full bit width. It uses the square condition modulo a power of two, the actual real interval for the trace, and the separation of the useful location from the reference modulo 3. On inputs where the integer square root has enough factors of 2, adjusting the reference strength gives a sufficiently correlated reading for the quarter-cost decoder. The calculation also quantifies the loss when the modular test admits many other locations.

Use the [integer trace and three-bin reader](a-known-reference-and-three-fourier-bins.md). After the elementary screens, \(N=pq\) has two distinct odd prime factors different from 3. Set \(K=\lceil\log_3 N\rceil,\ M=3^K N,\ n=\lceil\log_2(2N+1)\rceil,\ L=n+1\). The useful integer \(b_*\) satisfies
\[
 b_*\in I=[\sqrt M,\sqrt{4M/3}],\qquad 3\mid b_*,
 \qquad b_*^2-M=s_*^2.
\]
The known reference occupies a nonzero residue modulo 3. The interval contains \(\Theta(2^n)\) integers and is inside \([0,2^n)\). For \(b\) in that full binary range define
\[
 w(b)=\mathbf1_{I}(b)\mathbf1_{3\mid b}
       \#\{v\bmod 2^L:v^2=b^2-M\bmod 2^L\}.
\]
The definition sums over all modular square roots. Enforcing a second real interval on \(v\), or implementing an arbitrary hash filter, would change the calculation. The results below for useful locations are for semiprimes.

## Exact computation for any requested mask

Write \(\chi_a(b)=(-1)^{a\cdot b}\) using the \(n\) binary digits, and put
\[
 W=\sum_b w(b),\quad E_2=\sum_b w(b)^2,\quad A(a)=\sum_b w(b)\chi_a(b).
\]
All three integers can be computed in \(\operatorname{poly}(n)\) bit operations given \(N,a\). The key is that the unfiltered weight is constant on a list of \(O(n)\) disjoint classes, each prescribing just the low binary digits of \(b\).

For \(z=b^2-M\), let \(v\) be its 2-adic valuation truncated at \(L\). When \(v=L\), the weight is \(2^{\lfloor L/2\rfloor}\). Otherwise it is zero for odd \(v\). For \(v=2j<L\), set \(g=\min(3,L-2j)\). The unit part must equal 1 modulo \(2^g\). If it does, the weight is \(2^j\) times \(1,2,4\) for \(g=1,2,3\), respectively. This follows by dividing a root by \(2^j\) and counting the roots of an odd unit square. For odd squares modulo \(2^e\), \(e\ge3\), the four roots consist of two opposite residues and their translates by \(2^{e-1}\), as follows by taking valuations of the difference of two squares.

Thus the positive classes for \(v=2j\) solve \(b^2=M+2^{2j}\bmod 2^{2j+g}\). There are at most four when \(j>0\), since the right-hand side is odd. When \(j=0\) the modulus is at most 8 and can be tested directly. The zero-discriminant classes solve \(b^2=M\bmod 2^L\). Find all classes by trying the two lifts per surviving odd root at each level. A class at width \(n+1\) can be intersected directly with the \(n\)-bit domain. The different valuation cases are disjoint.

For each class, sum \(\chi_a(b)\) over its members in \(I\) divisible by 3. A digit recurrence from the most significant bit keeps the residue modulo 3 and the comparison flag against an endpoint. It admits only the prescribed low bits and multiplies the contribution by \((-1)^{a_i b_i}\). Subtract two prefix sums to enforce \(I\). Replacing the signs by ones gives the class size, allowing its contributions to \(W,E_2\) to be computed with the same work. Integer interval endpoints use square roots with directed rounding. Counts and weights have \(O(n)\) bits.

## The price of a useful correlation

Use a positive rational reference amplitude \(R\) and put the useful-side amplitude \(A(a)\) in residue zero. Then
\[
 \Pr(J=0)=\frac{(R+A(a))^2}{3(R^2+A(a)^2)},\qquad
 F_R(a)=\mathbb E\!\left[\frac{3\mathbf1_{J=0}-1}{2}\right]
       =\frac{R A(a)}{R^2+A(a)^2}.
\]
The other two bins have equal mass. The probabilities are rational and can be sampled exactly in expected polynomial time for polynomial-bit \(R\). The bounded mean can also be returned directly to the list decoder, to prescribed precision.

For the equal-total-weight reference \(R=W\), every fixed \(b\) has
\[
   |\mathbb E_a F_W(a)\chi_a(b)|\le \sqrt{\mathbb E_a F_W(a)^2}
   \le\sqrt{E_2}/W\ll \sqrt{n/2^n}.
\]
Here \(a\) is uniform and Walsh orthogonality gives \(\mathbb E_a A(a)^2=E_2\).
To see the uniform estimates, one positive class of bounded modulus always exists. For \(M=7,3\bmod8\) take \(b=0,2\bmod4\), respectively. For \(M=5\bmod8\), solve \(b^2=M+4\bmod32\). For \(M=1\bmod8\), solve \(b^2=M+16\bmod128\). In the last two cases the odd right-hand sides are 1 modulo 8, so a class exists. Combining with divisibility by 3 preserves positive constant density on the stated interval. Thus \(W\gg2^n\). For the second moment, a squared weight is at most \(16\cdot2^v\). For \(1\le j\le L\), at most \(4(2^{n-j}+1)\) values of \(b\) satisfy \(2^j\mid b^2-M\). Summing these bounds with weights \(2^j\) gives \(E_2=O(n2^n)\). The displayed bound concerns the mean response for each mask. It does not assert small variance for a single detector shot.

Changing the reference strength gives a positive result at a heavy location. For any \(w(b)>0\) choose \(R=E_2/w(b)\). With \(x=A(a)/R\), the inequality \(|x-x/(1+x^2)|\le x^2/2\) gives
\[
  \mathbb E_a F_R(a)\chi_a(b)\ \ge\
       \frac{w(b)}R-\frac{E_2}{2R^2}
       =\frac{w(b)^2}{2E_2}.
\]
Every positive \(w(b)\) belongs to the \(O(n)\) weight levels above. Trying all their reference strengths requires no information about the hidden location. In particular put \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). If
\[
          2v_2(s_*)\ge n-CQ_N
\]
for fixed \(C\), the square-root count gives \(w(b_*)^2\gg 2^{n-CQ_N}\), also when \(2v_2(s_*)\ge L\). The reading has correlation at least \(\exp(-O_C(Q_N))\). Trying the reference levels and applying the verified Hadamard decoder at this lower bound costs \(L_N[1/4,O_C(1)]\), including the generation of its readings. This is a fixed-input sufficient condition. It does not cover typical large odd parts of \(s_*\).

There is an arithmetic check on exactly what this positive result buys. Sample \(b\) with probability \(w(b)^2/E_2\) by selecting its low-bit class with weight equal to class size times squared weight, then sampling uniformly in the resulting arithmetic progression inside \(I\). Test \(b^2-M\) for an integer square and verify the proper divisor. On the same condition this direct algorithm succeeds at the same exponential scale. Equivalently one can enumerate the high-valuation classes at that scale.

The condition occurs on an explicit population. Let \(X=2\cdot3^{j-1}\) and use all prime pairs \(X\le p<q\le3^j\). Then \(K=2j\) and \(s_*=3^j(q-p)/2\). Write \(n_+\) for \(\lceil\log_2(2\cdot3^{2j}+1)\rceil\). Take any integer \(r=\Theta((\log X)^{1/4}(\log\log X)^{3/4})\), and \(D=2^{1+\lceil(n_+-r)/2\rceil}\asymp X2^{-r/2}\). With \(J\asymp X/\log X\) primes, Cauchy–Schwarz gives at least \((J^2/D-J)/2\) pairs in shared residue classes modulo \(D\). Since \(J/D\to\infty\), a fraction \(\gg 2^{r/2}/X\) of the pairs satisfy \(2v_2(s_*)\ge n-r\). This counts inputs on which an informative response is actually available, without an assumption on prime distribution in individual residue classes.

## How far arbitrary gain can go before the real cuts

For the pure local distribution \(\mu_n\), omit both cuts and divide the square-root count by \(2^n\). This is the law of \((x+M/x)/2\bmod2^n\) for uniformly odd \(x\bmod2^{n+1}\). Indeed \(x=b+v\) bijects the roots defining each weight with its odd preimages. The law projects consistently to \(\mu_s\) at each smaller width \(s\).

Allow any bounded response in \([-1,1]\) depending on a nonzero mask only through its highest set bit \(s-1\) and the exact scalar \(\widehat\mu_n(a)=\mathbb E_b\chi_a(b)\). This allows unbounded input gain, sign thresholds, and an arbitrary rule for zero. For an integer \(r\ge0\) with \(n-r\ge6\), correlation of magnitude at least \(2^{-r}\) with \(\chi_a(b)\) forces one of three conditions at the single modulus \(2^{n-r-3}\):
\[
                       b=0,\qquad b=-2,\qquad b^2=M
                       \pmod {2^{n-r-3}}.
\]
There are at most \(48\cdot2^r\) candidate integers, directly enumerable from \(M,n,r\).

To prove this, in band \(s\) write \(a'\) for the low \(s-1\) mask bits. The scalar being postprocessed is the sum over \(v<2^{s-1}\) of
\[
  (-1)^{a'\cdot v}\bigl(\mu_s(v)-\mu_s(v+2^{s-1})\bigr).
\]
For \(s\ge6\) the two discriminants differ by a multiple of \(2^s\). If \(v_2(v^2-M)<s-2\), the valuation and all unit bits required in the square-root formula at width \(s+1\) agree. Thus only \(v\) with \(v^2=M\bmod 2^{s-2}\) can contribute. The scalar, and any function of it, is unchanged on cosets of the binary orthogonal complement of the span of these \(v\)'s in \(\mathbb F_2^{s-1}\). The Fourier coefficient on this mask band at \(b\) can consequently be nonzero only if its low \(s-1\) digits belong to that span.

Projected modulo \(2^{s-3}\), the possible \(v\)'s have only two values, \(z,-z\), when roots exist. Since \(z\) is odd, the bitwise XOR of these values has every bit except the lowest set, which is \(-2\bmod2^{s-3}\). The projected span is therefore contained in \(0,-2,z,-z\). With no roots the span contains just zero. Bands with \(s<n-r\), including the zero mask, have total probability \(2^{-r-1}\). A coefficient of the claimed size needs a nonzero contribution from a remaining band. Reducing that band's congruence to \(2^{n-r-3}\) proves the conditions and the count.

This last enumeration covers the full-width dyadic moment followed by scalar postprocessing. The arbitrary-gain proof does not transfer through a real interval cut, a separate condition modulo 3, or a postprocessor combining several distinct moments. For the real-interval and modulo-3 measurement, exact evaluation and the equal-weight and heavy-location results above apply. Acquiring an inverse-quarter correlation on the remaining fixed inputs is open.
