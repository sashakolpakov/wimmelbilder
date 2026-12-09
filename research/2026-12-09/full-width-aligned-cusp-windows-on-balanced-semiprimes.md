# Full-width aligned cusp windows on balanced semiprimes

When the entire odd denominator \(c\) divides \(2N-jq\), its elementary cusp row has an explicit linear phase in the offset. Cancellation in that phase gives the same \(1/|j|\) bound previously obtained by narrowing the interval. It applies to **every contiguous interval in the moderate cusp range**, even one chosen after seeing both primes.

Use the native setup \(q=2^m\), \(X=\sqrt{q/m}\), \(V=2\pi m/\log 2\), \(t=2\pi V/q\), and \(e(z)=\exp(2\pi iz)\). Draw \(N=p_1p_2\) by taking independent uniform primes in two intervals with lengths and endpoints \(\asymp X\), whose entire product rectangle lies in a single native length band. Thus \(N\asymp X^2\), \(N\le q/(64m)\), and \(q\) is common. Constants fixing the rectangle are uniform across lengths. Let
\[
 1\le D\le C\sqrt m,\quad J\ge1,\quad \log(2J)=o(m).
\]
For every \(0<|j|\le J\), include every odd \(c\in[X/D,X]\) satisfying \((c,j)=1\) and \(c\mid 2N-jq\). At each such pair choose up to a fixed number of contiguous intervals \(I\subset[-C_1m,C_1m]\). All reduced numerators of the row use the same interval. The normalized full row \(H_c(I)\) sums \((2e^{tN}/q)e(-Na/q) A((a+iV)/q)\) over reduced \(h\bmod c\) and odd integers \(a\) with \(s=a-qh/c\in I\), where \(A(\tau)=\sum_{n\ge1}\sigma_1(n)e(n\tau)\). Including all indicated overlaps, we have
\[
 \mathbb E\sum_{j,c,I}|H_c(I)|
    \ll \frac{XD}{m}\log(2J).                                           \tag{1}
\]
Here the constants may depend on the rectangle, \(C,C_1\), and the allowed number of intervals per pair. [Native input law and unit-class prime-pair estimate](aligned-hard-cusp-windows-on-balanced-semiprimes.md#uniform-prime-pair-count-in-a-unit-product-class)

## Cancellation at a resonance of the entire denominator

Define
\[
 B_c(s)=\frac1{24}\left(1-\frac{q^2}{c^2(s+iV)^2}
                           -\frac{6iq}{\pi(s+iV)}\right),\qquad
 F_c(s)=\frac{2e^{tN}}q e(-Ns/q) B_c(s),\qquad
 A_c=\frac{1+X^2/c^2}{m}.
\]
The supremum and the total variation of \(F_c\) on \([-C_1m,C_1m]\) are \(O_{C_1}(A_c)\). Indeed the supremum follows from \(|s+iV|\ge V\), and differentiating gives a uniform \(O(A_c/m)\) bound over an interval of length \(O(m)\).

The variable \(k=ca-qh\) runs once through the odd integers coprime to \(c\) with \(k/c\in I\). Its numerator is \(h\equiv-\bar q k\bmod c\), where \(\bar q\) is an integer inverse of \(q\bmod c\). Therefore \(e(-Na/q)=e(-Ns/q)e(N\bar q k/c)\). Since \(c\mid 2N-jq\), write \(2N\bar q=j+bc\) for an integer \(b\). Oddness of \(k\) gives the exact phase identity
\[
 e(N\bar q k/c)=(-1)^b e(jk/(2c)).                                      \tag{2}
\]

The count of odd integers coprime to \(c\) on any real interval of length \(u\) differs from \(u\varphi(c)/(2c)\) by \(O(2^{\omega(c)})\). To see this, insert the Möbius sum for coprimality, and count odd multiples of each odd divisor with endpoint error at most a constant. Thus scaled sites \(s=k/c\) have density \(\varphi(c)/2\) per unit length on the offset axis, with the same discrepancy on every subinterval. Apply partial summation on \(I\) with \(G(s)=e(js/2)F_c(s)\). Its supremum plus total variation is \(O(A_c(1+m|j|))\). Up to the sign in (2), the elementary row equals
\[
 \frac{\varphi(c)}2\int_I e(js/2)F_c(s)\,ds
       +O\bigl(A_c2^{\omega(c)}(1+m|j|)\bigr).                           \tag{3}
\]
This estimate allows either endpoint convention and singleton intervals. One integration by parts bounds the integral by \(O(A_c/|j|)\), including its two endpoints. To compare the error, use \(\varphi(c)\ge c/(1+\log_2 c)\), \(2^{\omega(c)}=c^{o(1)}\), \(c\ge X/(C\sqrt m)\), and \(J=q^{o(1)}\). Uniformly throughout the range,
\[
 2^{\omega(c)}(|j|+m|j|^2)=o(\varphi(c)).
\]
Consequently \(\sup_I |H_c^{\rm pol}(I)|\ll A_c\varphi(c)/|j|\), where the supremum is over all admitted contiguous intervals.

## Population bound and the other Fourier modes

For fixed \(j,c\) with \((c,2j)=1\), resonance means \(p_1p_2\equiv j(q/2)\pmod c\), a unit product class. The two-coordinate upper sieve gives this event probability \(O(1/\varphi(c))\) on the prescribed rectangle. Multiplying by the elementary-row majorant and summing over \(j,c\) gives the right side of (1), since \(\sum_{X/D\le c\le X}(1+X^2/c^2)\ll XD\). [Prime-pair sieve](aligned-hard-cusp-windows-on-balanced-semiprimes.md#uniform-prime-pair-count-in-a-unit-product-class)

Uniformly over contiguous moderate intervals, the nonconstant contribution to a single row is at most \(X^{1/2+o(1)}\), by completion with the composite-modulus Kloosterman bound. For each input the total number of resonant pairs is at most \(\sum_{0<|j|\le J}\tau(|2N-jq|)=q^{o(1)}\). Here \(0<2N<q\) ensures these integers are nonzero, their sizes are at most \(q^{1+o(1)}\), and \(\tau(n)=n^{o(1)}\). The total nonconstant contribution in absolute value is therefore \(X^{1/2+o(1)}=o(X/m)\) pointwise, which is absorbed in (1). [Uniform hard-interval bound for the nonconstant modes](hard-moderate-cusp-rows-and-their-resonant-prime-denominators.md#all-denominators-after-removing-the-elementary-term)

If \(\log(2J)=O(m^{1/4}(\log m)^{3/4})\), the right side of (1) is \(o(X)\). With probability tending to one, even an input-dependent selection with complex weights of modulus at most one has absolute contribution below any fixed positive fraction of \(X\). The same statement holds conditionally on \(p_1\ne p_2\), an event of probability \(1-o(1)\). On that event \(\sigma_1(N)-(N+1)=p_1+p_2\asymp X\). The phase identity uses resonance modulo \(c\) itself. A resonance modulo a proper divisor from Möbius expansion gives no such identity over all the original sites.
