# Factor coefficients after clipping crossed Fourier readings

For the crossed modular-inverse arrays, one uniform pair of residual labels has an exact mean with Fourier coefficient one at each prime factor. Consider applying a bounded scalar response to each product before taking the mean. The response may depend on the input and both residual labels, and its thresholds and gains may be chosen separately on every input. If its total variation is bounded, its mean has an inverse-quarter-size coefficient at either factor on at most a \(Y^{-1+o(1)}\) fraction of prime pairs in \([Y,2Y]\). The proof counts possible factor frequencies directly. [Crossed modular-inverse Fourier readings](crossed-modular-inverse-fourier-readings.md)

## The observable and its common orderings

Write \(N=pq\) with primes \(3<p<q<2p\), and put \(X=\lceil\sqrt N\rceil\). Let \(T,C\) be the least powers of 2 and 3 at least \(5X\), respectively. Let \(U\) be the least power of two exceeding \(64X^2\). Use the same even real window \(w_X\) for all inputs with this \(X\). The original window equals one on \(|x|\le7X/4\) and vanishes outside \(|x|\le9X/4\). Its precision parameter \(b\) can be any fixed function of \(X\). Write \(e_D(z)=\exp(2\pi i z/D)\), with divisions inside a modular phase taken at its own modulus. The arrays are
\[
\begin{split}
 B_2(a;c,t)&=\sum_{2\nmid x} w_X(x)e_U(ax)e_C(cx)e_T(tN/x),\\
 B_3(c,t)&=\sum_{3\nmid y} w_X(y)e_C(cN/y)e_T(ty).
\end{split}
\]
Both are real by pairing opposite coordinates. For independent uniform \(c\bmod C,t\bmod T\), the raw mean of \(B_2\overline{B_3}\) is \(2\cos(2\pi ap/U)+2\cos(2\pi aq/U)\) for sufficiently large inputs. Indeed the two character averages impose \(xy=N\pmod{TC}\), which forces equality on the windows. Only the four signed ordered proper-factor pairs survive.

For each \(N,c,t\), allow a scalar function \(\Phi_{N,c,t}:\mathbb R\to[-1,1]\) of total variation at most \(V\). Form
\[
 H_N(a)=\mathbb E_{c,t}\,\Phi_{N,c,t}\bigl(B_2(a;c,t)\overline{B_3(c,t)}\bigr).
\]
This includes hard clipping to \([-1,1]\) after any shift and positive or negative gain, sign thresholds, and rejection to zero on any label set specified independently of \(a\). For example, the total variation of a monotone response with values in \([-1,1]\) is at most two, regardless of the gain. More generally the proof allows any response of variation at most \(V\) as a function of \(B_2\), including choices made using the value of \(B_3\).

Set \(s=Nt\pmod T\). Multiplication by \(N\) permutes the binary labels. At each fixed \(X,c,s\),
\[
 A_{c,s}(a)=\sum_{2\nmid x} w_X(x)e_U(ax)e_C(cx)e_T(s/x)
\]
is one real array common to every such input. For the corresponding \(t=N^{-1}s\), the other factor \(B_3(c,t)\) is constant as \(a\) varies. Multiplication by that scalar preserves or reverses order, or gives a constant. Consequently the effective function of \(A_{c,s}\) has variation at most \(V\). The law of \((c,s)\) is common across inputs. The same argument applies when \(c\) is uniform on ternary units and \(t\) on odd binary labels, or for any other sampling rule whose transported law of \((c,s)\) is common at fixed \(X\).

## A bound for all thresholds at once

For any permutation of the \(U\) addresses, let \(P_j\) be its first \(j\) addresses, including \(P_0=\varnothing\). Use the normalization \(\widehat f(k)=U^{-1}\sum_a f(a)e_U(-ka)\). Then
\[
 \sum_{k\bmod U}\max_{0\le j\le U}|\widehat{\mathbf 1}_{P_j}(k)|^2
 \le (1+\log_2 U)^2.                                             \tag{1}
\]
Indeed at each depth the dyadic blocks of the permutation partition the address set. By Parseval the sum of the squared Fourier coefficients over all blocks at that depth and all frequencies is one. Each prefix is a disjoint union of at most one block at each depth. Cauchy–Schwarz bounds its squared coefficient by \((1+\log_2 U)\) times the sum of squared coefficients over all blocks at all depths at that frequency. This bound holds simultaneously for every prefix, proving (1).

For each \((c,s)\), order the addresses by \(A_{c,s}(a)\), breaking ties in a fixed way. Let \(L_{c,s}(k)\) be the maximum in (1) before squaring, in this ordering. For a scalar response of variation at most \(V\), summation by parts gives Fourier coefficient at most \(V L_{c,s}(k)\) in absolute value at \(k\ne0\). In detail, the response along the ordered addresses is its last value plus a sum of prefix indicators weighted by adjacent differences. Their absolute weights sum to at most \(V\), and the constant contributes zero. Thus even though each input chooses its own responses,
\[
 |\widehat H_N(k)|\le V L_X(k),\qquad
 L_X(k)=\mathbb E_{c,s}L_{c,s}(k),\qquad
 \sum_k L_X(k)^2\le(1+\log_2 U)^2.                                \tag{2}
\]
The last inequality is Jensen's inequality followed by (1). These are bounds on coefficients of the actual nonlinear mean.

## Counting prime pairs

At fixed \(X\), (2) leaves at most \(V^2(1+\log_2 U)^2/\eta^2\) possible nonzero frequencies with coefficient of magnitude at least \(\eta\), common to all inputs. The candidate prime factors are less than \(U/2\). Each candidate prime \(r\) belongs to only \(O(1)\) balanced pairs at that \(X\), since the complementary prime lies in \(((X-1)^2/r,X^2/r]\) and \(r\asymp X\). This counts success at either \(p\) or \(q\); the negative frequencies have the same magnitudes since \(H_N\) is real.

There are \(O(Y)\) possible \(X\) for \(Y\le p<q\le2Y\). By the prime number theorem this population contains \(\asymp Y^2/\log^2Y\) unordered pairs. The fraction admitting a response as above with coefficient at either factor of magnitude at least \(\eta\) is therefore
\[
                 O\!\left(\frac{V^2(1+\log Y)^4}{Y\eta^2}\right). \tag{3}
\]
If \(V,\eta^{-1}\le\exp(O(Q_Y))\), with \(Q_Y=(\log Y)^{1/4}(\log\log Y)^{3/4}\), this is \(Y^{-1+o(1)}\). A choice among \(S\) window/precision prescriptions fixed in advance for each \(X\) costs a factor \(S\) in (3), so \(S\le\exp(O(Q_Y))\) preserves that conclusion. Sharp thresholds in (3) are allowed even when comparing an approximate array value with the threshold would need extra precision. Responses depending on the requested address \(a\), joint processing of multiple products, and general oscillatory responses with larger variation require separate analysis. For example, an average absolute error below \(1/8\) relative to the raw mean divided by four would force a coefficient of magnitude at least \(1/8\) at each factor, by the Fourier triangle inequality. Equation (3) counts this Fourier contrast on the specified population. Algorithms using other features and separate factor exits have different success events.

## An exactly computable high-order average

A change to the binary array permits an individual full-order ternary character to be retained through the binary-label average at polynomial bit cost. Set \(K=8\), \(M=KC\), and use output modulus \(M\). In \(B_2\) replace the weighted \(x\)-sum by one unweighted complete system of residues modulo \(T\), restricted to odd \(x\); choose fixed integer representatives. Retain the original \(y\)-window in \(B_3\). For each \(a\bmod M\) write \(a/M=j/K+l/C\pmod1\) by CRT and set \(c=-l\bmod C\). The product of the linear \(x\)-phases is then \(e_K(jx)\). Averaging the product over all \(t\) selects the unique representative \(x=N/y\bmod T\) for each odd \(y\) prime to 3. Since \(K\mid T\), the answer is independent of the representative and equals
\[
 F_N(a)=\sum_{(y,6)=1}w_X(y)e_M(aN/y)=F_X(aN),\qquad
 F_X(s)=\sum_{(y,6)=1}w_X(y)e_M(s/y).                              \tag{4}
\]
The ternary component of the remaining character has order \(C\) whenever \(3\nmid a\), and the full character has order \(M/\gcd(M,a)\). The planted cyclic coefficients in (4) at \(p,q\) equal one, since modular inversion is injective on the unit coordinates in the support, whose diameter is less than \(M\), and \(w_X(p)=w_X(q)=1\).

For completeness, periodize \(w_X\) modulo \(M\). With the original window it is the convolution of the indicator of \([-2X,2X]\) and \(J=b+40\lceil\log_2(2UTC)\rceil+40\) uniform intervals of radius \(m=\lfloor X/(4J)\rfloor\). If \(X\ge8J\), the Fourier expansion needs only the \(O(MJ/X)=O(J)\) modes of circular absolute index at most \(8MJ/X\). Beyond these modes the geometric sum of a normalized interval has magnitude at most \(1/2\), so the discarded coefficient one-norm is at most \((4X+1)2^{-J}\). Complete each retained mode into \(\sum_{y\bmod M}^{*}e_M(hy+aN/y)\). CRT splits it into a sum at 8 and a sum at \(C\), multiplied together with unit twists in the phases. At the ternary modulus let \(g\) be the common gcd of both coefficients and the modulus. For \(g<C\), reduction contributes a factor \(g\) from the unit lifts; for \(g=C\) the sum is \(\varphi(C)\). If the reduced modulus is \(3^v\), \(v\ge2\), expand each unit as \(y=y_0+3^{\lceil v/2\rceil}z\). Orthogonality in \(z\) enforces \(h'y_0^2=b'\pmod{3^{\lfloor v/2\rfloor}}\) for the reduced coefficients \(h',b'\). If needed invert the variable to put the unit coefficient first. At most two unit roots survive at the half modulus, found by successive lifting, with at most three lifts each. At reduced modulus 3 use direct summation. Each retained term thus uses polynomially many bit operations in \(b+\log N\); the size of a complete sum is at most \(M\), so the discarded tail costs less than \(2^{-b}\) with slack for numerical evaluation. If \(X<8J\), all the coordinates can be tabulated in time polynomial in \(J\).

For an address-independent bounded-variation response to the scalar (4), the frequency \(p\) becomes \(pN^{-1}=q^{-1}\bmod M\) in the common \(F_X\) ordering. Distinct possible complementary primes at fixed \(X\) have distinct inverses. Applying (1) in that ordering gives (3) also for this changed observable, using dyadic zero-padding in the ordering when \(M\) is not a power of two. This example prices a high-order average at each prescribed address while keeping all the other unit coordinates visible in (4).
