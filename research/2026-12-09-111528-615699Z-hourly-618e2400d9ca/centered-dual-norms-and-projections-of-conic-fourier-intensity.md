# Projections and centered dual norms of conic Fourier intensity

Fix an odd integer \(n>1\), set \(M=n^2\), and let \(\lambda\) be a unit modulo \(M\). Put \(Q(x,y)=x^2+\lambda y^2\), \(B(r,s)=r_1s_1+\lambda r_2s_2\), and \(D(a,b)=a^2+\lambda^{-1}b^2\). For \(d\mid M\) let \(T(d)=\{r\bmod d:Q(r)=1\}\). With \(e_d(t)=\exp(2\pi it/d)\), draw the Fourier frequency \(f\in(\mathbb Z/M)^2\) with probability
\[
 \frac{|S_M(f)|^2}{M^2|T(M)|},\qquad S_M(f)=\sum_{r\in T(M)}e_M(f\cdot r).
\]
The input is the binary integer \(n\). We use prime powers to prove the distribution identities.

## An exact sampler for both reduced coordinates

**Projection theorem.** For any supplied \(d\mid M\) such that every prime of \(n\) divides \(M/d\), the full pair \(f\bmod d\) has the following law. Choose \(u\bmod d\) uniformly, choose \((X,Y)\) independently and uniformly on \(T(d)\), and return \(u(X,\lambda Y)\bmod d\). In particular \(D(f)\bmod d\) has the law of \(u^2\bmod d\).

To prove this, fix any character \(t\in(\mathbb Z/d)^2\) and put \(a=(M/d)t\bmod M\). Orthogonality gives
\[
 \mathbb E e_d(t\cdot f)=\frac{\#\{r\in T(M):r+a\in T(M)\}}{|T(M)|}.
\]
For each such pair its midpoint \(s=r+a/2\) satisfies \(B(s,a)=0\) and \(Q(s)=1-Q(a)/4\). These two conditions also suffice. Since both entries of \(a\) vanish modulo every prime of \(n\), the latter norm is a unit square modulo \(M\). At each odd prime power its square root congruent to one modulo that prime exists uniquely by successive linear lifting. Choose the resulting root \(c\) by CRT. The substitution \(s=cR\) identifies the numerator with \(\#\{R\in T(M): B(R,a)=0\}\). This condition on \(R\) is \(B(R,t)=0\bmod d\). The reduction of a uniform point of \(T(M)\) is uniform on \(T(d)\), since reduction has constant fibers by the unit gradient locally and CRT. Equivalently this probability is the expectation of \(e_d(t\cdot u(X,\lambda Y))\), averaging first over the uniform scalar. Equality at every character proves the theorem.

The divisibility hypothesis can be checked by reducing \((M/d)^{\lceil\log_2 n\rceil}\) modulo \(n\). The case \(d=1\) is immediate. Otherwise a uniform conic point is obtained by sampling a unit \(\alpha\) in \((\mathbb Z/d)[s]/(s^2+\lambda)\) and returning \(\alpha/\bar\alpha\). This quotient map onto the norm-one group is surjective. The probability that a uniform pair of residues gives a unit is at least \(\prod_{p\mid d}(1-1/p)^2\), with inverse polynomial in \(\log(2d)\). Thus the sampler costs polynomial expected bit time. For \(p^e\parallel n\), the theorem permits all local precisions up to \(p^{2e-1}\) simultaneously. For squarefree \(n\) the largest such \(d\) is \(n\). [Uniform torus quotient and conic Fourier projections](one-complete-high-digit-of-the-conic-fourier-intensity.md)

## The full centered norm

Define \(F_n(u)=\sum_{z^2=1\bmod M}e_M(uz)\), write \(r=\omega(n)\), and define a probability on a single residue \(U\bmod M\) by
\[
               \Pr(U=u)=\frac{|F_n(u)|^2}{M 2^r}.
\]
Oddness gives \(2^r\) distinct roots and Fourier orthogonality gives the normalization. Then
\[
                       D(f)\ \overset{\rm law}= U^2\pmod M.                 \tag{1}
\]
In particular the centered law at full precision is independent of \(\lambda\). The right side specifies a weighted distribution.

First take any unit modulation \(h\bmod M\). Expand \(|S_M(f)|^2\) in the two conic points and sum over \(f\). A quadratic Gauss sum with unit leading coefficient at the odd square modulus \(n^2\) equals \(n\), by summing over the last base-\(n\) digit first. Completing the two squares gives
\[
 \mathbb E e_M(hD(f))=
 \frac{1}{M |T(M)|}\sum_{r_1,r_2\in T(M)} e_M\big(-Q(r_1-r_2)/(4h)\big).
\]
In the norm-one group write \(r_2=r_1z\), giving \(Q(r_1-r_2)=2-2z_x\). For unit \(t\), one has \(S_M((t,0))=nF_n(t)\). Indeed the tangent lifts of a conic point modulo \(n\) sum to zero unless its second coordinate is zero modulo \(n\). Each surviving base point has first coordinate a root of one. Its unique sign lift modulo \(M\) gives a representative with second coordinate zero, and all \(n\) lifts contribute the same phase. Consequently
\[
 \mathbb E e_M(hD(f))=\frac{1}{n}e_M\big(-(2h)^{-1}\big)F_n\big((2h)^{-1}\big).       \tag{2}
\]

For general modulations we compare all local characters. At \(P=p^{2e}\parallel M\), put \(c=M/P\). The local frequency is \(f_P=c^{-1} f\bmod P\), from the additive-character factorization. These local frequencies are independent and each has the conic intensity at \(P\). The corresponding local scalar is \(U_P=c^{-1}U\bmod P\). CRT factors \(F_n\) into local sums of two phases, so the \(U_P\) are independent with masses \((1+\cos(4\pi v/P))/P\). The local modulation in a global quadratic character \(h\) is \(h_P=ch\bmod P\) for both variables. Indeed \(f\bmod P=c f_P\), \(U\bmod P=c U_P\), and \(e_M\) contributes an additional multiplier \(c^{-1}\) at \(P\).

If \(p\mid h_P\), the projection theorem at \(P/p\) shows that \(\mathbb E e_P(h_P D(f_P))=P^{-1}\sum_v e_P(h_Pv^2)\). The same expression is obtained for \(U_P^2\). Both terms from expanding the extra cosine vanish on summing the translates \(v+jP/p\), since their linear coefficients are \(\pm2\). This includes \(h_P=0\). For unit \(h_P\), (2) at \(P\) gives \(p^{-e}(1+e_P(-h_P^{-1}))\). Completing the squares in the two cosine terms of \(\mathbb E e_P(h_P U_P^2)\) gives exactly that value. Multiplying the local answers proves (1).

At \(h=4^{-1}\bmod M\), formula (2) reads \(n\,e_M(2)\mathbb E e_M(hD(f))=F_n(2)\). Thus estimating this unit-character mean to absolute error \(1/(128n)\) suffices for the fixed signed comparison outside its \(1/64\) margin. A normalized point draw by itself gives a bounded complex observation. The target-cost estimation of this small mean remains open. [Single-prime comparison with a fixed margin](one-prime-padding-for-a-fixed-signed-kloosterman-comparison.md)
