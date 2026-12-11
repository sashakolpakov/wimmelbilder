# Exact transport between three-square shells in the same squareclass

Given a uniform signed ordered representation of \(s\) by three squares and another written positive integer \(t\) in the same rational squareclass, one can draw a representation whose marginal law is exactly uniform at \(t\). The transformation has expected bit cost polynomial in \(\log(2st)\), with no input factorization. It preserves physical coordinates through a quaternion correspondence. It works in either direction and includes shared prime factors, arbitrary multiplicities, and the contents of nonprimitive vectors. For primitive shells alone, a known odd square multiplier gives an exact regular correspondence with twenty-four inverse descriptions per upper point.

In particular, starting from a random signed coordinate unit vector gives exact uniform sampling on the entire shell at \(M^2\) for any positive binary \(M\). Restricting to the primitive correspondence gives the primitive shell there for odd \(M\). Its cardinality is \(6M\prod_{p\mid M}(1-(-4/p)/p)\), an integer from which the factors of \(M\) can be recovered. Sampling a vector requires no such cardinality as input. [Counting formula and exact-count reduction](/tmp/primitive-three-square-counts-and-single-query-complete-factorization-discussion.md)

## A primitive square step

Write \(\mathcal H\) for the Hurwitz quaternion order. Pure quaternions in it are precisely the integral ternary vectors. Let \(y\) be a primitive vector of positive norm \(v\), and let \(h\) be an arbitrary odd positive integer. Draw a uniform primitive Hurwitz quaternion \(\alpha\) of norm \(h\). An expected-polynomial algorithm first acquires a primitive seed and applies a uniform modular quaternion unit to its cyclic ideal, then chooses a uniform unit associate. Use all 24 Hurwitz associates. At each \(p\mid h\) the kernel line of \(\alpha\bmod p\) is independent and uniform in \(\mathbb P^1(\mathbb F_p)\). This follows from the free row-line description over \(\mathbb Z/p^a\), followed by reduction. Local matrix identifications serve only to prove the law. [Primitive seed and uniform cyclic ideal sampler](</Users/sasha/rumor/semiprime-recovery-2026-12-01/primitive-seeds-and-uniform-four-square-conditionals.md>)

Form \(z=\alpha y\bar\alpha\), a pure integer quaternion of norm \(v h^2\). Retain it if its three coordinates have gcd one, repeating the \(\alpha\) draw otherwise. At odd \(p\mid h\), the matrix of \(\alpha\) has rank one and \(\bar\alpha\) is its adjugate. Hence \(z\equiv0\pmod p\) exactly when the kernel line of \(\alpha\) is stable under \(y\). The reduction of \(y\) is nonscalar, since its trace is zero and it is primitive. Its characteristic polynomial is \(X^2+v\). It has \(1+(-v/p)\) distinct eigenlines, including exactly one in the nilpotent case. At primes away from \(h\) the operation preserves primitiveness since \(\alpha\) is a local unit. It follows that the acceptance probability
\[
         \prod_{p\mid h}\frac{p-(-v/p)}{p+1}
           \ \ge\ \prod_{i=1}^{\omega(h)}\frac{i}{i+1}
           =\frac1{1+\omega(h)}
\]
is independent of the chosen \(y\). For the inequality, the \(i\)-th distinct odd prime is at least \(2i+1\).

Every primitive upper vector \(z\) has exactly 24 inverse pairs \((\alpha,y)\). Compute the right ideal
\[
                           J=z\mathcal H+h\mathcal H .
\]
At \(p^a\parallel h\), the matrix of \(z\) has unit first Smith invariant and determinant \(v h^2\). Modulo \(p^a\) its column span is a free line, so the local right ideal has additive index \(p^{2a}\). At the other primes the ideal is full. Therefore \(J=\alpha\mathcal H\) for a primitive \(\alpha\) of norm \(h\), with exactly 24 choices differing by right units. The operator of left multiplication by \(z/h\) preserves \(J\), since \(z^2/h=-vh\). Thus
\[
               y=\alpha^{-1}(z/h)\alpha\in\mathcal H
\]
is pure of norm \(v\). If all its coordinates were divisible by a prime then the same would hold for \(z=\alpha y\bar\alpha\). Here at two the norm of \(\alpha\) is odd and pure vectors have integral coordinates. Conversely any proposed pair giving a primitive \(z\) satisfies \(J\subset\alpha\mathcal H\), since both \(z\) and \(h\) belong to that ideal. The equal indices give equality. This proves the fiber count. A generator is computable by the Hurwitz Euclidean algorithm or a shortest-vector computation in rank four. [Hurwitz ideal arithmetic in Voight, chapter 11](https://jvoight.github.io/quat-book.pdf)

Starting with a uniform primitive \(y\), repetition conditional on \(y\) gives constant mass to each successful pair. The inverse count gives uniform \(z\). Starting with uniform primitive \(z\), choosing a uniform generator of \(J\) and using the displayed formula returns uniform primitive \(y\), since every lower \(y\) has the same number of successful \(\alpha\)'s. From an arbitrary seed these operations still give a valid primitive seed at the other end. The preservation of uniformity uses uniformity of the starting vector.

## Changing a full shell

Remove powers of four from each integer, dividing or multiplying all physical coordinates by the corresponding power of two. Call the stripped values \(s,t\) from here on. Their squareclass agrees exactly when, for \(g=\gcd(s,t)\), the coprime integers \(s/g,t/g\) are both squares. Write \(t/s=(a/b)^2\) in lowest terms, with \(a,b\) odd, and set \(H=ab\). If \(H=1\), no further work is needed. Square-equivalent stripped inputs have the same Gauss branch. An empty shell is recognized by the residue seven modulo eight.

For analysis write \(t=d f^2\) with \(d\) squarefree; \(f\) is odd. Let \(\chi\) be the primitive quadratic character of \(\mathbb Q(\sqrt{-d})\). At each odd \(p\), put
\[
 E_{p,0}=1,\qquad E_{p,j}=p^{j-1}(p-\chi(p))\quad(j\ge1),
 \qquad V_{p,e}=\sum_{j=0}^e E_{p,j}.
\]
For a uniform physical vector at \(t\), its content exponents are independent. At \(p^e\parallel f\), the probability of exponent \(k\in[0,e]\) is \(E_{p,e-k}/V_{p,e}\). This follows by grouping vectors by content and using the primitive formula. The unit-weighted order class number at conductor \(f'\) is the fundamental unit-weighted class number times \(f'\prod_{p\mid f'}(1-\chi(p)/p)\). The unit weights cancel even for \(d=1,3\). These are odd conductors after removing powers of four. At \(e=0\) the exponent is zero. [Mortenson, Gauss's formulas and the conductor formula (2.2)](https://arxiv.org/pdf/1702.01627#page=3)

Take the content \(c\) of the given uniform vector at \(s\), and remove from it all factors supported on \(H\), producing \(c_0\). Repeated gcd and division suffice. At primes outside \(H\) its law is already the desired one for \(t\). Independently generate all positive target exponents at primes of \(H\) as follows. For \(e\ge1\) their marginal probability is
\[
       \theta_p=V_{p,e-1}/V_{p,e}\le1/p,
       \qquad pV_{p,e-1}-V_{p,e}=\chi(p)-1.
\]
Set \(\theta_p=0\) when \(e=0\). Draw a uniform residue \(U\bmod H\) and factor just \(g'=\gcd(U,H)\) by ascending trial division. CRT proposes each \(p\mid H\) independently with probability \(1/p\). At a proposed prime compute \(e=\lfloor v_p(t)/2\rfloor\) and \(\chi(p)=(-t/p^{2e}\,/\,p)\), meaning the Legendre symbol of the integer \(-t/p^{2e}\); it is zero if the remaining valuation is odd. Retain with probability \(p\theta_p\), then draw \(k\ge1\) with the displayed conditional masses. The local sums, comparisons and rational coins use polynomial bit lengths. Trial division of \(g'\) costs at most \((1+\sum_{p\mid g'}p)\operatorname{poly}(\log(2H))\): after previous factors have been stripped the next prime is found or the remaining cofactor is declared prime before the counter passes its largest prime divisor. The expected sum is \(\omega(H)\). This pays even the rare histories containing a large prime; the algorithm needs no full factorization of \(H\).

Let \(c'=c_0\prod p^k\). It has the exact target content law. The primitive input is \(y\) obtained by division by \(c\). Compare its norm \(s/c^2\) and the target primitive norm \(t/c'^2\). Reduce their square-root ratio \(a c/(b c')=A/B\) to lowest terms. Then \(B^2\mid s/c^2\). Use the primitive downward correspondence with multiplier \(B\), followed by the upward correspondence with multiplier \(A\). Conditional on the two contents, the input primitive vector is uniform, since the additional content choices used independent coins and depended on the old vector only through \(c\). Consequently the resulting primitive vector is uniform conditional on \(c'\). Scale by \(c'\) and restore the removed dyadic factor. This proves the full-shell transport with the asserted expected cost, including when \(h^2\) rescales a norm already divisible by every prime of \(h\).

For \((h,2s)=1,\ t=sh^2\), one can keep the old content outside \(h\) and sample the new conductor levels by the same formula. This supplies a coupled pair of actual shell vectors for the ordinary three-square ratio. The two marginal laws are uniform. Independence between the vectors and evaluation of the cardinality ratio are additional requirements.
