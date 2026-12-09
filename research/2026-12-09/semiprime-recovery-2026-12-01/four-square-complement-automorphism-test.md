# Factoring from an automorphism of a four-square complement

Let \(N=pq\) with distinct primes \(5\le p<q\). The input is \(N\) and an ordered, signed integer vector \(\alpha\in\mathbb Z^4\) of squared length \(N\). In deterministic polynomial bit time one can decide whether an isometry of \(L=\alpha^\perp\cap\mathbb Z^4\) acts by opposite signs at the two primes and, if so, recover a factor. With uniform \(\alpha\) the probability of this event is at most \(N^{-3/4+o(1)}\) when both primes are of order \(\sqrt N\).

## The public calculation

Squarefreeness makes \(\alpha\) primitive. Find \(z\in\mathbb Z^4\) with \(z\cdot\alpha=1\) by Bézout, and a basis for \(L\) by integer column reduction. The direct sum \(L\oplus\mathbb Z\alpha\) has index \(N\) in \(\mathbb Z^4\), by the dot product with \(\alpha\) modulo \(N\). Hence the Gram determinant of \(L\) is \(N\). Put \(h=Nz-\alpha\). The class of \(h/N\) generates \(L^*/L\), since it has order \(N\), and has self-pairing \(-1/N\) modulo one.

Enumerate the isometries \(g\) of the integral Gram matrix of \(L\). The characteristic vector set of Dutour Sikirić, Haensch, Voight and van Woerden spans the lattice, has bounded size in rank three, and is computed deterministically in polynomial bit time. Enumerate its permutations, recover each candidate linear map on three independent vectors, and check the permutation, integral invertibility and preservation of the Gram matrix. This recovers every isometry. [A canonical form for positive definite matrices, Theorem 2.2.7](https://jvoight.github.io/articles/CanonicalForm.pdf#page=6)

For each \(g\), read its action on the generator as \(r=-z\cdot g(h)\bmod N\). Indeed \(g(h)\equiv rh\bmod NL\) and \(z\cdot h\equiv-1\bmod N\). Preservation of the self-pairing implies \(r^2\equiv1\bmod N\). The gcd of \(r-1\) with \(N\) is proper exactly when the signs differ. The test uses only \(\alpha\) and \(N\).

## Which isometries succeed

For a primitive \(v\in L\), put \(D(v)=\gcd_{x\in L}(v\cdot x)\) and \(m=v\cdot v\). Reflection across \(v^\perp\) preserves \(L\) exactly when \(m\mid2D(v)\). Also \(D(v)\mid m\) and \(D(v)\mid N\), the latter since \(v/D(v)\) has order \(D(v)\) in \(L^*/L\). At each \(\ell\mid N\), reduction identifies \(L/\ell L\) with \(\alpha^\perp\subset\mathbb F_\ell^4\). Its radical is spanned by \(h\bmod\ell=-\alpha\bmod\ell\), so action on this radical reads the local sign. If \(\ell\mid D(v)\), the nonzero reduction of \(v\) spans the radical and the reflection negates it. Otherwise \(m\) is a unit at \(\ell\) for an integral reflection, and the reflection fixes the radical.

Every mixed action entails a mixed reflection. Multiplying by \(-I\) if needed gives an orientation-preserving isometry with mixed signs. Its finite rotation order is \(1,2,3,4,\) or \(6\), since the trace of the planar rotation is an integer. Odd order cannot give a mixed sign. At order four the characteristic polynomial \((X-1)(X^2+1)\) is nonzero at \(-1\) at every odd prime. At order six cubing preserves the signs and gives order two. An order-two rotation is minus the reflection perpendicular to its primitive rotation axis. Thus the exact success condition is a primitive vector with
\[
 D(v)=\ell,\qquad v\cdot v\in\{\ell,2\ell\}
 \quad\text{for some }\ell\in\{p,q\}.
\]

## Probability for a uniform four-square vector

Let \(E_p\) denote the condition with \(\ell=p\), let \(r_3(s)\) count ordered, signed three-square representations, and set \(a_k=1\) if \(-kq\) is a quadratic residue modulo \(p\), zero otherwise. Then
\[
 \Pr(E_p)=W_p=\frac{a_1r_3(q)+a_2r_3(2q)}{(p+1)(q+1)}.
\]
For \(E_q,W_q\) exchange \(p,q\).

Use integral quaternion factorization for the probability calculation. Independent uniform four-square quaternions \(\gamma,\delta\) of norms \(p,q\) give uniform \(\alpha=\gamma\delta\). Every norm-\(N\) quaternion has exactly eight such ordered integral factorizations, and the row line of \(\gamma\bmod p\) is uniform in the projective line over \(\mathbb F_p\). These are consequences of the Hurwitz ideal correspondence and the eight integral unit associates. The norm-\(q\) shell has \(8(q+1)\) elements. [Shell sampling and factorization law, §§1, 2 and 5](uniform-four-square-and-orthogonal-twins.md)

Suppose \(v\) witnesses \(E_p\) with squared norm \(kp\). It is proportional to \(\alpha\bmod p\), so \(\bar\gamma v=0\bmod p\) and \(u=\bar\gamma v/p\) is integral. Thus \(v=\gamma u\), \(\|u\|^2=k\), and \(\delta\cdot u=0\). In the split matrix algebra at \(p\), write the rank-one matrix \(\gamma=xy\) using a column \(x\) and a row \(y\). The nonzero matrices \(\gamma u,\gamma\delta\) are proportional exactly when the row line of \(y\) is an eigenline of \(u\bar\delta\). Conversely, given such \(u,y\), one has \(p\mid D(v)\). Its squarefree norm \(kp\) gives primitivity, and \(D(v)\mid\gcd(kp,N)=p\), proving sufficiency. The matrix \(u\bar\delta\) is traceless with determinant \(kq\), hence has precisely \(2a_k\) eigenlines.

Distinct qualifying directions \(u,u'\) up to sign never share an eigenline at \(p\). For the pure quaternions \(A=u\bar\delta,B=u'\bar\delta\), the cross product gives
\[
 \operatorname{Nm}(AB-BA)=4q^2\bigl(\|u\|^2\|u'\|^2-(u\cdot u')^2\bigr).
\]
The parenthesis belongs to \(\{1,2,3,4\}\) for distinct short directions. Thus the commutator is invertible modulo \(p\), whereas a common row eigenline annihilates it. We may sum the individual probabilities. There are four coordinate directions of norm one up to sign, each with \(r_3(q)\) orthogonal choices of \(\delta\). The twelve directions of norm two each give \(\#\{(a,b,c):2a^2+b^2+c^2=q\}=r_3(2q)/3\). The map to three squares is \((a,b,c)\mapsto (b+c,b-c,2a)\), and precisely one coordinate is even in every representation of \(2q\). Dividing by \(8(q+1)\) and multiplying each term by its eigenline probability \(2a_k/(p+1)\) proves the formula.

The success probability lies between \(\max(W_p,W_q)\) and \(W_p+W_q\). Each prime has actual successful inputs whenever its numerator is positive. For example, \(r_3(2q)>0\) for every odd prime by the three-square theorem, so \(a_2=1\) suffices. At the opposite extreme, if both primes are \(1\bmod8\) and are quadratic nonresidues of one another, all four indicators vanish and every four-square input fails this test. Finally \(r_3(s)\le s^{1/2+o(1)}\) by slicing on one coordinate and using \(r_2(t)\le4\tau(t)\) for \(t>0\), with \(t=0\) counted separately. This gives the balanced-input upper bound for this readout under uniform sampling. A deliberately selected representation is governed by the pointwise reflection criterion. Acquiring such a representation at quarter-exponent cost remains open.
