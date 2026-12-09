# A short root from a binary complement and its exact class condition

Let \(N=pq\) for distinct primes \(p,q\ge5\). For \(h=2\) or \(6\), suppose \(W\in\mathbb Z^3\) has \(\|W\|^2=hN\). This squarefree norm makes \(W\) primitive. The number \(hN\) is \(2\bmod4\), so a three-square representation exists. Under ERH, the algorithm of Pollack and Schorn produces such a representation in expected polynomial bit time. Its theorem supplies one representation without specifying a uniform output law. [Pollack and Schorn](https://doi.org/10.1090/mcom/3349)

## Scalar compression

The lattice \(K_W=W^\perp\cap\mathbb Z^3\) has covolume \(\sqrt{hN}\). A Gauss-reduced basis in this binary lattice supplies a shortest nonzero vector \(t\), primitive in \(\mathbb Z^3\), with
\[
 0<d=\|t\|^2\le (2/\sqrt3)\sqrt{hN}.
\]
At either input prime \(W\) is a nonzero isotropic vector. The cross product \(W\times t\) is a multiple of \(W\) locally. If \(W,t\) are independent this follows since \(W\) spans the common perpendicular line; if they are dependent the cross product vanishes. Consequently one computes \(r\bmod N\) from \(W\times t=rW\bmod N\) by a Bézout combination of the coordinates of \(W\). Taking the cross product with \(t\) a second time gives
\[
                   r^2=-d\bmod N.
\]
Reject nonunit \(d\) or return its proper gcd. For sufficiently large \(N\) the displayed bound gives \(d<N\). These steps use polynomial bit work given \(W\).

A short scalar with one root is elementary on its own. Choose \(x\) among the last four nonnegative integers at most \(\sqrt N\), taking \(x=2\bmod4\) if \(N=7\bmod8\) and \(x=0\bmod4\) otherwise. Then \(d_0=N-x^2=O(\sqrt N)\) is \(1,3\) or \(5\bmod8\) and \(x^2=-d_0\bmod N\). A three-square algorithm can also represent this \(d_0\); if a common content is invertible modulo \(N\), divide the vector and the root by that content. This elementary choice prescribes its root. The [signed small-square sampler](../wimmelbilder/notes/batched-square-relation-acquisition.md) instead has a four-root fiber at the larger \(N^{2/3}\) scale. The question here concerns which roots a given binary-complement incidence may supply at the smaller scale.

## Exact binary fiber for \(h=2\)

Fix any primitive \(t\) and any unit norm \(d=\|t\|^2\) modulo \(N\). Count every integer \(W\in K_t=t^\perp\cap\mathbb Z^3\) of norm \(2N\), with signs and order. Give \(K_t\) its orientation from \(t\). Let \(g\) denote the content of its binary norm form, the gcd of the integer norms represented. Then \(g=2\) when all three coordinates of \(t\) are odd, and \(g=1\) otherwise.

Indeed, \(K_t\) surjects onto \(t^\perp\bmod\ell\) for every prime \(\ell\) because \(t\) is primitive. At an odd prime this two-dimensional space cannot be totally isotropic for the nonsingular ternary dot product. Modulo two, the norm is the linear form with coefficient vector \((1,1,1)\), so even content occurs precisely in the stated all-odd case. There the plane contains the parity type with two odd coordinates, whose lifts have norm \(2\bmod4\).

Use an oriented basis \(b_1,b_2\) with \(b_1\times b_2=t\) and write its primitive norm form as \(Q(x,y)=a x^2+bxy+cy^2=\|xb_1+yb_2\|^2/g\). Its discriminant is \(\Delta=-4d/g^2\). In the quadratic order \(\mathcal O_\Delta\), choose \(\sqrt\Delta\) with positive imaginary part and write
\[
  I=\langle a,(b+\sqrt\Delta)/2\rangle,\qquad
  z=ax+\tfrac12(b+\sqrt\Delta)y .
\]
This is the standard proper invertible form ideal, with \(\operatorname{Nm}I=a\) and \(\operatorname{Nm}(z)=aQ(x,y)\). The map \(W\mapsto z\) preserves orientation and scales lengths by a fixed factor. Thus \(J(W)=W\times t\), the negative oriented quarter-turn scaled by \(\sqrt d\), acts as multiplication by \(\theta=-g\sqrt\Delta/2=-\sqrt{-d}\). Here \(\sqrt{-d}\) has positive imaginary part. In particular an isometry of \(K_t\) conjugates \(J\) to itself or its negative according to the determinant of the isometry. Applying such an isometry to \(W\) preserves \(r\) or changes it to \(-r\) at both primes together.

Here and below the fiber is empty unless \(-d\) is a nonzero square at both input primes. Suppose it is. For each of the four roots \(r\), put
\[
 \mathfrak l_\ell(r)=(\ell,\theta+r)\subset\mathcal O_\Delta,\qquad \ell=p,q .
\]
Each is one of the two distinct invertible primes above \(\ell\); the local change \(r\mapsto-r\) exchanges it for its conjugate. If \(g=1\), let \(D_2\) be the unique ideal prime above 2 of norm 2. It is invertible: \(t\) has one or two odd coordinates, so \(d=1\) or \(2\bmod4\), and \(\Delta=-4d\) has odd conductor with 2 ramified in the maximal order. For \(g=2\), set \(D_2=\mathcal O_\Delta\), the unit ideal.

**Class condition.** For a fixed root \(r\), the number of signed vectors \(W\) in the complete fiber is
\[
 |\mathcal O_\Delta^\times|\ {\bf1}\!\left\{
     [I]\,[D_2]\,[\mathfrak l_p(r)]\,[\mathfrak l_q(r)]=1
                              \text{ in }\operatorname{Pic}(\mathcal O_\Delta)
                            \right\}.
\]
To prove it, the ideal \(\mathfrak a=(z)I^{-1}\) is integral invertible and has norm \(2N/g\). Away from the conductor these primes have unique ideal factorization. At an input prime, trivialize \(I\) over \(\mathcal O_\Delta\otimes\mathbb Z_\ell\). Modulo \(\ell\), the coordinate \(z\) is zero in one split component and nonzero in the other, since the valuation of \(\operatorname{Nm}\mathfrak a\) is one. Multiplication by \(\theta\) at the surviving component is \(r\); at the other it is \(-r\). Thus precisely \(\mathfrak l_\ell(r)\) divides \(\mathfrak a\). The product of the three prescribed ideals equals \(\mathfrak a\) by the norm. Conversely this product gives a \(W\) for each generator of \(I\mathfrak a\) when that ideal is principal. All generators have the same norm and differ by a unit.

On a nonempty fiber, flipping just the root at \(\ell\) preserves the condition if and only if its prime ideal class has square one. Thus all four roots occur exactly when both these classes have square one. If exactly one class has square one, the two possible roots differ at just that input prime. If neither class has square one, any two possible roots can differ only by a simultaneous change of both signs. These are statements about complete sets of representations. A single representation algorithm or a rule selecting \(t\) from \(W\) requires its own law.

## An infinite family with two global signs

Fix \(t=(1,4,0)\), so \(d=17\). Every \(W\in K_t\) has the form \((-4y,y,x)\), and a norm \(2N\) vector corresponds to a generator \(x+y\sqrt{-17}\) of norm \(2N\). Both \(y\bmod p\) and \(y\bmod q\) are nonzero: divisibility of \(y\) would force divisibility of \(x\) and contradict squarefreeness. The cross product gives \(r=x/y\bmod N\).

In the maximal order \(\mathbb Z[\sqrt{-17}]\), let \(B_2\) denote the ramified prime of norm 2 and \(P_3=(3,1+\sqrt{-17})\). The prime 3 splits, and the principal ideal \((1+\sqrt{-17})\) is \(B_2 P_3^2\), by its norm \(18\) and the choice of the prime over 3. The class of \(B_2\) has order two: its square is \((2)\), and \(x^2+17y^2=2\) has no solution. Hence \(A=[P_3]\) has order four and \(A^2=[B_2]\).

Choose distinct arbitrarily large rational primes \(p,q\) for which one split prime above each has class \(A\). There are infinitely many such primes by the prime ideal theorem for ideal classes; prime ideals of degree greater than one have density zero in this counting theorem. The ideal with norm \(2pq\) determined by a choice at each prime is principal exactly when
\[
              [B_2]A^{\epsilon_p+\epsilon_q}=1,\qquad
                              \epsilon_p,\epsilon_q\in\{1,-1\}.
\]
This holds precisely when the two exponents are equal. Thus there are genuine \(W\)'s, but their roots form one globally opposite pair. The two mixed choices of local signs never occur for this \(t\). The example uses only the classical existence theorem for prime ideals and the ideal identity above. It involves no instance or randomness assumption.

For sufficiently large such \(p,q\), the shortest vectors in each corresponding \(K_W\) are exactly \(\pm t\). If an independent \(v\in K_W\) had \(\|v\|\le\sqrt{17}\), then \(t\times v\) would be a nonzero integral multiple of the primitive \(W\), giving \(\sqrt{2N}\le \|t\times v\|\le17\). Thus admitting all shortest vectors still leaves the displayed restriction.

## An extra prime in the norm

The compression formula above holds also for \(h=6\). If \(3\nmid\Delta\) and splits, a complete norm-\(6N\) incidence replaces \(D_2\) by \(D_2P_3\) or \(D_2\bar P_3\). These two possible class conditions differ by \([P_3]^2\). They can supply an additional choice only when the class equations permit it. If the prime 3 is unramified inert then no such ideal has norm with valuation exactly one at 3. In the order-four example 3 splits but the two norm-\(6N\) conditions add an odd exponent of \(A\) to the even exponent \(2+\epsilon_p+\epsilon_q\). Neither condition is principal. Thus the union of the norm-\(2N\) and norm-\(6N\) incidence sets for that fixed public \(t\) still contains just the globally opposite pair.

## Equal scalar fibers after hiding the representing vector

There is a stronger conclusion for the scalar output of a uniform reference experiment. For fixed \(h=2\) or \(6\), draw \(W\) uniformly from the signed, ordered ternary norm-\(hN\) shell and draw \(t\) uniformly from the shortest nonzero vectors of \(K_W\). For each attained unit scalar \(d\), conditional on \(d\) alone the four roots \(r\) have exactly equal probabilities. The same holds for uniform choice from any finite, nonempty list in \(K_W\) that is carried onto the corresponding list by every lattice isometry. Shortest-vector lists satisfy this requirement. The fixed-\(t\) calculation above shows the importance of specifying what is revealed.

Here is an incidence-counting proof. Identify integral ternary vectors with pure elements of the Hurwitz quaternion order \(\mathcal H\). Pure elements of this order have integer coordinates. Fix \(\ell=p\) or \(q\), and identify \(\mathcal H\otimes\mathbb Z_\ell\) with \(M_2(\mathbb Z_\ell)\). The trace-zero reduction of \(W\) is a nonzero nilpotent, with the same kernel and image line \(L\). The right ideal of Hurwitz quaternions whose reduction has image contained in \(L\) has index \(\ell^2\). It is principal by norm Euclidean division. Since the index of \(\gamma\mathcal H\) is \(\operatorname{Nm}(\gamma)^2\), there are exactly 24 generators \(\gamma\) of norm \(\ell\), one per right unit. For each consider
\[
      (W',t')=(\gamma^{-1}W\gamma,\gamma^{-1}t\gamma).
\]
Away from \(\ell\) conjugation preserves the local order. At \(\ell\), take left and right integral bases in which \(\gamma\) has Smith matrix \(D=\operatorname{diag}(1,\ell)\). In the left basis the first axis reduces to \(L\), so
\[
  W=\begin{pmatrix}u&v\\ w&-u\end{pmatrix},
  \quad \ell\mid u,w,\quad v\in\mathbb Z_\ell^\times,
  \quad w/\ell\in\mathbb Z_\ell^\times .
\]
The last assertion follows from \(v_\ell(\det W)=1\). In the right basis \(W'=D^{-1}WD\) is integral and its surviving line modulo \(\ell\) is the second axis. Every integral \(t\in K_W\) stabilizes \(L\) by \(tW=-Wt\). Its lower-left entry is consequently divisible by \(\ell\); \(t'=D^{-1}tD\) is integral as well. If the diagonal entries modulo \(\ell\) of \(t\) are \(s,-s\), then \(t\) acts on \(L\) by \(s\), while \(t'\) acts on the new surviving line by \(-s\). From \(tW=-rW\) the root therefore changes sign at \(\ell\). At the other input prime conjugation preserves the equation with its original scalar.

The line of \(W'\) modulo \(\ell\) is also the image of \(\bar\gamma\), by the Smith matrices of \(\gamma\) and its adjugate. Thus \(\bar\gamma\) is one of the 24 eligible generators for the reverse operation. Repeating the integrality proof for \(W',\bar\gamma\) proves that conjugation is an isometry of the full integral complements. It also proves that \((W,t,\gamma)\mapsto(W',t',\bar\gamma)\) is a bijection, preserving both \(d\) and the number of choices in the vector list. Each triple has weight proportional to the reciprocal of 24 times that list size. This gives equality of the two weights exchanged by flipping the root at one input prime. The two separate flips act transitively on the four unit roots.

The counting bijections use the input primes solely in the proof of the reference law. The algorithm to get a scalar from an acquired \(W\) uses integer lattice arithmetic. The conditional scalar theorem depends on uniform shell sampling or a separately quantified comparison with that law. An algorithm producing one representation, including the three-square algorithm cited above, does not by itself establish the comparison. The probability of a useful factoring relation also remains open.
