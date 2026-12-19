# Rational projection in the determinant lattice

Let \(N=pq\) be a product of distinct odd primes, \(R\) a unit square modulo \(N\), and \(\gcd(1-R,N)=1\). A proper gcd already splits \(N\), while \(R=1\bmod N\) has the public root 1. Matrices in the projective line of \(\operatorname{diag}(R,1)\) have the integral presentation
\[
 X=\begin{pmatrix}Rt+Na&Nb\\Nc&t\end{pmatrix},\qquad
 Q(a,t,b,c,v)=\det X-v^2=Rt^2+Nat-N^2bc-v^2 .
\]
Suppose a nonzero solution has \(t\) invertible modulo \(N\). Then \(v/t\) is a modular square root of \(R\). Conversely, given \(s^2=R\bmod N\), the vector \(((s^2-R)/N,1,0,0,s)\) is a primitive integral solution with unit scale. Thus the extra local requirement on the solution already has the full modular square-root content. The rational quadric itself has the primitive point \(P=(1-R,N,0,0,N)\).

**What does projection from \(P\) give?** For \(W=(a,t,b,c,v)\) put \(D=(1+R)t+Na-2v\). The polar cross term is \(Q(P+W)-Q(P)-Q(W)=ND\). A second integral point is
\[
 P'=Q(W)P-ND W .
\]
Reject \(P'=0\), and otherwise divide all five coordinates by their positive gcd. Suppose the two coordinates \((t,v)\) of \(W\) are uniform modulo \(N\), with no condition on the other three. For \(r=p,q\), every coordinate of \(P'\) except its first vanishes modulo \(r\); the first reduces to \((1-R)(Rt^2-v^2)\). Accordingly a factor \(r\) cancels from the content only if \(v^2=Rt^2\bmod r\). Exactly \(2r-1\) of the \(r^2\) residue pairs lie on these two isotropic lines.

Every point of either line away from the origin does cancel precisely one \(r\), with primitive scale and primitive last coordinate both units at \(r\). Indeed \(v=\epsilon u t\), where \(u^2=R\bmod r\), \(\epsilon=\pm1\), \(t\ne0\bmod r\). Then \(D=(u-\epsilon)^2t\ne0\bmod r\). The scale and the last coordinate of \(P'\), divided by \(N\), reduce respectively to \(-Dt\) and \(-Dv\), both nonzero modulo \(r\). Since \(v_r(N)=1\), the full gcd has \(r\)-valuation exactly one.

Thus the probability of obtaining a primitive solution with unit scale lies between
\[
 \frac{4(p-1)(q-1)}{N^2}
 \quad\text{and}\quad
 \frac{(2p-1)(2q-1)}{N^2}<\frac4N .
\]
CRT applies to these necessary and sufficient subevents even when the other coordinates depend on \((t,v)\). Allowing a proper gcd from the primitive scale or last coordinate also permits escape at just one prime; that probability together with unit-scale exits is at most \((2p-1)/p^2+(2q-1)/q^2\). These are bounds for the displayed projection and output tests.

At an odd prime divisor \(r\) of \(N\), the radical of the reduced polar form is exactly \(t=v=0\). The known point reduces to a nonzero vector in this radical. Every integral unimodular lattice isometry preserves both the radical and primitivity at \(r\); the same holds for an isometry and inverse integral at \(r\). Left and right multiplication of the matrix by integral \(\mathrm{SL}_2\) matrices are determinant isometries transporting the corresponding projective lattices. A primitive solution in the orbit of the known point under these isometries therefore retains the bad local scale. Algorithms sampling another orbit require their own local acquisition bound.
