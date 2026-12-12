# Smith content and short prescribed lifts on the six-prime conics

The rectangle census uses six distinct known odd primes \(v_1,\ldots,v_6\). Its three channels have equation \(AX^2-BY^2=\epsilon Z^2\), with \(\epsilon=\pm1\) and
\[
 (A,B)=(v_1,v_4),\quad(v_3,v_6),\quad(v_1v_6,v_3v_4).
\]
Starting from any rational point, one can construct an integral parametrization with Smith invariants \((1,2,2AB)\) in deterministic polynomial bit time. Its raw coordinate content at every coprime parameter pair is the gcd of \(2AB\) with one explicitly computable linear form. The coefficient primes therefore suffice for the entire content preprocessing of the bounded-height conic algorithm described in the locally reviewed chart study. This gives at most 8 divisor choices on each of the first two channels and 32 on the third.

## Constructing the integral matrix

Let \(Q\) be any nonsingular integral ternary quadratic and \(P\) a rational point on \(Q=0\). Clear denominators and divide by the gcd to obtain its primitive column \(w\). Compute \(U\in\mathrm{SL}_3(\mathbb Z)\) with last column \(w\) by extended gcd. For example, for \(w=(x,y,z)\), \(g=\gcd(x,y)>0\), choose \(s x+t y=g\) and \(m g+n z=1\). The first two columns \((-t,s,0)\) and \((-n x/g,-n y/g,m)\) work. The case \(g=0\) has \(w=\pm(0,0,1)\) and is immediate. Consequently
\[
 Q\bigl(U(X,Y,Z)^t\bigr)=aX^2+bXY+cY^2+(dX+eY)Z.
\]
Put \(L=du+ev\), \(q_0=au^2+buv+cv^2\), and define
\[
 G=\begin{pmatrix}d&e&0\\0&d&e\\-a&-b&-c\end{pmatrix},
 \qquad M=UG,\qquad F(u,v)=M(u^2,uv,v^2)^t=U(uL,vL,-q_0)^t .
\]
The displayed substitution satisfies \(Q(F)=0\). Its determinant is
\[
 \det M=bde-ae^2-cd^2=\tfrac12\det\operatorname{Hess}(Q).
\]
Indeed the polar matrix in the new coordinates has rows \((2a,b,d),(b,2c,e),(d,e,0)\), and the Hessian determinant is invariant under \(U\). The matrix is invertible over \(\mathbb Q\), so no parameter gives the zero column. Projection from \(w\) recovers the parameter \([X:Y]\) off \(w\) in the changed coordinates. The tangent parameter \([-e:d]\) gives \(w\), since \(q_0(-e,d)=-\det M\). Thus \(F\) gives every rational projective point exactly once from \(\mathbf P^1(\mathbb Q)\). Arithmetic on the fixed-size matrices and Euclidean coefficients takes polynomial time in the written point and equation. The integral line matrix with discriminant determinant is also given in §§2 and 6 of [Sofos, *Uniformly counting rational points on conics*](https://arxiv.org/abs/1305.0374). For squarefree diagonal equations the exact determinant and individual discriminants are proved in Proposition 3.1 of [Cremona and Rusin, *Efficient solution of rational conics*](https://johncremona.github.io/papers/conics.pdf#page=18).

For general \(Q\), write \(D\) for the largest Smith invariant of \(M\). It divides \(|\det M|\), and is computable as \(|\det M|\) divided by the gcd of the two-by-two minors. A supplied factorization of the nonzero half-Hessian determinant therefore suffices to factor \(D\) by division. For coprime \(u,v\), the content of \(F\) divides \(D\), since \(DM^{-1}\) is integral and \((u^2,uv,v^2)\) is primitive.

## One gcd for the exact content

On the three channels, \(|\det M|=4AB\), where \(AB\) is odd and squarefree. Each odd prime divisor of the determinant occurs only in the last Smith invariant. At 2, \(d,e,b\) are even because the original equation is diagonal. The first two rows of \(G\) vanish modulo 2. The third cannot also vanish because \(8\nmid\det G\). Hence the rank modulo 2 is exactly one, and the three 2-adic Smith valuations are \(0,1,1\). This proves \(D=2AB\).

For each odd \(\ell\mid AB\) at least one of \(d,e\) is a unit modulo \(\ell\), since the rank of \(G\bmod\ell\) is two. In the projective parameter line, the first two entries of \(G(u^2,uv,v^2)^t\) vanish simultaneously exactly when \(du+ev=0\). The single such direction is \([-e:d]\), and the third entry vanishes there because \(q_0(-e,d)=-\det M\). At 2 the same divisibility condition becomes \(au+cv=0\bmod 2\) with at least one odd coefficient. Unimodularity of \(U\) preserves each test. Choose \(\sigma,\tau\) by CRT so that
\[
 (\sigma,\tau)\equiv(d,e)\pmod{AB},\qquad
 (\sigma,\tau)\equiv(a,c)\pmod 2 .
\]
Because \(D\) is squarefree and all raw contents divide \(D\), for every primitive pair
\[
 \gcd\bigl(F_1(u,v),F_2(u,v),F_3(u,v)\bigr)
   =\gcd(2AB,\sigma u+\tau v).
\]
In particular this single linear test gives every divisor stratum without computing modular square roots. Each divisor of \(D\) occurs. At each prime choose its distinguished direction exactly for the desired divisors and any other direction otherwise. CRT gives an integral parameter pair primitive locally at \(D\), and division by its ambient gcd preserves those local directions.

Given the supplied seed, the matrix construction and local preprocessing are deterministic. The bounded-height algorithm now decides feasibility, finds a least-height projective point, and gives an expected polynomial-time exact uniform draw on every nonempty binary coordinate box. Its complete listing takes polynomial time multiplied by one plus the output size. These conclusions also hold on a supplied projective parameter class modulo an unfactored \(N\). When \(\gcd(2AB,N)=1\), a supplied unimodular physical conic point specifies just such a class. The helper-prime factorizations also allow the initial seed to be obtained on every soluble channel in probabilistic polynomial time. Cremona and Rusin give the solubility-certificate and point-construction algorithms and their complexity in §§1–2. [Cremona and Rusin](https://johncremona.github.io/papers/conics.pdf#page=1)

## A short lift of a named native point or a factor

Let \(N\ge2\) and \(\gcd(N,2AB)=1\). For a named unimodular physical point, \(M^{-1}\) sends its projective coordinates to \([I:J:K]\) with \(IK=J^2\bmod N\). This follows from the polynomial identity \(Q(M(I,J,K)^t)=\det(M)(IK-J^2)\): in the changed coordinates the first two forms are \(dI+eJ,dJ+eK\), and direct expansion gives the identity. Determinants use the orientation above. The unit determinant permits cancelling its residue. Invert the Veronese map by taking \([1:J/I]\) on full prime powers where \(I\) is a unit, and \([J/K:1]\) on the others. There \(K\) is a unit by unimodularity. These coprime pieces are computable as \(\gcd(N,\gcd(N,I)^{\lceil\log_2 N\rceil})\) and its complement, including repeated native primes. CRT gives \([\alpha:\beta]\) globally. Canonical integral representatives divided by their ambient gcd lift this direction because the gcd is a unit modulo \(N\). They immediately give a rational lift of ordinary height at most \(3\|M\|_{\max} N^2\).

A smaller bound uses the lattice
\[
 \Lambda=\{(u,v)\in\mathbb Z^2:\ \beta u-\alpha v=0\bmod N\}.
\]
It has determinant \(N\) by unimodularity. For an explicit basis, first normalize integral representatives \((a_0,b_0)=(\alpha,\beta)/\gcd(\alpha,\beta)\) and choose \(s a_0+t b_0=1\); then \((a_0,b_0),N(-t,s)\) span \(\Lambda\). Binary Gauss reduction finds a Euclidean shortest nonzero vector \((u,v)\) with \(u^2+v^2\le 2N/\sqrt3\). Indeed in a Gauss-reduced basis the angle between the basis vectors has sine at least \(\sqrt3/2\). Compute \(g=\gcd(u,v,N)\). As the length is less than \(N\), any \(g>1\) is a proper factor. Otherwise the lattice congruence and unimodularity imply that \((u,v)\) equals a unit times \((\alpha,\beta)\) modulo \(N\). Divide by the ambient gcd and evaluate \(F\). Its coordinate content divides \(D\) and is a unit modulo \(N\), so primitive normalization recovers the specified physical class. Its ordinary height is at most
\[
 \|M\|_{\max}(u^2+|uv|+v^2)\le \sqrt3\,\|M\|_{\max}N .
\]
All these steps take deterministic polynomial bit time. The size bound depends on the written parametrization. It neither selects a particular invisible native label nor compares roots with independent local signs.

For a uniform projective direction modulo \(N=pq\) with distinct primes \(p<q\), this particular shortest-vector routine returns a factor with probability \(\Theta(1/p+1/q)\), uniformly for every shortest-vector tie rule. To upper-bound the chance that \(p\) divides both coordinates, write the vector as \(p z\). There are \(O(N/p^2)\) nonzero integer candidates for \(z\) under the squared length bound (or none if the radius is below one). Each reduces to a nonzero direction modulo \(q\) and therefore has probability at most \(1/(q+1)\). Interchange \(p,q\) for the other branch.

For the lower bound choose one sign per primitive direction \(z\) with \(\|z\|^2<q/p\). There are \(\gg q/p\) such directions, including \((1,0)\) for bounded \(q/p\). For large \(q/p\), count coprime positive pairs in a square of side \(\lfloor\frac12\sqrt{q/p}\rfloor\); the fraction discarded is at most \(\sum_{k\ge2}k^{-2}<1\). These directions are distinct modulo \(q\) because the absolute determinant of any two is less than \(q\). Require the \(q\)-direction to equal \(z\) and the \(p\)-direction to differ. The disjoint events each have probability \(p/((q+1)(p+1))\). Now \(pz\) is the shortest nonzero lattice vector on its rational line, and its squared norm is less than \(N\). Any linearly independent lattice vector has length at least \(N/\|pz\|>\|pz\|\), by the determinant. Thus the actual routine exposes \(p\) on all those events. The estimate concerns uniform native directions and Euclidean minimization in this parameter lattice. The height-box law on physical points is a different distribution.

## Small exact checks

The standard-library verifier checked all 72 six-prime census conics with the supplied rational seeds. It verified 13,968 primitive-parameter identities, 1,152 prescribed content divisors, all 72 tangent returns and all 72 independently recorded height minimizers. The 48 direct channels had 8 divisor choices each; the 24 mixed channels had 32 each. It used no factorization of a native \(N\). The companion check exhausts six small semiprime projective lines using their known test primes to form the reference population. For \(N=61\cdot67\), Gauss reduction exposed a factor on 146 of 4,216 directions. The number that succeed on the actual input-dependent distribution of height minimizers remains a separate question. [Smith and content check](../../code/conic_height_checks/check_six_prime_conic_smith_content.py) · The 72-conic fixture and its receipt were reviewed locally. [Independently reproduced public fixture](../../code/conic_height_checks/smith-public-conic-fixture.json) · [Check on the public fixture](../../code/conic_height_checks/smith-public-conic-check.json) · [Shortest-vector check](../../code/conic_height_checks/check_conic_parameter_short_lifts.py) · [Receipt](../../code/conic_height_checks/check_conic_parameter_short_lifts.json)
