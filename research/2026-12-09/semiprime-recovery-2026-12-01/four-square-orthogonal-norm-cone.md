# Orthogonal vectors of arbitrary norm divisible by a semiprime

Let \(N=pq\) be a product of distinct odd primes. Start with any integral four-vector \(\alpha\) of squared length \(N\), and put \(L=\alpha^\perp\cap\mathbb Z^4\). The earlier shell sampler obtains such an \(\alpha\) uniformly at expected polynomial bit cost. The following statements hold for each fixed \(\alpha\). Write quaternions in the integral coordinate basis \(1,i,j,k\). For \(\beta\in L\), the two observations are the gcd with \(N\) of all coordinates of \(\beta\bar\alpha\), and likewise of \(\bar\alpha\beta\). A useful observation is a proper divisor of \(N\). [Initial sampler, local matrix model, and twin counts](uniform-four-square-and-orthogonal-twins.md)

## The congruence and its public coordinates

In \(L/NL\), consider the full set \(C\) on which \(N\mid\|\beta\|^2\). Up to a proper gcd exit, one can construct an invertible linear change of coordinates over \(R=\mathbb Z/N\) in deterministic polynomial bit time such that
\[
 \|\beta\|^2=\kappa xy,\qquad
 \gcd(N,\operatorname{coords}(\beta\bar\alpha))=\gcd(N,y),\qquad
 \gcd(N,\operatorname{coords}(\bar\alpha\beta))=\gcd(N,x),
\]
where \(\kappa\) is a unit and \(z\) is a free third coordinate. The two gcd identities also hold outside \(C\).

Indeed \(\alpha\) is primitive by squarefreeness. Bézout gives \(w\cdot\alpha=1\). Consequently reduction identifies \(L/NL\) with the entire perpendicular space over \(R\). A lift \(b\) of any residue in that space can be corrected to \(b-(b\cdot\alpha)w\) without changing its residue. Eliminate a coordinate using a unit of \(\alpha\), then split off the vector \(\alpha\bmod N\) in the remaining rank-three module, again with a unit pivot. A nonzero nonunit pivot already gives a proper gcd. At each prime the radical of the restricted form is exactly the line through \(\alpha\). Its complementary binary form is nondegenerate.

Project \(i\alpha,j\alpha,k\alpha\) to the binary complement. Locally at each prime their images span an isotropic line. In the split matrix model, trace-zero two-by-two matrices acting on the left of the nonzero rank-one matrix \(\alpha\) span the full fixed-kernel plane. This follows by choosing coordinates so that its image is the first coordinate line and observing that the first column of a trace-zero matrix is arbitrary. Passing to the quotient kills precisely the radical. Scan the three projections for a unit coordinate, or take the proper gcd encountered. A chosen primitive isotropic vector \(v\) extends to a binary basis \(v,w'\) by adding a coordinate vector. In this basis \(\kappa=2v\cdot w'\) is a unit by nondegeneracy. Write the coordinates as \(sv+tw'+z\alpha\). Set \(y=t\), \(x=s+t\,\|w'\|^2/\kappa\). The norm identity follows. At either prime the plane \(y=0\) is the fixed-kernel plane and \(x=0\) is the fixed-image plane, since these are the two distinct planes of singular matrices in the perpendicular space. This proves both content identities, including points on their intersection. All the operations are on fixed-size matrices with polynomial-length integers.

At a prime \(\ell\), the three types of solutions are \(x=0,y\ne0\), \(x\ne0,y=0\), and \(x=y=0\), of sizes \(\ell(\ell-1),\ell(\ell-1),\ell\). Thus
\[
 |C|=N(2p-1)(2q-1),\qquad
 \Pr_{\beta\ {\rm uniform\ on}\ C}(\text{proper gcd})
 =\frac{2(N-1)}{(2p-1)(2q-1)}>\frac12 .
\]
Failure means the same type at both primes. Uniform rejection from the \(N^3\) ambient residues costs \(N^2/[(2p-1)(2q-1)]\) draws on average, asymptotic to \(N/4\) as both primes grow. Setting \(x=0\) and randomizing \(y,z\) enforces eligibility cheaply, with proper-gcd probability \(1/p+1/q-2/N\). Given the factors one can sample the full set uniformly by choosing the three local types in proportion to the counts, sampling their coordinates uniformly, and applying CRT. Conversely, an independently repeatable uniform sampler for the full set gives factoring in expected fewer than two calls. This is an equivalence for the specified sampling law.

## The integral lifts and Gaussian weights

Each choice of a plane at each prime gives a sublattice of \(L\) of index \(N\). Their union is exactly the set of \(\beta\in L\) satisfying the norm congruence, including zero. Each is isometric to \(\sqrt N\,\mathbb Z^3\). To see this, choose an ordered integral quaternion factorization \(\alpha=\gamma\delta\) with the norm of \(\gamma\) equal to \(1,p,q,\) or \(N\). Existence of each factorization and integrality after transferring a unit follow from the earlier shell note. The lattice \(\gamma\,\operatorname{Im}(\mathbb Z^4)\,\delta\) satisfies the prescribed image conditions at primes in \(\operatorname{Nm}(\gamma)\) and kernel conditions at the others. Its three basis vectors are perpendicular with squared length \(N\). Its covolume \(N^{3/2}\) matches that of the specified sublattice, since \(L\) has covolume \(\sqrt N\). This proves equality. The two intermediate factorizations enter this counting proof only.

Take a centered discrete Gaussian on \(L\) of weights \(\exp(-\pi\|\beta\|^2/s^2)\), with zero included in the normalization. For every \(s>0\),
\[
 \Pr(\beta\ne0,\ N\mid\|\beta\|^2)\le 28/N .
\]
Write \(\vartheta(t)=\sum_{m\in\mathbb Z}\exp(-\pi m^2/t^2)\). For \(t\ge1\) the integral bound gives \(\vartheta(t)\le1+t\), hence \(\vartheta(t)^3-1\le7t^3\). For \(0<t\le1\), each nonconstant three-dimensional summand is at most \(t^3\) times its value at \(t=1\), since \(\pi(t^{-2}-1)\ge3\log(1/t)\). Sum the four nonzero cubic-lattice weights at \(t=s/\sqrt N\). The full Gaussian mass of \(L\) is at least \(s^3/\sqrt N\) by Poisson summation. Their ratio gives the displayed bound. Proper gcds on points outside the cone are separate events.

At weights \(\exp(-\|\beta\|^2/N)\), the *joint* event of eligibility and a proper gcd has probability \(\Theta(1/N)\). At least four successful norm-\(N\) twins have weight \(e^{-1}\) each. The full \(L\)-mass is at most \(N(1+\sqrt\pi)^3\) because each coset of one cubic sublattice has at most its unshifted Gaussian mass by Poisson summation. Combined with the upper bound this proves the stated order. Direct sampling with the same weights restricted to the union would give success probability at least \(1/[e(1+\sqrt\pi)^3]>1/60\), since the total union mass is at most \(4(1+\sqrt\pi)^3\).

The ordinary centered Gaussian is attainable. For weights \(\exp(-a\|\beta\|^2)\) with positive rational \(a\), use an LLL-reduced basis of \(L\) with Gram matrix \(G\) and diagonal \(J\). The rank-three orthogonality defect bound gives \(\det(J^{-1/2}GJ^{-1/2})\ge1/8\), and the trace is three. In particular \(J/72\preceq G\preceq3J\). Propose independent one-dimensional integer Gaussians with exponent \(aJ/72\); accept with an exact coin of probability \(\exp[-a z^{\mathsf T}(G-J/72)z]\). By one-dimensional Poisson summation, increasing the width by \(\sqrt{216}\) increases centered mass by at most that factor. The total acceptance is at least \(216^{-3/2}\). The scalar Gaussian at rational variance and the exponential coin admit exact sampling with expected polynomial bit cost in this application. For large widths use geometric sampling in blocks of size comparable to the standard deviation, with a uniform position in the block. This avoids a loop of length proportional to that width. [Canonne, Kamath and Steinke, exact discrete Gaussian sampling](https://proceedings.neurips.cc/paper/2020/file/b53b3a3d6ab90ce0268229151c9bde11-Supplemental.pdf#page=30)

The public coordinates and lattice sampler apply to every odd squarefree semiprime. Sampling a useful vector from the restricted union at quarter-exponent cost remains an additional acquisition problem.
