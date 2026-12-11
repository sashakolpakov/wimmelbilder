# Legendre encodings and exact overlaps in a deep quaternion path window

Let \(n\) be an odd squarefree input. Use a fixed pole at \(nu\), with \(\operatorname{Nm}(u)=D\) coprime to \(n\), such that \(-D\) is a nonzero square at every input prime. This promise can be arranged by the primitive four-square construction, with a possible earlier proper-factor exit. Write \(m=(2n)^3,\ T=4m+1,\ s=2m+1\), and take the uniform oriented path of \(T\) edges. For \(t=s,\ldots,s+h\), \(0\le h\le m\), let \(c_t\mid n\) be the content measured on its projection.

There is an expected \(\operatorname{poly}(h,\log(2n),\log(2D))\) operation returning a written second pure pole, known signed changes to its quadratic characters, and the **actual numerical overlap divisors**
\[
                        g_t=c_t c_{t+1}/n
                       \qquad (s\le t<s+h)
\]
with complete prime factorizations. Their joint law is exactly that of the indicated window, with the contents represented by local quadratic characters. In particular \(c_{t+2}/c_t=g_{t+1}/g_t\) is available as a rational number. The initial divisor \(c_s\) is represented in this encoding; its numerical value would permit factor recovery. The input does not include the factorization of \(n\).

## A second pole realizes the one-time local law

Fix \(p\mid n\). The normalized symmetric content transfer on states zero and one is
\[
 K=p^{-1/2}
 \begin{pmatrix} 0&\sqrt{p-1}\\\sqrt{p-1}&2\end{pmatrix}.
\]
Its eigenvalues are \(1+p^{-1/2},-1+p^{-1/2}\). The top unit eigenvector \(w\) has \(w_1^2=(1+p^{-1/2})/2\) and \(w_0^2=(1-p^{-1/2})/2\), by direct substitution. The probability \(\nu_p\) of a positive middle state comes from the two propagated positive boundary vectors. Each has a nonzero projection on \(w\) bounded below by a constant times its norm since \(p\ge3\). The relative error from using only the top eigenspace is therefore \(O(r^{2m})\) coordinatewise, where \(r=(\sqrt p-1)/(\sqrt p+1)\). Thus \(\nu_p=w_1^2+O(\exp(-cm/\sqrt p))\), with an effective absolute constant; \(\nu_p\) itself is available after discovering \(p\) by nonnegative two-state matrix powering. The prime states are independent. [Middle distribution and pole construction](/tmp/boundary-and-interior-projections-of-binary-quaternion-paths-discussion.md)

Draw \(x,y\bmod n\) uniformly, rejecting until \(x^2+y^2\) is a unit. At each odd \(p\), conditional on nonzero norm, \(x^2+y^2\) is exactly uniform in \(\mathbb F_p^\times\). For split \(p\) change coordinates to a pair of nonzero factors; for inert \(p\) this is the norm in the finite field of order \(p^2\), whose nonzero norm fibers have size \(p+1\). The local acceptance probability is at least \((1-1/p)^2\). Hence the global cost is polynomial in \(\log(2n)\) using \(\prod(1-1/p)^{-1}\le1+\omega(n)\). Initially the splitting bits \(b_p={\bf1}_{(-x^2-y^2\,/p)=1}\) are independent fair coins.

At each prime use a correction gate \(\eta_p=\min(1,C/\sqrt p)\) with \(C\) such that \(2|\nu_p-1/2|\le\eta_p\). These independent gates can be sampled with a factored list of successes by dyadic prime-range thinning. At each success resample the desired bit with probability
\[
                  \tfrac12+(\nu_p-\tfrac12)/\eta_p
\]
of one, and replace \(x,y\) at that prime with a uniform residue pair of nonzero norm having the chosen bit. The latter takes constant expected trials. Use CRT to leave the remaining residues intact. This produces the actual split-type probabilities \(\nu_p\). The initial written pole \(v=(x,y,0)\) now has \(p\mid c_s\) represented by the splitting of \(X^2+(x^2+y^2)\bmod p\). Equivalently the unit \(z=-(x^2+y^2)\bmod n\) has Legendre symbol \(+1\) exactly at the selected primes in the encoded law. Endpoints with zero integer norm are excluded by the modular unit guard. [Exact range gates and positive matrix arithmetic](/tmp/integer-quaternion-paths-of-growing-and-binary-length-discussion.md)

## Advancing the encoded window and recovering its overlaps

Store a public sign and a unit modulo \(n\) whose signed Legendre symbols give the current states, with positive sign denoting state one. Starting at \(s\), a transition from zero is forced to one. Conditional on state one at \(p\), a transition to one has probability
\[
                  q_{p,t}=2F_{T-t-1}(p)/F_{T-t}(p),
\quad
 F_j(p)=\big((1+\sqrt p)^{j+1}+(1-\sqrt p)^{j+1}\big)/2 .
\]
This is a conditional probability with the required remaining suffix included. In the requested window \(T-t\ge m\). The split-state formula yields \(q_{p,t}\ll1/\sqrt p\) at either parity, so one can sample independent proposals with these probabilities by the same range mechanism. At every proposed prime, evaluate the current signed Legendre symbol explicitly. Keep only proposals in state one, and let \(g_t\) be the product of these prime factors. Exactly these primes stay in state one; at every other prime the bit flips. This is the true conditional product transition. Its full-window law follows by induction.

Change the public sign and multiply the encoding unit by a CRT unit which is a nonsquare at the retained primes and one at all others. A random nonsquare at a discovered prime costs two trials on average and the other modulus is just the written cofactor. This updates the encoding exactly. It is also sufficient to return the initial pole and the factored lists \(g_t\) with the public flip rule. There are no consecutive zeros, and the simultaneous ones occur precisely at those listed primes. This proves the asserted overlap identity, all product and ratio statements, and the expected bit invoice. In the \(D=1\) case each \(g_t\) is a Gaussian norm occurring in the physical edge completion rule. At \(D=2\) it is a norm for the form \(X^2+2Y^2\). The formula for arbitrary all-split poles is the numeric content overlap and does not presume such a global principal norm in an arbitrary quadratic order.

## Scope of the encoding

For a squarefree semiprime the Jacobi symbol \((z/n)=-1\) certifies that the encoded initial content is a proper factor. This test reports a sign; neither it nor the factored short-window overlaps identifies the initial factor on every such draw. When \(n=pq\) is balanced, the law of the second pole differs in total variation from the uncorrected planar pole by \(O(n^{-1/4})\), by coupling the two rare gates. The probability any nonunit overlap is seen over \(h\) edges is \(O(h n^{-1/4})\). These bounds concern the acquired law and statistics and do not constrain other uses of the written pole.

The fixed plane of \(v=(x,y,0)\) makes one proposed further operation explicit. With \(g=\gcd(x,y)\) and \(x_0=x/g,\ y_0=y/g\), its full perpendicular integer lattice has basis \((-y_0,x_0,0)\) and \((0,0,1)\). Its norm form is \(A^2+(x_0^2+y_0^2)B^2\). At an input prime inert for the encoded pole, the valuation of any nonzero value of this form is even, because its reduction is anisotropic and removing a common factor from \(A,B\) removes a square. In particular a norm-\(n\) integral vector in that plane is impossible at any inert prime of the squarefree input. At norm \(n^2\), both coordinates must be divisible by every inert prime. The evident vector \(n(0,0,1)\) satisfies that property at every prime. A second vector primitive at a split prime would give a proper divisor in the mixed case. Sampling such a vector is a binary norm problem with an unfactored norm and a variable form; the encoded pole and the one supplied solution do not perform that operation.
