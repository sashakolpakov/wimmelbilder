# Exact return to two scaled ternary blocks

Let \(t\ge1\) be odd, \(n=d+t^2\) odd, \(\gcd(t,n)=1\), \(d>n/2\), and \(n>2t\). Write \(I_3\) for the standard ternary lattice and put \(L=I_3\perp dI_3\). Given the integers alone, one can draw exactly uniformly from all ordered saturated frames of Gram \(nI_3\) in \(L\) in expected polynomial bit work. One can also draw the uniform gluing matrix conditioned on returning to \(L\). Both draws use rational orthogonal matrices of denominator dividing \(t\). If \(\psi\) is the Dedekind function and \(S(t)=\sum_{j\mid t}\psi(j)\), the numbers of raw frames and returning gluing matrices are respectively \(48^2 S(t)\) and \(48 S(t)\).

## All frames in the specified ambient lattice

Write each column as \((u_i,v_i)\) in the two ternary blocks. Its norm implies that \(v_i=0\) or \(v_i\) is a signed coordinate vector. In the latter case \(\|u_i\|^2=t^2\). Two nonzero lower columns cannot use the same axis, since orthogonality would require an upper dot product of magnitude \(d>t^2\). Fix any prime \(p\mid n\) for the following proof. Saturation makes the three columns independent modulo \(p\). If at least two lower columns vanish, their upper vectors span a totally isotropic plane in the regular ternary space over \(\mathbb F_p\), impossible by dimension. If exactly one vanishes, the other two upper columns are orthogonal of unit norm \(t^2\bmod p\). Their perpendicular line is regular and cannot contain the remaining nonzero isotropic column. Hence all three lower columns are nonzero.

The frames are therefore exactly
\[
                 \binom{W}{P},\qquad W^tW=t^2I_3,\quad P\in O_3(\mathbb Z).
\]
Every such frame is saturated because \(P\) is a unimodular minor. An independent uniform signed permutation \(P\) and uniform integral \(W\) satisfying this equation yield the uniform raw law. The matrix \(W/t\) ranges bijectively over the rational orthogonal matrices whose least common denominator divides \(t\).

## Returning glues

Over \(R=\mathbb Z/n\), let \(A\) satisfy \(dA^tA=-I_3\). Equivalently \(tA\in O_3(R)\), because \(d=-t^2\bmod n\). Take \((ne_i,0)\) as the three labeled columns of the integral graph lattice
\[
 L_A=\{(u,v)\in\mathbb Z^3\oplus\mathbb Z^3:v\equiv Au\bmod n\},
 \qquad Q(u,v)=(\|u\|^2+d\|v\|^2)/n .
\]
The congruence makes the pairing integral. Projection to the lower block is onto since \(A\) is invertible, with kernel precisely the labeled span, proving saturation. Let \(W\) be the matrix of centered integer representatives of \(t^2A\bmod n\). Then
\[
                L_A\simeq L\quad\Longleftrightarrow\quad W^tW=t^2 I_3 .
\]
Indeed a norm-one vector must have \(v=\pm e_j\). The alternative \(v=0\) forces \(u\in n\mathbb Z^3\). Since \(A^{-1}=t^2 A^t\bmod n\), its upper part must be \(\pm W^t e_j\), uniquely because \(\|u\|=t<n/2\). A return gives three orthonormal unit vectors and so uses all three axes. Their upper parts give \(WW^t=t^2 I_3\), equivalent to the displayed equation.

Conversely, under that equation \(h_i=(W^t e_i,e_i)\) are integral orthonormal vectors and split off. Their integral orthogonal complement satisfies \(Wu+dv=0\). Since \(|\det W|=t^3\) is coprime to \(d\), reduction modulo \(d\) gives \(u=dz\), and then \(v=-Wz\). Conversely every such pair satisfies the graph congruence and has norm \(d\|z\|^2\). Thus \(k_i=(de_i,-We_i)\) give the full remaining block, also at the primes of \(2d\). The labeled frame in this basis has coordinates \(\binom WI\).

Every integral \(W\) in the displayed shell gives exactly one returning \(A=t^{-2}W\bmod n\), since every entry of \(W\) is already centered. This bijection proves the conditional law for glues sampled uniformly from the whole finite torsor. If the input is uniform in a prescribed determinant fiber of \(tA\), the same statement restricts to that fiber whenever its return probability is positive. On return \(\det(tA)=\det(W/t)\bmod n\), a single global sign. The two global signs occur equally often, and all mixed CRT signs have return probability zero.

## Drawing the rational orthogonal matrix

For a primitive integer quaternion \(q\), conjugation on the pure quaternions gives a rational rotation \(R(q)\). Every rational rotation has exactly the two primitive representatives \(q,-q\), and its denominator is the odd part \(j\) of \(\operatorname{Nm}(q)\). For the denominator assertion, an odd \(p\mid\operatorname{Nm}(q)\) cannot divide all three numerator vectors \(q i\bar q,q j_{\rm H}\bar q,q k\bar q\), where \(j_{\rm H}\) denotes the quaternion unit. Otherwise \(q M_2(\mathbb F_p)\bar q=0\) in the split quaternion algebra modulo \(p\), since \(q\bar q=0\) there as well. This is impossible for the two nonzero matrices \(q,\bar q\). At 2, two odd coordinates give even Euler numerators and valuation one of the norm. Four odd coordinates give Euler numerators divisible by four and valuation two of the norm. These follow from the diagonal numerators being signed sums of squares with two signs of each kind and the off-diagonal entries being twice signed sums of two products. [Baake, *Solution of the coincidence problem in dimensions \(d\le4\)*, §3.3 and Proposition 3.2](https://arxiv.org/pdf/math/0605222#page=11)

For given positive odd \(j\), the primitive signed four-square counts at norms \(j,2j,4j\) are \(8\psi(j),24\psi(j),16\psi(j)\), respectively. Indeed the unrestricted counts are \(8\sigma(j),24\sigma(j),24\sigma(j)\) by Jacobi. Removing common odd content by Möbius inversion replaces \(\sigma(j)\) by \(\psi(j)\), as one checks prime by prime. At \(4j\), subtract the all-even quaternions remaining after that inversion, of which there are \(8\psi(j)\). Division by the sign pair gives \(24\psi(j)\) rotations of denominator exactly \(j\).

First draw a divisor \(j\mid t\) with weights \(\psi(j)\). Write \(\psi(1)=1\) and \(\psi(p^e)=p^{e-1}(p+1)\) for \(e\ge1\). At each \(p^a\parallel t\) the desired exponent \(e\) has probability proportional to \(\psi(p^e)\) for \(0\le e\le a\). These local laws are independent. The probability that the exponent of this prime lies below its full value is
\[
     q_{p,a}=\frac{\sum_{e<a}\psi(p^e)}{\sum_{e\le a}\psi(p^e)}\le\frac1p,
     \qquad (p-1)\sum_{e<a}\psi(p^e)=\psi(p^a)-2 .
\]
Draw a uniform residue \(V\bmod t\) and factor \(g=\gcd(V,t)\) by trial division. Each \(p\mid t\) is proposed by \(p\mid g\) independently with probability \(1/p\). For each proposed prime get \(a\) by dividing \(t\), and retain it independently with probability \(p q_{p,a}\). On retention draw \(e<a\) with weights \(\psi(p^e)\). Start from \(j=t\) and divide out just the retained excess powers \(p^{a-e}\). This also gives \(j=1\) directly when \(t=1\).

The trial divisions for \(g\), with factors removed as found, cost at most \((1+\sum_{p\mid g}p)\operatorname{poly}(\log(2t))\) bit operations. This bound includes testing the possible final prime factor and repeated divisions. Taking expectations charges \(\sum_{p\mid t}p\Pr(p\mid g)=\omega(t)\), including the ticket \(V=0\). The rational coins and categorical weights use at most \(O(\log(2t))\) terms of polynomial bit length. No other part of \(t\) is factored.

Given \(j\), select norm \(j,2j,4j\) with respective probabilities \(1/6,1/2,1/3\). Keep this norm fixed while repeating independent exact uniform four-square draws until the coordinate gcd is one. The acceptance is at least \(2/(3\zeta(2))\) in every branch, since \(\psi(j)/\sigma(j)=\prod_{p^a\parallel j}(1-p^{-2})/(1-p^{-a-1})\). The resulting primitive quaternions over all three norms are equiprobable at this \(j\). Their rotations are therefore uniform, and the choice of \(j\) makes every rotation of denominator dividing \(t\) equiprobable. Multiplication by an independent fair scalar sign gives both components of \(O_3(\mathbb Q)\) uniformly. Set \(W=tR\) for the resulting orthogonal \(R\). This proves the asserted counts and samplers with expected polynomial cost, including arbitrarily repeated prime factors of \(t\). [Exact uniform four-square sampling, §§2–4](semiprime-recovery-2026-12-01/primitive-seeds-and-uniform-four-square-conditionals.md)

## Probability under unrestricted modular proposals

Write \(C_n=|\mathrm{SO}_3(\mathbb Z/n)|=n^3\prod_{p\mid n}(1-p^{-2})\). Over \(\mathbb F_p\), the norm-one sphere count and its binary special-orthogonal stabilizer order multiply to \((p^2+\chi_{-1}(p)p)(p-\chi_{-1}(p))=p(p^2-1)\). Each lift to the next digit has \(p^3\) choices, from the three skew-symmetric degrees of freedom in the linearized Gram equation over the odd residue field. Determinants of the full modular orthogonal group range over all \(2^{\omega(n)}\) square roots of one, using diagonal matrices. Thus the whole uniform torsor and either fixed global-sign fiber have return probabilities, respectively,
\[
 \frac{48 S(t)}{2^{\omega(n)} C_n},\qquad \frac{24 S(t)}{C_n}.
\]
Their reciprocals are the expected numbers of independent proposals in rejection sampling. The positive determinant fiber itself can be drawn in polynomial expected bit work. Here \(t\le S(t)\le(1+\omega(t))t\), since each ratio \(S(p^a)/p^a\le(p+1)/(p-1)\), and the \(i\)-th distinct odd prime is at least \(2i+1\). Consequently even that fiber costs \(\Theta(n^3/S(t))\) trials under blind rejection. The direct conditional sampler realizes the two synchronized signs without computing \(S(t)\) or \(C_n\). [Modular special-orthogonal sampler and finite-field counts](special-orthogonal-sampling-modulo-unfactored-integers.md)
