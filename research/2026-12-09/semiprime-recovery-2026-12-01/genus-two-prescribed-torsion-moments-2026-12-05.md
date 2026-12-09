# Prescribed rational torsion in the random quintic family

Use the [random quintic laws and Morse-pencil comparison](genus-two-moderate-torsion-count-2026-12-05.md). Thus \(p>5\) is prime and \(f\) is uniform among squarefree polynomials of degree five over \(\mathbb F_p\), with either fixed or unrestricted nonzero leading coefficient. The affine-point-weighted law also qualifies. Write \(Z_d\) for the number of elements of exact additive order \(d\) in \(J_f(\mathbb F_p)\), and take \(2\le d\le p^{1/20}\). Set
\[
  k_d=\begin{cases}1,&d\text{ odd},\\2,&d\text{ even},\end{cases}
  \qquad
  R_d=d\prod_{\ell^e\parallel d}\bigl(1+e(1-\ell^{-1})\bigr).
\]
Uniformly for all sufficiently large \(p\) and all such \(d\),
\[
  \mathbb E Z_d=k_d+O(d^4p^{-1/2}),\qquad
  \mathbb E Z_d^2\ll R_d,\qquad
  \frac{c}{R_d}\le \Pr(Z_d>0)\le\frac{C}{\varphi(d)}
\tag{1}
\]
for absolute constants \(c,C>0\). For odd primes \(\ell\le p^{1/20}\) the sharper estimate is
\[
  \Pr(Z_\ell>0)=\frac{1}{\ell-1}+O(\ell^{-2}+\ell^3p^{-1/2}).
\tag{2}
\]
These are positive incidences in the actual finite-field polynomial law, including even and composite \(d\) in (1).

## The exact-order vector cover

For each Morse pencil the geometric monodromy comes from the characteristic-zero braid image, preserves the symplectic pairing, and is transported at level \(d\) by prime-to-\(p\) specialization as in the moderate torsion proof. In characteristic zero the braid image contains the integral principal subgroup \(\Gamma(2)\) and induces the full permutation group \(S_5\) of the five finite branch points. The image has index at most 720 in the integral symplectic group. This statement retains the actual subgroup at even levels. [Kulikov, Theorem 1](https://arxiv.org/pdf/2008.05187) · [Brendle–Margalit, Theorem 3.3(1)](https://eprints.gla.ac.uk/100981/1/100981.pdf#page=8)

Here is a lifting fact for that subgroup. Primitive vectors modulo an integer admit primitive integral lifts, by the coordinate and Chinese remainder argument in the moderate torsion proof. Two primitive integral vectors with the same nonzero reduction modulo two can be sent to each other by \(\Gamma(2)\). Indeed, fix a symplectic basis modulo two having their common residue as first vector. For a primitive integral first vector \(v\), take any lift \(w_0\) of its desired partner. The pairing \(\langle v,w_0\rangle\) is odd, so adding a vector of the form \(2u\) to \(w_0\) can make the pairing one, since \(\langle v,\mathbb Z^4\rangle=\mathbb Z\). Their plane is unimodular. Its integral orthogonal complement has rank two and reduces to the prescribed complement modulo two. In that complement choose a primitive lift of the next desired vector and adjust its partner by the same even correction. This produces an integral symplectic basis reducing to the prescribed one. Bases for the two integral vectors have identical reductions and the change of basis belongs to \(\Gamma(2)\).

Consequently \(\Gamma(2)\) acts transitively on primitive vectors modulo odd \(d\), since lifts can be chosen with a common nonzero parity by applying the primitive lifting fact modulo \(2d\). For even \(d\) it is transitive within each fiber of reduction to a fixed nonzero vector modulo two. A primitive vector in \((\mathbb Z/d\mathbb Z)^4\) means one whose coordinates generate the unit ideal, equivalently one of exact additive order \(d\).

At even levels that reduction is the map \([d/2]:J_f[d]\to J_f[2]\). The fifteen nonzero geometric two-torsion points correspond equivariantly to unordered pairs of distinct Weierstrass points via \(\{W_i,W_j\}\mapsto[W_i-W_j]\). The classes are nonzero by the Abel–Jacobi embedding and killed by two since \(2W_i\) and \(2W_j\) are canonical. Their distinctness follows from uniqueness of effective divisors in noncanonical degree-two classes, with the canonical case identifying only the reversed ordered pair. The geometric \(S_5\) has two orbits, pairs containing infinity and pairs avoiding infinity. Arithmetic Frobenius also fixes the point at infinity, so it preserves both orbits. Thus the exact-order-\(d\) cover has one geometric component at odd \(d\) and two at even \(d\), and all these components are defined over \(\mathbb F_p\). [Flynn, two-torsion description on p. 2](https://people.maths.ox.ac.uk/flynn/arts/art31.pdf#page=2) · [Boxer–Calegari–Gee–Pilloni, §8.1](https://www.imo.universite-paris-saclay.fr/~vincent.pilloni/modularityabeliansurfaces.pdf#page=180)

The degree of the cover is at most \(d^4\). Its geometric Galois closure has order less than \(p\), so the maps of its smooth projective compactifications are tame at the five punctures. As in the moderate torsion proof, their genus sum and the number of geometric boundary points are both \(O(d^4)\). Apply Weil in both directions on the \(k_d\) rational components and then delete the boundary. The sum of \(Z_d\) over the good parameters is \(k_d(p+1)+O(d^4\sqrt p)\). Division by \(p-O(1)\) gives the first moment in (1) for every Morse pencil.

## The pair orbits and second moment

For \(L=\mathbb Z/\ell^e\mathbb Z\), take a symplectic basis \(e_1,f_1,e_2,f_2\). The symplectic group acts transitively on primitive vectors, by basis extension over \(L\). Fix the first vector of the pair to be \(e_1\) and write the second as \(a e_1+b f_1+z\), with \(z\) in the complementary plane \(W=\langle e_2,f_2\rangle\). The stabilizer acts by
\[
  (a,b,z)\longmapsto(a+bu+\langle t,Az\rangle,\ b,\ Az+bt),
   \quad A\in\operatorname{Sp}(W),\quad t\in W,\quad u\in L.
\tag{3}
\]
This is obtained by fixing \(e_1\), sending \(f_1\) to \(f_1+t+u e_1\), and sending \(z\) to \(Az+\langle t,Az\rangle e_1\). It gives all stabilizer elements, since the image of \(f_1\) has \(f_1\)-coefficient one and preservation of the pairings determines the remaining off-plane entries. It works also at \(\ell=2\).

Put \(s=v_\ell(b)\) truncated at \(e\), and let \(c\) be the minimum of \(s\) and the content valuation of \(z\), where zero has valuation \(e\). The complete invariants are \(b,c,a\bmod \ell^c\). They are preserved by (3) because the ideal generated by the two coordinates of \(z\) and \(b\) is preserved and the added terms in \(a\) lie in that ideal. To prove completeness, if \(c=s\) then \(z\) can be killed by choosing \(t\) with \(bt=-z\). After that \(u\) changes \(a\) by any multiple of \(\ell^s\). This includes \(s=e\), where \(b=z=0\). If \(c<s\), first use \(\operatorname{Sp}(W)\) to normalize \(z\) to \(\ell^c e_2\). Choose \(b_0\) with \(\ell^c b_0=b\). For any \(\delta\in L\), take \(t=-\delta f_2\), \(u=0\), and the shear \(Ae_2=e_2+b_0\delta f_2\), \(Af_2=f_2\). It fixes \(z\) in the result of (3) and changes \(a\) by \(\ell^c\delta\). This reaches every residue lift with the same invariants.

For fixed \(b\), requiring the second vector primitive allows one choice at \(c=0\), and \(\varphi(\ell^c)\) choices at \(1\le c\le s\) because then \(a\) must be a unit. Their sum is \(\ell^s\). For \(s<e\) there are \(\varphi(\ell^{e-s})\) choices of \(b\), and for \(s=e\) there is just zero. Summing gives exactly \(\ell^e(1+e(1-\ell^{-1}))\) orbits on pairs of primitive vectors. CRT gives \(R_d\) orbits for the full symplectic group at level \(d\).

For the monodromy subgroup it suffices to multiply by 720. Integral symplectic reduction is surjective here by the same basis-lifting argument used above with \(d\) in place of two. First lift the initial basis vector primitively, adjust the chosen partner by a multiple of \(d\) to obtain pairing one, and then lift the complementary rank-two symplectic basis in their integral orthogonal complement. Hence the level-\(d\) image has index at most 720 in the full symplectic group. The ordered pair cover of the Morse pencil has at most \(720R_d\) geometric components and degree at most \(d^8\). Its geometric Galois closure still lies in the level-\(d\) monodromy group, so the same tame genus bound applies with total degree \(d^8\). Only Frobenius-stable components can contribute rational points. Applying the Weil upper bound and normalizing gives
\[
    \mathbb E_t Z_d^2\ll R_d + d^8 p^{-1/2}.
\]
For \(d\le p^{1/20}\) the error is \(O(p^{-1/10})\).

## Full-model moments and simultaneous incidence

Averaging over all squarefree degree-five models adds at most \(O(d^4/p)\) and \(O(d^8/p)\) to the respective moment errors, since non-Morse pencils have relative frequency \(O(p^{-1})\). Affine-point weighting changes nonnegative expectations by factors \(1+O(p^{-1/2})\), so both (1) moments follow. Cauchy–Schwarz gives the lower bound \(\Pr(Z_d>0)\ge(\mathbb E Z_d)^2/\mathbb E Z_d^2\). If positive, \(Z_d\ge\varphi(d)\) because a cyclic subgroup of order \(d\) has that many generators. Markov gives the upper bound.

To obtain (2), for odd prime \(\ell\) let \(I_\ell\) count ordered pairs of linearly independent rational \(\ell\)-torsion vectors. If \(Z_\ell>0\), the number of nonzero rational vectors is \(\ell^r-1\) for some \(1\le r\le4\), and \(I_\ell=Z_\ell(Z_\ell-(\ell-1))\). For rank at least two, \(Z_\ell-(\ell-1)\le I_\ell/(\ell^2-1)\). In rank one, the difference is zero. Thus
\[
 0\le \mathbb E Z_\ell-(\ell-1)\Pr(Z_\ell>0)
    \le \frac{\mathbb E I_\ell}{\ell^2-1}\ll \ell^{-1},
\]
using \(\mathbb E I_\ell\le\mathbb E Z_\ell^2\ll R_\ell\ll\ell\). Combining this with the first moment proves (2).

For the affine-weighted law let \(D=[P-\infty]\), with \(P\) uniform among the affine points of the same curve. The [affine coset bound](genus-two-jacobian-point-law-2026-12-05.md#exact-fibers-and-cosets) applied to \(H=J_f(\mathbb F_p)[d]\) gives, on each curve,
\[
   \Pr(dD=0\mid f)\ll \frac{\sqrt{|J_f(\mathbb F_p)[d]|}}p\le\frac{O(d^2)}p.
\]
It follows that the incidence on the same draw obeys
\[
   0\le\Pr(Z_d>0)-\Pr(Z_d>0,\ dD\ne0)\ll(d^2/p)\Pr(Z_d>0).
\tag{4}
\]
In particular when \(d\le\exp(O(Q_p))\), the event in (4) has probability at least \(\exp(-O(Q_p))\), where \(Q_p=(\log p)^{1/4}(\log\log p)^{3/4}\). The event concerns existence of one point and the behavior of a separately sampled affine mark on the same curve. It supplies neither an acquired rational point of prescribed order over an unknown composite modulus nor the matching and saved-root bound in the original factoring source. The all-input quarter-time objective remains open.
