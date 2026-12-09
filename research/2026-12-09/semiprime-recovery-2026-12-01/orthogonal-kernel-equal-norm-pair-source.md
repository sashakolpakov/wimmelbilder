# Equal-norm pairs from a binary orthogonal kernel

Let \(N=pq\), with distinct primes \(p,q\ge5\). The exact uniform signed, ordered integer quaternion shell of norm \(N\) is already acquired in expected polynomial bit time by [the uniform shell source](uniform-four-square-and-orthogonal-twins.md). This note changes the second-vector selection in [the earlier equal-norm pair construction](primitive-equal-norm-quaternion-pair-source.md).

Given any shell record \(\alpha\), a deterministic polynomial-bit-time procedure either returns a proper factor of \(N\), or constructs distinct, nonopposite primitive integer vectors \(\beta_+,\beta_-\perp\alpha\) with
\[
 \|\beta_+\|^2=\|\beta_-\|^2=h,
 \qquad (h,N)=1,
 \qquad h<69N^{2/3}.                                      \tag{1}
\]
It computes all the corresponding binary cross-isometries and their factor readouts with polynomial bit work. No probability lower bound for a useful isometry is part of this statement.

## Exact shortest vectors in the two kernels

The primitive lattice
\[
 L=\alpha^\perp\cap\mathbb Z^4
\]
has rank three and Gram determinant \(N\). Compute an integer kernel basis and a size-reduced LLL basis with parameter \(3/4\). Its first vector has squared length at most \(2N^{1/3}\). One can acquire an *actual* shortest nonzero vector \(u\) of \(L\) in polynomial bit time, without a shortest-vector oracle: enumerate the LLL ball through its first vector and minimize the exact squared norm.

For the cost assertion, let \(R\) be the length of that first LLL vector and let \(b_i^*\) be the Gram--Schmidt vectors. In rank three the LLL conditions give \(\|b_i^*\|\ge2^{-(i-1)/2}R\). Recursive enumeration of a vector of length at most \(R\), starting with its last coefficient, allows an interval of length at most \(2R/\|b_i^*\|\) at each step. The number of choices is therefore bounded by an absolute constant in this fixed rank. The centers and the squared-norm tests use rational arithmetic on polynomial-length data. The ball contains a shortest vector because it contains a nonzero lattice vector. Fix deterministic ties, including the sign of \(u\).

Write \(A=\|u\|^2\). A shortest vector is primitive and
\[
                         0<A\le2N^{1/3}<N.                  \tag{2}
\]
Compute \(\gcd(A,N)\); a nonunit result is a proper factor. On the unit branch compute
\[
                         K=L\cap u^\perp.
\]
This is a saturated rank-two integer lattice. Its Gram determinant is \(NA\) on the unit branch. To account for possible saturation, let \(e\) be the gcd of the two-by-two minors of the integer matrix with columns \(\alpha,u\). Their plane has saturation index \(e\), and the Gram determinant of its primitive orthogonal complement is \(NA/e^2\). The latter identity follows from the equality of discriminant orders for primitive orthogonal complements in the unimodular lattice \(\mathbb Z^4\), or directly from integer normal forms and Cauchy--Binet.

Here \(e\mid\gcd(N,A)\). Indeed, if a prime power \(\ell^a\) divides all the minors, primitivity of \(\alpha\) lets us solve locally \(u=c\alpha\pmod{\ell^a}\). Primitivity of \(u\) makes \(c\) a unit modulo \(\ell\). Pairing with \(\alpha\) gives \(cN\equiv0\pmod{\ell^a}\), so \(\ell^a\mid N\). Since \(N\) is squarefree, \(a=1\), and taking norms also gives \(\ell\mid A\). Thus \((A,N)=1\) implies \(e=1\). In particular no saturation factor is being assumed away, and in general the upper bound \(\det\operatorname{Gram}(K)\le NA\) would still hold.

Gauss-reduce \(K\) and let \(w\) be a shortest nonzero vector, again with deterministic ties. Put \(B=\|w\|^2\). A reduced binary Gram matrix has first diagonal entry \(B\), second entry at least \(B\), and off-diagonal magnitude at most \(B/2\). Its determinant is at least \(3B^2/4\), so
\[
 B\le\frac2{\sqrt3}\sqrt{NA}\le\sqrt{2NA}\le2N^{2/3}.
                                                               \tag{3}
\]
The vector \(w\) is primitive in \(K\), hence in \(L\) and \(\mathbb Z^4\), because these kernels are saturated. It is perpendicular to \(u\) by construction. This is a different acquisition from taking the second vector of the ternary LLL basis.

## Saturation makes the pair primitive

Let
\[
 S=\operatorname{span}_{\mathbb Q}(u,w)\cap\mathbb Z^4,
 \qquad j=[S:\mathbb Zu+\mathbb Zw].
\]
The primitive vector \(u\) extends to an integer basis \(u,z\) of \(S\). Changing the sign of \(z\) if necessary, write
\[
                         w=jz-ku,
 \qquad j>0,\quad \gcd(k,j)=1.                              \tag{4}
\]
The gcd condition follows from primitivity of \(w\). Saturation, its index, and this basis are computed by integer minors, normal forms and Bezout operations; no factorization is required. Orthogonality gives
\[
                         j\langle u,z\rangle=kA,
 \qquad j\mid A.                                           \tag{5}
\]
Replace \(z\) by an integer translate along \(u\) to arrange \(|k|\le j/2\). Since \(z=(w+ku)/j\) is a nonzero vector of \(L\), the exact minimality of \(u\), not just its LLL estimate, gives
\[
 A\le\|z\|^2=\frac{B+k^2A}{j^2}
 \le\frac B{j^2}+\frac A4,
 \qquad j^2A\le\frac43B.                                  \tag{6}
\]

For \(t=1,\ldots,5\), form
\[
 \beta_+(t)=tj\,u+w,\qquad
 \beta_-(t)=tj\,u-w,\qquad
 h(t)=t^2j^2A+B.                                           \tag{7}
\]
In the saturated plane basis their coordinates are \((tj-k,j)\) and \((tj+k,-j)\). Each pair has gcd one by (4), so both vectors are primitive in \(\mathbb Z^4\). Their difference is \(2w\ne0\), their sum is \(2tj\,u\ne0\), and their norms agree by orthogonality.

The coefficient \(j^2A\) is a unit modulo both input primes by (5) and the \(A\)-gcd gate. Each prime excludes at most two of the five distinct choices of \(t\), so at least one has unit \(h(t)\). Test the choices in order. Return a proper \(h\)-gcd if found, skip gcd \(N\), and otherwise retain the first unit choice. All unsuccessful choices are included in the cost. Removing these gates would remove the unit-norm guarantee.

Equations (3), (6), and (7) now prove
\[
 h(t)\le25\frac43B+B=\frac{103}{3}B
 \le\frac{206}{3}N^{2/3}<69N^{2/3},                        \tag{8}
\]
as asserted. This uses exact shortestness to control the saturation index; the earlier ternary-LLL argument alone does not establish (6).

## Readout, actual law, and what remains open

For a retained pair, \(U_\pm=\beta_\pm\bar\alpha\) are primitive pure integer quaternions of norm \(Nh\). The previous pair note already proves how to compute the binary lattices \(U_\pm^\perp\cap\mathbb Z^3\), enumerate *all* their integral isometries by binary reduction, and read each discriminant multiplier. A multiplier with different signs at \(p,q\) gives a proper factor through its stated gcd. Those algorithms apply to any primitive eligible pair and are used unchanged here.

All fixed-rank kernel and normal-form steps have polynomial bit cost. The length bounds above control the selected vectors; saturation and extended-gcd operations have polynomial-size written output. In (4), \(j\le A\) and \(|k|\le j/2\), so the final vectors have \(O(\log N)\)-bit coordinates. There are only five norm gates and a bounded number of binary isometries. Thus the new complete trial, including acquisition of the original shell record, has expected polynomial bit cost.

The common normal now is
\[
 Z'=\operatorname{Im}(u\bar z)
    =\operatorname{Im}(u\bar w)/j,
 \qquad \Delta'=\|Z'\|^2=AB/j^2\le4N/j^2.                 \tag{9}
\]
It remains in the original stabilizer lattice because \(j\) is a unit modulo \(N\). The previous policy's \(O(N^{1/3})\) radius bound is not supplied by (9) when \(j\) is small. Neither its gcd-incidence estimate nor its small-norm cross-isometry reduction is therefore transferred to this changed policy. Conversely, failure to transfer an upper bound is not evidence for a lower bound.

With all ties fixed, this construction defines an explicit pushforward of the uniform shell law. If its actual probability of a declared gcd or mixed-isometry success is \(\rho_N^\perp>0\), fresh repetitions have expected work \(\operatorname{poly}(\log N)/\rho_N^\perp\). No adequate lower bound for \(\rho_N^\perp\), and no expected quarter-exponent factorer, is proved here. The bound (1) is a norm bound for an acquired pair, not a claimed factoring complexity exponent.

## Provenance

The original shell source is unchanged at SHA-256 `f137c8f88c959f86c0302f65cec7004aab802f65d22968a800e7f2ffe132a517`; the original pair/readout note is unchanged at `5f9f8595231f5a060cecb5a8b478cde7b860d6f34d59b3cb3f56b6e9a36fb720`. The new success upper for that original selection policy is preserved separately in [the complete policy bound](equal-norm-pair-success-probability-2026-12-06/complete-policy-bound.md); it is not weakened or withdrawn.

ROOT proposed selecting the second vector in the binary orthogonal kernel. The localized reviewer checked that construction and its saturation data. ROOT then proposed taking the first vector exactly shortest to obtain (6); the fiber reviewer checked the finite inequalities, cost, and determinant qualification. These are disclosed prefreeze contributions, not completed whole reviews of this new text. No source sample, factoring or lattice instance, numerical experiment, solver, build, Git operation, or stopped-task material was used.
