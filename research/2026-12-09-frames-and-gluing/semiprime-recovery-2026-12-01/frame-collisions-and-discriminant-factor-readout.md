# Frame collisions and discriminant factor readout

For an odd integer \(n>1\), use the published [uniform saturated two-frame source](../uniform-primitive-orthogonal-pairs-in-five-coordinates.md), 10726 bytes / SHA256 773df200fffea41d3c19a2e738b50d4fc4ecf94f8bdd3cfddf15f34fca561fc9. It samples ordered integral columns \(V=(v_1,v_2)\) in \(\mathbb Z^5\), uniformly subject to \(V^tV=nI_2\) and saturation of their span, in expected polynomial bit work. Let \(\mathcal K_n\) be the finite set of integral isometry classes of their ternary orthogonal complements. Write
\[
 a_K=|\operatorname{Aut}(K)|,\qquad
 \mathcal M_n=\sum_{K\in\mathcal K_n}a_K^{-1},\qquad
 \pi_K=\frac{a_K^{-1}}{\mathcal M_n},\qquad
 s_2=\sum_K\pi_K^2,\quad H_{\rm eff}=s_2^{-1}.                    \tag{1}
\]
These quantities specify the cost; the algorithm need not evaluate them.

After primality and perfect-power preprocessing, the source gives a proper factor with expected bit work
\[
                  O\!\left(\sqrt{H_{\rm eff}}\,
                                      \operatorname{poly}(\log n)\right). \tag{2}
\]
The algorithm uses exact canonical complement keys and a birthday search, not pairwise isometry scans. The mass specialization in Section 6 gives \(H_{\rm eff}=n^{1+o(1)}\), so this independent birthday channel has a numerical \(n^{1/2+o(1)}\) sample inventory. The operation is an acquired source-to-factor readout, not a replacement for the all-input quarter-exponential goal. Section 6 also bounds the specified single-frame automorphism certificates; it does not bound all possible readouts from frames.

## 1. Exact gluing and the factor readout

Put \(S=\mathbb Zv_1+\mathbb Zv_2\) and \(K=S^\perp\cap\mathbb Z^5\). Saturation and unimodularity give
\[
 \det K=n^2,\qquad A_K=K^*/K\simeq(\mathbb Z/n)^2,
\]
with pairing opposite to the pairing \(n^{-1}I_2\) on \(A_S\). All needed data are computed by integer kernels, Hermite forms and Smith forms of polynomial bit height. In particular, saturation supplies integer columns \(z_i\) with \(V^tz_i=e_i\), and the anti-gluing generators are
\[
                   \gamma_i=[z_i-v_i/n]\in K^*/K.                \tag{3}
\]
They have order \(n\), generate \(A_K\), and satisfy
\((\gamma_i,\gamma_j)\equiv-\delta_{ij}/n\pmod{\mathbb Z}\).

For two frames \(V,W\) with isometric complements, an acquired integral isometry \(\psi:K_V\to K_W\) therefore gives an explicitly computed matrix
\[
 A=\gamma_W^{-1}\psi_*\gamma_V\in O_2(\mathbb Z/n),\qquad
                      \det(A)^2=1\pmod n.                       \tag{4}
\]
The integer \(\gcd(\det(A)-1,n)\) is a verified proper factor precisely when this determinant has both local signs at prime divisors of \(n\). This works at arbitrary odd prime powers, with no squarefree hypothesis. A rational isometry of the complements alone does not give (4): integrality is what gives the discriminant-group action.

The same computation applies to every integral automorphism of one complement. If any such determinant is mixed, enumeration of that automorphism group already supplies a factor. Section 3 acquires the complete group and every comparison isometry it needs in polynomial bit work at fixed rank three.

## 2. The exact complement law and conditional success

Fix an admissible abstract complement \(K\). Its anti-gluings form the torsor
\[
           \Gamma_K=\operatorname{Iso}^{-}(A_{nI_2},A_K)
                         \quad\text{for }O_2(\mathbb Z/n).        \tag{5}
\]
Every element of this torsor glues \(nI_2\perp K\) to a positive integral unimodular lattice of rank five, hence to \(\mathbb Z^5\), by the rank-five classification proved in the frame source. Both summands remain primitive. Thus every anti-gluing is realized; no extra embedding selector is being assumed. Moreover \(\mathcal K_n\) is the entire genus of \(K_0=\langle1\rangle\perp nI_2\). Indeed, complement localization puts every sampled class in this genus. Conversely, every lattice in that genus has an anti-isomorphism of discriminant pairings with \(A_{nI_2}\), acquired as a mathematical existence statement from its local isometries and CRT. Any such gluing produces an integral unimodular rank-five lattice and therefore an admitted frame. No algorithm for independently selecting that gluing is inferred.

The group \(\operatorname{Aut}(K)\) acts on \(\Gamma_K\). The stabilizer of a gluing is exactly the stabilizer of the labeled frame in the ambient lattice. Since \(|\operatorname{Aut}(\mathbb Z^5)|=2^5 5!=3840\), summing orbit sizes gives
\[
 \#\{\text{frames with complement class }K\}
       =3840\sum_{\text{gluing orbits}}\frac1{|\operatorname{Stab}(\gamma)|}
       =\frac{3840\,|O_2(\mathbb Z/n)|}{a_K}.                     \tag{6}
\]
Consequently the actual complement law is exactly (1). Conditional on \(K\), the gluing orbit has the law induced by a uniform element of \(\Gamma_K\).

The determinant map from \(O_2(\mathbb Z/n)\) onto
\[
        \mathcal R_n=\{u\bmod n:u^2=1\},\qquad
                         |\mathcal R_n|=2^{\omega(n)}
\]
is surjective: \(\operatorname{diag}(u,1)\) realizes each \(u\). If the discriminant determinants of \(\operatorname{Aut}(K)\) include a mixed sign, Section 1 already factors. Otherwise their image lies in the two global signs \(\{1,-1\}\). The determinant modulo these global signs is then well-defined on each gluing orbit and uniform in \(\mathcal R_n/\{1,-1\}\). It is independent of the choice of comparison isometry.

It follows that two independent conditional frames with the same complement class give a proper factor with probability exactly
\[
                        1-2^{1-\omega(n)}                       \tag{7}
\]
when the automorphism test has not already succeeded. For the inputs remaining after prime-power preprocessing, this is at least \(1/2\). The statement remains true for the first matched pair selected by any rule depending only on complement classes: conditional on the entire class sequence, the sampled gluing orbits remain independent with the just-described laws. It does not require a uniform local-plane reduction of the global integral frames.

## 3. Polynomial-bit canonical keys in rank three

Here is an intrinsic finite canonicalization, including its inventory. For a rational-Gram lattice \(\Lambda\) of rank \(r\le3\), enumerate every shortest nonzero vector \(v\). Such vectors are primitive, and there are at most \(3^r-1\): two distinct shortest vectors cannot agree modulo \(3\Lambda\), since their difference divided by 3 would be a shorter nonzero lattice vector.

All shortest vectors are obtained by filtering the complete Voronoi-relevant-vector list. Indeed, at \(v/2\), the only nearest lattice points are \(0,v\): for \(z\ne0\), Cauchy--Schwarz and minimality give
\[
 \|z-v/2\|^2-\|v/2\|^2
       =\|z\|^2-\langle z,v\rangle\ge\|z\|(\|z\|-\|v\|)\ge0,
\]
with equality only at \(z=v\). Exact SVP, CVP and this finite relevant-vector list for rational Gram matrices are paid in \(2^{O(r)}\operatorname{poly}(\text{input height})\) by the [four-free-square source, Section 1](flatness-and-uniform-shells-with-four-free-squares.md), 16782 bytes / SHA256 5a612d9eef76bf75650c81d40e3f69fd2dbf8fdca31158d9314e1c70775afcfa.

Project \(\Lambda\) orthogonally to \(v^\perp\), and recursively enumerate the bases obtained by this same rule in the projected lattice. Primitivity of \(v\) makes the quotient by \(\mathbb Zv\) torsion-free. For each projected basis, lift each vector by all shortest lifts in its coset modulo \(\mathbb Zv\). There are one or two such lifts, found by rounding the exact rational coefficient along \(v\). Every resulting ordered tuple together with \(v\) is a basis of \(\Lambda\). More generally, any CVP query has at most \(2^r\) minimizers: two distinct minimizers in the same class modulo \(2\Lambda\) would have a lattice midpoint strictly closer to the target.

If \(B_r\) bounds the candidate-basis count, then
\[
 B_0=1,\qquad B_r\le(3^r-1)\,2^{r-1}B_{r-1},\qquad B_3\le3328.   \tag{8}
\]
The candidate set is intrinsic and equivariant under every isometry. Arbitrary computational choices of an initial basis or a completion of \(v\) do not change it. Take the lexicographically least Gram matrix among these candidates and retain one attaining basis as its transport certificate. Two lattices are isometric exactly when these keys agree; the two recorded bases give the isometry. The images of the recorded basis under all automorphisms are among the same candidates, so the candidates having its Gram matrix enumerate the complete automorphism group as well.

Projection uses a rational Schur complement; lattice lifts and completions use integer basis operations. In fixed rank, shortest-vector coordinate bounds follow from comparison with a basis vector and the inverse Gram. These bounds and the nearest-lift formula keep all intermediate and output heights polynomial in the original height. Thus the whole procedure has polynomial bit cost, with no enumeration of a numerical-radius box. Frame complements start with height polynomial in \(\log n\). In particular their exact keys have polynomially many bits in \(\log n\), so
\[
             \log|\mathcal K_n|,\ \log(1/s_2)
                              \le\operatorname{poly}(\log n).    \tag{9}
\]

## 4. A finite birthday algorithm without knowing \(s_2\)

At stage \(j=0,1,\ldots\), put \(T=2^j\). Perform four independent blocks. In a block draw two independent batches \(A,B\) of \(T\) frames each. Store the first \(A\)-frame of each exact canonical class key. Scan \(B\) until its first matching key, if any, and apply the automorphism and comparison tests of Section 1 to that pair. A failed block is discarded. Exact-key hashing with full equality checks, or a balanced search tree, uses \(O(T\log(2T))\) key operations rather than \(T^2\) isometry tests.

For analysis only, let \(X\) count all equal-class cross pairs between the two batches, and put \(s_3=\sum_K\pi_K^3\). Then
\[
 \mathbb EX=T^2s_2,\qquad
 \mathbb EX^2=T^2s_2+2T^2(T-1)s_3+T^2(T-1)^2s_2^2.
\]
Since \(s_3\le s_2^{3/2}\), the second-moment inequality gives
\[
 \Pr(X>0)\ge
 \frac1{1+2/(T\sqrt{s_2})+1/(T^2s_2)}
                     \ge\frac{16}{25}
       \quad\text{when }T\sqrt{s_2}\ge4.                         \tag{10}
\]
The first matched pair is chosen from classes alone, so (7) supplies a conditional split probability at least \(1/2\). Each block therefore succeeds with probability at least \(8/25\) once (10) applies. Four blocks fail with probability at most
\[
                         q=(17/25)^4<1/4.                       \tag{11}
\]
Let \(j_0\) be the first stage satisfying \(2^{j_0}\sqrt{s_2}\ge4\). Then \(2^{j_0}<8/\sqrt{s_2}\). Work before that stage is a geometric sum. Afterwards the probability of reaching the \(k\)-th later stage is at most \(q^k\), while its batch size grows by \(2^k\); hence \(\sum_k(2q)^k\) converges. The logarithmic dictionary factors are absorbed using (9). This proves (2), and also the same bound on expected storage.

This work calculation does not assume that frame-generation cost is independent of its output class. Each new block is independent of the event that the algorithm reached it, and its unconditional expected generation cost is at most \(2T\) times the published source cost. Completing a full block only increases the cost of an implementation that stops at its first usable collision. No rare-event conditional frame sampler is invoked.

## 5. The supplied quaternion seed and the remaining parameter

The frame source starts with a saturated quaternion pair \((\alpha,\alpha i)\) in four coordinates, padded by zero. In four dimensions, \(\alpha j,\alpha k\) span an orthogonal sublattice of Gram \(nI_2\). The primitive normal pair has determinant \(n^2\), so its entire orthogonal complement also has determinant \(n^2\); comparison of determinants makes this displayed sublattice the full complement. Thus the padded seed has
\[
                    K_0\simeq\langle1\rangle\perp nI_2,
          \qquad a_{K_0}=16,\qquad
                    \pi_{K_0}=\frac1{16\mathcal M_n}.           \tag{12}
\]
Here \(n>1\): its only norm-one direction is the first summand, and the binary factor has its eight signed-permutation automorphisms.

A frame has this complement class if and only if its two columns have a common zero coordinate. One direction follows from the norm-one vector in \(K_0\), since all norm-one vectors of \(\mathbb Z^5\) are signed coordinate axes. Conversely a frame in a coordinate \(\mathbb Z^4\) remains primitive there. Its binary complement has determinant \(n^2\) and discriminant group \((\mathbb Z/n)^2\); hence its Gram entries have gcd \(n\). Dividing the Gram by \(n\) gives a positive integral unimodular binary lattice, necessarily \(\mathbb Z^2\). This proves the converse. Consequently conditioning a new frame to the seed complement is exactly this common-zero-coordinate restriction, whose probability is (12); it is not supplied for free by the five-coordinate sampler.

The birthday algorithm replaces this particular collision by collisions anywhere in the actual complement mass law. It acquires a useful discriminant determinant conditional on a match, and pays \(\sqrt{H_{\rm eff}}\) for finding one. The following mass and automorphism counts price these independent returned-frame certificates. Global rational transport or the existence of locally isometric complements does not supply a more favorable coupling.

## 6. Exact mass and the scope of returned-frame certificates

The independently reviewed [ternary mass calculation](../marked-quaternary-receiver-and-ternary-mass-invoices.md), 12127 bytes / SHA256 8616a3ad65d2797df4aef0b828e12230f7afe6fe5863b3c62bf18fc7cc0c2046, uses full-orthogonal mass and gives
\[
 \mathcal M_n=\frac{\kappa_n}{48}\frac{n}{2^{\omega(n)}}
       \prod_{p\mid n}\left(1+\frac{(-1/p)}p\right)=n^{1+o(1)},
 \quad
 \kappa_n=\begin{cases}1&n\equiv1\pmod4,\\3&n\equiv3\pmod4.\end{cases} \tag{13}
\]
This formula holds at arbitrary prime powers. It is used analytically; the sampler does not evaluate the prime product. Its local-density normalization and dyadic calibration are proved in the linked note.

Every ternary automorphism group contains \(\{\pm I\}\) and, by (8), has order at most 3328. Thus
\[
 \frac1{3328\mathcal M_n}\le s_2\le\frac1{2\mathcal M_n},\qquad
 H_{\rm eff}=\Theta(\mathcal M_n)=n^{1+o(1)}.                     \tag{14}
\]
The independent first-collision sample count is consequently \(n^{1/2+o(1)}\): the lower bound follows by a union bound on equal-class pairs, and the birthday construction supplies the matching upper order. This collision statement alone does not bound automorphism readouts.

Here is a separate count for that latter certificate. Let \(\mathcal A_n\) be the classes in this genus whose automorphism group is larger than \(\{\pm I\}\). Any such class has a nonidentity integral proper rotation. Its eigenvalues are \(1,e^{i\theta},e^{-i\theta}\); the integral trace restricts its order to \(2,3,4,6\). Taking a power gives an automorphism \(g\) of prime order \(\ell=2\) or 3. Let \(S\) be the primitive lattice on its fixed axis and \(B\) the lattice in the perpendicular plane. For the averaging projection \(P=\ell^{-1}\sum_{j=0}^{\ell-1}g^j\),
\[
 \ell P(K)\subset S,\qquad
 K/(S\perp B)\hookrightarrow (1/\ell)S/S,\qquad
                  I=[K:S\perp B]\in\{1,\ell\}.                 \tag{15}
\]

The resulting short-index decomposition includes the primes 2 and 3. To see its precise arithmetic restrictions, let \(G\) be a Gram matrix of \(K\), and \(U\) the basis inclusion of \(S\perp B\). At a prime \(p\), put \(a=v_p(n)\) and \(j=v_p(I)\). The ordered Smith exponents of \(G\) are \((0,a,a)\), and those of \(U^tGU\) lie componentwise between
\[
                         (0,a,a)\quad\text{and}\quad
                         (0,a,a)+(2j,2j,2j).                    \tag{16}
\]
Integral left or right multiplication cannot decrease invariant exponents. This gives the lower bound; the upper bound follows by applying it to
\(p^{2j}G=(p^jU^{-t})(U^tGU)(p^jU^{-1})\), whose multipliers are integral.

Assign the axis exponent to the corresponding ordered base exponent in (16), assigning ties in either consistent order. It is either the base 0 or a base \(a\). Put the full prime power \(p^a\) into a unitary divisor \(d\parallel n\) exactly in the second case. The remaining plane is divisible by \(n/d\). Writing \(h=\det S\) and \(B'=(d/n)B\) for its divided Gram, determinant comparison yields
\[
 h=c\,d,\qquad \det B'=c'd,\qquad
 c,c'\in\{1,\ell,\ell^2\},\qquad cc'=I^2.                         \tag{17}
\]
At \(p\ne\ell\) there is no shift in (16). At \(p=\ell\) the possible shifts are between 0 and \(2j\); using the axis's ordered position ensures the remaining two exponents are at least \(a\) when the axis is assigned base 0. This also covers the overlapping intervals when \(a\) is small. Here \(B'\) denotes division of the bilinear form by \(n/d\), not a claimed coordinate dilation.

For fixed positive determinant \(D\), a reduced integral binary Gram \(\begin{pmatrix}a&b\\b&c\end{pmatrix}\) satisfies \(|2b|\le a\le c\), so \(a=O(\sqrt D)\), \(|b|=O(\sqrt D)\), and \(a\mid D+b^2\). The elementary divisor bound therefore gives \(O_\varepsilon(D^{1/2+\varepsilon})\) binary isometry classes. For each \(d,c,c'\) in (17), this counts all possible perpendicular planes. There are only a constant number of integral overlattices of \(S\perp B\) of index \(I\le3\): their gluing subgroups have order \(I\) in a discriminant group generated by at most three elements. Counting classes several times only enlarges the upper bound. Hence
\[
 |\mathcal A_n|\le C_\varepsilon
             \sum_{d\parallel n}d^{1/2+\varepsilon/2}
                 \le C'_\varepsilon n^{1/2+\varepsilon}.        \tag{18}
\]
The second inequality uses the elementary divisor bound for the number of unitary divisors. Since every fixed positive \(\varepsilon\) is allowed, this is an upper bound \(n^{1/2+o(1)}\).

Since each class has mass at most \(1/(2\mathcal M_n)\), (13)–(18) imply
\[
 \pi(\mathcal A_n)\le n^{-1/2+o(1)},\qquad
              \max_K\pi_K\le n^{-1+o(1)}.
\]
Both \(I\) and \(-I\) have determinant \(+1\) on the two-generator discriminant group, so a mixed automorphism certificate requires membership in \(\mathcal A_n\). For at most \(T\) independent returned frames, the probability of obtaining a factor through either such an automorphism or any equal-complement comparison is at most
\[
                 Tn^{-1/2+o(1)}+T^2n^{-1+o(1)}.                \tag{19}
\]
This follows by two union bounds. Adaptive stopping can be padded by unused independent draws. If each successive draw has conditional total variation distance at most \(\delta\) from the exact independent law, sequential coupling adds at most \(T\delta\); for example one may take \(\delta=n^{-10}\).

Equation (19) scopes only these automorphism-or-equal-class certificates from independent returned frames. It excludes neither arithmetic information in the sampler's internal execution, other tests on frame coordinates, nor a new structured coupling of frames or marked complements. In particular it is not a lower bound for arbitrary factoring algorithms. The all-input classical \(\exp(O((\log n)^{1/4}(\log\log n)^{3/4}))\) factoring goal remains open.

The beta support reviewer derived the gluing/collision readout and assembled the source; the analytic reviewer independently checked the torsor and supplied the separate mass normalization. ROOT proposed the canonical-key birthday improvement, the two-batch bound and the noncentral-automorphism count. The convex-integer reviewer checked canonicalization, the probability invoice and the short-index Smith-exponent argument. Predecessor drafts and all published sources are preserved. No target arithmetic experiment or simulation was used.
