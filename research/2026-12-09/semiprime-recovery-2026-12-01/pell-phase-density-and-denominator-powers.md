# Mixed Pell witnesses in a full period

Let \(N=pq\) with \(p,q\) distinct odd primes, \(D=cN\) squarefree and \(1\bmod8\), and \(F=\mathbb Q(\sqrt D)\). Write \(R=\log\epsilon_+\) for the natural logarithm of the least totally positive unit above one in the maximal order. We consider primitive written triples
\[
x^2-Dy^2=z^2,\qquad x,z>0,\quad y\in\mathbb Z,\quad z\le Z.
\]
Their phase is \(t=\log((x+y\sqrt D)/z)\). Primitivity gives \(\gcd(z,D)=1\). A triple is mixed if \(x/z\bmod N\) has opposite signs at \(p,q\). Then \(\gcd(x-z,N)\) gives a proper factor.

Let \(\mu_E(H)\) be the fraction of the circle of length \(2R\) covered by intervals of length \(H\) about mixed phases. Restrict every prime exponent of \(z\) to at most \(E\), or omit this restriction. The period \(2R\) preserves all signs. The existing binary-phase search relates these intervals to finite random targets. The count here is for a fixed field in the principal class. [Terminal phase search](../wimmelbilder/notes/real-quadratic-terminal-phase-sampler.md) · [Earlier full-class average](quarter-coset-phase-2026-12-02/evidence/069a6928ea45-real-quadratic-terminal-phase-full-class-density.md).

## The ideal count underlying phase density

For a primitive maximal-order integral ideal \(A\) supported at unramified split primes put \(a=\mathrm N A\) and \(z(A)=a\) for odd \(a\), \(z(A)=2a\) for even \(a\). Count those \(A\) whose narrow ideal class has order dividing two and whose \(z(A)\) meets the caps. Call this count \(M\). It includes the unit ideal.

Here is the precise correspondence. Write \(\beta=x+y\sqrt D\), divide by two when \(z\) is even, and denote the resulting maximal-order element by \(\alpha\). When \(z\) is even, \(x,y\) are odd. The element \(\alpha\) is primitive in the maximal order. At odd primes this follows from written primitivity, and at two it follows from odd norm when \(z\) is odd and from the odd half-coordinates when \(z\) is even. Its norm is a square. Unique ideal factorization now gives \((\alpha)=A^2\): primitivity excludes inert primes and simultaneous conjugate factors, and the square norm excludes a lone ramified prime. The generator is totally positive.

Conversely \(A^2\) has a totally positive generator \(\alpha\) of norm \(a^2\). Modulo two the maximal order is \(\mathbb F_2\times\mathbb F_2\), and the written order \(\mathbb Z[\sqrt D]\) has diagonal image. For odd \(a\) the residue of \(\alpha\) is \((1,1)\). For even \(a\) it is \((0,1)\) or \((1,0)\), by primitivity. Thus the least multiple in the written order is respectively \(\alpha\) or \(2\alpha\), giving exactly \(z(A)\) and a primitive written triple. The same description shows that all maximal-order units lie in the written order. The totally positive generators of \(A^2\) differ by powers of \(\epsilon_+\).

If \(\epsilon_+\) has mixed signs, each \(A\) gives exactly one mixed center modulo \(2R\). On an arbitrary field it gives at most two. Different \(A\)'s give different centers: the phase determines the positive norm-one element, whose primitive written triple with \(z>0\) is unique, and a shift by \(2R\) preserves \(A\).

There is quantitative separation. For two distinct mixed triples with phases \(t_i\), put \(P=z_1z_2\), \(U=x_1x_2-Dy_1y_2=P\cosh(t_1-t_2)\). Their sign pairs agree at both primes or disagree at both primes. Hence \(N\mid U-P\) or \(N\mid U+P\). Since \(U-P>0\), this gives \(2P\cosh^2((t_1-t_2)/2)\ge N\). It applies also to distinct lifts of the same center. Consequently, when \(N>2Z^2\), put \(d=2\operatorname{arcosh}\sqrt{N/(2Z^2)}\). With a mixed fundamental unit,
\[
\frac{M\min(H,d)}{2R}\le\mu_E(H)\le\min(1,MH/(2R)).
\]
The lower bound uses disjoint subintervals. In all fields one has \(\mu_E(H)\le\min(1,MH/R)\). For \(Z=D^{1/4}\exp(O(Q_N))\) and \(c=\exp(O(Q_N))\), \(d\sim(\log N)/2\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). In particular, windows of length comparable to \(\log N\) on a field with a mixed fundamental unit have coverage comparable to \(M\log N/R\).

## How multiplication bounds the number of witnesses

Put \(g=|\mathrm{Cl}^+(F)[2]|\). Each narrow class has at most \(\lceil R\rceil(1+2eW/\sqrt D)\) primitive integral ideals of norm at most \(W\). To see this, fix an integral representative \(I\) and write \(J=\lambda I\) with \(\lambda\) totally positive in \(I^{-1}\). Normalize its phase \(\frac12\log(\lambda_1/\lambda_2)\) into \([0,R)\) by a unit. In the two real embeddings scaled by \(\sqrt{\mathrm N I}\), the lattice has determinant \(\sqrt D\) and the product of the coordinates is \(\mathrm N J\). Each phase bin \([j,j+1)\) lies in a rectangle of area \(eW\). Distinct primitive vectors ordered by slope determine disjoint triangles of area at least \(\sqrt D/2\). Primitivity of \(J\) is equivalent to primitivity of \(\lambda\) in this lattice.

At each occurring split rational prime choose one of the two prime ideals. Encode \(A\) by its integer vector of valuation differences between the chosen primes and their conjugates. This encoding is injective on primitive split-supported ideals. Its entries lie in \([-L,L]\), for \(L=\min(E,\lfloor\log_2 Z\rfloor)\), with just the second bound in the unrestricted case. Let \(S\) be the resulting set of \(M\) vectors. Addition corresponds to multiplying two ideals and then dividing out their maximal positive rational-integer content. The resulting ideals are primitive, have norm at most \(Z^2\), and remain in the narrow two-torsion. Therefore
\[
|S+S|\le g\lceil R\rceil(1+2eZ^2/\sqrt D).                 \tag{1}
\]
Removing the content is essential even when all the original denominators are squarefree.

For \(L\ge1\) put \(j=\lceil\log_2(2L+1)\rceil\). The following elementary consequence of the Plünnecke–Ruzsa inequalities suffices:
\[
|S+S|\ge M^{1+1/(3j)}.                                    \tag{2}
\]
Indeed write \(k=|S+S|/M\). The sumset estimate \(|S-S-S|\le k^3 M\) bounds \(|S-2\cdot S|\), where the dot denotes dilation of each vector. The Ruzsa triangle inequality through the successive sets \(2^i\cdot S\), all of size \(M\), gives \(|S-2^j\cdot S|\le k^{3j}M\). Every pair in the latter difference is distinct because the coordinate differences within \(S\) have magnitude at most \(2L<2^j\). This proves (2). The case \(L=0\) gives just \(M=1\). A sharper exponent in (2) is \(\log(4L+1)/\log(2L+1)\) by the quoted preprint's Corollary 2. The weaker bound just proved gives all conclusions below. [Petridis, *New Proofs of Plünnecke-type Estimates*](https://arxiv.org/abs/1101.3507) · [Gonçalves and Radchenko, Corollary 2](https://arxiv.org/html/2607.01458v1#S1.SS1).

## Consequence for the quarter-time search

Take \(K,c,1+H\le\exp(O(Q_N))\), \(K,Z\ge1\), and \(Z^2\le K\sqrt D\). Gauss's narrow genus formula gives \(g=2^{\omega(D)-1}\le 2c\). If \(\mu_E(H)\ge\exp(-O(Q_N))\), then \(M\ge R\exp(-O(Q_N))\). Substitution in (1)–(2) yields
\[
\log(2+R)=O\big(Q_N\log(2+L)\big).
\]
For fixed \(E\), this forces \(R\le\exp(O(Q_N))\). Unrestricted denominators give the weaker \(R\le\exp(O(Q_N\log\log N))\). Constants in the fixed-\(E\) statement may depend on the fixed exponent cap. [Genus formula, §9](https://www.numdam.org/item/PMB_1989___1_A1_0.pdf#page=76).

This implication also applies to a uniform finite-grid target at polynomially large numerical phase range \(X_0\ge4R\), with spacings of order one and a compiler whose phase error is \(O(\log D)\). There are at most \(2M\) centers per period, so the probability of landing within width \(H+O(\log D)\) of any mixed center is \(O(M(1+H+\log D)/R)\) by direct interval counting. For the supplied principal-ideal phase compiler, \(X_0=100(D+2)^3\) suffices on its stated helper domain. This counts success via an actual witness in the specified window. An earlier factor exit is a separate event.

Positive coverage ensures at least one mixed witness exists. Translating by a power of \(\epsilon_+^2\) places its phase in \([-R,R]\), preserves the denominator and signs, and gives \(\log(2+|y|)=O(\log(2Z)+R)\). Thus whenever fixed-exponent full-period coverage is at least inverse-quarter, a deterministic search from phase zero already finds a mixed witness at quarter cost. Translation proves existence within the search range. The algorithm uses the public input, helper and height cap. This conclusion also holds if the fundamental unit has global signs. The successful witness then comes from another ideal orbit. [Deterministic search and cost](mixed-square-norm-coverage.md).

## Denominators with exceptional prime powers

Allow each denominator its own exceptional primes. Fix an integer \(E\ge1\) and permit at most \(b\) distinct primes to occur with exponent greater than \(E\), without capping their exponents separately. Set \(L=\max(1,\lfloor\log_2 Z\rfloor)\) and take \(0\le b\le L\). Each signed valuation vector has at most \(L\) nonzero coordinates, every entry has magnitude at most \(L\), and at most \(b\) entries have magnitude greater than \(E\). In (1) use this larger family for \(S\) and \(M\). The upper bound on \(|S+S|\) continues to hold.

Let \(j=\max(1,\lceil\log_2(2\min(E,L)+1)\rceil)\) and \(h=2^j\). Draw \(v,w\) independently and uniformly from \(S\) for the counting argument. Call an index frequent if its chance of belonging to the support of \(v\) is at least \(1/(8\max(1,b))\). The set \(P\) of frequent indices has size at most \(8\max(1,b)L\). With probability at least \(3/4\), each exceptional index of \(v\) outside \(P\) is absent from the support of \(w\) and vice versa. In each direction, conditioning on the first vector and summing at most \(b\) chances bounds failure by \(1/8\).

For such a pair write \(d'=v-hw\). The union of its exceptional indices is contained in \(P\cup\operatorname{supp}(d')\), a set of size \(U\le(8\max(1,b)+2)L\) determined by the difference and the fixed family. Given this union of at most \(2b\) indices and the entries of \(v\) on it, the pair is determined. On the union solve \(w_i=(v_i-d'_i)/h\). Elsewhere the digits have size at most \(\min(E,L)\), so are uniquely determined because \(h>2\min(E,L)\). Thus each difference has at most
\[
G=\sum_{i=0}^{\min(2b,U)}\binom Ui(2L+1)^i
\le \exp(O(b\log(2L+2)))
\]
such preimages. One may take the uniform upper bound for \(U\) in this formula. When \(b=0\), every pair has unique difference. The difference-set lower bound \(3M^2/(4G)\) and the same dilation upper bound \(M(|S+S|/M)^{3j}\) now yield
\[
\log M\le 3j\log(|S+S|/M)+O(1+b\log(2L+2)).
\]

Write \(\mu_{E,b}(H)\) for coverage using these denominators. If \(\mu_{E,b}(H)\ge \exp(-O(Q_N))\), the interval count again gives \(M\ge R\exp(-O(Q_N))\). By (1), \(|S+S|/M\le\exp(O(Q_N))\). Under the same helper, denominator and window bounds as above this proves
\[
\boxed{\log(2+R)=O\!\left(Q_N\log(2+E)+b\log\log(3D)\right).}
\]
For fixed \(E\) and \(b=O(Q_N/\log\log N)\) this still gives a quarter-cost deterministic origin search. The exceptional primes may vary from witness to witness and may include \(2\). The finite-grid implication follows from the same upper count for grid targets. All statements here concern success through a mixed witness.

## Using the unused norm range

There is a stronger conclusion when the norm cap permits products of more than two ideals. For \(W\ge1\) let \(S_W\) contain **all** vectors of primitive split-supported ideals in narrow two-torsion of norm at most \(W\). Let \(M_W=|S_W|\). This family is symmetric under negation by conjugation. The following implication only needs a lower bound on the number of ideals, independently of their generator signs.

Choose an integer \(r\ge2\) with \(W^{r+1}\le K\sqrt D\), and put \(B_0=g\lceil R\rceil(1+2eK)\). The set \(S_W-r\cdot S_W\) has size at most \(B_0\). Indeed, each difference is the valuation vector of a primitive ideal obtained by removing the integer content from a product of one ideal and \(r\) copies of a conjugate ideal. Its norm is at most \(W^{r+1}\). If \(r^j>2\lfloor\log_2 W\rfloor\), \(j\ge1\), the digit argument gives
\[
 M_W^2=|S_W-r^j\cdot S_W|\le M_W(B_0/M_W)^j .
\]
The upper bound follows by the Ruzsa triangle inequality through the \(j\) successive dilations. In particular, if \(M_W\ge R\exp(-O(Q_N))\), then \(\log(2+R)=O((j+1)Q_N)\). For fixed \(0<\delta<1\) and \(\log W=O((\log D)^{1-\delta})\), one may take \(r=\lfloor(\log D)^{\delta/2}\rfloor\) and \(j\) a sufficiently large constant depending on \(\delta\). This gives the strict quarter bound on \(R\) with **unrestricted prime exponents**. A witness-coverage lower bound at \(Z\le W\) supplies the required count.

The same argument also applies to denominators near the original \(D^{1/4}\) bound when their repeated prime factors have modest total logarithmic size. Here is the combined criterion. For each denominator \(z\), allow a set \(T_z\) of at most \(b\) primes and suppose
\[
 \sum_{\ell\notin T_z}(\nu_\ell(z)-E)_+\log\ell\le V,\qquad
 V=O((\log D)^{1-\delta}).
\]
The notation \((u)_+\) denotes \(\max(0,u)\). Take \(E\ge1\) fixed and \(b=O(Q_N/\log\log N)\). If these witnesses cover an \(\exp(-O(Q_N))\) fraction of the period, the deterministic quarter-cost origin search still succeeds.

To prove this, take the ideal vectors of all allowed denominators as \(S\), with size \(M\), and for each pick one exceptional set of size at most \(b\) inside its support. A set for \(z\) also works for the ideal vector since the exponent at \(2\) can only decrease. Our phase and product counts give \(M\ge R\exp(-O(Q_N))\) and \(k=|S+S|/M\le\exp(O(Q_N))\). Fix \(h=2^j>2E\) with \(j\) constant. As above, at least \(3M^2/4\) pairs have the union of their two chosen exceptional sets contained in \(P\cup\operatorname{supp}(v-hw)\). By the dilation estimate at most \(Mk^{3j}\) differences occur. For each good pair record the difference, this union, and the entries of \(v\) on the union. For a fixed difference the number of such supplementary records is \(\exp(O(b\log(2L+2)))\). Hence some common record has at least \(M\exp(-O(Q_N))\) pairs.

Fix one of these pairs \((v',w')\). Across the record the differences \(u=w-w'\) are distinct and vanish on the recorded union. Off the union one has \(hu_i=v_i-v'_i\). On every coordinate with \(u_i\ne0\),
\[
 (h-2E)|u_i|\le (|v_i|-E)_+ + (|v'_i|-E)_+ .
\]
Consequently \(\sum_i|u_i|\log\ell_i\le 2V/(h-2E)\). Each \(u\) represents a primitive split-supported ideal in narrow two-torsion, obtained from the ideal for \(w\) times the conjugate ideal for \(w'\) by division by its integer content. Thus \(M_W\ge R\exp(-O(Q_N))\) at \(W=\exp(2V/(h-2E))\). Applying the preceding product count gives \(R\le\exp(O(Q_N))\). Translating an original mixed witness finishes the argument. The ideals counted at the smaller cap serve only to bound \(R\); no sign assumption about them is necessary. The finite-grid version uses the same interval count.

One can retain the density explicitly. Write \(a=3j\) for the exponent used in the common-record argument, \(j_1\ge1\) for the digit length in the smaller family, and \(G\) for the uniform bound on supplementary records per difference. Before imposing any coverage hypothesis the two inequalities are
\[
 M_W\ge \frac{3M^{a+1}}{4G B_0^a},\qquad
 M_W\le B_0^{j_1/(j_1+1)} .
\]
Consequently \(M\le(4G/3)^{1/(a+1)}B_0^{1-\eta}\) for \(\eta=1/((a+1)(j_1+1))\). In the combined criterion \(a,j_1\) are bounded using only \(E,\delta\) for all sufficiently large \(D\). The geometric coverage of this family is therefore at most \(\exp(O(Q_N))R^{-\eta}\), with fixed \(\eta>0\). The proof counts all admissible ideal orbits, regardless of which ones actually produce mixed generators.

For fields whose least totally positive unit is mixed, this gives an equivalence when \(H\ge1\). The covered fraction for the combined family is at least \(\exp(-O(Q_N))\) if and only if \(R\le\exp(O(Q_N))\), as asymptotic statements on any sequence satisfying the displayed caps. Indeed the reverse direction already follows from the single orbit \(z=1\): the unit supplies a mixed center, whose interval covers \(\min(1,H/(2R))\). In this case the deterministic test of **unit norm alone** factors the input within the quarter cost. Across a public list of at most \(\exp(O(Q_N))\) such candidate helpers one can run that test on each, without knowing which units are mixed.

## An explicit search horizon

For a desired period fraction \(1/U\), \(U\ge1\) integral, the preceding implication has a public finite bound even if the sign of the fundamental unit is unknown. Use \(L=\max(1,\lfloor\log_2 Z\rfloor)\), \(U_0=(8\max(1,b)+2)L\), \(G_*=(1+U_0(2L+1))^{2b}\), and \(C_0=4c(1+6\lceil K\rceil)\). These bound respectively the supplementary record count by \(G_*\) and \(B_0/R\) by \(C_0\). Indeed \(R>1\) here because the least totally positive unit has integer coordinates and positive \(\sqrt D\) coefficient. For \(h=2^j>2E\), choose an integer upper bound \(W_*\ge \exp(2V/(h-2E))\) and integers \(r\ge2,j_1\ge1\) with \(W_*^{r+1}\le K\sqrt D\) and \(r^{j_1}>2\lfloor\log_2 W_*\rfloor\). Only applications with such a pair use this version of the bound. Put
\[
 \nu=(3j+1)(j_1+1),\qquad
 T_0=\bigl[2U(1+\lceil H\rceil)G_* C_0\bigr]^\nu .
\]
The inequalities \((4G_*/3)^{1/(3j+1)}\le 2G_*\), \(C_0^{1-\eta}\le C_0\), and \(\mu\le MH/R\) give \(R\le T_0\) if the covered fraction is at least \(1/U\). Translating a mixed witness then gives \(|y|\le Z e^{T_0}\). Run the origin search with \(T=2T_0+\lceil\log_2(2Z)\rceil\) bits as the denominator-coordinate height cap. It returns a proper factor or proves that the specified family covers less than \(1/U\) of this field's period. It tests all primitive triples in its search range, so factoring their denominators to check the restrictions is unnecessary. For fixed \(E,\delta\), \(b=O(Q_N/\log\log N)\), and \(U\le\exp(O(Q_N))\), the displayed horizon and the total bit work are \(\exp(O(Q_N))\) under the combined criterion. Public integer bounds suffice throughout, for example by prescribing a bit-length cap for the excess factor outside the exceptional primes.

The density bound is per field and per window. A specified early witness can exist in a field whose full-period coverage is tiny. For unrestricted denominators at the full norm cap the logarithmic loss remains, and no all-input existence theorem follows.
