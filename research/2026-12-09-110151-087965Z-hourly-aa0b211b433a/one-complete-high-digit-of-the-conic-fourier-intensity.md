# One complete high digit of the Fourier intensity of a conic

Let \(n>1\) be odd, \(M=n^2\), and fix an integer \(\lambda\bmod M\) coprime to \(n\). For \(Q\mid M\) write
\[
 T(Q)=\{(x,y)\bmod Q:x^2+\lambda y^2=1\},\qquad
 S_Q(f)=\sum_{(x,y)\in T(Q)}e_Q(f_1x+f_2y),\qquad e_Q(t)=\exp(2\pi i t/Q).
\]
Give \(f\bmod M\) probability \(|S_M(f)|^2/(M^2|T(M)|)\), as normalized by Fourier orthogonality. Write its two coordinates uniquely as \(f=(w_1+ni,w_2+nj)\) with \(0\le w_1,w_2<n\) and \(i,j\bmod n\).

**Theorem.** Fix any supplied pair \(A,B\bmod n\) with \((A,B,n)=1\), before the random choices. There is an exact sampler of the joint law of \((w_1,w_2,Ai+Bj\bmod n)\) with expected bit cost polynomial in \(\log n\) for reduced inputs. It uses the unfactored \(n\). It can spend \(O(p\,\operatorname{poly}(\log n))\) on a prime \(p\mid n\) that is exposed during a draw. The proof charges this work to the actual probability of that event. The retained digit is the complete scalar modulo \(n\), including for an input-dependent fixed direction. Conditional sampling at an arbitrarily prescribed low frequency would require its own cost analysis.

## Generating the low frequency

Multiplication identifies \(T(Q)\) with the norm-one group in the ring \((\mathbb Z/Q)[s]/(s^2+\lambda)\), with conjugation \(s\mapsto-s\). A uniform point of \(T(n)\) is obtained by drawing a uniform unit \(\alpha\) in this ring and taking \(\alpha/\bar\alpha\). The map is a surjective homomorphism. Locally at \(p^e\parallel n\), for a norm-one \(v\) with \(v\ne-1\bmod p\) use \(\alpha=1+v\). It is a unit also in the split case, since the two components of \(v\bmod p\) are reciprocals. When \(v=-1\bmod p\), use \(\alpha=s(1-v)\). Both formulas give the required quotient. CRT proves surjectivity globally. Drawing two uniform residues and testing that their norm is a unit succeeds with probability at least \(\prod_{p\mid n}(1-1/p)^2\), by the split and inert cases modulo \(p\). Its inverse is polynomial in \(\log n\), for example by \(\prod_{p\mid n}(1-1/p)^{-1}\le\zeta(2)\sum_{j\le n}1/j\). The group sizes used below are \(|T(p^e)|=p^{e-1}(p-\chi_p(-\lambda))\). Over the field this follows from the quotient map with kernel the scalar units, and each lift to the next power has \(p\) choices by the unit gradient.

The sampler first draws \((X,Y)\) uniformly in \(T(n)\) and an independent uniform \(u\bmod n\). It sets
\[
                         w=u(X,\lambda Y)\pmod n.                              \tag{1}
\]
For \(r=(x,y)\in T(n)\), its \(n\) lifts in \(T(M)\) form one affine tangent line with direction \(n(-\lambda y,x)\). A lift exists because \((x,y,n)=1\) and two and \(\lambda\) are units. The tangent vector generates the kernel of the linearized norm form. Hence the lifts contribute zero unless \(w\cdot(-\lambda y,x)=0\bmod n\). This condition is equivalent to \(w=v(x,\lambda y)\) for a unique \(v\bmod n\), since \(x^2+\lambda y^2=1\). On such a base point the phase is constant over the lifts. Let \(C(w)\) be the set of those critical base points. With an arbitrary lift \(\tilde r\in T(M)\) of each,
\[
               S_M(w+n(i,j))=
               n\sum_{r\in C(w)} e_M(w\cdot\tilde r)e_n((i,j)\cdot r).
\]
Summing the squared modulus over \(i,j\bmod n\) gives \(n^4|C(w)|\). Since \(|T(M)|=n|T(n)|\), the low frequency has probability \(|C(w)|/(n|T(n)|)\), exactly the distribution in (1).

## Which primes require computation

Form \(d=(n,u(AY-BX))\). Factor \(d\) by trial division and remove the entire powers of the found primes from \(n\). Trial division can stop as soon as its running cofactor is one. Its numerical loop length is at most the largest prime factor of \(d\) when \(d>1\). For each \(p\mid n\), the probability that \(p\mid u\) is \(1/p\). The line \(AY-BX=0\bmod p\) meets the conic over the field in at most two points, because \((A,B)\ne(0,0)\bmod p\) and the line passes through the origin. Reduction of the uniform conic point is uniform on \(T(p)\). Thus
\[
           \Pr(p\mid d)\le 1/p+2/(p-1),\qquad
           \mathbb E\sum_{p\mid d}p=O(\log n).                                \tag{2}
\]
This bound covers powers of primes in \(n\), with each prime charged once.

Here is the conditional law in CRT coordinates. For a whole prime power \(m=p^e\parallel n\), put \(h=n/m\), \(\kappa=h^{-2}\bmod m^2\). The global Fourier phase at this prime uses the local frequency \(\kappa f\bmod m^2\). Thus the local low coordinates are \(v_\ell=[\kappa w_\ell]_m\), where the brackets give least nonnegative representatives. The local high coordinates \((I,J)\) have affine relation to the global ones
\[
     (I,J)=c+\kappa h(i,j)\pmod m,\qquad
     c_\ell=(\kappa w_\ell-v_\ell)/m\bmod m .                                \tag{3}
\]
CRT factors the raw sums and the torus sizes, so given \(w\), the high coordinates are independent across these prime powers in (3).

If \(p\nmid d\), the local scalar \(\nu=\kappa u\bmod m\) and \(AY-BX\) are units. The critical points at \(v=\nu(X,\lambda Y)\bmod m\) are exactly \(\pm(X,Y)\bmod m\). Indeed for a second point \(r=(X+sY)\gamma\) in the norm-one group, the tangent condition reads \(\nu\operatorname{Im}\gamma=0\bmod m\), where \(\operatorname{Im}\) denotes the coefficient of \(s\). The scalar norm-one elements are the two signs at an odd prime power. Evaluate the phases at opposite lifts of these two points. Their dependence on \(I,J\) is solely through \(IX+JY\bmod m\). Since \(AY-BX\) is a unit, \((I,J)\mapsto(IX+JY,AI+BJ)\) is invertible. The second coordinate is therefore precisely uniform given the low frequency. By (3), \(Ai+Bj\bmod m\) is uniform too. The algorithm draws one uniform residue modulo the entire untouched cofactor without its prime factors. The remainder of the proof gives local draws for the primes found in \(d\).

## A known prime power

Fix an exposed \(m=p^e\) and the local low frequency \(v=\nu(X,\lambda Y)\bmod m\). Write \(j_0=\min(v_p(\nu),e)\), with \(j_0=e\) for \(\nu=0\). If \(j_0<e\), all local frequency lifts have common valuation \(j_0\), meaning the minimum valuation of their two coordinates. In the group description above the condition on \(\gamma\) is that it reduces to one of the two scalar signs modulo \(p^{e-j_0}\). Reduction has fibers of size \(p^{j_0}\), so \(|C(v)|=2p^{j_0}\). Consequently the mean of \(|S_{m^2}|^2\) over uniform high pairs at this low frequency is \(2p^{2e+j_0}\).

For a frequency \(p^{j_0} f'\) of this type, summing over lifts gives \(S_{m^2}(p^{j_0} f')=p^{j_0}S_{p^{2e-j_0}}(f')\), where \(f'\) is primitive. We show below that \(|S_{p^\ell}(f')|\le2p^{\ell/2}\) for every primitive pair and \(\ell\ge1\), with an evaluation costing \(O(p\,\operatorname{poly}(\log n,b))\) for \(b\) bits of absolute accuracy. Hence \(|S_{m^2}|^2\le4p^{2e+j_0}\). Uniform high-pair rejection against this envelope accepts with probability exactly \(1/2\).

If \(j_0=e\), the low frequency is zero. Then \(S_{m^2}(m f')=m S_m(f')\), and the desired high pair has the full intensity law at modulus \(p^e\). Under that law let \(K\) be the common valuation of the coordinates of \(f'\), capped at \(e\). For \(0\le k<e\) one has \(\Pr(K\ge k)=p^{-k}\), and \(\Pr(K=e)=|T(p^e)|/p^{2e}\). To verify this, the amplitude at a multiple of \(p^k\) equals \(|T(p^e)|/|T(p^{e-k})|\) times the reduced amplitude. Use orthogonality at \(p^{e-k}\) and take \(|T(1)|=1\). These rational tails give an exact draw of \(K\). At \(K=e\) return zero. Otherwise draw a primitive pair at the reduced level \(p^\ell\), \(\ell=e-K\), weighted by \(|S_{p^\ell}|^2\), and multiply by \(p^K\). Rejection from uniform primitive pairs against \(4p^\ell\) has acceptance bounded below by an absolute positive constant. In detail it equals
\[
  \frac{|T(p^\ell)|}{4p^\ell(1-p^{-2})}
       \Pr_{\,\mathrm{intensity}\ p^\ell}(\text{primitive}),
\]
where the probability is \(1-1/p\) for \(\ell\ge2\) and \(1-|T(p)|/p^2\ge5/9\) for \(\ell=1\).

## Primitive frequencies and the bit cost

For \(Q=p^\ell\), write \(f'=(a,b)\) primitive and \(D=a^2+b^2/\lambda\bmod Q\). Expanding the conic constraint by additive characters and completing the two quadratic Gauss sums gives
\[
 S_Q(a,b)=\left(\frac{-\lambda}{Q}\right)
                 \sum_{t\bmod Q}^{*} e_Q(-t-D/(4t)).                          \tag{4}
\]
If \(p\mid t\) then at least one of the two quadratic sums vanishes because its linear coefficient is a unit. On units each Gauss sum has absolute value \(\sqrt Q\), and the two Jacobi symbols depending on \(t\) cancel. The factors of \(\sqrt Q\) cancel the constraint normalization \(1/Q\). At \(\ell=1\), a direct \(O(p)\)-term evaluation suffices. The sum in (4) has modulus at most \(2\sqrt p\) by Weil for \(D\ne0\bmod p\), and is \(-1\) for \(D=0\bmod p\). [Weil, On Some Exponential Sums](https://doi.org/10.1073/pnas.34.5.204) and [Harcos, Theorem 1](https://users.renyi.hu/~gharcos/weil.pdf#page=1)

For \(\ell\ge2\), set \(h_0=\lfloor\ell/2\rfloor\). Summing over the last \(h_0\) base-\(p\) digits of \(t\) requires \(t^2=D/4\bmod p^{h_0}\). This is impossible for nonunit \(D\), and otherwise every surviving class lifts to one of at most two roots \(t_*\) modulo \(Q\), since \(2t_*\) is a unit. Enumerating roots modulo \(p\) costs \(O(p)\) simple tests and a root lifts by linear congruences. For \(\ell=2h_0\) the phase in the class \(t=t_*+p^{h_0}z\) is constant, contributing \(p^{h_0}e_Q(-2t_*)\). For \(\ell=2h_0+1\),
\[
   -t-D/(4t)=-2t_*-p^{2h_0}z^2/t_*\pmod Q.
\]
The class contributes \(p^{h_0}e_Q(-2t_*)G_p(-1/t_*)\), where \(G_p(c)=\sum_z e_p(cz^2)\) has absolute value \(\sqrt p\) for unit \(c\). This proves the stated bound and evaluation cost at every reduced conductor. The quadratic phases and their square-root factors can be evaluated with polynomially many guard bits. Rejection comparisons use a fresh uniform binary real and progressively refined certified intervals. At absolute probability precision \(2^{-b}\) the chance of an unresolved comparison is \(O(2^{-b})\), which pays the polynomial dependence on precision.

For each exposed prime undo the affine change (3), retain \(Ai+Bj\bmod p^e\), and combine the residues with the uniform untouched residue by CRT. Although the algorithm uses the sampled representation (1) to select which primes to process, for every representation of a given \(w\) it implements the same conditional projected law, since each untreated component is uniform and each treated component is drawn from its full conditional distribution. This verifies joint exactness. The low-frequency draw, the CRT arithmetic and the uniform untouched draw cost polynomial expected work in \(\log n\). Trial division of \(d\) and the numerical \(p\)-costs at the exposed primes have the same expected bound by (2). The proof leaves open how to provide two linearly independent projections of the same high-digit pair simultaneously. In the unit case the additional coordinate along the sampled normal has exactly the squared stationary-root intensity. [Square-modulus stationary phases](factorization-from-magnitudes-of-square-modulus-kloosterman-sums.md)

## Shifted dual norms and polynomial observables

A low-dependent direction is admissible when its exceptional primes have a sufficient probability bound. Fix \(c,d\bmod M\) with \((c,d,n)=1\). The whole shifted dual norm
\[
                  (f_1+c)^2+\lambda^{-1}(f_2+\lambda d)^2\bmod M               \tag{5}
\]
can be drawn jointly with \(w\) in polynomial expected bit time. Its high-digit direction, up to a unit factor two, is \(A=w_1+c,\ B=\lambda^{-1}w_2+d\bmod n\). Equation (1) gives \(AY-BX=cY-dX\bmod n\). The estimate (2) therefore applies unchanged. At a hit prime the sampler already draws the entire high pair, so the direction coefficients need not be primitive there. Expanding (5) adds the known value at the canonical \(w\), including its carry.

More generally, supply an integer polynomial \(P(s,t)\) of numerical degree \(D\ge1\) and set
\[
                  H(s,t)=t\,\partial_s P(s,t)-\lambda s\,\partial_t P(s,t).
\]
If the gcd of \(n\) and all coefficients of \(H\) is one, the pair \((w,P(f_1,f_2)\bmod M)\) has an exact sampler in expected work polynomial in \(D\), the coefficient input length and \(\log n\). Taylor expansion modulo \(n^2\) shows that the required high digit has direction \(A=\partial_s P(w),\,B=\partial_t P(w)\). At \(p\mid n\), conditional on \(u\ne0\bmod p\), \(w\bmod p\) is uniform on \((p-1)|T(p)|/2\) points. Indeed its dual norm \(w_1^2+w_2^2/\lambda=u^2\) determines the two choices of \(u\bmod p\), and either choice determines the point of \(T(p)\). Also \(H(w)=\lambda u(AY-BX)\bmod p\). The reduction of \(H\) is a nonzero polynomial of degree at most \(D\), with at most \(Dp\) zeros in the plane over the field. If its degree in \(t\) is \(k\), its leading coefficient vanishes at at most \(D-k\) values of \(s\), and each other fiber has at most \(k\) roots. Thus
\[
       \Pr\big(p\mid u(AY-BX)\big)\le 1/p+2D/|T(p)|.
\]
This replaces (2), giving expected \(\sum_{p\ {\rm exposed}}p=O((1+D)\log n)\). The local routines and CRT carries apply as before. For the centered dual norm \(s^2+\lambda^{-1}t^2\), the angular derivative \(H\) vanishes identically modulo \(n\).

## A second high digit in bins for a semiprime

Suppose \(n=pq\) for distinct odd primes. Fix two linear forms \(L=Ai+Bj,\ L'=Ci+Ej\bmod n\) with \(AE-BC\) a unit. Along with \(w\) and the complete \(L\), one can sample the bin of \(L'\) in a canonical partition with \(1\le B_0\le\lfloor\sqrt n\rfloor\) bins, whose boundaries are \(\lfloor h n/B_0\rfloor\). The expected bit work is polynomial in \(\log n\). Here both forms are fixed before the low-frequency draw.

Use the original hit test (2) for \(L\). If it finds a prime, then the two primes are known, including when the gcd is \(n\) and trial division processes both. Draw each local high pair as above. A prime that did not hit must have unit local scalar \(\nu\). Evaluating the primitive sum at that prime costs polynomial work in \(\log n\) alone. The dual norm \(D\) of the frequency equals \(\nu^2\bmod p\) by (1) and the factor \(\kappa\) in (3), so the two roots needed in (4) modulo \(p^2\) come from lifting the supplied \(\pm\nu/2\bmod p\). Uniform-pair rejection accepts one half of the time. Thus only the hit primes pay numerical \(p\)-costs. Apply (3) in reverse and combine the local coordinates before binning \(L'\).

If no prime hit, \(u\) and \(AY-BX\) are units modulo \(n\). Lift \((X,Y)\) to \((\tilde X,\tilde Y)\in T(M)\) by one linear congruence modulo \(n\), and choose an integer lift \(\tilde u\) of \(u\). Write
\[
 (\eta_1,\eta_2)=\big((w_1-\tilde u\tilde X)/n,\ (w_2-\tilde u\lambda\tilde Y)/n\big)\bmod n.
\]
All critical base points are scalar sign multiples of \((X,Y)\). Evaluate their phases using lifts \(z(\tilde X,\tilde Y)\), \(z^2=1\bmod M\). This gives
\[
 S_M(w+n(i,j))=nF_n(a_0+n(Xi+Yj)),\quad
 F_n(a)=\sum_{z^2=1\ (M)}e_M(az),\quad a_0=\tilde u+n(X\eta_1+Y\eta_2).
\]
The low residue of \(a_0\) is a unit. Write \(Xi+Yj=\alpha L+\beta L'\bmod n\) by inverting the matrix of the two forms. The coefficient \(\beta=(AY-BX)/(AE-BC)\) is a unit. First choose \(L\) uniformly modulo \(n\). Given \(L\), the conditional probability of \(L'=v\) is \(|F_n(a_0+n(\alpha L+\beta v))|^2/(4n)\). Orthogonality gives the denominator because the four roots modulo \(M\) reduce to distinct sites modulo \(n\). The exact bin sampler for the squared first power on a binary unit stride gives the requested bin at expected cost \((1+B_0/\sqrt n)\operatorname{poly}(\log n)\). It includes a small-prime test and needs no list of all bin probabilities. Combining the branches proves the claim for the original global high digits. [Short frequency windows and exact bin draws](short-frequency-windows-in-square-modulus-kloosterman-powers.md)
