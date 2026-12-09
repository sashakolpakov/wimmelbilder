# Bounded-degree cyclotomic trace targets for odd semiprimes

Let \(N=pq\) with distinct odd primes. From \(N\) alone one can select two known primes and specify at most 32 integer traces of algebraic units. The field for the traces has degree at most 64 and admits an explicit integral arithmetic model of polynomial bit cost. With probability bounded below by an absolute constant on **every** such input, one of the traces \(T\) satisfies
\[
 \gcd(T-[K:\mathbb Q],N)=p.
\]
The field, the probability, and the indexed formulas for the units can be obtained unconditionally. Computing the indicated trace residues from those formulas is the remaining operation. The formulas include products over the large conductors.

## Selecting the auxiliary primes

Write \(n=\lceil\log_2(8N)\rceil\), \(t_0=\max(n,n_0)\), \(x=2^{t_0^4}\), with a fixed effective constant \(n_0\) chosen below. Draw independent uniform primes \(r,s\) in \([x,2x]\) by integer rejection and exact primality testing. The written bit length and expected work are polynomial in \(n\). Abort this trial for equal primes or a prime congruent to \(1\bmod8\). Order the two surviving primes increasingly. For the proof, associate to each auxiliary prime \(r\) the vector
\[
 w(r)=((r/p),(r/q))\in\mathbb F_2^2,
\]
where a minus sign is a one. The sampler never queries these two symbols.

For a single draw, at least two distinct nonzero vectors \(w\) each have probability at least \(1/8-o(1)\) of occurring jointly with \(r\not\equiv1\bmod8\). The error tends to zero effectively and uniformly in \(N\). Consequently the unconditional probability of surviving and getting independent vectors on the two draws is at least \(1/32-o(1)\). Reordering preserves independence.

To prove the bound, use the 16 joint classes for \(r\bmod8\) and the two Legendre signs. They are exactly the values of four independent quadratic characters at modulus \(8N\). The effective prime number theorem for progressions gives relative mass
\[
 \frac1{16}(1-b\,\chi_*(t,w))+o(1)
\]
for the class \((t,w)\), where \(0\le b\le1\). The character term is absent unless the one possible exceptional real nonprincipal character belongs to this span. Indeed, in the character expansion the principal term is \(A=\int_x^{2x}dt/\log t\), the exceptional term has magnitude \(\int_x^{2x}t^{\beta-1}dt/\log t\le A\), and the remaining errors are \(o(A)\). Here \(\log(8N)=o(\sqrt{\log x})\), so the classical uniform error suffices. Removing prime powers and passing to uniform primes preserves the stated error. [Davenport, *Multiplicative Number Theory*, §20](https://djvu.online/file/Rh8B8jEVpxFgk) and [Tao, Exercise 55](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/)

If the exceptional character has a nontrivial modulo-eight component, its sum on \(t=3,5,7\) has absolute value one, giving mass at least \(2/16-o(1)\) for every \(w\). If it depends only on \(w\), its negative coset contains two distinct nonzero vectors, each with mass at least \(3/16-o(1)\). With no contributing exceptional character all four masses are \(3/16+o(1)\). Take \(n_0\) sufficiently large that the effective single-vector error is at most \(1/16\) for all \(t_0\ge n_0\) and moduli \(8N\le2^{t_0}\). This gives at least \(1/128\) on every input. The broad prime interval is important to the proof. The numerical values of the helper primes can be much larger than \(N\).

One may instead take \(x=\max(8N,m_0)^C\) with sufficiently large effective fixed constants, keeping each helper to \(O(\log N)\) bits. The same 16-cell calculation holds with arbitrarily small fixed additive error by the effective relative progression estimate of Thorner and Zaman. Thus the pointwise constant lower bound persists, and the conductor and discriminant of the bounded-degree fields are \(N^{O(1)}\). For this range the probability estimate uses fixed error. The [quadratic-field reduction](pointwise-polynomial-conductor-mixed-pell-fields.md) gives the prime-count argument and a separate route using only one real quadratic unit. [Thorner and Zaman, Corollary 1.4](https://arxiv.org/pdf/2108.10878v2#page=3)

## An alternating sign in a field of bounded degree

Put \(M=4rs\), \(E=\mathbb Q(\zeta_M)\), \(G=(\mathbb Z/M)^\times\). Write \(G=H\times P\) as its odd part times its Sylow 2-subgroup, and \(L=E^H\). Thus \(d=[L:\mathbb Q]=|P|\le2\cdot4\cdot4=32\). The subgroup \(P\) is public. At each odd prime divisor \(l\) of \(M\), raise a quadratic nonresidue to the odd part of \(l-1\) to obtain a generator of its 2-part. Random nonresidues can be recognized by Euler's criterion. CRT and the elementary projections for cyclic groups give every representative and the projection \(u_N\in P\) of \(N\bmod M\) in expected polynomial bit time.

We use Anderson's explicit sine product for \(r<s\). On formal symbols \([z]\) for rational \(z\bmod1\), write \(D_l[z]=[z]-\sum_{a=0}^{l-1}[(z+a)/l]\), and let \(J\) select representatives in \((0,1/2)\) on its domain. Set
\[
 {\bf a}=(JD_rJD_s-JD_sJD_r)[0]=\sum_t n_t[t],\qquad
 \alpha=\prod_{0<t<1}(2\sin\pi t)^{n_t}.
\]
The occurrences of \(J\) act after the zero coefficient cancels wherever the operator requires it. All nonzero arguments have denominators dividing \(rs\). For \(\sigma\in G\) there is an indexed product \(v_\sigma\in E^\times\) such that
\[
 v_\sigma^2=\sigma\alpha/\alpha,\qquad
 \frac{\sigma(v_\tau)/v_\tau}{\tau(v_\sigma)/v_\sigma}
 =(-1)^{e_r(\sigma)e_s(\tau)+e_s(\sigma)e_r(\tau)}.                 \tag{1}
\]
Here \(e_l(\sigma)\) encodes its action on the positive \(\sqrt l\). The product is \(1/\sin({\bf c}_\sigma)\), in Anderson's multiplicative notation, where
\[
 {\bf b}_\sigma=(D_rJ(1-\sigma)JD_s-D_sJ(1-\sigma)JD_r)[0],
 \qquad {\bf c}_\sigma=J(1-\sigma){\bf a}-J{\bf b}_\sigma.
\]
Equation (1) uses his conjugation formula, his interpretation of the alternating pairing, and his Main Formula. His finite conductor statement places all these computations in \(E\). Each sine factor is a root of unity times \(1-\zeta_j^a\) at its reduced order \(j\). At \(j=rs\) its ideal is the unit ideal, and at \(j=r,s\) it is the extension of the unique prime above \(j\) in the corresponding prime cyclotomic field. Consequently \((\alpha)\) is Galois invariant, and \(v_\sigma\) is a unit. [Anderson, §§3.3.4, 4.1–4.3 and 5.1.2](https://arxiv.org/pdf/math/0103241)

For the finite reduction we need the product of differences without the factor \(i^{-1}\) in each sine. Let \(j_0=\sum_t n_t\), \(Z_t=\exp(\pi i t)\), and
\[
 D(X)=\prod_t(X Z_t-X^{-1} Z_t^{-1})^{n_t},\qquad
 \beta=D(1)=i^{j_0}\alpha.
\]
For \(c(\sigma)=0,1\) according as \(\sigma i=i,-i\), put \(v^\circ_\sigma=i^{j_0c(\sigma)}v_\sigma\). Then \((v^\circ_\sigma)^2=\sigma\beta/\beta\). The extra signs in the two cross ratios of (1) are both \((-1)^{j_0c(\sigma)c(\tau)}\), so the same alternating sign holds for \(v^\circ\). For these odd \(r,s\) the two halves of the canonical expression have equal total coefficient, giving \(j_0=0\) directly from Anderson's displayed two-prime formula in §4.3.2.

Use the odd-degree norm \(N_H(y)=\prod_{h\in H}h(y)\). Set \(\beta'=N_H\beta\) and \(b_u=N_H v^\circ_u\) for \(u\in P\). These units \(b_u\) satisfy \(b_u^2=u(\beta')/\beta'\). Applying \(N_H\) to (1) preserves the sign because \(|H|\) is odd. Define \(z_{u,v}=u(b_v)/b_v\in\mathcal O_L^\times\). We have
\[
 z_{u,v}/z_{v,u}=(-1)^{e_r(u)e_s(v)+e_s(u)e_r(v)}.                \tag{2}
\]

## The trace and its two reductions

Let \(F=\mathbb Q(\sqrt{(-1)^{(N-1)/2}N})\), the field of the primitive Jacobi character \(\chi_N\). In the compositum with \(\mathbb Q(\zeta_N)\), extend \(H\) to fix \(\zeta_N\). Define
\[
 B=N_H\!\left(\prod_{\substack{a\in(\mathbb Z/N)^\times\\\chi_N(a)=1}}
                  D(\zeta_N^a)\right),\qquad K=FL.
\]
The Jacobi kernel and \(H\) fix \(B\), so \(B\in K\). Every factor \(\zeta_N^aZ_t-(\zeta_N^aZ_t)^{-1}\) is a root of unity times \(1-(\zeta_N^a Z_t)^2\), of order in the latter argument divisible by both \(p\) and \(q\). Such a cyclotomic difference is a unit. This covers negative exponents too. The fields \(F,L\) have coprime conductors, giving \([K:\mathbb Q]=2d\).

For each \(u\in P\) set \(v=u_Nu^{-1}\) and specify the rational integer
\[
 T_u=\operatorname{Tr}_{K/\mathbb Q}(B/z_{u,v}).
\]
The ordered pair relevant to the proof is the projection \(u\) of \(p\bmod M\) and the projection \(v\) of \(q\bmod M\). At any prime above \(p\), the \(p\)-part of \(\zeta_N\) becomes 1, and every nonzero \(q\)-coordinate occurs \((p-1)/2\) times in the selected Jacobi half. For any primitive \(\zeta_q\),
\[
 \prod_{a=1}^{q-1}(Z\zeta_q^a-Z^{-1}\zeta_q^{-a})
   =\frac{Z^q-Z^{-q}}{Z-Z^{-1}}.
\]
This follows by including \(a=0\) and factoring \(X^q-1\); \(q\) is odd. All denominators at \(Z_t\) are units at the input primes. Multiplication over the indexed factors and the odd norm yield
\[
 B\bmod p
 =\left(\frac{v\beta'}{\beta'}\right)^{(p-1)/2}
 =b_v^{\,p-1}\bmod p
 =z_{u,v}\bmod p.
\]
The last equality is Frobenius on the unramified helper field \(L\). At every prime above \(q\) the corresponding residue is \(z_{v,u}\). The characters \(e_r,e_s\) are trivial on \(H\). Their signs at Frobenius \(p\) are \((r/p),(s/p)\), with the corresponding signs at \(q\). Thus independence gives \(z_{v,u}=-z_{u,v}\) by (2). For this guess \(B/z_{u,v}\) is \(1\) at every prime above \(p\) and \(-1\) at every prime above \(q\). The same is true of all its conjugates. Its trace is \(2d\bmod p\) and \(-2d\bmod q\). As \(2d\) is a power of two, a single gcd at the correct guess gives \(p\). Correctness only needs congruences in residue fields, even though \(F\) ramifies at the input primes.

## Constructing the arithmetic model

The field \(L\) is the compositum of \(\mathbb Q(i)\) and the prime-conductor fields \(C_l=\mathbb Q(\zeta_l)^{H_l}\) for \(l=r,s\), where \(H_l\) is the odd subgroup. For \(l=3,7\bmod8\), \(C_l=\mathbb Q(\sqrt{-l})\) with its usual quadratic integral basis. For \(l=5\bmod8\), \(H_l\) is the quartic residue subgroup. The periods \(\pi_j=\sum_{a\in 2^jH_l}\zeta_l^a\), \(j\bmod4\), form an integral basis. Indeed the nonzero powers of \(\zeta_l\) form an integral basis before taking \(H_l\)-invariants. The class of 2 generates the four cosets.

Here is a polynomial-bit construction of the **oriented** quartic multiplication table. Write \(h=(l-1)/4\), \(i_0=2^h\bmod l\). This is a square root of \(-1\). Orient the character \(\chi\) by \(\chi(a)\mapsto a^h\) under \(i\mapsto i_0\). Its Jacobi sum \(J(\chi,\chi)=a+bi\) has norm \(l\) and \(a=-1\bmod4\). Its image modulo \((l,i-i_0)\) is zero since \(\sum_{t\bmod l}t^h(1-t)^h=0\bmod l\) by the degree bound \(2h<l-1\). The Gaussian Euclidean algorithm finds a generator of this ideal, and the real-part congruence selects its unique associate. [Berndt and Evans, Corollary 3.10](https://mathweb.ucsd.edu/~revans/GaussJacobi1979.pdf#page=13)

Put \(S=\sqrt l\), \(X=\pi_0-\pi_2\), \(Y=\pi_1-\pi_3\). The identities for Gauss and Jacobi sums give
\[
 X^2=(-l+aS)/2,\quad Y^2=(-l-aS)/2,\quad XY=bS/2,\quad S^2=l,
 \qquad SX=-aX-bY,\quad SY=-bX+aY .
\]
In fact \(X+iY\) is the quartic Gauss sum; its square is \((a+bi)S\), and its product with \(X-iY\) is \(-l\). The periods in the two opposite pairs are \((-1+S\pm2X)/4\) and \((-1-S\pm2Y)/4\). These identities recover the complete table with \(O(\log l)\)-bit coefficients. The Galois action cycles the four periods, with the coset index of a public automorphism obtained by one modular powering. In the quadratic helper fields its action is the ordinary quadratic character.

Tensor the integral bases of the three helper fields and of \(F\). Their discriminants are pairwise coprime and their conductors disjoint, so the product basis is integral and maximal in \(K\). This constructs the ring, its trace operator, and the mod-\(N\) table in polynomial bit time. Consequently the readout from the coordinates of the normalized units modulo \(N\) costs polynomial work. All indexed products, subgroup membership tests, and automorphism guesses above have descriptions of polynomial bit length. Their numerical loop bounds can be enormous. In particular this table construction does not compute \(B\) or the normalized units in it.

The specialized single-helper rectangle for \(N=3\bmod4\) from the [earlier local calculation](cyclotomic-products-and-mixed-unit-residues.md) gives a further degree reduction. Use a sampled prime \(r=3,5,7\bmod8\). In the real field \((F\mathbb Q(\zeta_r))^+\) take the odd-part norm of its \(r\)-rectangle \(W_{+,1}\). This puts the new unit in \((FC_r)^+\) of degree \(d_r=2^{v_2(r-1)}\le4\). Its residues remain \(1\bmod p\) and \((r/p)\bmod q\) for the labeling \(p=1,\ q=3\bmod4\). The single-prime event has mass at least \(1/4-o(1)\), since its indicator is \((3-\eta_1-\eta_2-\eta_3)(1-\chi_p)/8\), for the three nontrivial characters mod 8, and the maximum unfavorable exceptional coefficient is \(1/8\). Conjugation invariants of the tensor basis can be taken by pairing \(\theta\pi_j\) with \(\bar\theta\pi_{j+d_r/2}\), where \(\theta=(1+\sqrt{-N})/2\) and \(\pi_j\) are the prime periods in cyclic coset order. These pair sums each have trace \(-1\). If the normed rectangle has coordinates \(b_j\), then \(\gcd(-\sum_j b_j-d_r,N)=p\) on the indicated event.

## What the full norm computes

Let \(\tau\) generate \(\operatorname{Gal}(K/L)\) and take the actual pair \(u,v\). Including both Jacobi halves removes the character constraint. For an odd integer \(k\) coprime to \(rs\), the product of \(Z\zeta_k^a-Z^{-1}\zeta_k^{-a}\) over every \(a\bmod k\) equals \(Z^k-Z^{-k}\). Inclusion and exclusion of the multiples of \(p,q\) in the product at \(k=N\) therefore gives the exact identity
\[
 B\,\tau B=\frac{\beta'\,uv(\beta')}{u(\beta')v(\beta')}=z_{u,v}^{\,2}.
\]
In particular \(B/z_{u,v}\) has relative norm one. The unit group of \(K\) contains a relative norm-one element with opposite ramified signs on every successful draw. If generators of the relative norm-one group modulo its squares were independently acquired, one could try their subset products. Indeed \(\tau\) is inertia at every prime above \(p,q\), since \(L\) is unramified there while the quadratic field \(F\) is ramified. Every relative norm-one unit therefore has residue \(\pm1\) at each such prime, and every square in this group has residue \(+1\). The subset representing the class of \(B/z_{u,v}\) has all of its local signs, so a rational trace suffices. A basis modulo squares has size at most 64 by the unit theorem and cyclicity of the roots of unity. This alternative still needs actual representatives with evaluable coordinates.

There is a direct test of a potential faster product formula. For \(\xi\ne1\), a product on the real half of all \(k\)-th roots, with odd \(k\), satisfies
\[
 \prod_{j=1}^{(k-1)/2}(\xi+\xi^{-1}-\zeta_k^j-\zeta_k^{-j})
 =\xi^{-(k-1)/2}\frac{\xi^k-1}{\xi-1}.
\]
Factoring each term and pairing \(j,-j\) proves the identity. In a supplied small ring its right side takes \(O(\log k)\) multiplications, using a geometric sum for the quotient. To see why pairing cannot be applied directly to our projected function, write \(D_H(X)=\prod_{h\in H}h(D(X))\). Its leading Laurent coefficient at infinity is a root of unity. Its nonzero finite zeros and poles are roots of unity different from \(1,-1\). If their divisor were invariant under inversion, its evaluation at 1 would be a square in \(\mathbb Q^{\rm ab}\). Indeed each inversion pair contributes a power of \((1-\xi)(1-\xi^{-1})=-\xi^{-1}(1-\xi)^2\), and roots of unity have square roots there. But \(D_H(1)=\beta'\) has the nontrivial alternating pairing (2). A square \(\beta'=\gamma^2\) in \(\mathbb Q^{\rm ab}\) would have \(b_u=\pm u(\gamma)/\gamma\) after choosing global abelian lifts, making every cross ratio in (2) equal to one. Independent \(e_r,e_s\) on \(P\) contradict this. Thus even after the odd norm the projected divisor lacks the inversion symmetry this short product formula requires. This checks one specific evaluation proposal.

For either construction the trial overhead outside evaluating the indexed unit expressions is polynomial in \(\log N\). Evaluate the prescribed list, return any verified proper gcd, and restart with independent coins otherwise. A uniform classical evaluator costing \(\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) expected bit operations per trial, including unsuccessful trials, would therefore give the requested factoring bound. The conductor-sized expansion and the field table have very different costs. An algorithm achieving that evaluation bound remains open.
