# A positive character value gives the class number of the written quartic order

For every odd \(N>1\), let \(F=\mathbb Q(\sqrt2)\), \(B=\mathbb Z[\sqrt2]\), \(\pi_0=2-\sqrt2\), \(w^2=-N\pi_0\), \(K=F(w)\), and \(S=B[w]\). Let \(\omega\) be the even character modulo 16 with \(\omega(5)=i\). At the written modulus \(M=16N\), use the odd Dirichlet character \(\kappa(a)=\omega(a)(\frac{-4N}{a})\), including its zero values. Then
\[
          U=\frac{M}{\pi^2}|L(1,\kappa)|^2
            = 2\,|\operatorname{Pic}(S)|.
\]
The character and the input precision for estimating \(U\) are available without knowing any prime divisor of \(N\). A single exact \(U\), or its residue modulo \(N\), suffices to recover the complete prime-power factorization of \(N\) in expected polynomial time. The unknown evaluation cost is concentrated in a fixed degree, and the written modulus has only four more bits than \(N\).

This is an application of the relative class-number formula and the order class-number formula to the [written dyadic CM construction](/tmp/dyadic-real-cyclotomic-bases-and-polynomial-degree-invariant-class-sampling-discussion.md). The [primitive Bernoulli norm calculation](/tmp/rumor-integral-dyadic-bernoulli-coefficients-and-shared-weight-batching-discussion.md) gives the maximal-order specialization. Positive character values at \(s=1\) retain the local class-group factors at primes appearing to an even exponent in the input.

## Maximal and written factors

Write \(N=n f^2\) with \(n\) squarefree, in the proof only. Then the maximal order is \(D=B[w/f]\), and \(S=B+fD\). At primes over \(2n\) the quadratic equation for \(w/f\) is Eisenstein; its discriminant is a unit elsewhere. The sole quadratic subfield of \(K\) is \(F\), hence \(\mu(K)=\{\pm1\}\). For \(u\in D^\times\) the norm-one unit \(u/\bar u\) is such a root of unity. If \(\bar u=-u\), then \(u\in w F^\times\) has odd dyadic valuation. Therefore \(D^\times=S^\times=B^\times\). The base \(B\) is norm-Euclidean: rounding the two rational coordinates leaves \(|a^2-2b^2|\le1/2\). In particular \(h_F=1\).

Let \(\kappa_0\) be the primitive character inducing \(\kappa\), of conductor \(m=16n\). The faithful odd characters of \(K\) are \(\kappa_0,\bar\kappa_0\). This follows by twisting the cyclic real extension of conductor 16 by \(\mathbb Q(\sqrt{-n})\), or directly from the [explicit character derivation](/tmp/rumor-dyadic-cm-stickelberger-acquisition-and-gauss-repair-discussion.md). It also holds for \(n=1\). The primitive odd functional equation and the relative class-number formula, with the Hasse unit index one, give
\[
      \frac{m}{\pi^2}|L(1,\kappa_0)|^2
      = |B_{1,\bar\kappa_0}|^2=2 h(D).
\]
Here \(h(D)=|\operatorname{Cl}(D)|\). The functional equation only uses the absolute value of the primitive Gauss sum. [Louboutin, equations (1)–(3)](https://arxiv.org/pdf/2508.10563#page=2).

For \(\mathcal T=\{p:p\mid N,\ p\nmid n\}\) the imprimitive Euler relation gives
\[
     U=2h(D) f^2\prod_{p\in\mathcal T}
                   (1-\kappa_0(p)/p)(1-\bar\kappa_0(p)/p).
\]
Every factor is positive. Indeed the extra multiplier is the integer
\[
              \left(f\Big/\prod_{p\in\mathcal T}p\right)^2
                    \prod_{p\in\mathcal T}|p-\kappa_0(p)|^2 .
\]
The formulas apply to every multiplicity of every input prime.

The conductor \(fD\) is the largest \(D\)-ideal contained in \(S\). To see the reverse containment in the conductor calculation, write \(D=B+Bz\), \(z=w/f\), so \(x=a+f b z\in S\) satisfies \(xz\in S\) only when \(a\in f B\). The extension map from \(\operatorname{Pic}(S)\) onto \(\operatorname{Cl}(D)\) has kernel of cardinality
\[
           \frac{|(D/fD)^\times|}{|(B/fB)^\times|}.
\]
The unit index in the standard conductor sequence is one by the equality of units above. Equivalently, a residue unit gives the lattice reducing to its scalar \(B/fB\) line, and changing the lift by a base residue unit or a maximal-order unit preserves the class. For \(f=1\) the ratio is one. [Kopp and Lagarias, class groups of orders](https://arxiv.org/abs/2212.09177).

Here are the local factors of this kernel. At \(\lambda\mid p\) of \(B\), write \(q=|B/\lambda|\), \(p^a\Vert f\). If \(\lambda\) ramifies in \(K/F\), the unit ratio is \(q^a\). If it splits or stays inert, the ratio is \(q^a(1-\epsilon_\lambda/q)\), where \(\epsilon_\lambda=1,-1\), respectively. These formulas follow by counting units modulo \(\lambda^aD\) and \(\lambda^aB\), including in the ramified case with residue degree one. When \(p\mid n\), each \(\lambda\mid p\) ramifies and the rational prime contributes \(p^{2a}\). For \(p\nmid n\) split in \(F\), both degree-one base primes have \(\epsilon_\lambda=\kappa_0(p)=\pm1\). For \(p\) inert in \(F\) its quartic Frobenius has order four, so \(\kappa_0(p)=\pm i\) and the unique degree-two base prime has \(\epsilon_\lambda=-1\). In both unramified cases the total is \(p^{2a}|1-\kappa_0(p)/p|^2\). Multiplying the factors proves \(U=2|\operatorname{Pic}(S)|\).

## Factoring with one value

For \(C=\operatorname{Pic}(S)\), let \(e=\operatorname{oddpart}(U)\). The whole odd subgroup of the written group is annihilated by \(e\). The earlier [signed invariant-class algorithm](/tmp/dyadic-real-cyclotomic-bases-and-polynomial-degree-invariant-class-sampling-discussion.md) therefore works in this fixed order with odd image size one. Its ingredients are sampling near-uniform ideal classes, bounded ordinary ideal arithmetic, polarized principal ideal testing over \(S\), and binary elimination using the normalized signs on the invertible line at \(N\). The sign map identifies \(C[2]\) with \(\mu_2(B/NB)\) at all prime powers, including conductor primes. The determinant norm is a base ideal; because \(B\) is a PID, conjugation acts as inversion on the whole group. A jointly Haar input bank and the image-only unimodular elimination consequently give a uniform sign on \(\mu_2(B/NB)\). In particular this step uses the written order throughout, including on nonsquarefree inputs.

Compute the multiplication trace of \((1-a)/2\in B/NB\) at each resulting sign \(a\). At each input prime power \(p^v\), this is the rank of a direct summand of a free module of rank two. At an inert prime the ranks 0 and 2 have equal probabilities. At a split prime the ranks 0, 1 and 2 have probabilities \(1/4,1/2,1/4\). Distinct rational primes are independent. Ranks \(0,1,2\) are distinct modulo every odd \(p\); hence gcds with the three rank differences partition the current blocks into entire prime powers. The chance that any fixed pair of rational primes stays together through \(k\) independent signs is at most \(2^{-k}\). Take \(k=O(\log\log(3N))\) large enough that \(\binom{\lceil\log_2 N\rceil}{2}2^{-k}<1/16\). Use a single bounded bank with total variation error at most \(1/32\) for all draws in a trial. Verify primality and identify prime powers by exact roots, and verify the product with multiplicities. Independent fresh trials complete the factorization with constant success probability and expected polynomial work. This uses the scalar of the original integer once for all prime-power blocks. A positive odd multiple of the entire written odd class-group order suffices in the same proof.

For the residue assertion, first bound \(|L(1,\kappa)|\le \log M+C\) by splitting its Dirichlet series at \(M\) and using the period-\(M\) partial sum bound \(M\) on the tail. Hence \(0<U\ll N\log^2(2N)\) with an effective absolute constant. Given \(U\bmod N\), list all positive even lifts in this interval. Their product, with its two-part removed, is a valid annihilator with \(O(\log^3(2N))\) bits. This also works with any certified list of polynomially many candidate integers of polynomial bit length containing \(U\). A certified interval of width \(W\) gives an exponent with \(O((W+1)\log(2N))\) bits by the same construction. Thus width \(\exp(O(Q))\) can be afforded at the original quarter exponent \(Q=(\log N)^{1/4}(\log\log N)^{3/4}\).

## What is currently evaluable

For an odd, possibly imprimitive character the exact cotangent identity reads
\[
        L(1,\kappa)=\frac{\pi}{2M}
           \sum_{a=1}^{M-1}\kappa(a)\cot(\pi a/M).
\]
It follows by grouping the symmetric partial fractions for the cotangent into residue classes. Thus \(U\) is a positive integer determined by a finite sum at an explicit modulus. Pairing and bounding each term at its distance from a pole shows that \(O(\log M)\) working bits, with a suitable absolute constant, suffice for certified rounding. For example, evaluating the sum to absolute error \(1/(100\log(2M))\) yields \(U\) to within \(1/2\) by the preceding bound. The termwise algorithm takes \(O(M\operatorname{poly}(\log M))\) bit operations. Equivalently an approximation to \(L(1,\kappa)\) of absolute error at most \(c/(M\log(2M))\), with small effective \(c\), gives the same integer. [Cotangent identity for an odd Dirichlet character, Lemma 3.1](https://www.dml.cz/bitstream/handle/10338.dmlcz/149236/CzechMathJ_71-2021-4_9.pdf#page=6).

An alternative finite target always has two integer coordinates after a known rotation. On odd arguments write \(\kappa_0=\nu_{16}\chi_n\), where \(\chi_n(a)=(a/n)\) and the primitive dyadic character \(\nu_{16}=\omega\chi_4^{(N+1)/2}\) is known since \(N\equiv n\bmod4\). Its Gauss sum has 16 explicit terms. The primitive Gauss factorization at coprime conductors gives
\[
   \frac{\tau(\kappa_0)}{\sqrt m}
      =\nu_{16}(n)\,\epsilon_n\,\frac{\tau(\nu_{16})}{4},
   \qquad
   \epsilon_n=\begin{cases}1&n\equiv1\bmod4,\\ i&n\equiv3\bmod4.\end{cases}
\]
Here \(\chi_n(16)=1\), and the formula includes \(n=1\). Replacing \(\nu_{16}(n)\) by \(\nu_{16}(N)\) changes the phase by at most a sign since \(N/n=f^2\). Call the resulting public phase \(\xi\). The primitive odd functional equation, with \(B_{1,\bar\kappa_0}=m^{-1}\sum a\bar\kappa_0(a)\), gives \(L(1,\kappa_0)=i\pi\,\tau(\kappa_0)B_{1,\bar\kappa_0}/m\). Consequently
\[
       w_1=\frac{\sqrt M}{i\pi\xi} L(1,\kappa)
        =\pm B_{1,\bar\kappa_0}\,
                \frac{f}{\prod_{p\in\mathcal T}p}
                \prod_{p\in\mathcal T}(p-\kappa_0(p)),\qquad
        |w_1|^2=U .
\]
For \(n>1\) the primitive Bernoulli coefficient is Gaussian integral by the primitive integrality proof, for example by CRT with the dyadic and odd conductors. For \(n=1\), the four odd residue pairs modulo 16 give \(B_{1,\bar\nu_{16}}=-1+i\) directly. This proves the integral-coordinate assertion also on square inputs. Recovering the two coordinates up to a bounded list, when integral, needs absolute accuracy \(O(M^{-1/2})\) in \(L\). The Gaussian norm gives the same integer without identifying the unknown sign of the primitive phase.

The dyadic proof extends the class-number identity to all \(h=2^{t-2}\ge2\) from that construction. At written modulus \(M=8hN\), put
\[
      U_h=(\sqrt M/\pi)^h
          \prod_{j\bmod 2h,\ j\ {\rm odd}} |L(1,\kappa_{\rm wr}^{\,j})|.
\]
All primitive odd characters have conductor \(8hn\). Their primitive product has relative value \(2^{h-1}h(D)/h_F\), since all units are real. In the conductor quotient each base prime over \(p^a\Vert f\) contributes \((N\lambda)^a\) in the ramified case and \((N\lambda)^a(1-\epsilon_\lambda/N\lambda)\) otherwise. Multiplying the latter factors over \(\lambda\mid p\) is equivalent to taking the product of the primitive odd character Euler factors at \(p\), by the decomposition of \(\zeta_K/\zeta_F\). The maximal and written-order units agree, so
\[
                U_h=2^{h-1}\,|\operatorname{Pic}(S)|/h_F.
\]
Since \(h_F\) is odd, extension of its base class group is injective by the degree-two norm identity. Its image on odd classes equals the conjugation-invariant odd part upstairs, by \(I\bar I\) being the extension of its determinant norm ideal. Hence \(\operatorname{oddpart}(U_h)\) is exactly the order of \((1-\tau)\operatorname{Pic}(S)_{\rm odd}\). The quartic case already suffices for the single-scalar factorization reduction. Neither direct finite summation nor a bound for the sizes of the local Euler factors currently evaluates this input-dependent scalar at the quarter cost.

Local discussion. The conductor calculation, conditioning of the sign readout and precision bounds were checked jointly in the agent exchange.
