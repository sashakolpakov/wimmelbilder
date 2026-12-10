# Divisors of one sampled multiplier cover every required residue

For any written modulus \(Q\ge2\), put \(r=\lceil\log_2 Q\rceil\). In expected polynomial bit work in \(r\) one can draw a positive integer \(K\), of bit length \(O(r\log^2(2r))\), together with a list of factors whose product is \(K\). With probability at least \(0.99\), the subset products of this **one list** cover every unit modulo \(Q\) simultaneously. In fact choosing each list entry independently with probability one half gives every unit probability between \(1/(2\varphi(Q))\) and \(3/(2\varphi(Q))\) on the same event. Entries in the list can repeat.

This gives a single public padding multiplier for a prescribed reciprocal binary target. With high probability the unrestricted integer coefficient family at that multiplier contains a square witnessing a proper factor. Finding that member of the family requires additional information or search. The construction and its application were developed in discussion with ROOT and the independent reciprocal-field team.

## The divisor cover

The prime sizes in the construction depend on \(Q\). At some stages individual factors can have \(O(r)\) bits. For comparison, Klurman, Shparlinski and Teräväinen construct one set of primes of polylogarithmic numerical size that works for almost all moduli in a range. The argument here applies to each prescribed modulus and bounds the sum of the bit lengths of the factors. [On the generation of multiplicative groups by small primes](https://arxiv.org/abs/2609.25393)

Write \(G=(\mathbb Z/Q)^\times\). Take the powers of two \(t\) from the largest at most \(r/(8\log_2(r+2))\) down to 1. For the finitely many bounded small \(r\), omit the prime stages and use the uniform-unit stage below with \(U=Q\). At stage \(t\), let \(Y=\lfloor(Q-1)^{1/t}\rfloor\) and let \(\mathcal P_t\) consist of the primes in \((Y/2,Y]\) coprime to \(Q\). For sufficiently large \(r\), \(Y\ge r^3\), \(Q/Y^t\le4\), and \(|\mathcal P_t|\ge Y/(C\log Y)\) for an absolute constant \(C\). Indeed the dyadic prime interval contains \(\gg Y/\log Y\) primes by the prime number theorem, and at most \(r\) can divide \(Q\).

For each multiplicative character \(\chi\) of \(G\), put \(z_t(\chi)=\mathbb E_{p\in\mathcal P_t}\chi(p)\). Orthogonality and integer unique factorization give
\[
 \sum_\chi |z_t(\chi)|^{2t}\le |G|\,t! / |\mathcal P_t|^t.
\]
Indeed every product of \(t\) selected primes is at most \(Q-1\). Two such products congruent modulo \(Q\) are equal as integers, and an ordered tuple has at most \(t!\) matching permutations. Consequently the number with \(|z_t|>1/2\) is at most
\[
 4^t |G|\,t!/|\mathcal P_t|^t\le [C_1(r+2)]^t=:B_t,
\]
using \(t\log Y\le\log Q\) and an absolute integer \(C_1\). For any other character, one independent draw at this scale satisfies
\[
 \mathbb E_p\left|\frac{1+\chi(p)}2\right|
 \le\sqrt{(1+\Re z_t)/2}\le\sqrt{3}/2.
\]

Append one final stage drawing independent uniform units modulo \(Q\). Its character mean is zero for every nonprincipal character. Let \(b\) be the total number of stages. At the first take \(U=Q\), and at each subsequent one take \(U=B_{t_{\rm prev}}\) from the previous prime stage. Use \(8\lceil\log_2(1000 b U)\rceil\) independent factors at that stage. Assign each nonprincipal character to the first stage where its mean has modulus at most \(1/2\). The number assigned to a stage is at most its \(U\), whether or not the exceptional sets are nested. If \(\mu\) is the fair-subset distribution for the sampled list, then \(\widehat\mu(\chi)=\prod_a(1+\chi(a))/2\) up to complex conjugation. In expectation over the list, the factors at the assigned stage give a bound at most \(1/(1000 b U)\) on its absolute value. All remaining factors have modulus at most one. Summing and applying Markov gives \(\sum_{\chi\ne1}|\widehat\mu(\chi)|\le1/2\) with probability at least \(0.998\). Fourier inversion gives the asserted simultaneous pointwise bounds.

The first stage costs \(O(r\log(2r))\) written bits for its factors, since \(\log Y=O(\log r)\) there. At later prime stages the count is \(O(t_{\rm prev}\log(2r))\), each factor has \(O(r/t)\) bits, and \(t_{\rm prev}=2t\). The final stage has \(O(\log(2r))\) factors of at most \(r+1\) bits. There are \(O(\log(2r))\) stages. Integer roots, uniform interval draws, primality tests and gcds implement the prime draws in expected polynomial bit work. Uniform unit rejection costs at most \(r+1\) proposals on average, since the \(i\)-th distinct prime of \(Q\) is at least \(i+1\). If prime factorizations of the terminal factors are desired, first draw a uniform factored integer from \([1,Q-1]\) and apply the same gcd rejection. The cover probability applies to the list as sampled and does not require testing all residues. Rejection on a specified residue using fair subset products alone would cost \(\Theta(\varphi(Q))\) trials on the stated event. [Kalai's uniform factored-integer sampler](https://www.microsoft.com/en-us/research/publication/generating-random-factored-numbers-easily/)

There is an elementary lower bound on the bit length of any covering integer. Its divisor count is at least \(\varphi(Q)\ge Q/(r+1)\). Assume \(\log K\le r^2\), since larger values already exceed the claim. The primes at most \(\sqrt r\) contribute \(O(\sqrt r\log r)=o(r)\) to \(\log\tau(K)\), since every exponent is \(O(r^2)\). For the other primes use \(a+1\le2^a\) and \(\log p\ge(\log r)/2\). Their contribution is at most \(2\log(2)\log K/\log r\). Thus \(\log K=\Omega(r\log r)\), within one factor of \(\log r\) of the construction.

## One multiplier in the reciprocal coefficient family

Let \(N=P Q_1\) be a product of two odd integers \(P,Q_1>1\) of bounded ratio. This factorization is used only to prove existence. Write \(s\) for a power of two, \(m=s^2\), \(M=m+1\). At the parameters of the reciprocal radix construction, \(k\asymp(\log N/\log\log N)^{1/4}\), \(s^{2k}\ge\sqrt N\) and \(s^{2k}=\sqrt N\exp(O(k))\). Fix one monic reciprocal irreducible binary polynomial \(h\) of degree \(2k\), and write \(h_i=[Z^i]h\). The binary bank and its public selection costs are in the [reciprocal radix construction](reciprocal-radix-fields-and-global-square-factor-tests.md).

Draw the cover integer \(K\) for modulus \(2s\). Put \(\kappa=M^2Kz\), with the unique positive \(z\le4m\) satisfying
\[
 \kappa N\equiv 1+m(2h_2-h_1)\pmod{4m}.                 \tag{1}
\]
All inverted quantities here are odd. This specifies one multiplier using the public input and the sampled factors. Since \(h_1\) is the next-to-leading coefficient of the binary radix polynomial \(\bar P_h\), (1) gives the required original class \(\kappa N\equiv1+mh_1\pmod{2m}\). Equation (1) also fixes the next bit needed below. The bound \(\log\kappa=O(\log s (\log\log(3s))^2)=o(\log N)\) holds for every draw.

On cover success there exists \(D\mid K\) with \(MDP\equiv1+s h_1\pmod{2s}\). Set \(d=MD\), \(e=M(K/D)z\), \(U=dP\) and \(V=eQ_1\). Both \(U,V\) are divisible by \(M\), and \(UV=\kappa N\). The identity \((U-1)^2\equiv m h_1\pmod{4m}\), together with (1) and oddness of \(U\), gives
\[
 U+V\equiv2+2m h_2\pmod{4m},\qquad
 U-V\equiv2s h_1\pmod{4s},\qquad
 V\equiv(-1)^kU\pmod M.                                  \tag{2}
\]
There is also a version with both values units mod \(M\) if \(\gcd(N,M)=1\). Draw \(K\) for \(2sM\), set \(\kappa=Kz\), and choose positive \(z\le4mM\) by (1) and \(\kappa N\equiv(-1)^k\pmod M\). On the cover event there is a divisor \(d\mid K\) with \(dP\equiv1+s h_1\pmod{2s}\) and \(dP\equiv1\pmod M\). Taking \(e=\kappa/d\) proves (2) with unit values.

Here are the integral interpolation and height checks. Write \(G(Z)=E(Z^2)+ZO(Z^2)\), monic reciprocal of degree \(2k\), initially the zero-one lift of \(h\). The even part \(E\) is reciprocal of degree \(k\) with its outer coefficients fixed at 1, and the odd part \(O\) has reciprocal coefficient positions of formal degree \(k-1\). For a reciprocal array of degree \(l\), the free paired evaluation steps at \(m\) are \(m^i+m^{l-i}\), with a single middle \(m^{l/2}\) if \(l\) is even. They start at \(i=1\) for \(E\) and 0 for \(O\). Their gcd is \(m^{i_{\min}}\) times \(M\) when \(l\) is odd and times 1 otherwise. After removing these factors, the innermost step is a pure power of \(m\) and the outermost is coprime to \(m\). Preserving \(h\) doubles the steps. By (2), \((U+V)/2\) agrees with the initial \(E(m)\) modulo \(2m\), and \((U-V)/(2s)\) agrees with the initial \(O(m)\) modulo 2. Whichever array has odd degree also has both target and initial values divisible by \(M\). Thus the exact evaluations \(G(s)=U, G(-s)=V\) have an integral solution with that reduction.

To see that a short solution exists, let \(V_i=s^i+s^{2k-i}\) for \(1\le i<k\) and \(V_k=s^k\). Within either parity of free indices the scalar evaluation has kernel spanned over the reals by local integer relations. At each index \(i\) after the first, use
\[
 (s^4+1)V_i=s^2(V_{i-2}+V_{i+2})
\]
when \(i+2\le k\), counting the final \(V_k\) twice on the right if \(i+2=k\). At the terminal index use \(s^2V_{k-2}=(s^4+1)V_k\) or \(s^2V_{k-3}=(s^4-s^2+1)V_{k-1}\). The first nonzero coordinate of each row is \(i-2\), proving real independence of the required number of rows. A singleton block has zero kernel. There is a real solution supported at the first free index of each parity, with coefficients \(O_R((1+\kappa)s^2)\), where \(R\) bounds the aspect ratio. Indeed those two weights are at least \(s^{2k-2}\), the fixed outer contribution is \(1+s^{2k}\), and \(\max(U,V)\le\kappa\max(P,Q_1)=O_R(\kappa s^{2k})\). Express the difference between an integral parity-correct solution and this real solution in twice the kernel rows. Rounding the coordinates of that difference and subtracting the resulting integer combination preserves evaluation and parity. Each column meets at most three rows, so the extra coefficient height is \(O(s^4)\).

Now \(F(Z^2)=G(Z)G(-Z)\) defines a monic reciprocal degree-\(2k\) integer polynomial with \(F(m)=\kappa N\). Since \(h(Z)^2=h(Z^2)\) over \(\mathbb F_2\), both \(G\) and \(F\) reduce to \(h\) and are irreducible over \(\mathbb Q\). The square of a root of \(G\) generates the same degree-\(2k\) field and is a root of \(F\). The height bound just proved gives \(\|F\|_2\le(2k+1)^{3/2}\|G\|_\infty^2=N^{o(1)}\), so \(\sqrt{\|F\|_2}(s+1)^{2k}<N\) for sufficiently large inputs. Thus the sampled multiplier admits a guarded global square. The named input supplies neither \(D\) for a private residue depending on \(P\) nor a coefficient line passing through the interpolated polynomial.

One public padding suffices for an odd composite original input \(n\) coprime to 3. Set \(a=\lceil\log_3 n\rceil\) and \(N=3^a n\), so \(n^2\le N<3n^2\). Fix an unknown split \(n=pq\) with \(1<p\le q\). For \(0\le j\le a\), the ratios \((3^j p)/(3^{a-j}q)\) increase by a factor of 9 per step, starting at most 1 and ending at least 1 because \(3^a\ge n\). The nearest on a logarithmic scale is in \([1/3,3]\). Thus some \(P=3^jp, Q_1=3^{a-j}q\) meet the aspect-ratio hypothesis for this same public \(N\), even if they share a prime divisor. Neither \(j\) nor the split enters the multiplier draw. To keep \(3\nmid\kappa\), draw the first construction's core for \(6s\) (its unit classes project onto all units modulo \(2s\)) and impose \(z\equiv1\pmod3\) along with (1), with positive representative at most \(12m\). Here \(3\nmid M\). At the witnessing pair, \(\gcd(U,n)=p\gcd(d,q)\) is greater than 1 and less than \(n\), since \(3\nmid n\) and \(d\le\kappa=n^{o(1)}<\sqrt n\le q\) for sufficiently large \(n\). Small inputs and divisibility by 2 or 3 are handled directly. This gives one sampled multiplier per original input and prescribed binary target, with a proper original-factor readout if the square witness is obtained.

## One list of small primes for every modulus up to a bound

Let \(Q\ge2\) be an upper bound and \(r=\lceil\log_2 Q\rceil\). In expected polynomial bit work in \(r\), draw a single list of \(O(r)\) primes of numerical size \(O((r+1)^{32})\), with repetitions allowed. With probability at least \(0.998\), the following holds for **every** \(2\le q\le Q\). Discard the list entries dividing \(q\) and include each remaining entry independently with probability one half. Each unit modulo \(q\) then occurs with probability between \(1/(2\varphi(q))\) and \(3/(2\varphi(q))\). The same integer \(K\), the product of the original list, therefore has divisors in every required class. Its bit length is \(\Theta(r\log(2r))\), attaining the lower bound above already at \(q=Q\).

The independent reciprocal-field team suggested using OpenAI's September 30, 2026 zero-free theorem for this strengthening. Theorem 1.1 places all nontrivial zeros of every primitive Dirichlet \(L\)-function, including zeta for conductor 1, in \(\Re s\le7/8\). The functional equation gives the other edge \(\Re s\ge1/8\). The principal pole at 1 supplies the prime main term. This input enters only the one-scale construction. [OpenAI, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/The-Quasi-Riemann-Hypothesis-September-30-2026/paper.pdf) · [Official statement of the formalization's scope](https://raw.githubusercontent.com/openai/math/main/lean/docs/003.md)

Use \(w(v)=(v-1)^3(2-v)^3\) on \([1,2]\) and zero elsewhere. Its Mellin transform \(W(z)=\int w(v)v^{z-1}\,dv\) has \(W(1)=1/140\) and \(|W(\sigma+it)|\ll(1+|t|)^{-2}\) uniformly for \(-1/2\le\sigma\le2\), by two integrations by parts in \(\log v\). For primitive \(\xi\) of conductor \(f\le Q\), let \(\delta=1\) at \(f=1\) and zero otherwise. The smoothed explicit formula gives
\[
 \sum_{j\ge1}\Lambda(j)\xi(j)w(j/X)
 =\delta X/140-\sum_{\rho}W(\rho)X^\rho
      +O\bigl(1+X^{-1/2}\log(2f)\bigr).
\]
Indeed on the shifted line \(\Re z=-1/2\) the functional equation and absolute convergence at \(3/2\) give \(|L'/L|\ll\log(2f(2+|t|))\). A trivial zero at zero contributes at most \(|W(0)|\). The number of nontrivial zeros, counted with multiplicity, through height \(T\ge1\) is \(O((T+1)\log(2f(T+2)))\). Summing the Mellin bound on dyadic height intervals gives \(\sum_\rho |W(\rho)|\ll\log(2f)\), so the zero contribution is \(O(X^{7/8}\log(2f))\), including possible zeros on the boundary. All implied constants here are effective and absolute for the stated bump. [Helfgott, smoothed explicit formula, Lemma 4.1](https://arxiv.org/pdf/1305.2897#page=31) · [Bennett, Martin, O'Bryant and Rechnitzer, conductor-uniform zero counts](https://arxiv.org/abs/2005.02989)

For a unit-group character \(\chi\) modulo \(q\le Q\), put \(a_q(p)=p\bmod q\) when \(p\nmid q\), and \(a_q(p)=1\) otherwise. Compare \(\chi(a_q(p))\) with its inducing primitive character on primes. All differences occur at primes dividing \(q\), whose total log weight is at most \(\log q\). Removing proper prime powers in the formula costs \(O(\sqrt X\log(2X))\), since each base \(p\le\sqrt{2X}\) contributes at most \(\log(2X)\). Thus with \(D_\chi=\sum_p w(p/X)\chi(a_q(p))\log p\),
\[
 \left|D_\chi-\mathbf1_{\chi=1}X/140\right|
 \ll X^{7/8}\log(2Q)+\sqrt X\log(2X)+\log(2Q).
\]
Take the integer \(X=C(r+1)^{32}\) with a sufficiently large absolute integer \(C\). The error is at most \(X/(32\cdot140)\) for every \(Q\), since \(X^{-1/8}\log(2Q)\ll C^{-1/8}(r+1)^{-3}\) and the other relative errors decrease uniformly to zero. Also require \(\log2/\log X\le1/16\). Let \(A=\sum_p w(p/X)\). Then \(A\ge D_1/\log(2X)\), and replacing \(\log p\) by \(\log X\) in \(D_\chi\) costs at most \(A\log2\). Under the common prime law \(\Pr(p)=w(p/X)/A\), every nonprincipal character consequently has
\[
 |\mathbb E\chi(a_q(p))|\le \frac1{31}\frac{\log(2X)}{\log X}
                    +\frac{\log2}{\log X}<\tfrac14 .
\]
This sampling law depends only on \(Q\). Its exact integer weights are \((p-X)^3(2X-p)^3\). For example, sieve \([X,2X]\), sum the weights and choose a uniform integer rank in their sum, all in polynomial bit work in \(r\).

Draw \(l=8\lceil\log_2(1000Q^2)\rceil\) independent primes from that law. For each nonprincipal \(\chi\), Cauchy–Schwarz gives \(\mathbb E|(1+\chi(a_q(p)))/2|\le\sqrt{3}/2\). Independence bounds the expected absolute Fourier coefficient of the fair subset law by \((\sqrt3/2)^l\). There are at most \(Q^2\) characters across all the moduli. The expected sum of these absolute coefficients over all nonprincipal characters and moduli is at most \(1/1000\). Markov's inequality and Fourier inversion give the simultaneous bounds. Each listed prime has \(\Theta(\log(2r))\) bits. A subsequent modulus needs only individual gcd tests to form the eligible sublist. Its product can serve as the unit core of the reciprocal construction above. Producing a divisor for a specified residue remains a separate search problem.
