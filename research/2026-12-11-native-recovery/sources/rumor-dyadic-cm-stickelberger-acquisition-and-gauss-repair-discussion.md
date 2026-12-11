# Exact annihilator acquisition in the dyadic cyclic CM family

LOCAL discussion only. This note prices one explicit Bernoulli/Stickelberger computation in the cyclic CM family supplied by the external colleague. On promised squarefree input it gives an unconditional, factorization-free exact odd annihilator with polynomial output length, but its verified acquisition cost still contains a numerical square root of the conductor. On squareful input the naive written-modulus minus element can vanish. Neither statement supplies the required all-input classical quarter-time algorithm.

The field, its units, the original/maximal-order sampling interface, and the resultant bridge are taken from [the external dyadic CM discussion](/tmp/dyadic-real-cyclotomic-bases-and-polynomial-degree-invariant-class-sampling-discussion.md), reviewed at 23742 bytes, SHA-256 `1eda693ee0b20d5176aee96921db96181dae14dfaa2c04f07e37aaead771ccb2`. The character calculation and squarefree root-number repair arose in discussion with ROOT and were independently checked by the parameter auditor. Fast weighted-character-sum acquisition is being investigated separately; it is not assumed here.

## 1. Explicit characters without factoring the input

Put
\[
 h=2^{t-2},\quad t\ge3,\quad m_2=2^{t+1}=8h,\quad
 F=\mathbb Q(\zeta_{2^t}+\zeta_{2^t}^{-1}),\qquad
 K=F\bigl(\sqrt{-N(2-\theta)}\bigr).
\]
Assume throughout that \(N>1\) is odd and \(3\nmid N\); a proper gcd with 3 is an immediate factor, while primes and perfect powers can be handled before this interface. Let \(\omega\) be the even faithful character of the real quotient of \((\mathbb Z/m_2)^\times\), specified by
\[
 \omega(-1)=1,\qquad \omega(5)=\zeta_{2h}.
\]
Here even refers to parity; \(\omega\) is complex-valued and has order \(2h\). The real field of conductor \(m_2\) has degree \(2h\). Twisting its faithful character by the quadratic character of \(\mathbb Q(\sqrt{-N})\) gives
\[
       \psi=\omega\chi_{-4N}.                                      \tag{1}
\]
The kernel cuts out \(K\): on the product of the real cyclic extension and the imaginary quadratic extension, this is the quotient by the diagonal pair of involutions. Formula (1) can be used at the written modulus \(M=4m_2N\), whether or not it is primitive. Its odd powers are exactly the odd characters of \(K\); they are faithful and form one Galois orbit of size \(h\).

There is no discrete logarithm at an unknown input prime in (1). An \(O(h)\)-entry table of powers of 5 modulo \(m_2\), with the separate sign, evaluates \(\omega\). The Kronecker symbol evaluates \(\chi_{-4N}\) in polynomial time in \(\log N\). Thus a weighted sum over the written modulus is a valid deterministic computation, costing \(M\operatorname{poly}(h,\log N)\) bit operations by direct summation. Its individual character evaluations being cheap does not shorten the range of summation.

## 2. A nonzero odd annihilator on squarefree input

For this section suppose \(N\) is squarefree; this is a promise, not a squarefreeness test. Quadratic reciprocity gives, on odd arguments coprime to \(N\),
\[
 \chi_{-4N}(a)=\left(\frac aN\right)\chi_4(a)^{(N+1)/2}.
\]
Consequently
\[
 \psi=\nu\left(\frac{\cdot}{N}\right),\qquad
 \nu=\begin{cases}\omega\chi_4,&N\equiv1\pmod4,\\
                         \omega,&N\equiv3\pmod4.
          \end{cases}                                             \tag{2}
\]
The character \(\nu\) is primitive modulo \(m_2\). Indeed \(\omega\) is nontrivial on the kernel of reduction modulo \(m_2/2\), while \(\chi_4\) is trivial there. The Jacobi character is primitive modulo squarefree \(N\). Hence \(\psi\), and each odd power, is primitive of conductor
\[
                         f=m_2N.                                  \tag{3}
\]

Let \(G=\langle\sigma\rangle\) have order \(2h\), with \(\psi(\sigma)=\zeta_{2h}\), and let \(\tau=\sigma^h\). Take the depletion set consisting of infinity and the primes dividing \(f\), and the smoothing set \(\{3\}\). The smoothed Stickelberger element \(\Theta\) is integral and annihilates the odd ray class group, hence its ordinary class-group quotient. The hypotheses apply because the base is \(\mathbb Q\), 3 is unramified, and the roots of unity of \(K\) are \(\{\pm1\}\). This is the precise annihilation contract used here. [Dasgupta–Kakde, definition (2) and Theorem 1.2, pp. 3–4](https://arxiv.org/pdf/2010.00657#page=4).

Set \(\zeta=\zeta_{2h}\) and define \(b\in\mathbb Q(\zeta)\) by
\[
 b=B_{1,\psi^{-1}}=\frac1f\sum_{a=1}^{f}a\psi^{-1}(a)
       =\sum_{r=0}^{h-1}b_r\zeta^r,\qquad fb_r\in\mathbb Z.         \tag{4}
\]
Choose \(k_3\) by \(\psi(3)=\zeta^{k_3}\), using (1). In \(\mathbb Z[X]/(X^h+1)\), form
\[
 Q(X)=-f(1-3X^{-k_3})\sum_{r=0}^{h-1}b_rX^r,
 \qquad P(X)=(1-X^h)Q(X).                                         \tag{5}
\]
Negative exponents are reduced using \(X^h=-1\), and \(Q\) has its degree-below-\(h\) representative. Evaluating at \(\zeta^j\), for odd \(j\), gives
\[
 P(\zeta^j)=-2f\bigl(1-3\psi^{-j}(3)\bigr)B_{1,\psi^{-j}}
                  =2f\,\psi^j(\Theta).
\]
Even characters annihilate \(P\). Therefore \(P(\sigma)\) equals \(2f\) times the minus projection of \(\Theta\), and annihilates
\(V=(1-\tau)\mathrm{Cl}(\mathcal O_K)_{\rm odd}\).
For a primitive odd Dirichlet character \(B_1\ne0\); also \(|3\psi^{-j}(3)|=3\), so none of the displayed eigenvalues vanishes. In particular \(X^h+1\nmid P\).

The supplied resultant bridge now gives the explicitly computable positive odd integer
\[
 e=\operatorname{oddpart}\left|\operatorname{Res}(X^h+1,P)\right|,
                         \qquad eV=0.                            \tag{6}
\]
It preserves every order-two class. This avoids asking the integral group-ring annihilator itself to preserve the ramified two-torsion: its odd scalar descendant does so. Equation (6) concerns the maximal odd image; it is not a claim that the same element annihilates the conductor kernel of the nonmaximal order. The external maximal-PIP repair is the separate interface for that issue.

From (4), \(|fb_r|\le f(f+1)/2\). Consequently \(P\) has \(O(h)\) coefficients of \(O(\log f)\) bits, and
\[
       \log(2e)=O\bigl(h(\log f+\log(2h))\bigr).                  \tag{7}
\]
Polynomial-time integer resultant arithmetic pays all postprocessing. A known annihilator of this form therefore fits the quarter output budget when \(h=\exp(O(Q))\), \(Q=(\log N)^{1/4}(\log\log N)^{3/4}\). Output length is not the missing acquisition step.

## 3. An explicit squarefree Gauss repair

For coprime character moduli \(a,b\), direct CRT substitution gives
\[
 \tau(\chi_a\chi_b)=\chi_a(b)\chi_b(a)\tau(\chi_a)\tau(\chi_b).
\]
The classical prime quadratic Gauss evaluation, followed by this identity and quadratic reciprocity, gives
\[
 \tau\left(\frac{\cdot}{N}\right)=\epsilon_N\sqrt N,
 \qquad \epsilon_N=\begin{cases}1,&N\equiv1\pmod4,\\i,&N\equiv3\pmod4.
                         \end{cases}
\]
For clarity, in the proof the cross-prime reciprocity signs combine with the factors \(i\) at primes congruent to 3 modulo 4 to leave exactly \(\epsilon_N\); the algorithm needs no list of those primes. The prime evaluation with this positive additive-character convention is stated in [Berndt–Evans, §2, pp. 351–352](https://mathweb.ucsd.edu/~revans/GaussJacobi1979.pdf#page=3).

Thus for every odd \(j\),
\[
 \tau(\psi^j)=\nu^j(N)\left(\frac{m_2}{N}\right)
                   \tau(\nu^j)\epsilon_N\sqrt N,
 \qquad W_j=\frac{\tau(\psi^j)}{i\sqrt f}.                        \tag{8}
\]
Each \(\tau(\nu^j)\) is a sum of \(m_2=8h\) explicitly known roots of unity; its normalized value and all the other factors in (8) can be approximated with certified error \(2^{-P_0}\) in \(\operatorname{poly}(h,\log N,P_0)\) bit time. Exact algebraic representations are also available in a cyclotomic field of degree \(O(h)\). This resolves the root-number acquisition in this family under the squarefree promise.

## 4. Certified analytic acquisition and its actual cost

For an odd primitive character \(\chi\) of conductor \(f\), use the convergent identity
\[
 B_{1,\chi}=-\frac{\sqrt f}{\pi}
 \left(W_\chi\sum_{n\ge1}\frac{\bar\chi(n)}n e^{-\pi n^2/f}
       +\sum_{n\ge1}\frac{\chi(n)}n\mathcal F(\pi n^2/f)\right),
 \quad
 \mathcal F(x)=x\int_1^\infty e^{-xv}\frac{dv}{\sqrt v}\le e^{-x}.
                                                                    \tag{9}
\]
This is [Louboutin, ANTS 1998, §2, formula (6) and Theorem 2](https://www.researchgate.net/publication/221451498_Computation_of_relative_class_numbers_of_imaginary_cyclic_fields_of_2-power_degrees). His general numerical root-number method has a nonvanishing guard on an auxiliary theta sum; (8) replaces that step here. We use the primitive-character identity in §2, not the prime-conductor specialization in his introductory class-number formula.

Here is a sufficient explicit accuracy invoice. Truncate both sums after
\[
 L=\left\lceil\sqrt{\frac f\pi\bigl(8\log(2f)+10\bigr)}\right\rceil.
\]
With \(A=\pi L^2/f\), monotonicity and \(\mathcal F(x)\le e^{-x}\) bound the two tails together by
\[
 \frac{2\sqrt f}{\pi}\int_L^\infty\frac{e^{-\pi x^2/f}}x\,dx
       \le \frac{\sqrt f}{\pi A}e^{-A}<\frac1{16f}.                 \tag{10}
\]
Compute each of the \(h\) conjugates to absolute error below \(1/(8f)\), increasing the working precision by a fixed multiple of \(\log(2f)+\log(2h)\). This pays the root-number error and summation/rounding errors. In the retained range, the real arguments in the exponentials and in \(\mathcal F(x)=\sqrt{\pi x}\operatorname{erfc}(\sqrt x)\) are \(O(\log f)\); elementary series with explicit remainder bounds therefore suffice in polynomial working precision.

Odd-character Fourier inversion is
\[
 b_r=\frac1h\sum_{\substack{1\le j<2h\\j\ {\rm odd}}}
                         \zeta^{-jr} B_{1,\psi^{-j}}.
\]
Certified root-of-unity precision makes its total error below \(1/(4f)\). Round \(fb_r\) to the unique nearest integer. This recovers (4) exactly, after which (5)–(6) are integer arithmetic. The resulting deterministic bound is
\[
       \sqrt{hN}\,\operatorname{poly}(h,\log N),                  \tag{11}
\]
including all character evaluations, analytic precision and written output. No factorization of squarefree \(N\) or computed maximal-order basis occurs. The numerical \(\sqrt N\) factor in (11) is not an \(L_N[1/4,O(1)]\) invoice. The missing improvement is an acquisition of these exact twisted weighted character sums, or a different nonzero annihilator, within the required budget; this note makes no lower bound for that task.

## 5. A squareful written-modulus zero

For a character \(\chi_0\) of primitive conductor \(f_0\), extended to a multiple \(M\), the Bernoulli value satisfies
\[
 B_{1,\chi\ {\rm mod}\ M}
   = B_{1,\chi_0}\prod_{\substack{\ell\mid M\\\ell\nmid f_0}}
                                 (1-\chi_0(\ell)).                \tag{12}
\]
The exact distribution relation, including the Euler factors, is in [Kučera, Lemma 3 and its proof, pp. 174–175](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/25BBF103DACD6B51D6AD5F3BAA551E1B/S0027763000007959a.pdf/formulae-for-the-relative-class-number-of-an-imaginary-abelian-field-in-the-form-of-a-determinant.pdf#page=8).

Choose distinct odd primes \(p,q\ne3\) with
\[
                 p\equiv1\pmod{4m_2q},\qquad N=p^2q.              \tag{13}
\]
This is an existence example, not an algorithm that finds hidden factors. The field equals the \(q\)-twist and its primitive faithful character \(\psi_0\) has conductor \(m_2q\). The extra prime \(p\) splits completely, so \(\psi_0^j(p)=1\) for every odd \(j\). Equation (12) makes every odd component at the written modulus \(4m_2N\) zero. Hence its minus projection is zero, and any additional smoothing preserves that zero. In particular the written-modulus version of (5) is divisible by \(X^h+1\) and gives zero resultant. This assertion is only about the minus projection; it does not need a statement about the other components.

Thus using the displayed modulus instead of the primitive conductor is not an all-input repair. Primitive-character extraction, appropriate independently computed Euler-factor corrections, or another acquired nonzero annihilator would be additional input. The maximal-PIP repair in the external note supplies none of those automatically. Conversely, (13) is not an obstruction theorem for other annihilator constructions or for factoring these inputs.

The concrete advance is the certified squarefree Gauss repair and exact output invoice. The required all-input quarter-time acquisition remains open, including both faster primitive sums and the squareful nonvanishing issue.
