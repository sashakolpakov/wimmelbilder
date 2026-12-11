# Sampling two isolated half-integral weight coefficients at binary indices

Write \(r_3(n)=\#\{(x,y,z)\in\mathbb Z^3:x^2+y^2+z^2=n\}\). Also let \(a_n\) denote the coefficient of the fixed level-16, weight-\(3/2\) Eisenstein series with even quartic character in [the written-order coefficient formula](/tmp/rumor-one-fixed-half-integral-coefficient-and-native-class-annihilators-discussion.md). Given binary \(n,D,b\ge1\), one may estimate \(r_3(n)\), or \(a_n\) for odd \(n\), to absolute error \(\sqrt n/D\) with probability at least \(1-2^{-b}\). Sampling and arithmetic take bounded \(D^2\operatorname{poly}(\log(2n),\log(2D),b)\) classical bit operations. The sample uses two random positive integers, two divisibility or range tests, and one Dirichlet character evaluation. This gives a direct construction for the square-divisor sums even when the squarefree part and conductor of the input are unknown.

## The two square-divisor formulas

For \(r_3\), divide out powers of four, putting \(u=n/4^{v_4(n)}\) where \(v_4(n)=\max\{a:4^a\mid n\}\). If \(u\equiv7\bmod8\) the count vanishes. For \(u\equiv3\bmod8\), use \((c,\Delta)=(24,u)\); in the other possible residues use \((12,4u)\). Then \(r_3(n)=cH(\Delta)\). Group positive binary quadratic forms by the common divisor of their three coefficients. At negative discriminant \(-v\), the weighted primitive contribution is \(2h(-v)/w(-v)=\sqrt v\,L(1,\chi_{-v})/\pi\), with the Kronecker character evaluated at its written modulus \(v\), including its imprimitive zeros. The weights include \(1/3\) at \(v=3\) and \(1/2\) at \(v=4\). Thus
\[
 \frac{H(\Delta)}{\sqrt\Delta}
  =\sum_{\substack{d^2\mid\Delta\\v=\Delta/d^2,\;v\equiv0,3\pmod4}}
       \frac1d \frac{L(1,\chi_{-v})}{\pi}.
\]
Every indicated negative discriminant is an order discriminant. The Kronecker symbol is evaluable by the Euclidean algorithm. [Mortenson, Theorem 1.4 and §2](https://arxiv.org/pdf/1702.01627#page=3)

For the fixed level-16 form, let \(\kappa_v\) be its odd quartic character at the written modulus \(16v\), and \(\xi_v\) the public unit phase depending on \(v\bmod16\), as specified in the coefficient formula. For odd \(n\),
\[
 \frac{a_n}{\sqrt n}=\frac{8i^{5/2}}{i}
      \sum_{d^2\mid n}\frac{\xi_n}{d\,\xi_v}
                  \frac{L(1,\kappa_v)}{\pi},\qquad v=n/d^2.
\]
Indeed \(w_v=4\sqrt v\,L(1,\kappa_v)/(i\pi\xi_v)\) and \(a_n=2i^{5/2}\xi_n\sum_{d^2\mid n}w_{n/d^2}\). This fixes the phase of each term. Every argument of the character evaluation is written explicitly. [Fixed-form derivation and phase conventions](/tmp/rumor-one-fixed-half-integral-coefficient-and-native-class-annihilators-discussion.md) [Bhand, Shankhadhar and Singh, Theorem 4.2](https://arxiv.org/pdf/2011.07796)

## Two random integers

For either formula put \(H_*=\Delta\) or \(n\) and \(U=64n\), so all possible \(d\), \(v\) and written moduli \(M\) are at most \(U\). Let \(J\) be the smallest power of two strictly greater than \(\lfloor\log_2 U\rfloor\). Select \(j\) uniformly in \(\{0,\ldots,J-1\}\), then \(d\) uniformly in \([2^j,2^{j+1})\). Independently select \(h,k\) by the same rule. Each positive integer \(v'\le U\) has probability \(1/(J2^{\lfloor\log_2 v'\rfloor})\). The largest sampled integer has \(O(\log(2n))\) bits. Exact sampling uses a bounded number of fair bits because both ranges have power-of-two cardinalities.

Return zero unless \(d^2\mid H_*\) and the corresponding discriminant or parity condition holds. Read the written modulus \(M\) and character \(\chi\) from \(v=H_*/d^2\). Return zero unless \(1\le k<M/2\). For odd Dirichlet characters the symmetric partial-fraction identity, paired across \(k,M-k\), gives
\[
     L(1,\chi)/\pi
           =M^{-1}\sum_{1\le k<M/2}\chi(k)\cot(\pi k/M).
\]
At an even modulus the central term contributes zero. This formula holds for imprimitive characters as well. [Elma, Lemma 3.1](https://www.dml.cz/bitstream/handle/10338.dmlcz/149236/CzechMathJ_71-2021-4_9.pdf#page=6)

On retention return
\[
       X=\frac{J2^j}{d}\frac{J2^h}{k}\,\chi(k)
                   \frac{k}{M}\cot(\pi k/M)\,P_v .
\]
For the three-square count take \(P_v=c\sqrt{\Delta/n}\). For the quartic coefficient take \(P_v=8i^{5/2}\xi_n/(i\xi_v)\). Cancelling the two draw probabilities gives exactly the desired coefficient divided by \(\sqrt n\). Also \(|P_v|\le48\), both dyadic fractions after removing \(J\) are at most one, and \(0\le y\cot(\pi y)\le1/\pi\) for \(0<y<1/2\). Every normalized sample has absolute value \(O(J^2)\).

For computation, approximate a retained sample within \(1/(16D)\) in absolute value. The function \(y\cot(\pi y)=\cos(\pi y)/(\pi\operatorname{sinc}(\pi y))\), where \(\operatorname{sinc}(z)=\sin(z)/z\), has denominator bounded away from zero over the required interval. Taylor series on \([0,\pi/2]\), fixed unit phases and integer square roots evaluated to \(O(\log(2n)+\log(2D)+\log(2J))\) working bits suffice, with an absolute guard constant. Fixed-precision errors therefore contribute at most \(1/(16D)\) to the normalized sample mean for every random history. Hoeffding's inequality for real and imaginary coordinates with \(O(J^4D^2(b+1))\) independent draws bounds their joint statistical error by \(1/(2D)\) in complex magnitude except with probability \(2^{-b}\). Multiply by \(\sqrt n\) using \(O(\log(2n)+\log(2D)+\log(2J))\) bits and reserve \(1/(8D)\) of normalized error for writing the answer. A dyadic rational or complex dyadic pair at the asserted absolute tolerance results. If an integer output for \(r_3\) is desired, run the same procedure with \(2D\) and round: at tolerance below one this gives the exact integer on the good event, and at larger tolerance the rounding uses at most half the allowed error.

This procedure estimates the coefficient directly. Achieving absolute error \(n^{1/2-\epsilon}\) by its stated sampling bound takes a number of draws polynomial in \(n^\epsilon\). The [three-square factoring reduction](/tmp/three-square-coefficients-and-ambiguous-quadratic-forms-at-all-inputs-discussion.md) and the [fixed-prime quartic padding identity](/tmp/rumor-sub-square-root-coefficient-errors-and-fixed-prime-padding-discussion.md) explain why that precision would matter if achieved in subexponential time at the specified target.

## Relative approximation for the quartic coefficient and class order

Here \(L=\log(32M)\) for a written period \(M\). A nonreal Dirichlet character \(\chi\) and its square are both nonprincipal. For \(1\le\sigma\le2\), periodic partial summation gives \(|L(\sigma,\chi^2)|\le C L\) and \(|L'(\sigma,\chi)|\le C L^2\). This follows by summing absolutely through \(M\), then using the bound \(M\) on partial sums in the tail. The constants are effective. For \(\sigma>1\), the logarithm of
\[
                \zeta(\sigma)^3 |L(\sigma,\chi)|^4 |L(\sigma,\chi^2)|
\]
has nonnegative prime-power coefficients. At unit primes their numerators are \(3+4\cos\theta+\cos(2\theta)=2(1+\cos\theta)^2\); at deleted primes they are three. Take \(\sigma=1+\gamma L^{-9}\) for a sufficiently small fixed positive \(\gamma\). The Euler inequality gives \(|L(\sigma,\chi)|\ge c\gamma^{3/4}L^{-7}\), and the displacement to one costs at most \(C\gamma L^{-7}\). Choosing \(\gamma\) once gives the uniform effective bound \(|L(1,\chi)|\ge c' L^{-7}\).

Put \(n=n_0 f^2\), with \(n_0\) squarefree for the analysis. The [quartic Euler identity](/tmp/rumor-one-fixed-half-integral-coefficient-and-native-class-annihilators-discussion.md) expresses \(|a_n|/\sqrt n\) as an absolute positive constant times \(|L(1,\kappa_{n_0})|\) multiplied by one factor at each \(p^j\parallel f\). Write \(A=(2/p)p\) and \(z=(2/p)\kappa_{n_0}(p)\), so \(|z|\le1\). That factor is
\[
     \frac{|(A-z)A^j+z-1|}{p^j |A-1|}
           \ \ge\ \frac{p-1-2/p}{p+1}=1-2/p .
\]
If the distinct odd primes of \(f\) in increasing order are \(p_1,\ldots,p_r\), then \(p_i\ge2i+1\). Multiplication gives \(\prod(1-2/p_i)\ge1/(2r+1)\). The primitive quartic character is nonreal, including at \(n_0=1\). Hence \(|a_n|\gg\sqrt n/\log^8(32n)\) effectively at every odd \(n\). Choosing \(D\) polynomial in \(\log(32n)\) and \(1/\epsilon\) achieves complex absolute error \(\epsilon|a_n|\). In particular its magnitude has a fully polynomial randomized approximation scheme.

For the positive integer \(U=M|L(1,\kappa_n)|^2/\pi^2=2|\operatorname{Pic}(S)|\), \(M=16n\), the inner dyadic sampler alone estimates the nonreal written \(L\)-value to relative complex error \(\epsilon/4\), and taking the squared absolute value gives relative error \(\epsilon\) in \(U\) for \(0<\epsilon\le1\). The same argument applies to each of the \(h\) nonreal odd powers of the native order-\(2h\) character for dyadic \(h\ge2\) at period \(8hn\). Use individual relative tolerance \(\epsilon/(4h)\) and failure probability \(\delta/h\); the product of the magnitudes then estimates \(U_h\) to relative error \(\epsilon\) with probability at least \(1-\delta\), in bit work polynomial in \(h,\log(2n),1/\epsilon,\log(2/\delta)\), including the product's output length. [Written-order identity and dyadic relative class orders](/tmp/positive-character-values-and-the-written-class-number-at-all-input-primes-discussion.md)

These estimates also give a conditional exact recovery step. If a supplied integer \(g>0\) divides the target positive integer class order \(h_S\), and \(h_S/g\le J_0\) for a known bound, relative error \(1/(3J_0)\) permits rounding \(h_S/g\) to its exact value. The sampling work is polynomial in the numerical bound \(J_0\). The divisibility information is an additional input.
