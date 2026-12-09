# Sampling short norm-minus-one field records

Use the parameters of the [short negative Pell field count](short-negative-pell-field-count-2026-12-05.md), with positive integers \(X,H\) and sufficiently large \(X\). Thus \(0<\alpha<1/4\), \(5/6+2\alpha/3<\gamma\le1\), \(X^\gamma\le H\le X\), \(U=\lfloor X^\alpha\rfloor\), and \(W=\sqrt{X+H}-\sqrt X\). The bound \(U\) may instead be supplied as an integer comparable to \(X^\alpha\). Let \(\Omega_X\) be the finite set of all raw triples consisting of one of the three parity rows from that proof and a pair \((x,v)\) satisfying the row's norm equation, before requiring its quotient to be squarefree. Each record carries a positive real quadratic radicand and an explicit written norm-minus-one unit.

There is an exact uniform sampler on \(\Omega_X\) in expected polynomial bit work in \(\log X\). A finite additional screen at any integer \(2\le B\le\lfloor X^\beta\rfloor\), for a fixed \(\beta\) in the range of the earlier sieve, gives an output law within
\[
                 O_{\alpha,\gamma,\beta}(B^{-1}+X^{-\delta})
\tag{1}
\]
in total variation of the uniform law on the distinct fields counted there, with their fundamental units. Here \(\delta>0\) depends only on the fixed exponents. Expected work is \(O(B\,\operatorname{poly}(\log X))\). The screen leaves a stated probability of nonsquarefree outcomes, and the sampler labels the discriminant as a candidate. Conditional on squarefreeness the law is exactly the desired uniform law.

## Constant multiplicity of Gaussian representatives

Fix an admissible positive odd denominator \(v\). A primitive Gaussian integer \(w\) of norm \(v\) has a primitive square \(w^2=A_1+iA_2\). For example, if an odd prime divides both coordinates of the square, its divisibility into \(2\Re(w)\Im(w)\) and \(\Re(w)^2-\Im(w)^2\) forces it to divide both coordinates of \(w\). The norm being odd rules out two. Consequently \(\gcd(A_2,v)=1\) for \(v>1\), since \(A_1^2+A_2^2=v^2\). The quotient ring \(\mathbb Z[i]/(w^2)\) has cardinality \(v^2\) and the image of the integers generates it. Indeed \(A_2i=-A_1\) in the quotient and \(A_2\) is invertible there by Bézout. Thus the condition \(x+i\sqrt c\in(w^2)\), where \(c\) is \(1\) or \(4\), determines one class of \(x\) modulo \(v^2\), with \(x^2+c=0\) in that quotient. For \(v=1\) the class modulo one is automatic. The class and the required parity give one progression of step \(2v^2\). Its bounds and representative use integer square roots and integer arithmetic in the given coordinates.

Conversely, any permitted class of \(x\) selects precisely one Gaussian prime orientation over each prime dividing \(v\). In fact each such prime splits, and the two conjugate factors of \(x^2+c\) have no common Gaussian prime above an odd prime divisor of \(v\), since their difference is \(2i\sqrt c\). For a prime with exponent \(j\) in \(v\), exactly one Gaussian prime above it divides \(x+i\sqrt c\), with exponent at least \(2j\). The product of the selected primes to exponent \(j\) is the unique primitive ideal with the required square divisibility and norm \(v\). Gaussian unique factorization gives exactly four choices of its generator \(w\), including the four units when \(v=1\). This is a multiplicity argument and no factorization of \(v\) is needed in forming the progression from the given \(w\). [Bumby, Gaussian ideal correspondence](https://sites.math.rutgers.edu/~bumby/squares1.pdf#page=3)

## Uniform proposals in polynomial written work

For each parity row and each dyadic shell \(2^j\le v<2^{j+1}\) intersecting its denominator cap, put \(M_j=\lfloor\sqrt{2^{j+1}}\rfloor\). Reserve the square integer box \([-M_j,M_j]^2\) for the coordinates of \(w\). It contains \(O(2^j)\) positions, including every norm in that shell. Set \(W_0=\lfloor\sqrt{X+H}\rfloor-\lfloor\sqrt X\rfloor+4\), a positive integer with \(W\le W_0\le W+5\). For each box position allocate
\[
                  J_j=3+\lceil W_0/2^j\rceil
\]
candidate progression indices, starting at the first allowed integer position in the row's interval. The length estimate (3) from the field count makes this a uniform cap on the number of positions for all allowed \(w\), for large \(X\). The cap also works in the third row, whose square-root interval length is half the other rows'.

Choose one uniform integer below the sum of these integer capacities for the three rows and all their shells. Decode it into row, shell, coordinate pair and progression index. This requires only \(O(\log X)\) capacities. Reject a coordinate pair that is not primitive of the specified odd norm range, and reject a padded progression index. Each admissible row-labelled pair \((x,v)\) has exactly four slots by the preceding multiplicity. Conditional on acceptance it therefore has exact uniform mass in \(\Omega_X\). The number of allocated slots is
\[
                  O(W\log U+U)=O(W\log X),
\]
since \(W/U\to\infty\) in the given width range. One trial uses polynomial written work, including the generation of an exact uniform integer by fair bits.

For completeness the raw count follows from (3) in the field-count proof by omitting the squarefree sieve. The unrestricted split-prime-power weights \(g_0(v)=2^{\omega(v)}\), set to zero off the split-prime denominators, have Dirichlet series
\[
       \sum_{v\ge1}\frac{g_0(v)}{v^s}
            =\frac{\zeta(s)L(s,\chi_4)}{(1+2^{-s})\zeta(2s)}.
\]
The same hyperbola and absolutely convergent convolution argument gives \(\sum_{v\le U}g_0(v)/v=(1/\pi)\log U+O(1)\). The leading coefficient is \(L(1,\chi_4)/((1+1/2)\zeta(2))=1/\pi\). The three row factors are \(W/2,W/2,W/4\) and the integer endpoint errors are \(O(U\log(2U))\), giving
\[
                 |\Omega_X|=\left(\frac{5\alpha}{4\pi}+o(1)\right)W\log X.
\]
This proves positive constant acceptance for the flat proposals.

## Finite screen and exact comparison with the field law

Write \(\mu\) for uniform measure on \(\Omega_X\). Let \(G\) be squarefreeness of the quotient, and let \(E_B\) be success of the finite screen rejecting a quotient divisible by the square of any integer from two through \(B\). This screen can simply test those squares, at cost \(O(B\,\operatorname{poly}(\log X))\). It is equivalent to testing the squares of primes through \(B\), and \(G\subseteq E_B\).

Choose \(\beta\) with \(\alpha+\beta<\gamma-1/2\) and \(1-2\beta<\gamma-1/2\), and set \(Z=\lfloor X^\beta\rfloor\). A bad screened quotient has a prime-square divisor \(q^2\) with \(q>B\). For \(B<q\le Z\), each progression has at most two such root classes modulo \(q^2\). Summing over those primes, the total number of incidences is
\[
            O\left(\frac{W\log X}{B}+UZ\log(2U)\right).
\]
The first term uses \(\sum_{q>B}q^{-2}\ll1/B\) and the raw reciprocal denominator estimate. The second uses at most \(Z\) primes and at most \(O(U\log(2U))\) denominator root classes. The remaining prime-square divisors \(q>Z\) are covered by the earlier large-square-divisor count, which bounds even all integer square-divisor incidences in every row by \(O_\epsilon(XZ^{-2}X^\epsilon\log X)\). The strict exponent margins make these last counting errors, divided by \(|\Omega_X|\), at most \(O(X^{-\delta})\) for some fixed \(\delta>0\). Thus
\[
                    \mu(E_B\setminus G)\ll B^{-1}+X^{-\delta}.
\]

By the field-count theorem, \(\mu(G)\to\pi S_0\kappa>0\). So the screen accepts with probability bounded below. Repeating the entire procedure gives exactly \(\mu(\cdot\mid E_B)\) in the advertised expected work. The identity for nested events is
\[
 d_{\rm TV}\bigl(\mu(\cdot\mid E_B),\mu(\cdot\mid G)\bigr)
 =\frac{\mu(E_B\setminus G)}{\mu(E_B)}.
\]
More explicitly the screened law is a mixture containing the ideal good law with weight \(\mu(G)/\mu(E_B)\). Every good event therefore retains that fraction of its original conditional probability, even when it is rare. As proved in the field count, there is exactly one good record per qualifying distinct field for large \(X\). Passing from a raw record to its candidate discriminant and written unit preserves this comparison and gives (1). The screen supplies a probability guarantee rather than recognition of individual squarefree outcomes.

For \(Q(X)=(\log X)^{1/4}(\log\log X)^{3/4}\), taking \(B=\exp(CQ(X)+O(1))\) with any fixed \(C>0\) fits the power cap for large \(X\). This gives an explicit auxiliary field sampler at quarter-scale cost and with error \(O(\exp(-C Q(X))+X^{-\delta})\). Its law concerns the prescribed field interval and short fundamental units. No comparison to the factoring source's matching and saved-root event is proved here.
