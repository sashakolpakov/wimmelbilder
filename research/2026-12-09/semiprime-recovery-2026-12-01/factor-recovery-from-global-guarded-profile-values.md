# Factor recovery from global values of the guarded profile menu

The explicit dyadic profile menu has a stronger scalar receiver than its earlier prefix-sampling interface. A factor-two approximation to each of its \(O(L)\) **global** positive masked sums suffices to recover a proper divisor with only \(O(L)\) tested integer candidates. No prefix sums or samples are requested. This is a conditional reduction: the required all-class guarded global values have not been acquired at the general target cost. The [published menu and visibility proof](explicit-visible-profiles-on-a-dyadic-product-guard.md), SHA256 beginning \(40b3e475\), remains unchanged.

## Input and the exact scalar interface

Handle even inputs, inputs below \(64\), perfect squares, and primes by the usual polynomial-bit operations and direct tests. It remains to split an odd nonsquare composite \(N\ge64\). Define
\[
 L=\operatorname{bitlen}N,\qquad M=2^{L-1},\qquad
 E=64N(L+3),\qquad N/2<M<N.
\]
All these integers have \(O(L+\log L)\) binary length. Use the same domain at every node,
\[
 \Omega_M=\{(x,y)\in\mathbb Z^2:2\le x<y<N,\ x,y\ {\rm odd},
                 \ xy\ge N,\ xy\equiv N\pmod M\},
\]
and the \(2L+1\) parameters
\[
                  \delta=2^i,\qquad i=2-L,\ldots,L+2.          \tag{1}
\]
For \(d=y-x\), put
\[
 f_\delta(x,y)=\left(\frac{d}{4xy+\delta d^2}\right)^E,\qquad
 S_\delta=\sum_{w\in\Omega_M}f_\delta(w)^2,\qquad
 A_\delta=(16N\delta)^{-E}.                                    \tag{2}
\]
The source is required to return a positive scientific-number output \(\widetilde S_\delta\) with
\[
                       S_\delta/2\le\widetilde S_\delta
                                      \le2S_\delta.           \tag{3}
\]
A rational mantissa in \([1,2)\) and a signed integer binary exponent suffice. The expanded numerator or denominator of \(S_\delta\), \(A_\delta\), or the output value is not requested. Every call, preprocessing step and output bit is charged. The interface concerns the actual same-word product guard over all its residue classes, not a single selected inverse class or an unmasked additive reading.

Every remaining input has at least one proper ordered true pair, so each \(S_\delta>0\). Invalid scientific outputs need not be tolerated by this contract. A deterministic source yields a deterministic reduction. An always-correct Las Vegas source with an expected work bound yields the corresponding expected work bound. Merely probabilistically correct readings require a separate failure analysis.

## One good node encodes the distance to a true ratio

For any word write \(n=xy\), and set \(\alpha=4n/d^2\). The exact identity is
\[
 \frac{f_\delta(x,y)^2}{A_\delta}
       =\left(\frac Nn\right)^E
          \operatorname{sech}^{2E}
             \left(\frac{\log\alpha-\log\delta}{2}\right).       \tag{4}
\]
For a true pair \(n=N\), one has \(4/N<\alpha\le4N\). A nearest dyadic parameter in (1) is therefore within \((\log2)/2\) in logarithm. At such a node let
\[
 u_*=\min_{\substack{w\in\Omega_M\\xy=N}}
             |\log\alpha(w)-\log\delta|,
 \qquad w_*=\operatorname{sech}^{2E}(u_*/2).
\]
Thus \(0\le u_*\le(\log2)/2\), and the largest single true squared weight is exactly \(A_\delta w_*\). The minimizing true pair need not be the pair initially used to select the good node.

Let \(\kappa=\cosh^2(\log2/4)=(4+3\sqrt2)/8<25/24\). Every false admitted word has \(n\ge N+M>3N/2\). Its squared weight is at most \(A_\delta(2/3)^E\), and there are fewer than \(N^2\) words. Since \(w_*\ge\kappa^{-E}\),
\[
 \frac{\text{total false squared weight}}{A_\delta w_*}
 \le N^2(2\kappa/3)^E
 <2^{2L-E/2}<\frac12.                                         \tag{5}
\]
Here \(2\kappa/3<25/36<2^{-1/2}\), and the chosen \(E\) exceeds \(4L+2\). There are fewer than \(N\) proper ordered true words. Consequently
\[
 S_\delta=A_\delta w_*R_\delta,\qquad
                         1\le R_\delta\le N+1.                \tag{6}
\]
This estimate uses the largest true weight, rather than only the total true mass. It holds at every good node defined above; the algorithm does not have to identify one in advance.

## Stable inversion with explicit constants

Let
\[
              h(u)=\log\cosh(u/2)\quad(u\ge0).
\]
At each menu node compute a rational \(z_0\) to absolute error at most \(1/(4E)\) from
\[
                   -\frac{\log(\widetilde S_\delta/A_\delta)}
                           {2E}.
\]
Clamp it to \(z=\min(1,\max(0,z_0))\), and define the nonnegative real
\[
                        \widehat u=2\operatorname{arcosh}(e^z).
                                                                    \tag{7}
\]
For the proof, the value in (7) can first be treated exactly; the subsequent center construction is then rounded with a certified error.

At a good node, (3) and (6) imply
\[
 \left|-\frac{\log(\widetilde S_\delta/A_\delta)}{2E}
                  -h(u_*)\right|
 \le\frac{\log(2(N+1))}{2E}.
\]
The true \(h(u_*)\) lies in \([0,1]\), so the clamp cannot increase its error. Since \(\log(2(N+1))\le(L+1)\log2\), the additional log-evaluation error is safely covered by
\[
          |z-h(u_*)|\le\varepsilon,\qquad
                        \varepsilon=(L+3)/E.                 \tag{8}
\]
On the entire interval where \(0\le h(u)\le1\),
\[
              h''(u)=\tfrac14\operatorname{sech}^2(u/2)
                     \ge\frac1{4e^2}>\frac1{32}.
\]
Because \(h'(0)=0\), integrating this inequality shows, for any nonnegative \(u,v\) in that interval,
\[
             |h(u)-h(v)|\ge |u-v|^2/64.
\]
Both \(u_*\) and \(\widehat u\) are in it. Therefore
\[
                         |\widehat u-u_*|\le8\sqrt\varepsilon.
                                                                    \tag{9}
\]
The square-root estimate is needed at \(u_*=0\); an inverse derivative bound there would be invalid.

Construct two candidate ratios
\[
                   \widehat\alpha_\pm=\delta e^{\pm\widehat u}.
\]
One sign is within \(8\sqrt\varepsilon\) in log ratio of a true pair attaining \(u_*\). The smaller coordinate on the continuous hyperbola \(xy=N\) at ratio \(\alpha=4N/(y-x)^2\) is
\[
 x(\alpha)=\frac{\sqrt N\,\sqrt\alpha}{\sqrt{1+\alpha}+1}.
                                                                    \tag{10}
\]
If \(v=\log\alpha\), differentiation gives
\[
 \frac{dx}{dv}=\frac{\lambda}{2},\qquad
       \lambda=\frac{x(y-x)}{x+y}\le x\le\sqrt N.
\]
This is a global bound for all \(\alpha>0\), including very unbalanced pairs and the near-diagonal limit. From (9), one of the two centers is within
\[
              4\sqrt{N\varepsilon}
                =4\sqrt{\frac{N(L+3)}{64N(L+3)}}=\frac12        \tag{11}
\]
of a true integer smaller operand.

Compute each center in (10) with absolute error at most \(1/4\), yielding a rational \(c_\pm\). For each sign test the five integers
\[
       \lfloor c_\pm\rfloor-2,\ \lfloor c_\pm\rfloor-1,\
       \lfloor c_\pm\rfloor,\ \lfloor c_\pm\rfloor+1,\
       \lfloor c_\pm\rfloor+2.
\]
Reject integers outside \(2\le x<N\), and verify proper divisibility by ordinary exact division. At a good node the true smaller operand is within \(3/4\) of one computed center, so it is in this tested list. The other nodes need not satisfy (8): their clamped \(z\) still gives two bounded finite centers, and every reported divisor is verified. Thus bad nodes affect neither completeness nor soundness.

## Binary precision and the complete invoice

For the chosen \(E\), \(\log_2 E=O(L+\log L)\). All raw values \(x,y,\delta\) in (1)–(2) have \(O(L)\)-bit rational descriptions, and every positive factor \(d/(4xy+\delta d^2)\) has a logarithm of magnitude \(O(L)\). Thus \(|\log S_\delta|=O(EL+L)\), and the signed scientific exponent of a factor-two output has polynomial binary length. The requested source work must include acquiring that output; its short encoding is not a way to compute it.

To obtain \(z_0\), it suffices to compute
\[
 \log\widetilde S_\delta-\log A_\delta
   =\log(\text{mantissa})+
      (\text{binary exponent})\log2+E\log(16N\delta)
\]
to absolute error at most \(1/2\), then divide by \(2E\). Multiplication by the large binary exponent and by \(E\) requires \(O(L+\log E)\) guard bits. This remains polynomial bit work; no expanded binary-power rational is formed. Computing logarithms of the given rational mantissa also charges its written length.

The clamp makes \(0\le z\le1\). A stable formula for the two centers uses
\[
 a=e^z+\sqrt{e^{2z}-1},\qquad
          \widehat\alpha_+=\delta a^2,\quad
          \widehat\alpha_-=\delta/a^2,
\]
followed by the positive expression (10). One may use \(\operatorname{expm1}(2z)\) or certified series for the subtraction at \(z=0\). On \([0,1]\), square root has its usual one-half Hölder bound; computing the bounded exponential arguments to \(O(L)\) additional fractional bits, with a sufficiently large fixed constant, therefore suffices to get each physical center within \(1/4\). The formula (10) avoids subtracting two large nearly equal square roots. All elementary-function evaluations can be performed with certified rational intervals in polynomial bit work. The exact cases \(z=0\) and the clamp endpoints cause no singular numerical division.

One splitting call uses \(2L+1\) global source calls and at most \(10(2L+1)\) exact candidate tests, plus polynomial-bit preprocessing and arithmetic. More precisely its cost is the sum of the actual costs for the parameters (1), including outputs and failures charged by the source contract, plus a polynomial in \(L\) and those output lengths. No small-root lattice receiver, coordinate prefix query, normalization of child masses, or sampling operation is used.

Recursive verified splitting, primality testing, and square handling give the complete prime factorization with a polynomial additional factor in \(L\): there are at most \(L\) prime factors counted with multiplicity and hence polynomially many recursive nodes and menu calls. If the requested global-value supplier had uniform deterministic (respectively Las Vegas expected) cost \(\exp(O(Q_L))\), where \(Q_L=L^{1/4}(\log(L+2))^{3/4}\), this reduction would preserve that cost up to polynomial factors. This statement is conditional on the actual supplier.

The [near-endpoint guarded cardinal source](relative-guarded-cardinal-grams-near-the-endpoint.md) covers only \(\delta\le1/N\), and the present menu cannot be confined to that strip. The [unmasked cardinal source](../cardinal-coordinates-for-grams-of-cauchy-product-profiles.md) gives masked additive accuracy on its unmasked Gram scale, which need not imply (3). The new receiver removes the earlier requirement for prefix sums, but does not price the missing global all-class contraction itself. The published visibility note and all existing source contracts retain their stated scopes.

