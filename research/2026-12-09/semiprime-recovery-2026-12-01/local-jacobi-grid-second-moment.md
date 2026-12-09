# The factor-sum Fourier coefficient of shifted Jacobi readings

Choose distinct primes \(p,q\) uniformly from \((x,2x]\), with \(x\) a positive integer tending to infinity. Write \(N=pq\) and \(s=p+q\). For the two [labelled grid words measured previously](weak-labelled-readings-on-many-rational-grids.md#two-actual-readings), the normalized Fourier coefficient satisfies
\[
  \mathbb E_{p,q}\,|\widehat Z_B(1+s)|^2\ll 1/B
\]
uniformly for odd primes \(B=x^{o(1)}\). The bound extends to bounded nonlinear functions of the local readings described below. Only an \(O(1/\log x)\) fraction of this ensemble meets the earlier sufficient many-grid amplitude threshold.

## The readings and their periods

Use the least residue \(t=j\bmod B\), put \(c=N\bmod B\), \(r_t=tc\bmod B\) in \([0,B)\), and put \(q_t=\lfloor tN/B\rfloor\). Write \(J_N(u)=(u/N)\), including zero values. The first measured word on the \(2B\)-cycle is \((-1)^jJ_N(q_t)\). The second is \((-1)^jJ_N(q_t)J_N(q_t+1)\). Indeed \(Bq_t=tN-r_t\), so their base words are \(J_N(-B)J_N(r_t)\) and \(J_N(-1)J_N(r_t)J_N(B-r_t)\), respectively. The next integer after a given floor is \(q_t+1\). Shifting the numerator gives the separate address \(q_{(t+1)\bmod B}\).

More generally choose up to \(d\) labels \(t_i\bmod B\) and integer offsets \(a_i\) of size at most \(A\) for each \((B,t,c)\). These choices are fixed functions of those three values. One may use \(t_i=(t+u_i)\bmod B\), including wraps, or take every \(t_i=t\). With \(v_i=B a_i-r_{t_i}\), the symbol at this address is exactly
\[
  J_N(q_{t_i}+a_i)=J_N(B)J_N(v_i).
\]
Adding \(B\) to an unwrapped numerator adds \(N\) to its floor and preserves its symbol. A zero \(v_i\) supplies zero. At \(t_i=0\) the formula gives \(J_N(a_i)\), including \(a_i=0\). Form the base word \(f(t)\) by applying any specified real or complex function of the symbols and \((B,t,c)\) with modulus at most one. For example, the indicator that all three offsets \(0,1,2\) give \(+1\) is allowed. The class includes bounded functions of \((B,t,c)\) alone, such as normalized exponential sums.

For odd integer variables \(n,m>1\) extend the word by \(N=nm\) and multiplicativity in the denominator. At fixed unit \(c\), one label is periodic in each variable with a period dividing \(8B\prod_{i:v_i\ne0}|v_i|\). This follows from quadratic reciprocity and its supplementary laws, including the test for a common prime divisor. For two labels at that \(c\) a common period is bounded by
\[
 M_0=8B[B(1+A)]^{2d}.
\]
We require \(M_0=x^{o(1)}\) uniformly, as holds for fixed \(d\), \(B=x^{o(1)}\), and \(1+A=x^{o(1)}\). A smaller explicit bound for each pair of periods also suffices. For \(Z_B(j)=(-1)^j f(j\bmod B)\), the coefficient at the odd frequency \(1+n+m\) equals the normalized \(B\)-point coefficient of \(f\) at \(k=(1+n+m-B)/2\bmod B\). This frequency runs over all classes as the factor sum runs over \(\mathbb F_B\).

## Uniform residues with a nonnegative sieve weight

Let \(z=\lfloor x^{1/25}\rfloor\). Use independent, uniform residue vectors \(n,m\) modulo a common multiple of \(8B\), the integers through \(z\), and every local period above. This finite probability space enters only the proof. Define
\[
 G=\sum_{r\le z}\frac{\mu(r)^2}{\varphi(r)},\quad
 y_r=\frac{\mu(r)}{G\varphi(r)},\quad
 \lambda_d=d\sum_{t\le z/d}\mu(t)y_{dt},\qquad
 W(n)=\left(\sum_{d\le z,\ d\mid n}\lambda_d\right)^2 .
\]
Here \(G\gg\log z\). Indeed at least \((1-\sum_{k\ge2} k^{-2})u\) integers up to a positive integer \(u\) are squarefree, and partial summation bounds their harmonic sum below. We have \(\lambda_1=1\), \(|\lambda_d|\le z\), and \(W(p)=1\) for primes \(p>z\). Möbius inversion gives \(\sum_{d\le z:\,r\mid d}\lambda_d/d=y_r\). Since \(\gcd(d,e)=\sum_{r\mid d,e}\varphi(r)\), the exact mean of the squared sieve weight is
\[
 \mathbb E W(n)=\sum_{d,e\le z}\frac{\lambda_d\lambda_e}{\operatorname{lcm}(d,e)}
              =\sum_{r\le z}\varphi(r)y_r^2=1/G .
\]

Restrict to odd \(n,m\) which are units modulo \(B\). Condition on all prime-power components away from \(B\) and on \(nm=c\bmod B\). The weights \(W(n),W(m)\) are fixed since terms testing divisibility by \(B\) vanish and every other divisibility test uses the conditioned components. The entire base word is fixed as well. In fact
\[
  J_{nm}(B)=(B/n)(B/m)=(c/B)(-1)^{((B-1)/2)((nm-1)/2)}
\]
is determined by \(c\) and \(nm\bmod4\). From each nonzero numerator remove its full power of \(B\); all the factors left, including a possible sign, are determined by the components away from \(B\). Thus no coprimality between the allowed offsets and \(B\) is needed.

Under this conditioning \(n\bmod B\) is a uniform unit \(u\) and \(m\bmod B=c/u\). Any target sum \(v=u+c/u\) has at most two preimages because \(u^2-vu+c=0\). Parseval gives \(\sum_k|\widehat f(k)|^2\le1\). If \(V(n,m)\) denotes the squared target amplitude and is set to zero outside the odd-unit event, we obtain
\[
  \mathbb E_{\rm residues}\, W(n)W(m)V(n,m)
     \le \frac{2}{B-1}\mathbb E_{\rm residues}W(n)W(m)
     =\frac{2}{(B-1)G^2}.
\]

## Transfer to actual primes

Take \(n,m\) independently uniform in the integer interval \((x,2x]\). Expand the two sieve squares, then expand the Fourier power as the average of \(B^2\) terms indexed by \(t,t'\). Fix \(n\bmod B,m\bmod B\), specifying the product \(c\), the target frequency, and the period of these two labels. The resulting bounded test is a function of the two variables modulo some \(M\le M_0\). The four sieve divisors impose \(\operatorname{lcm}(d,e)\mid n\) and \(\operatorname{lcm}(d',e')\mid m\).

For a single class modulo \(M\) with \(l\mid n\), incompatible conditions have probability zero in both models. A compatible pair of conditions selects one class modulo \(\operatorname{lcm}(M,l)\); its interval probability differs from the uniform-residue probability by at most \(1/x\). For two independent integers the absolute error per pair of classes is at most \(2/x\). Sum over at most \(M_0^2\) class pairs and \(B^2\) choices of the original classes modulo \(B\). The sum of absolute products of four sieve coefficients is at most \(z^8\). Averaging over \(t,t'\) gives an error at most \(2B^2 M_0^2 z^8/x=x^{-17/25+o(1)}\). Only the period of a pair of labels enters this comparison.

Restricting the nonnegative weighted sum to distinct primes only decreases it; on those pairs the weights equal one. Dividing by the probability of two distinct primes, which is \(\gg1/(\log x)^2\) by the ordinary prime number theorem, proves
\[
 \mathbb E_{p,q\ {\rm distinct\ primes}} V(p,q)
  \ll \frac{(\log x)^2}{(B-1)G^2}+x^{-17/25+o(1)}\ll\frac1B .
\]

## Consequence for the many-grid score

For \(S_Y=\sum_{Y\le B<2Y}\log B\) over primes, let \(A_Y=S_Y^{-1}\sum_B(\log B)|\widehat Z_B(1+s)|\). Weighted Cauchy–Schwarz gives \(A_Y^2\le S_Y^{-1}\sum_B(\log B)V(p,q)\), with each summand evaluated at its own grid. The one-grid bound implies \(\mathbb E A_Y^2\ll1/Y\). For \(Y\to\infty\) the ordinary prime number theorem gives \(S_Y\asymp Y\). Write \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). The estimate also holds at scale \(1/Y_{\min}\) for \(Y_N=\exp(C Q_N)\) with fixed \(C>0\). Indeed \(N\in[x^2,4x^2]\) gives \(Y_{\max}/Y_{\min}=1+o(1)\). Bound the numerator of the weighted square estimate by the sum over the union \([Y_{\min},2Y_{\max}]\) of possible grids and its denominator below by a constant times \(Y_{\min}\). At each grid the masks retain the dependence specified above.

The [soft CRT decoder](weak-labelled-readings-on-many-rational-grids.md) has sufficient threshold \(12\theta_N\) with \(\theta_N^2\asymp(\log x)/Y_N\). Markov's inequality gives \(\Pr(A_{Y_N}\ge12\theta_N)\ll1/\log x\). If a selector can choose among \(R\) admissible alternatives per grid with uniform period bounds, its squared amplitude is at most the sum of their \(R\) squared amplitudes. This gives probability \(O(R/\log x)\), even if the selections use a shared hint or other information about the input. In particular, a binary choice contributes only a constant factor. Sources with other arithmetic dependence, recovery at lower scores, and separate factor exits remain open.
