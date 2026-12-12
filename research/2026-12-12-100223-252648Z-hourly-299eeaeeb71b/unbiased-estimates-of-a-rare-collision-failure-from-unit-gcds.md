# Unbiased estimates of a rare collision failure from unit gcds

An exact collision bit can be inexpensive to generate and still have a small probability of showing a failure. For the equal-target quadratic experiment, one uniform ring unit gives a nonnegative unbiased estimate of the **failure probability itself** on every odd input. On a balanced semiprime the estimate has relative variance of order \(\sqrt n\) at the canonical count. Using a control value computed from \(\sqrt n\), one can achieve bounded relative variance for prime gaps up to \(n^{9/20}\) with polynomial work per estimate. Resolving the smaller, factor-sensitive correction has a separate sampling cost.

Let \(L=\lceil\log_2(2n)\rceil\) and \(L\le h\le C L\), with fixed \(C\ge1\). With one common uniform unit parent \(U\), independently draw \(h\) monic quadratics and prescribe two unit readings \((1,1)\) for each at \(U,U^2\). Unit evaluations use independent uniform unit-square multipliers locally, and nonunits use fresh uniform unit fills. The event of interest is that the first quadratic's difference fails to vanish at one or more native primes. Its conditional probability satisfies
\[
 F=1-\prod_{p\mid n}(1-e_p),\qquad e_p=\frac{a_p}{u_p^h+p-2},\qquad
 a_p=(p-2)(1-1/p)^2,\quad u_p=2-1/p.                      \tag{1}
\]
Only distinct primes enter this product, including at nonsquarefree inputs. The estimators below use fresh public random units or independently chosen arithmetic search intervals. The prior local formula, the source's direct Bernoulli gate, and an earlier use of size-weighted divisor tickets are available separately. [Equal-target failure law](https://github.com/sashakolpakov/wimmelbilder/blob/5e622e1a6dcd281feaa1aafea4d311f3be5a2502/research/2026-12-12-094723-485049Z-hourly-42854393e0c4/recovering-every-native-prime-from-equal-target-collision-probabilities.md) · [Prime-size proposals for divisor laws](https://github.com/sashakolpakov/wimmelbilder/blob/36870eab39d738d7896ddc854b207df0f7d289d4/research/2026-12-09/sampling-product-congruences-by-prime-size.md)

## An estimator on every odd modulus

Draw a Haar unit \(V\bmod n\), compute \(J=\gcd(V-1,n)\), and trial-factor \(J\). For each distinct prime in \(J\) evaluate its rational \(e_p\). Return
\[
                         Z=1-\prod_{p\mid J}(1-(p-1)e_p).       \tag{2}
\]
Haar units can be drawn by gcd rejection, with expected polynomial bit work. The flags \(p\mid J\) are independent by CRT, with probabilities \(1/(p-1)\) even when \(n\) has prime-power factors. Trial division needs at most a constant plus the sum of the distinct primes present in \(J\), up to polynomial bit charges for multiplicities and each division. Its expected charge in candidate positions is \(O(1+\sum_{p\mid n}p/(p-1))\). Formula (2) therefore has polynomial expected bit cost, including rational output size. Independence gives both exact moments:
\[
 \mathbb EZ=F,\qquad
 \operatorname{Var}(Z)
   =\prod_{p\mid n}\big[(1-e_p)^2+(p-2)e_p^2\big]-(1-F)^2.     \tag{3}
\]

The estimate is always nonnegative. For \(p\le\sqrt n\), \(u_p^h\ge p^2\). For \(p=3,5\) it suffices to test \(h=5,6\) respectively. For \(p\ge7\), one has \(1+2\log_2 p\le p\). Raise \(u_p\) to \(1+2\log_2 p\) and use \((1-1/(2p))^{1+2\log_2 p}\ge1/2\). It follows that \((p-1)e_p\le1\) at these primes. At most one larger prime could give a negative factor in the product in (2). If it does, the return value is at least one; otherwise the product lies in \([0,1]\). Large numerical values occur in the estimator even though the quantity estimated is a probability.

When \(n=pq\) for distinct primes \(p,q\asymp X=\sqrt n\), (1) gives \(e_p=2^{-h}(p+O_C(h+1))\), uniformly for a fixed balance ratio, and likewise for \(q\). Substitution in (3) gives
\[
  \frac{\operatorname{Var}Z}{F^2}
      =(1+o(1))\frac{p^3+q^3}{(p+q)^2}=\Theta(X).
\]
A raw failure indicator has relative variance \(F^{-1}-1=\Theta(2^h/X)\). At \(h=L\) these are the same order. At larger counts (2) removes the dependence on inverse failure frequency from this relative-variance order.

## Using the unknown gap through a public control value

Continue with \(n=pq\), \(p<q\le Bp\), with a fixed public balance bound \(B\). Set \(G=q-p\) and \(X=\sqrt n\). Evaluate the formula for \(e_p\) also at a positive real argument \(x>2\), denoting it by \(e(x)\). The control
\[
                    F_0=1-(1-e(X))^2
\]
is computable by exact arithmetic in \(\mathbb Q(\sqrt n)\), choosing the positive real embedding. Since \(h=O(L)\), all numerators and denominators have polynomial bit length.

Uniformly for all sufficiently large balanced inputs,
\[
       F\asymp 2^{-h}X,\qquad 0\le F-F_0\asymp 2^{-h}G^2/X.     \tag{4}
\]
Here and below the constants may depend on \(B,C\). To see the second estimate, write \(p=Xe^{-t},q=Xe^t\). Put \(r=2^{-h}\), \(D=x\,d/dx\), \(\beta=(1-1/(2x))^{-1}\), and \(f(x)=2^h e(x)=a(x)\beta^h/[1+r(x-2)\beta^h]\). For \(x\asymp X\),
\[
                    f(x)=x+h/2-4-r x^2+O_{B,C}((h+1)^2/X).
\]
The same remainder bound holds after either of the first two \(D\)-derivatives of the error. In detail, \(\log\beta=1/(2x)+O(x^{-2})\) with those derivative bounds. Thus \(\beta^h=1+h/(2x)+O((h+1)^2/x^2)\) with the same two differentiated remainders. Multiply by \(a(x)=x-4+5/x-2/x^2\), and expand the denominator inverse to first order in \(r(x-2)\beta^h=O(1/X)\). The remaining quadratic denominator term and each of its first two differentiated contributions are \(O(1/X)\) after multiplication by the numerator. Replacing \(r\,a(x)(x-2)\beta^{2h}\) by \(rx^2\) costs \(O((h+1)/X)\) through the same two derivatives.

The scaled failure \(S(t)=f(Xe^{-t})+f(Xe^t)-r f(Xe^{-t})f(Xe^t)\) is even and has \(S''(t)=2X\cosh t+O_{B,C}(1+(h+1)^2/X)\). The second derivative of the product term is \(O(1)\) since \(rX^2\le1\). Integrate from zero and use \(G=2X\sinh t\) with \(t\) bounded to obtain (4). Bounded small inputs can be factored directly when using a nonnegative controlled estimator. Equation (4) also prices the deterministic approximation \(F_0\) itself: its relative error is \(O_{B,C}(G^2/X^2)\), which is already \(O(X^{-1/5})\) for \(G=O(X^{9/10})\). The random correction gives exact unbiasedness while retaining finite relative variance.

Suppose a public random test reveals the two bases on an event of probability \(\pi>0\), and \(\pi\) can be evaluated once they are revealed. Return \(F_0\) when the test misses and \(F_0+(F-F_0)/\pi\) on a hit. Its expectation is \(F\) and its variance is exactly
\[
                         (F-F_0)^2(\pi^{-1}-1).                 \tag{5}
\]
This is the minimum variance for unbiased estimates with this particular fixed return on every miss: the conditional mean on a hit is forced, and a deterministic return there incurs no further conditional variance. The estimator is nonnegative by (4). For \(J\) in the first section, trial-factoring it on every nonempty event reveals both bases. This gives \(\pi=1-(1-1/(p-1))(1-1/(q-1))\asymp1/X\). Thus the controlled relative variance is \(\Theta(G^4/X^3)\), bounded through \(G=O(X^{3/4})\).

## Proposals with a larger chance of identifying a factor

A written even exponent \(E\) can boost the unit test if a predecessor shares a large factor with \(E\). Compute \(\gcd(V^E-1,n)\). A proper divisor is a hit; on gcd one, return a miss. On gcd \(n\), start at \(V^{E/2^{v_2(E)}}\) and square through the ordinary Miller ladder, taking gcds of each value minus one. Here every path uses only polynomial arithmetic in \(L+\operatorname{bitlen}E\).

For \(i=p,q\) put \(d_i=(E,i-1)\), \(\rho_i=d_i/(i-1)\), and \(t_i=v_2(d_i)\ge1\). Given that both local \(E\)th powers equal one, the two unit coordinates are independent and uniform in the cyclic subgroups of respective sizes \(d_i\). The orders of their two-primary parts are \(2^j\) with probabilities \(\ell_i(0)=2^{-t_i}\), \(\ell_i(j)=2^{j-1-t_i}\) for \(1\le j\le t_i\), and zero at other indices. The ladder hits precisely when the two heights differ. Consequently
\[
 \pi=\rho_p+\rho_q-\rho_p\rho_q
             \left(1+\sum_{j\ge0}\ell_p(j)\ell_q(j)\right)
 \ \ge\ \tfrac12(\rho_p+\rho_q-\rho_p\rho_q).
\]
Each height distribution has maximum atom at most \(1/2\). Once a divisor is identified, all terms in \(\pi\) are elementary gcds and finite dyadic probabilities. This supplies (5) without assuming a predecessor factorization. A substantial probability gain from this method is also a gain for the underlying direct factor test.

A different proposal uses only the balance bound, without sampling any group order. Let \(s=\lfloor X\rfloor\), \(y=\max(2,\lfloor s/B\rfloor)\), \(j_0=\lfloor\log_2 y\rfloor\), and \(W=2^{\lfloor j_0^2/L\rfloor}\asymp_B\sqrt X\). For each dyadic shell of integer distances \(s-x\) in \([2^j,2^{j+1}-1]\) meeting \([0,s-y]\), partition the **full** shell into \(A_j=\lceil 2^j/W\rceil\) consecutive blocks with at most \(W\) candidates. Choose one block uniformly per shell. Intersect its integer operands with \([y,s]\), subdivide at dyadic operand-band boundaries, and list all divisors of \(n\) there. Test the distance zero separately. In the required interval a genuine divisor can only be \(p\). Even the last shell retains all its virtual blocks in the original ticket count, so clipping cannot give the last part an artificially high probability.

The linear divisor-window theorem lists all divisors in such a block by a deterministic polynomial-size lattice calculation and integer root extraction. In operand band \(2^a\le x<2^{a+1}\) the available width is at least \(2^{\lfloor a^2/L\rfloor}\), and \(a\ge j_0\). There are \(O(L)\) shell choices, all with polynomial processing cost even on a hit. [Divisor windows at a specified position, §2](https://github.com/sashakolpakov/wimmelbilder/blob/ca1ab9bc1e50118834ecbbbd59ea9b44141c8802/research/2026-12-09/semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md)

If \(s-p>0\) belongs to shell \(j\), its exact \(\pi\) is \(1/A_j\); at distance zero it is one. For \(G\gg\sqrt X\), \(s-p\asymp_B G\) and \(\pi\asymp_B\sqrt X/G\). For uniformly bounded \(G/\sqrt X\), \(\pi\) is bounded below. This gives a nonnegative unbiased estimator with relative variance
\[
              O_{B,C}(G^5/X^{9/2})\quad\text{for }G\gg\sqrt X
\]
and bounded relative variance for every \(G=O(X^{9/10})\), as claimed. Independent repetitions give constant relative accuracy in expected polynomial work on this range. Near the transition, the exact expression is (5); if the correct shell has one block the correction is acquired exactly.

At the canonical count \(2^h\asymp n\), (4) shows \(F-F_0\gg 1/n\) when \(G/\sqrt X\to\infty\), in the sense that their ratio tends to infinity. The empirical mean on all misses is exactly \(F_0\). To meet any fixed \(O(1/n)\) absolute tolerance with constant probability in this regime, independent use of a test of hit probability \(\pi\) therefore takes \(\Omega(1/\pi)\) trials. This applies to the one-parent and the addressed-block estimators just described. The latter cost matches the order of the number of consecutive divisor blocks between \(p\) and \(\sqrt n\). The statement concerns these particular sample means and their miss value. It leaves open other ways to evaluate the canonical scalar itself.

The exact finite checks compare (2) and (3) with every unit in 22 modulus/count cases. At \(n=303,\ h=10\), the largest nonnegative estimate was \(9.0411\ldots\). The boosted formula agreed on all 2,424 unit proposals across 30 modulus/exponent pairs. Twelve numerical controls, evaluated with 90 decimal digits, gave \(2^h(F-F_0)X/G^2\) between 0.247 and 0.251 on the six selected balanced inputs. These numerical controls illustrate the convexity estimate; its proof is the differentiated expansion above.
