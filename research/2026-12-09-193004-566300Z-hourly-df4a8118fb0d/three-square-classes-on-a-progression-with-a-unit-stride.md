# Three square classes on a progression with a unit stride

Let \(U=(\mathbb Z/M)^\times\), \(H=U^2\), and suppose every prime dividing the odd modulus \(M>1\) is at least 11. Given three units \(a,b,c\), we can sample a uniform residue \(y\) for which \(y,y+1,y+2\) are units and
\[
                (y/a)H=((y+1)/b)H=((y+2)/c)H .
\]
The algorithm takes polynomial expected bit work in \(\log M\). It uses the binary conic sampler on the original unfactored modulus. The common coset is an unspecified element of \(U/H\).

There is also an exact sampler for a physical progression \((x,x+d,x+2d)\) with unit stride \(d\), weighted by \(\mu_0(x)\mu_1(x+d)\mu_2(x+2d)\), given ordinary independent samplers for three square-invariant laws on \(U\). Here and below a product law is normalized over the stated domain. The expected sampler-call count and additional bit work are polynomial in \(\log M\), even when the local signs within each input word are correlated. For the raw quadratic value law, we include nonunit sites and small primes below.

## Two relative classes from a conic

Use the change of variable \(h=y/(y+2)\). At every admissible word it has inverse and consecutive sites
\[
 y=\frac{2h}{1-h},\qquad y+1=\frac{1+h}{1-h},\qquad y+2=\frac{2}{1-h}.
\]
Thus the domain consists of words \(h\) with \(h,h+1,1-h\) units. The class conditions are exactly \(h\in(a/c)H\) and \(h+1\in(2b/c)H\). The uniform two-class address sampler for \(h,h+1\) solves one binary unit-norm congruence. On its output reject unless \(1-h\) is a unit. The displayed bijection takes an accepted address to the uniform desired \(y\). [Uniform adjacent addresses and their conic sampler](adjacent-unit-classes-on-one-fixed-quadratic-value-law.md)

For the work bound let \(s=\chi_p(a/c)\), \(t=\chi_p(2b/c)\), where \(\chi_p\) is the quadratic character, extended by zero. Modulo \(p\) the number \(C_p\) of addresses before excluding \(h=1\) satisfies \(4C_p=p-2-s\chi_p(-1)-t-st\). This follows by summing \((1+s\chi_p(h))(1+t\chi_p(h+1))\) off \(0,-1\). The final number of addresses is
\[
 C'_p=C_p-\mathbf1_{\{s=1,\ t=\chi_p(2)\}},\qquad
                      p-9\le4C'_p\le4C_p\le p+1 .
\]
There are \(p^{e-1} C'_p\) valid addresses modulo \(p^e\). All higher digits lift freely. Writing \(r=\omega(M)\), the global retention is at least
\[
      \prod_{p\mid M}\frac{p-9}{p+1}
          \ \ge\prod_{i=1}^r\frac{i}{i+5}
          =\binom{r+5}{5}^{-1},
\]
since the \(i\)-th prime divisor is at least \(2i+9\).

For a uniform ordered progression in the three absolute classes \(aH,bH,cH\), independently draw \(z\) uniformly in \(cH\) by multiplying \(c\) by a fresh uniform unit square. Set \(x=hz\) and \(d=(1-h)z/2\). These give \(x+d=(1+h)z/2\) and \(x+2d=z\). The inverse reads \(z=x+2d\) and \(h=x/z\), so the whole progression, including the stride, is exactly uniform in the prescribed classes.

## Drawing the input classes at their correct weights

Take independent \(a,b,c\) from the three unit laws. Accept these class representatives with probability \(\prod_{p\mid M}4C'_p/(p+1)\). Each \(C'_p\) depends on the three representatives only through their local signs. The acceptance is at least \(\binom{r+5}{5}^{-1}\). To implement it without the factor list, handle primes through 24 by trial division. For larger primes take 24 independent uniform residues modulo \(M\) and factor only their gcds with \(M\) by trial division of the shrinking remainder. The expected sum of the prime divisors of one gcd is \(\sum_{p\mid M}p/p=r\), enough to pay the loop up to its largest prime, with polynomial bit overhead. The probability of seeing a given \(p\) in the pool is
\[
   \pi_p=1-(1-1/p)^{24}\ \ge\frac{24}{p+24}\ \ge\frac{10}{p+1}.
\]
Candidates are independent across bases. At a seen prime reject the proposed class tuple with probability \((1-4C'_p/(p+1))/\pi_p\); take all the local rejection coins independently. All these computations use rational probabilities and Legendre symbols at known primes.

Every \(H\)-coset has the same size. The proposal mass on a particular tuple of classes is therefore \(|H|^3\mu_0(a)\mu_1(b)\mu_2(c)\). The number of matching physical pairs \((x,d)\) is \(|H|\prod_{p^e\parallel M} p^{e-1}C'_p\), by the independent choices of \(z,h\). The acceptance multiplies by a constant times this count. Drawing a uniform such pair on acceptance gives the claimed physical weights. Retries at both stages have polynomial expected cost.

If only \(y=x/d\) is returned, its law on unit triples at fixed consecutive positions is proportional to
\[
             \sum_{d\in U}\mu_0(dy)\mu_1(d(y+1))\mu_2(d(y+2)).
\]
This follows by the bijection \((x,d)\leftrightarrow(y,d)\). In particular this algorithm implements the average over a *single shared* multiplier, with its value available as part of the physical draw. Prescribing stride \(1\) would require assigning the absolute class of \(y+2\) as well.

## The raw law on every odd modulus

For odd \(n>1\), including prime powers, suppose an ordinary sampler is supplied for the physical residue law \(\mu(w)=n^{-1}\prod_{p\mid n} f_p(w)\), with \(f_p(w)=1+\chi_p(w)/2\). We take three independent copies. The following extension gives the entire unit-stride progression law, including positions divisible by primes of \(n\), with expected polynomial overhead. Reduction modulo each base gives independent local factors, and the higher digits are conditionally uniform.

Write \(y=x/d\). At a given base \(p\), average \(\prod_{j=0}^2 f_p(d(y+j))\) over the uniform unit \(d\). Each odd power of \(\chi_p(d)\) averages to zero, giving the local marginal weight
\[
 G_p(y)=1+\tfrac14\!\sum_{0\le i<j\le2}\chi_p((y+i)(y+j)),\qquad
             \sum_{y\bmod p}G_p(y)=p-\tfrac34 .
\]
The three roots \(0,-1,-2\) are distinct for every odd prime, and the sum of each pair character is \(-1\). Thus the fixed-stride address \(y\) has the product of the normalized local \(G_p\) laws. In particular \(G_p(-j)\) lies between \(3/4\) and \(5/4\).

Strip primes through 24. At each, directly sample \((y,d)\bmod p\) from its weights with \(d\ne0\), then choose independent uniform lifts to \(p^e\). At each remaining prime select an exceptional site with probability
\[
             \frac{G_p(0)+G_p(-1)+G_p(-2)}{p-3/4}\ \le \frac4p.
\]
The same 24 gcd tickets independently supply these events by thinning. For each marked prime choose the residue \(-j\) in proportion to \(G_p(-j)\). Conditional on \(y=-j\bmod p\), choose the sign of \(d\) with probabilities proportional to \(\prod_{\ell=0}^2(1+\chi_p(d)\chi_p(\ell-j)/2)\) for its two possible signs. Both signs have the same number of representatives. A uniform unit of the chosen sign is obtained by local rejection. Lift \(y,d\) independently and uniformly to \(p^e\).

By division, remove from \(n\) the complete powers of all stripped and marked primes. On the remaining modulus \(V>1\), the three sites must be units. Independent projections of fresh \(\mu\)-draws, rejected when nonunit modulo \(V\), give the three unit priors there. The rejection sampler retains a draw with probability \(\phi(V)/V\ge 1/(1+\log_2 n)\), since the local zero mass is \(1/p\). The preceding unit progression sampler therefore generates precisely the remaining conditional law in polynomial expected work. For \(V=1\) no remaining coordinates are needed. CRT assembles \(y,d\) and hence all physical sites on the original ring. The construction requires an ordinary raw sampler as input. It supplies both the unit-stride progression and its shared-multiplier average at consecutive positions without a prime count or prescribed local signs.
