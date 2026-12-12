# Exact binomial counts under two interfering characters

Alexander Kolpakov — Thanksgiving 2026

Let \(K\sim{\rm Bin}(m,\rho)\), where \(m\ge0\) is written in binary and \(\rho\in[0,1]\) is rational. Supply two rational angles \(a,y\) in turns and put \(e(x)=\exp(2\pi i x)\). We can sample the full integer count with probabilities proportional to
\[
 f(k)W(k),\qquad f(k)=\Pr[K=k],\qquad W(k)=|1-e(a+yk)|^2 .
\]
The sampler identifies an empty law exactly. On every other input it uses expected bit work polynomial in the written input length, even when the average intensity \(Z=\sum_k f(k)W(k)\) is exponentially small. For \(V=m\rho(1-\rho)\ge1\), uniformly in both angles and the class \(c\bmod M\), the sampled count satisfies
\[
 \Pr_{\rm tilt}[K\equiv c\bmod M]\ \le\ C\left(\frac1M+\frac1{\sqrt V}\right).                  \tag{1}
\]
Thus destructive interference can make direct conditioning arbitrarily expensive while leaving a broad count diffuse on every long arithmetic progression.

This law is the measured word distribution for two unit characters whose relative phase changes by \(y\) when a binary switch occurs. The algorithm returns the count itself. Any commuting arithmetic action of the switch, including a modular powering and a native gcd, can then be evaluated on the same record.

## An envelope uniform in both phases

Use the representative \(-1/2<y\le1/2\), put \(\mu=m\rho\), \(t=\operatorname{dist}(a+y\mu,\mathbb Z)\), and \(B=Vy^2\). All four quantities are rational. If \(V=0\), the only base count is \(\mu\) and its phase decides emptiness by integer arithmetic. If \(V>0\) and \(y=0\), the law is empty at integral \(a\), and is the original binomial otherwise. For \(V>0,\ y\ne0\), the consecutive base sites 0 and 1 cannot both have zero intensity.

For any integer \(k\), the triangle inequality for the circle distance gives
\[
 W(k)\le 8\pi^2(t^2+y^2(k-\mu)^2)\le80(t^2+y^2(k-\mu)^2).
\]
Conversely,
\[
 \begin{split}
 Z&=2-2\operatorname{Re}\big(e(a)(1-\rho+\rho e(y))^m\big)\\
  &\ge2(1-\exp(-8B)),\\
 16t^2&\le |1-e(a+y\mu)|^2\le 2 Z+8\pi^2 B .
 \end{split}                                                             \tag{2}
\]
Indeed the magnitude of the characteristic function is
\((1-4\rho(1-\rho)\sin^2(\pi y))^{m/2}\), and \(\sin(\pi |y|)\ge2|y|\). For the last inequality compare the fixed chord at \(\mu\) with the random chord at \(K\), square, and average; the difference of the two endpoints is at most \(2\pi |y|\,|K-\mu|\).

When \(B>1\), use the original binomial proposal and retain with probability \(W(k)/4\). When \(0<B\le1\), (2) implies \(t^2+B\le C Z\) with an absolute constant. Use the rational mixture of \(f\) and
\[
                      g(k)=f(k)\frac{(k-\mu)^2}{V}
\]
with weights \(t^2/(t^2+B)\) and \(B/(t^2+B)\). The mass before retention is \(f(k)(t^2+y^2(k-\mu)^2)/(t^2+B)\). Retain with probability \(W(k)/[80(t^2+y^2(k-\mu)^2)]\). A zero denominator has zero proposal probability. Each accepted count then has exactly the required relative mass. The average number of outer draws in either regime is bounded by an absolute constant. The sampler never obtains \(Z\) by subtracting two numerical approximations.

## How to draw the centered-square component

The variance identity normalizes \(g\) exactly. On each integer side of \(\mu\) its positive probabilities are log-concave. The binomial is log-concave, and \(2\log|x-\mu|\) is concave on either side separately. If \(\mu\) is an integer its zero-probability site is omitted. On any nonempty piece locate a mode by bisection of the rational successive-mass ratio
\[
              \frac{m-k}{k+1}\frac{\rho}{1-\rho}
                          \left(\frac{k+1-\mu}{k-\mu}\right)^2 .
\]
For the base binomial drop the final square and use a single piece.

Partition each piece into its mode and the two sets of dyadic distance shells, clipped at the piece boundaries. Choose one shell uniformly among all shells on both pieces; then choose a uniform integer site \(k\) of that shell. If its size is \(h\), accept with probability \(h\,g(k)\). From the site to its mode there are at least \(h\) sites of equal or greater probability, so this coin is valid even when the two sides have very different total masses. Its unconditional output mass per attempt is \(g(k)\) divided by the number of shells. This proves exactness in \(O(\log(2+m))\) mean attempts. The same construction for \(f\) is the binary-sized binomial sampler. [Earlier binary-count sampler and its precision proof](https://github.com/sashakolpakov/wimmelbilder/blob/703d217ea8d7727c6808adf3a55b789eb5567f44/research/2026-12-09-212831-978616Z-hourly-6c34220d4988/binary-count-conditions-on-shared-elliptic-roots.md#sampling-a-binary-sized-binomial-count)

For completeness, each shell coin uses the log binomial mass from three log-factorials and the rational probability terms \(k\log\rho+(m-k)\log(1-\rho)\). Computing a log-factorial to \(b\) absolute fractional bits costs \(\operatorname{poly}(b,\log(2+m))\) bit operations: use exact factorials at small arguments, or the positive-real Stirling expansion with \(O(b+1)\) terms once the argument exceeds a sufficiently large multiple of \(b+1\). The first omitted term bounds the error. Include the logarithm of the rational shell and variance factors. Their bit lengths are polynomial in the written input. Internal precision needs only polynomially many input guard bits in addition to the requested comparison precision. Compare against one progressively refined uniform binary threshold; values below its positive lower endpoint can be rejected directly in the logarithmic domain. Equivalently, compute bounded absolute enclosures of the coin by clipping negative log probabilities before exponentiation. Every extra \(b\) fractional bits leave ambiguity on measure \(O(2^{-b})\). [DLMF, Stirling expansions and remainder bounds](https://dlmf.nist.gov/5.11)

The outer acceptance coin first reduces \(a+yk\) exactly modulo one and detects an integral phase. Otherwise compute \(4\sin^2(\pi(a+yk))\) with interval arithmetic. Every nonzero denominator in its rational envelope has inverse of at most polynomial bit length. The same retained-threshold argument prices this coin even near destructive interference. These bounds charge the written denominators of the two angles; they do not require a lower bound on \(Z\) as an additional input.

## Progression probabilities

For \(B>1\), the tilted law is pointwise at most \(C f\) by (2). For \(B\le1\), it is pointwise at most \(C(f+g)\), by the envelope and its normalized mean. This comparison is uniform in the input phases. For any unimodal integer mass function of total mass \(w\) and maximum \(h\), the mass in a class modulo \(M\) is at most \(w/M+h\). Integrate the class count over the interval superlevel sets. The corresponding bound for \(g\) has at most two peak contributions.

To bound both peaks, Fourier inversion and the characteristic-function estimate above give \(\sup_k f(k)\le\int_{-1/2}^{1/2}\exp(-8V u^2)\,du\le C/\sqrt V\). If \(V\ge1\), then \(m\ge4\). Split the binomial sum into two independent blocks of comparable sizes, each with variance at least \(V/3\). In the convolution at \(k\), one block must have centered absolute deviation at least \(|k-\mu|/2\). Charge the deviation tail of that block and use the other block's pointwise bound. This yields
\[
       f(k)\le \frac{C}{\sqrt V}
                \exp\!\left(-\frac{c(k-\mu)^2}{V+|k-\mu|}\right).
\]
The tail estimate follows, for example, by bounding the exponential moment of a centered Bernoulli variable \(T\) by \(\exp(\operatorname{Var}(T)(e^{|s|}-1-|s|))\), multiplying over each block and taking \(|s|=\min(1/2,u/(2V))\) for a one-sided deviation of size \(u\). For \(|k-\mu|\le V\), the Gaussian factor absorbs \((k-\mu)^2/V\); for \(|k-\mu|>V\), the bound \(\exp(-c'|k-\mu|)\) does so as \(V\ge1\). Hence \(\sup_k g(k)\le C/\sqrt V\). The superlevel-set bound proves (1).

## What a native test sees

For an odd composite \(n\) and a supplied unit \(b\bmod n\), work in \((\mathbb Z/n)[w]/(w^2-b)\). Given a translated mode \(o+k v=(s,t')\), compute \(z^s\bar z^{t'}-1\) at a supplied norm-unit \(z\) and take a gcd of its two coefficients with \(n\). Binary powering charges \(\log(2+m)\) and the written coefficients. The output is jointly distributed with the measured count on the actual sample. The same count applies to any supplied short list of such operations.

At a native prime \(r\), let \(\Lambda_r\) be the lattice of modes acting as the identity on every local unit. For \(v\ne0\), let \(M_r\) be the order of \(v\) in \(\mathbb Z^2/\Lambda_r\). Membership of \(o+Kv\) in this lattice requires one integer residue class modulo \(M_r\), if the affine line meets the lattice. For \(V\ge1\), (1) bounds its probability. Thus a broad switch with \(\sqrt V\) much larger than \(1/\eta\) can produce mass \(\eta\) only when \(M_r=O(1/\eta)\), independently of the translation and measurement phases. The known positive-multiple interval test can then find a verified divisor in \(\widetilde O(1+\eta^{-1/2})\operatorname{poly}(\text{written bits})\) expected work. The sampler itself tests an actual sampled mode even when no concentration is promised. More precisely, there is an unconditional factor-or-upper-bound test at accuracy \(0<\eta\le1\). If \(\sqrt V>2C/\eta\) for an effective constant \(C\) from (1), search the first \(\lceil2C/\eta\rceil\) positive multiples of the direction. Clearance bounds the native mass by \(\eta\) at every site. Otherwise search the original translated affine interval covering all but \(\eta\) of the tilted law. For \(V\ge1\), the binomial fourth central moment divided by \(V^2\) is \(3+(1-6\rho(1-\rho))/V\le4\). Cauchy–Schwarz and the bound by \(C(f+g)\) show that a base tail of mass \(\epsilon\) has tilted mass at most \(C' \sqrt\epsilon\). The exponential tail above gives a sufficient radius \(C''(\sqrt{V\log(2/\eta)}+\log(2/\eta))\). If \(0<V<1\), reflect to the rare side \(J\) with probability \(\rho_0=\min(\rho,1-\rho)\) and mean \(\lambda=m\rho_0\le2V<2\). Its centered-square component is bounded by \(4f_J(j)(j^2/\lambda+\lambda)\). The mass function \(j^2f_J(j)/\lambda\) is the sum of the laws of \(1+{\rm Bin}(m-1,\rho_0)\) and \(2+{\rm Bin}(m-2,\rho_0)\) with weights 1 and \((m-1)\rho_0\), omitting the latter at \(m=1\). Their exponential moments at \(\log 2\) are bounded by \(4e^2\). A cutoff \(C'''\log(2/\eta)\) therefore suffices. The constants are effective from (2) and the displayed elementary estimates. The constant-intensity case uses the same base tails; a point mass or zero direction gives one direct comparison. A clearance on the translated interval bounds the **nonzero** native mass by \(\eta\). In every case the interval length is \(O((1+\eta^{-1})\log(2/\eta))\), so the previously proved affine search gives the stated square-root cost. [Verified two-list and interval search](https://github.com/sashakolpakov/wimmelbilder/blob/f235b78f082e3d852c060badea444b25145dc78f/research/2026-12-12-231817-605108Z-hourly-35f57fbc4f24/factor-or-clear-certificates-for-translated-quadratic-exponent-modes.md)

An all-input quarter-time factoring conclusion would require a public instance with adequate successful incidence on every input. The measured two-character law supplies the count and bounds that incidence; it does not establish such a family.

## Finite checks

On \(m=0,\ldots,18\) a registered rational enumeration at quarter-turn angles found 218 empty laws, 492 point masses, 162 constant nondegenerate laws, 640 nonconstant narrow-spread laws and eight broad-spread laws. It reconstructed the normalized masses after rejection at every site, checked 70,308 residue-class probabilities, and compared 2,604 native-site events at \(n=77\) against their affine residue descriptions. A separate exact check of the shell construction, including success probabilities \(1/101\) and \(100/101\), exercised 180 normalized profiles and 1,046 shells.

The executable also drew 80 full counts over five binary input profiles. They included a centered two-character cancellation at a frequency of \(2^{-200}\) turns per step with \(m=2^{127}-1\), an off-center comparison, a negative frequency with broad spread, and the following deliberately chosen two-site demonstration. Use \(m=2^{127}-1\), rare-letter probability \(2^{-254}\), and relative phase one half-turn per rare letter. Choose the constant phase so that the intensity retains exactly odd rare-letter counts \(J\). The unmeasured mean rare-letter count is below \(2^{-127}\). Under retention \(\Pr[J>1]<2^{-254}\), by bounding successive odd-site binomial mass ratios by \((m\rho_0/(1-\rho_0))^2/6\). All 32 draws from this profile and its complemented version had \(J=1\). The shared exponent \(1+5J\) at base 2 modulo 77 returned the verified factor \(7=\gcd(2^6-1,77)\) on every draw. This fixture demonstrates exact sampling under rare destructive interference; its public direction was chosen to make the single-rare-letter outcome useful.
