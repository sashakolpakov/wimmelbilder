# Arithmetic progressions under finite coherent binomial powers

Alexander Kolpakov — Thanksgiving 2026

Consider a binomial count whose mass is multiplied by the squared modulus of a sum of \(s\) characters. We bound the mass of each arithmetic progression and both tails after normalization, uniformly in the coefficients and frequency separation. For two interfering unit characters we give an exact sampler of the full count, including when the normalizing mass is exponentially small. For a count read modulo a composite \(n\), the gain in proper-gcd probability under a public character filter on uniform residues is at most \(2/n\) unless a frequency difference already exposes a factor. We quantify the transfer to a broad binomial and treat a modular-power gcd, whose relevant period is a group order. For affine quadratic exponent modes the progression and tail bounds give a verified factor or a simultaneous incidence bound at every prime divisor of \(n\).

## A one-sided inequality

For integers \(x\), let \(f(x)=\sum_{i=1}^s c_i z_i^x\), with \(|z_i|=1\). Equal frequencies and vanishing coefficients are allowed. For any positive integer \(H\), either sign \(\epsilon\), and any \(x\),
\[
 |f(x)|^2\le \frac{16s^2}{H}\sum_{j=0}^{H-1}|f(x+\epsilon j)|^2.                 \tag{1}
\]
Write \(d=H-1\). When \(d>2s\), the circle polynomial construction of Halász gives a polynomial \(P\) of degree at most \(d\), constant term one, vanishing at all \(z_i^\epsilon\), with \(\|P\|_\infty\le\exp(4s^2/d)\). Indeed take the monic polynomial at the reciprocal points and reverse it. Parseval bounds the squared norm of the nonconstant coefficient vector by \(A=\exp(8s^2/d)-1\). Since \(f(x)=-\sum_{j=1}^d P_j f(x+\epsilon j)\), Cauchy–Schwarz gives the fraction \(A/(1+A)\le8s^2/d\) of the full sum. This implies (1). For \(d\le2s\) the sum contains its first term. The polynomial is used only for the inequality. Its coefficients never enter the search algorithm. [Vilmos Totik, *Polynomials with zeros and small norm on curves*, Proc. Amer. Math. Soc. **140** (2012), 3531–3539, (1) and Corollary 5](https://www.math.u-szeged.hu/pot/1minimalonarcs.pdf)

## Residue classes

Write \(b(x)=\Pr[K=x]\) for \(K\sim\operatorname{Bin}(m,\rho)\), with \(\mu=m\rho\), \(V=m\rho(1-\rho)>0\), and \(\sigma=\sqrt V\). Assume \(Z=\sum_x b(x)|f(x)|^2>0\), and denote the law with probabilities \(b(x)|f(x)|^2/Z\) by \(\mathbb P_f\). For every integer class \(a\bmod D\),
\[
 \mathbb P_f(K\equiv a\bmod D)\le\min\{1,512s^2(1/D+1/\sigma)\}.              \tag{2}
\]
If \(\sigma<8\) the bound is immediate. Otherwise set \(H=\min(D,\lfloor\sigma/4\rfloor)\) and \(\nu=\lfloor(m+1)\rho\rfloor\), a binomial mode within one of \(\mu\). For every class site \(x\), take an \(H\)-site interval pointing toward \(\nu\), choosing the rightward interval when \(x=\nu\). Its sites remain in the support since \(\min(\mu,m-\mu)\ge V\). Each site belongs to at most two such intervals, one from either direction.

On the interval starting at \(x\), every \(y\) satisfies \(b(y)\ge b(x)/2\). Up to the mode this follows by monotonicity. For steps up to distance \(H\) beyond the mode, use the exact ratio
\[
 \frac{b(u+1)}{b(u)}=\frac{V-\rho(u-\mu)}{V+(1-\rho)(u-\mu+1)}.
\]
For \(\nu\le u\le\nu+H\), the loss relative to one is at most \((H+2)/V\le 1/(2\sigma)\). Hence the weight there is at least \((1-1/(2\sigma))^H b(\nu)> b(\nu)/2\). Reflection proves the left-side bound, including either mode when two are tied. Weight (1) by \(b(x)\), replace each \(b(x)\) by at most \(2b(y)\), and sum over the class. The multiplicity two yields \(64s^2/H\) times the full mass, which implies (2).

An example shows why some dependence on \(s\) is necessary. Take the sum of all \(s\) cyclic characters with coefficients selecting \(K\equiv1\bmod s\). Under a fair binomial of growing width and fixed \(s\mid D\), the mass of each included class tends to \(s/D\). All other classes have zero mass.

## A short interval for any coefficients

For \(R\ge4s\) let \(d=\lfloor R/(2s)\rfloor\) and \(\gamma=\exp[-R^2/(8s(V+R))]\). An upper or lower tail has the bound
\[
 \mathbb P_f(K\ge\mu+R)^{1/2}\le (1+\sqrt\gamma)^s-1,                     \tag{3}
\]
with the corresponding lower inequality after reflection. For the upper tail all \(x-jd\), \(1\le j\le s\), remain in the support and are at least \(\mu+R/2\). At \(u\ge\mu+R/2\), the ratio above has loss at least \(R/[2(V+R)]\): its numerator in the loss is \(u-\mu+1-\rho\), and the denominator is \(V+(1-\rho)(u-\mu+1)\). The loss is increasing with \(u\), and \((1-\rho)(R/2+1)\le R\). Thus \(b(x)/b(x-jd)\le\gamma^j\), since \(d\ge R/(4s)\). The recurrence with roots \(z_i^d\) has elementary symmetric coefficients of absolute value at most \(\binom{s}{j}\). Apply it at \(x\) using the predecessors, multiply by \(\sqrt{b(x)}\), and take the Euclidean norm over the tail. Each shifted vector has norm at most \(\gamma^{j/2}\sqrt Z\), which gives (3). This argument still applies at repeated roots. At \(V=0\) the original support is a single point and any defined tilt stays there.

For \(0<\eta\le1\), take \(B=\lceil\log_2(32s^2/\eta)\rceil\) and
\[
 R=\lceil 32sB+8\sqrt{sVB}\rceil .
\]
Then \(R^2\ge16sB(V+R)\), so \(\sqrt\gamma\le e^{-B}\le\eta/(32s^2)\). By \((1+t)^s-1\le 2st\) for \(st\le1/2\), the total of the two tails is at most \(\eta/2\). Even complete destructive interference on the central points of the original law is covered by this estimate.

## Exact sampling under two interfering characters

Let \(m\) be given in binary and let \(\rho,a,y\) be rational, with \(a,y\) in turns. Put \(e(x)=\exp(2\pi i x)\) and \(W(k)=|1-e(a+yk)|^2\). We sample from \(b(k)W(k)/Z\) in expected polynomial bit work and decide exactly when this law is empty. The output is the integer \(K\), so a list of commuting powers or gcds can be evaluated on that same record.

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
 \end{split}                                                             \tag{4}
\]
Indeed the magnitude of the characteristic function is
\((1-4\rho(1-\rho)\sin^2(\pi y))^{m/2}\), and \(\sin(\pi |y|)\ge2|y|\). For the last inequality compare the fixed chord at \(\mu\) with the random chord at \(K\), square, and average; the difference of the two endpoints is at most \(2\pi |y|\,|K-\mu|\).

When \(B>1\), use the original binomial proposal and retain with probability \(W(k)/4\). When \(0<B\le1\), (4) implies \(t^2+B\le C Z\) with an absolute constant. Use the rational mixture of \(b\) and
\[
                      g(k)=b(k)\frac{(k-\mu)^2}{V}
\]
with weights \(t^2/(t^2+B)\) and \(B/(t^2+B)\). The mass before retention is \(b(k)(t^2+y^2(k-\mu)^2)/(t^2+B)\). Retain with probability \(W(k)/[80(t^2+y^2(k-\mu)^2)]\). A zero denominator has zero proposal probability. Each accepted count then has exactly the required relative mass. The average number of outer draws in either regime is bounded by an absolute constant.

The variance identity normalizes \(g\) exactly. On each integer side of \(\mu\) its positive probabilities are log-concave. The binomial is log-concave, and \(2\log|x-\mu|\) is concave on either side separately. If \(\mu\) is an integer its zero-probability site is omitted. On any nonempty piece locate a mode by bisection of the rational successive-mass ratio
\[
              \frac{m-k}{k+1}\frac{\rho}{1-\rho}
                          \left(\frac{k+1-\mu}{k-\mu}\right)^2 .
\]
For the base binomial drop the final square and use a single piece.

Partition each piece into its mode and the two sets of dyadic distance shells, clipped at the piece boundaries. Choose one shell uniformly among all shells on both pieces; then choose a uniform integer site \(k\) of that shell. If its size is \(h\), accept with probability \(h\,g(k)\). From the site to its mode there are at least \(h\) sites of equal or greater probability, so this coin is valid even when the two sides have very different total masses. Its unconditional output mass per attempt is \(g(k)\) divided by the number of shells. This proves exactness in \(O(\log(2+m))\) mean attempts. The same construction for \(b\) is the binary-sized binomial sampler.

Each shell coin uses the log binomial mass from three log-factorials and the rational probability terms \(k\log\rho+(m-k)\log(1-\rho)\). Computing a log-factorial to \(t_0\) absolute fractional bits costs \(\operatorname{poly}(t_0,\log(2+m))\) bit operations: use exact factorials at small arguments, or the positive-real Stirling expansion with \(O(t_0+1)\) terms once the argument exceeds a sufficiently large multiple of \(t_0+1\). The first omitted term bounds the error. Include the logarithm of the rational shell and variance factors. Their bit lengths are polynomial in the written input. Internal precision needs only polynomially many input guard bits in addition to the requested comparison precision. Compare against one progressively refined uniform binary threshold; values below its positive lower endpoint can be rejected directly in the logarithmic domain. Equivalently, compute bounded absolute enclosures of the coin by clipping negative log probabilities before exponentiation. Refining a retained ticket to \(t_0\) bits leaves an ambiguous set of measure \(O(2^{-t_0})\). [DLMF, Stirling expansions and remainder bounds](https://dlmf.nist.gov/5.11)

The outer acceptance coin first reduces \(a+yk\) exactly modulo one and detects an integral phase. Otherwise compute \(4\sin^2(\pi(a+yk))\) with interval arithmetic. Every nonzero denominator in its rational envelope has inverse of at most polynomial bit length. The same retained-threshold argument prices this coin even near destructive interference. The resulting work is polynomial in the written input length, uniformly in the normalizing mass.

The envelope also gives a pointwise estimate useful for this particular sampler. The tilted law is at most \(C(b+g)\), and at most \(Cb\) when \(B>1\). For \(V\ge1\), Fourier inversion gives \(\sup b\le\int_{-1/2}^{1/2}e^{-8Vu^2}\,du\ll V^{-1/2}\). Divide the binomial into two independent blocks of variance at least \(V/3\). At count \(k\) one block deviates from its mean by at least \(|k-\mu|/2\). Bound its tail using the centered Bernoulli moment estimate \(\mathbb E e^{zT}\le\exp(\operatorname{Var}(T)(e^{|z|}-1-|z|))\) at \(|z|=\min(1/2,|k-\mu|/(4V))\), and use the other block's pointwise bound. This gives \(b(k)\ll V^{-1/2}\exp[-c(k-\mu)^2/(V+|k-\mu|)]\), hence \(\sup g\ll V^{-1/2}\). Every unimodal mass profile of total mass \(w\) and peak \(h\) assigns at most \(w/D+h\) to one class modulo \(D\), by integrating its interval superlevel sets. Applied separately to the two pieces of \(g\), this recovers (2) up to an absolute constant at \(s=2\).

For \(V\ge1\), the fourth centered moment of the binomial divided by \(V^2\) is \(3+(1-6\rho(1-\rho))/V\le4\). Hence an event of base mass \(\epsilon\) has tilted mass \(O(\sqrt\epsilon)\) by the envelope and Cauchy–Schwarz. The exponential-moment estimate above gives a sufficient tail radius \(O(\sqrt{V\log(2/\eta)}+\log(2/\eta))\). When \(0<V<1\), reflect to the rare-letter count \(J\) with probability \(\rho_0=\min(\rho,1-\rho)\), mean \(\lambda=m\rho_0\le2V<2\), and pmf \(b_J\). The centered-square component is bounded by \(4b_J(j)(j^2/\lambda+\lambda)\). The measure \(j^2 b_J(j)/\lambda\) is the sum of the laws of \(1+\operatorname{Bin}(m-1,\rho_0)\) and \(2+\operatorname{Bin}(m-2,\rho_0)\) with weights one and \((m-1)\rho_0\), using \(j^2=j+j(j-1)\). Omit the second term at \(m=1\). Both exponential moments at \(\log2\) are at most \(4e^2\). This gives the rare-side cutoff \(O(\log(2/\eta))\) for tilted tail mass at most \(\eta\).

## Numeric gcds and modular-power gcds

Let \(n>1\), let \(a_1,\ldots,a_k\) be distinct residues modulo \(n\), and let \(c_j\in\mathbb C\) be supplied coefficients, not all zero. Write
\[
 f(u)=\sum_{j=1}^k c_j e^{2\pi i a_j u/n},\qquad
 S=\sum_j|c_j|^2,\qquad R=\frac{|\sum_jc_j|^2}{S}.
\]
Assume every difference \(a_i-a_j\), \(i\ne j\), is a unit modulo \(n\). Repeated frequencies can first be merged. Any proper nonunit difference already gives a verified factor by an ordinary gcd, before sampling.

For Haar \(U\) on \(\mathbb Z/n\), tilt its law by \(|f(U)|^2\). Orthogonality gives normalizer \(S\). With \(\varphi\) the Euler totient and \(\mu\) the Moebius function, the probability of a proper numeric gcd is exactly
\[
 \boxed{\quad
 \Pr_f[1<\gcd(U,n)<n]
 =1-\frac{\varphi(n)}n+\frac{\mu(n)}n
       -\frac{\mu(n)+1}{n}R .\quad}                         \tag{5}
\]
The factors of \(n\) are not inputs to the filter. They occur only in interpreting the formula.

Here is an elementary proof. For a unit \(h\bmod n\), inclusion-exclusion gives
\[
 \sum_{\gcd(u,n)=1}e^{2\pi i h u/n}
 =\sum_{d\mid n}\mu(d)\sum_{v\bmod n/d}e^{2\pi i h d v/n}
 =\mu(n).
\]
Thus the unnormalized unit mass is
\(\bigl(\varphi(n)S+\mu(n)(|\sum c_j|^2-S)\bigr)/n\).
The mass at residue zero is \(|\sum c_j|^2/n\). Remove these two disjoint events from total mass \(S\) to obtain (5).

The Haar proper-gcd probability is \(1-(\varphi(n)+1)/n\). Hence the change is
\[
                 \frac{\mu(n)+1}{n}(1-R)\le\frac2n.          \tag{6}
\]
For squarefree \(n\) with an odd number of prime factors it is identically zero. For nonsquarefree \(n\) the maximal improvement is \(1/n\). For a distinct semiprime \(n=pq\), (5) becomes
\[
                 \frac1p+\frac1q-\frac{2R}{n}.               \tag{7}
\]
The public two-character filter \(1-e^{2\pi i u/n}\) has \(R=0\), attaining the gain \(2/n\). This is a genuine correlation with the computed gcd, but on factor-balanced semiprimes its probability remains of order \(n^{-1/2}\).

Let \(U\sim\operatorname{Bin}(m,\rho)\), with binary \(m\), rational \(0<\rho<1\), and \(V=m\rho(1-\rho)>0\). Let \(\delta\) denote total variation distance of its residue law modulo \(n\) from Haar. Fourier inversion and \(\sin(\pi h/n)\ge2h/n\) for \(0\le h\le n/2\) give
\[
 \delta\le\frac12\sum_{h=1}^{n-1}
       |1-\rho+\rho e^{2\pi i h/n}|^m
 \le\sum_{h\ge1}e^{-8Vh^2/n^2}
 \le\frac{e^{-8V/n^2}}{1-e^{-24V/n^2}}.                     \tag{8}
\]
The last step uses \(h^2\ge1+3(h-1)\). This estimate is also valid for even \(n\); the central frequency only reduces the paired upper bound.

Put \(K=(\sum_j|c_j|)^2/S\le k\). If \(K\delta<1\), tilting the binomial and Haar laws by the same \(|f|^2\) changes the probability of every event by at most
\[
                       \frac{K\delta}{1-K\delta}.           \tag{9}
\]
To see this, let \(M=(\sum|c_j|)^2\), so the weight lies in \([0,M]\). Its binomial normalizer is at least \(S-M\delta\). For an event with tilted Haar probability \(b\), the function \(|f|^2(1_A-b)\) has oscillation at most \(M\). Integrating the difference of the two base laws therefore costs at most \(M\delta\); division proves (9). The same bound applies to total variation of the tilted laws by taking the supremum over events.

Consequently (5) approximates the actual proper-gcd probability of the binomial record with this explicit error. A variance of order \(n^2\log(k/\eta)\) makes that error at most a requested \(\eta\). This numerical variance has only \(O(\log n+\log\log(k/\eta))\) additional written bits.

For \(\gcd(a^U-1,n)\) the relevant period is the multiplicative order of \(a\). For example let \(n=35\), \(a=2\), and consider a uniform exponent modulo the public orbit period \(12\). The native orders are \(4\) and \(3\). A proper factor appears with probability \(5/12\). The public filter \((1+(-1)^U)/2\), whose squared weight is the indicator of even \(U\), raises it to \(1/2\).

More generally, for a distinct semiprime, a supplied unit \(a\), native orders \(d_p,d_q\), and \(L=\operatorname{lcm}(d_p,d_q)\), take Haar exponents modulo \(\operatorname{lcm}(L,2)\). Write \(\alpha(d)=2\) for even \(d\) and one for odd \(d\). The proper-gcd probability after the parity filter is
\[
             \frac{\alpha(d_p)}{d_p}
             +\frac{\alpha(d_q)}{d_q}
             -\frac{2\alpha(L)}{L}.                          \tag{10}
\]
Indeed conditioning an exponent to be even doubles its probability of being divisible by an even order, and leaves that probability unchanged for an odd order. Apply inclusion-exclusion and exclude the event where both native powers equal one. In particular (10) is at most \(2/d_p+2/d_q\). Large native orders can still make it very small.

For \(m\ge1\) the parity-conditioned count can be sampled even when \(m\) is supplied in binary. Draw \(S_0\sim\operatorname{Bin}(m-1,1/2)\) and return \(U=S_0+(S_0\bmod2)\). Its mass at any even \(u\) is \(\binom mu/2^{m-1}\), exactly the conditional binomial law. Then compute \(a^U\bmod n\) and its gcd by ordinary binary powering. No order or factor is supplied to these operations. Since \(L\le\varphi(n)<n\), applying (8) and (9) with period at most \(2n\) shows that a sufficiently broad public binomial approaches (10), without needing to discover the period. The dyadic shell sampler above implements the underlying binary-sized binomial draw in expected polynomial bit work.

## Factor or a bound at every native prime

Let \(n\) be an odd composite and \(a\) a unit modulo \(n\). For each prime divisor \(r\) let \(\Lambda_r\subset\mathbb Z^2\) be the modes \((u,v)\) for which \(z^u\bar z^v=1\) for every unit in \(\mathbb F_r[w]/(w^2-a)\); the bar sends \(w\) to \(-w\). At a split prime the lattice is \((r-1)\mathbb Z^2\). At an inert prime it is given by \(u+rv\equiv0\pmod{r^2-1}\). Cyclicity of finite field unit groups gives both assertions. For an integer vector \(v\ne0\), write \(M_r\) for its order modulo \(\Lambda_r\). The condition \(o+Kv\in\Lambda_r\) is either impossible or selects one class modulo \(M_r\).

In the two-character case the sampled count also permits a direct test on a supplied norm-unit \(z\). For \((s,t)=o+Kv\) compute \(z^s\bar z^t-1\) by binary powering in the quadratic algebra modulo \(n\), then take the gcd of its two coefficients with \(n\). This tests the sampled mode at the supplied unit. The interval test below concerns modes acting identically on *all* units at a native prime.

For any interval of \(L\) consecutive indices, there is a public Las Vegas test that outputs a verified proper factor or certifies the absence of *nonzero* native modes throughout the interval. Write \(k=k_0+i+bj\), \(b=\lceil\sqrt L\rceil\). Use the two lists \(o+(k_0+i)v\) and \(-bjv\) of size \(O(1+\sqrt L)\), treating the last partial block separately. A native relation is a cross-list equality modulo \(\Lambda_r\).

For a vector \((s,t)\) use the integer keys \(s+t\) and \(s\). Sample independent uniform scalar and norm-one units modulo \(n\), obtaining the latter as \(z/\bar z\) for a uniform norm-unit \(z\). Their reductions are independently uniform across distinct primes. Unequal first keys are compared via powers of the scalar unit. At equal first keys compare unequal second keys via powers of the norm-one unit. Identical integer vectors correspond to the excluded zero mode. A universal local equality forces the tested exponent difference to be divisible by \(r-1\) or \(r-(a/r)\), respectively. At a split prime agreement of norm-one powers in one coordinate implies agreement in both.

For each comparison, sort the union of the two lists' distinct key values. Bisect this common ordered set and compare the two cross rectangles between the opposite halves, recursing within each half. This visits every unequal cross-list key pair at its unique separating split. Group equal first keys before applying the same construction to their second keys. Product and monic remainder trees evaluate the products of cross differences, without division by node differences, in quasi-linear work in list length up to logarithms. A proper norm gcd splits \(n\). If all norm gcds are units, every nonzero relation has been excluded. At a whole-modulus gcd descend in the product tree until a proper gcd or a whole-modulus leaf gives a nonzero absolute exponent difference \(h\). With inverse-polynomial probability the first bases generate their two local cyclic groups at one fixed prime. On this event the corresponding local group order divides \(h\). Write \(h=2^u h_0\) with \(h_0\) odd, and test the powers \(2^jh_0\) of an independent fresh base of the same type, for \(0\le j\le u\). At the generating prime the first identity index has largest atom at most one half, since the local group has even order. The index at a second prime is independent and may be infinite. Different indices give a proper gcd with probability at least one half. Retry an inconclusive trial. Prime powers can first be split by integer roots. The expected cost is \(\widetilde O(1+\sqrt L)\) times a polynomial in the written bit lengths. [A. Bostan and S. Yurkevich, *Fast computation of the N-th term of a q-holonomic sequence and applications*](https://arxiv.org/abs/2012.08656)

Set \(H_0=\lceil2048s^2/\eta\rceil\). When \(\sigma\ge H_0\), test the positive multiples \(v,2v,\ldots,H_0v\). A clearance gives \(M_r>H_0\) for every prime divisor, so (2) bounds even the entire affine incidence by \(\eta/2\) per prime. When \(\sigma<H_0\), test the original affine interval inside \([\mu-R,\mu+R]\) and \([0,m]\). After clearance the probability of a **nonzero** native incidence at each prime is at most \(\eta/2\) by (3). The qualifier discards the universally identical zero mode. A zero direction needs only the direct test of the fixed offset. The interval length in the second case is \(O(1+s^{5/2}\sqrt B/\eta+sB)\). Together these give expected \(\widetilde O(1+s^{5/4}/\sqrt\eta)\) times polynomial bit cost. Public rational switch parameters suffice, with interval endpoints enlarged by one if square roots are rounded. Frequency and amplitude coefficients do not need to be evaluated for this procedure.

For several independent base counts \(K_1,\ldots,K_t\), consider the joint tilt by
\[
 \left|\sum_{i=1}^s c_i\prod_{j=1}^t z_{ij}^{K_j}\right|^2
\]
and affine modes \(o+\sum_j K_j v_j\). Fix every count other than \(K_h\). On each slice of positive mass, the remaining law has precisely the one-dimensional form with coefficients \(c_i\prod_{j\ne h}z_{ij}^{K_j}\). Slices with identically zero normalizer have zero probability. If any \(v_h\ne0\) has \(\sigma_h\ge H_0\), the single positive-multiple test for that direction therefore proves the same bound at every prime, uniformly in all other counts and hence after averaging. This use of a broad switch carries no exponential charge in the number of switches. With many narrow switches the conditional short interval has a varying offset; the one-dimensional short-interval search by itself does not inspect the resulting sum of intervals.

## Finite controls

The first exact enumeration covered 21 positive tilts and three empty inputs, with 2,520 rational class masses and 954 one-sided tail comparisons. In 152 combinations of input and radius a tail was nonempty and its recurrence bound was below one. Sixteen rational endpoint Gram calculations included near-coincident phases and discrete polynomial limits. A two-switch enumeration checked 34 unconditional class masses and 204 positive slice/modulus combinations, retaining nine empty slices. On short intervals the public arithmetic routine returned 11 at \(n=77\) and cleared a 17-site interval at \(n=1000000016000000063\). The 16,384-site positive-multiple search returned 7 at \(n=35\) and cleared at the latter large input, using lists of at most 128 vectors. Known primes were used to grade the reported returns.

A second registered calculation tests (2) where its explicit constant gives a bound below one. Use \(m=2^{46}\), \(\rho=1/2\), \(D=65536\), and the exact character filters of sizes \(s=1,2,4,8\) described above. For \(q=s,D\) the nonconstant Fourier coefficients of the binomial reduced modulo \(q\) have modulus at most \(\exp(-2m/q^2)\), from \(|\cos(\pi/q)|^m\). Every included class has probability within relative error \(2^{-98}\) of \(s/D\) and all excluded classes have zero probability. The explicit upper bounds (2) range from \(65/8192\) through \(65/128\).

On \(m=0,\ldots,18\) a registered rational enumeration at quarter-turn angles found 218 empty laws, 492 point masses, 162 constant nondegenerate laws, 640 nonconstant narrow-spread laws and eight broad-spread laws. It reconstructed the normalized masses after rejection at every site, checked 70,308 residue-class probabilities, and compared 2,604 native-site events at \(n=77\) against their affine residue descriptions. A separate exact check of the shell construction, including success probabilities \(1/101\) and \(100/101\), exercised 180 normalized profiles and 1,046 shells.

The executable also drew 80 full counts over five binary input profiles. They included a centered two-character cancellation at a frequency of \(2^{-200}\) turns per step with \(m=2^{127}-1\), an off-center comparison, a negative frequency with broad spread, and the following deliberately chosen two-site demonstration. Use \(m=2^{127}-1\), rare-letter probability \(2^{-254}\), and relative phase one half-turn per rare letter. Choose the constant phase so that the intensity retains exactly odd rare-letter counts \(J\). The unmeasured mean rare-letter count is below \(2^{-127}\). Under retention \(\Pr[J>1]<2^{-254}\), by bounding successive odd-site binomial mass ratios by \((m\rho_0/(1-\rho_0))^2/6\). All 32 draws from this profile and its complemented version had \(J=1\). The shared exponent \(1+5J\) at base 2 modulo 77 returned the verified factor \(7=\gcd(2^6-1,77)\) on every draw. This fixture demonstrates exact sampling under rare destructive interference; its public direction was chosen to make the single-rare-letter outcome useful.

Registered 192-bit interval controls checked nine semiprime Haar banks and eighteen finite binomial envelopes for a three-character profile. The latter used \(m=7,31,127\), \(\rho=1/2,1/7\), and \(n=35,77,143\). With a dyadic lower normalizer \(t_0\), the exact rational envelope \(s(u)=\max(2^{\lceil\log_2\Pr[U=u]\rceil},t_0/(m+1))\) obeyed its pointwise bound and acceptance at least \(1/3\). The smallest measured normalizer was approximately \(2.56\cdot10^{-6}\). Three further broad-binomial tests used \(m=8n^2\) and approached (7) within the certified recorded intervals.

A separately registered extension checked (5) on 39 banks over thirteen inputs, including prime powers, nonsquarefree products and squarefree products with an odd number of prime factors. Twenty broad-binomial cases checked (8) and (9), and eight modular-power cohorts checked (10) against their literal public gcd events. Reference factors were used only to grade the formulas. The modular Fourier controls enumerate the small reference grids. The factor example at 77 uses a planted direction. All-input recovery at the prescribed complexity still requires public inputs with sufficient successful incidence.
