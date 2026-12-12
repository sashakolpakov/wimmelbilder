# Arithmetic progressions under finite coherent binomial powers

Alexander Kolpakov — Thanksgiving 2026

Let a binomial count carry weight equal to the squared modulus of a sum of \(s\) unit-frequency characters. Its probability on any arithmetic progression of spacing \(D\) is at most \(512s^2(D^{-1}+V^{-1/2})\), where \(V\) is the variance before reweighting. The estimate holds at arbitrary frequency separation, with arbitrary complex coefficients, however small the total weight. A separate recurrence confines all but a prescribed probability to a short numerical interval when the original variance is small. For translated quadratic exponent modes the two estimates give a verified factor or a simultaneous upper bound on the nonzero native mass at every prime divisor of the input. A single sufficiently broad switch gives the same conclusion in any written number of dimensions.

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

## Factor or a bound at every native prime

Let \(n\) be an odd composite and \(a\) a unit modulo \(n\). For each prime divisor \(r\) let \(\Lambda_r\subset\mathbb Z^2\) be the modes \((u,v)\) for which \(z^u\bar z^v=1\) for every unit in \(\mathbb F_r[w]/(w^2-a)\); the bar sends \(w\) to \(-w\). At a split prime the lattice is \((r-1)\mathbb Z^2\). At an inert prime it is given by \(u+rv\equiv0\pmod{r^2-1}\). Cyclicity of finite field unit groups gives both assertions. For an integer vector \(v\ne0\), write \(M_r\) for its order modulo \(\Lambda_r\). The condition \(o+Kv\in\Lambda_r\) is either impossible or selects one class modulo \(M_r\).

We use a public arithmetic operation on an interval of \(L\) consecutive integer indices. It returns a verified proper divisor, or certifies that no nonzero \(o+kv\) on the interval belongs to any \(\Lambda_r\). Its expected work is \(\widetilde O(1+\sqrt L)\) times a polynomial in the written input lengths. Briefly, write \(k=k_0+i+bj\), \(b=\lceil\sqrt L\rceil\), and cover the rectangle and its final partial row separately. Write a vector as \((s,t)\). Unequal keys \(s+t\) are compared using powers of a uniform scalar unit, and within each equal-key group unequal first coordinates are compared using powers of an independent uniform norm-one unit. Products over differences, evaluated by monic polynomial remainders and followed by norm gcds, detect factors or certify separation. A whole-modulus leaf gives a nonzero exponent difference for a power-of-two ladder with a fresh base. With inverse-polynomial probability the first bases generate their selected local groups at one fixed native prime; conditional on reaching a whole-modulus leaf on that event, the fresh ladder splits with probability at least one half. Otherwise the procedure retries. Identical integer vectors are excluded before certifying separation. Repeated prime powers are allowed, and a perfect power can be handled directly. We use the proved Las Vegas two-list operation, including its explicit zero-vector handling and its stopping rule. [Exact affine two-list certificate and interval construction](https://github.com/sashakolpakov/wimmelbilder/blob/79f69ad9b748159ee0f301ae3d5e0514d474f552/research/2026-12-12-231817-605108Z-hourly-35f57fbc4f24/factor-or-clear-certificates-for-translated-quadratic-exponent-modes.md)

Set \(H_0=\lceil2048s^2/\eta\rceil\). When \(\sigma\ge H_0\), test the positive multiples \(v,2v,\ldots,H_0v\). A clearance gives \(M_r>H_0\) for every prime divisor, so (2) bounds even the entire affine incidence by \(\eta/2\) per prime. When \(\sigma<H_0\), test the original affine interval inside \([\mu-R,\mu+R]\) and \([0,m]\). After clearance the probability of a **nonzero** native incidence at each prime is at most \(\eta/2\) by (3). The qualifier discards the universally identical zero mode. A zero direction needs only the direct test of the fixed offset. The interval length in the second case is \(O(1+s^{5/2}\sqrt B/\eta+sB)\). Together these give expected \(\widetilde O(1+s^{5/4}/\sqrt\eta)\) times polynomial bit cost. Public rational switch parameters suffice, with interval endpoints enlarged by one if square roots are rounded. Frequency and amplitude coefficients do not need to be evaluated for this procedure.

For several independent base counts \(K_1,\ldots,K_t\), consider the joint tilt by
\[
 \left|\sum_{i=1}^s c_i\prod_{j=1}^t z_{ij}^{K_j}\right|^2
\]
and affine modes \(o+\sum_j K_j v_j\). Fix every count other than \(K_h\). On each slice of positive mass, the remaining law has precisely the one-dimensional form with coefficients \(c_i\prod_{j\ne h}z_{ij}^{K_j}\). Slices with identically zero normalizer have zero probability. If any \(v_h\ne0\) has \(\sigma_h\ge H_0\), the single positive-multiple test for that direction therefore proves the same bound at every prime, uniformly in all other counts and hence after averaging. This use of a broad switch carries no exponential charge in the number of switches. With many narrow switches the conditional short interval has a varying offset; the one-dimensional short-interval search by itself does not inspect the resulting sum of intervals.

## Finite controls

The first exact enumeration covered 21 positive tilts and three empty inputs, with 2,520 rational class masses and 954 one-sided tail comparisons. In 152 combinations of input and radius a tail was nonempty and its recurrence bound was below one. Sixteen rational endpoint Gram calculations included near-coincident phases and discrete polynomial limits. A two-switch enumeration checked 34 unconditional class masses and 204 positive slice/modulus combinations, retaining nine empty slices. On short intervals the public arithmetic routine returned 11 at \(n=77\) and cleared a 17-site interval at \(n=1000000016000000063\). The 16,384-site positive-multiple search returned 7 at \(n=35\) and cleared at the latter large input, using lists of at most 128 vectors. Known primes were used to grade the reported returns.

A second registered calculation tests (2) where its explicit constant gives a bound below one. Use \(m=2^{46}\), \(\rho=1/2\), \(D=65536\), and the exact character filters of sizes \(s=1,2,4,8\) described above. For \(q=s,D\) the nonconstant Fourier coefficients of the binomial reduced modulo \(q\) have modulus at most \(\exp(-2m/q^2)\), from \(|\cos(\pi/q)|^m\). Every included class has probability within relative error \(2^{-98}\) of \(s/D\) and all excluded classes have zero probability. The explicit upper bounds (2) range from \(65/8192\) through \(65/128\). These controls test probability bounds and the public arithmetic interval operation. An all-input factor search at a prescribed time would additionally need a public family exhibiting a sufficiently large successful incidence.
