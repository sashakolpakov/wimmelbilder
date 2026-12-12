# Upper divisor gaps on adaptive multiples of an integer

Alexander Kolpakov — Thanksgiving 2026

Let \(n\ge2\), let \(p\) be its least prime factor, and choose a positive integer \(r\). At an integer address \(1\le t<M=nr\), write \(d\le t<e\) for the consecutive positive divisors of \(M\). An observation consists of a uniform integer \(X\in[d,e)\), or any randomized public function of that integer. Suppose the reciprocal cutoff satisfies
\[
                          \frac Mt\le B<p .
\]
The complete site law then has total variation distance at most \(B/p\) from a reference that uses divisibility tests only on \(r\). The reference requires \(O((1+M/t)\operatorname{poly}(\log(2M)))\) expected bit operations even when \(r\) is unfactored. One may select a fresh \(r,t\) after each report. Over \(T\) such calls the joint bound is \(\min(1,TB/p)\), provided the cutoff promise holds along the experiment. The argument permits repeated prime powers and common factors of \(n\) and \(r\).

## One reciprocal interval

Retain the upper divisors \(\mathcal H=\{M/u:u\mid r\}\) and adjoin zero as a lower sentinel. Let \(d_0\le t<e_0\) be the neighbors in this ordered set. If \(u\mid M\) but \(u\nmid r\), some prime at which the exponent of \(u\) exceeds that in \(r\) must divide \(n\). Consequently \(u\ge p\). Every divisor of \(M\) strictly greater than \(t\) has a reciprocal divisor \(u<M/t<p\), so that \(e_0=e\). The lower endpoint satisfies \(d_0\le d\). If it moves, its missing reciprocal divisor gives \(d\le M/p\).

Let \(X_0\) be uniform in the integer interval \([d_0,e)\). For a nested pair of uniform intervals, total variation equals the relative number of sites deleted. Hence
\[
 d_{\rm TV}\bigl(\mathcal L(X),\mathcal L(X_0)\bigr)
 =\frac{d-d_0}{e-d_0}
 \le \frac{M}{pe}
 <\frac M{pt}\le\frac Bp.                                             \tag{1}
\]
Indeed the left side vanishes for \(d=d_0\); otherwise \((d-d_0)/(e-d_0)\le d/e\). The proof also gives a coupling: keep \(X_0\) when it lies in the true gap, and otherwise replace it by a fresh uniform site in the true gap. The reference algorithm below needs neither \(p\) nor this replacement rule.

For sharpness take a prime \(r<p\) and \(t=n-1\), with \(nr/(n-1)<p\). Then \(e=n\), \(d=nr/p\), and \(d_0=0\). The exact distance \(r/p\) is \((n-1)/n\) times the bound at the actual reciprocal cutoff. For example \(n=77,r=5,t=76\) gives the true interval \([35,77)\) and the reference \([0,77)\).

## Sampling the reference from an unfactored pad

Set \(R=\lceil M/t\rceil\). Test \(u\mid r\) for \(1\le u\le\min(r,2R)\). The largest divisor with \(u<R\) gives \(e_0=M/u\). If the scan includes a divisor \(u\ge R\), the least such \(u\) gives \(d_0=M/u\), and one directly samples the reference interval. The strict reciprocal inequality for the upper endpoint includes the case \(t\mid M\) with the stated rounding.

Otherwise \(d_0=0\) or \(d_0<M/(2R)\le t/2\). Propose \(x\) uniformly in \([0,e_0)\). Accept zero exactly when \(r<R\). Accept all \(x\ge t\). For \(0<x<t\) accept unless some divisor of \(r\) lies in
\[
                  R\le u\le\min\!\left(r,\left\lfloor
                       \frac{M-1}{x}\right\rfloor\right).
\]
Such a divisor is equivalent to \(x<M/u\le t\), so the rule accepts precisely \([d_0,e_0)\) and acceptance exceeds \(1/2\). The harmonic sum over the proposed \(x>0\) bounds the mean number of divisibility tests per attempt by \(O(1+(M/e_0)(1+\log e_0))\). Since \(e_0>t\), the expected work including the initial scan has the asserted bound. The reference sampler itself works at every address. The cutoff promise enters its comparison with the true site law. This is the reciprocal rejection method for a divisor gap applied with a restricted inventory of divisors. [Earlier full-site sampler and terminal threshold](https://github.com/sashakolpakov/wimmelbilder/blob/0627d3bc79b9b1e92423043d31d88ddd03c07552/research/2026-12-12-145551-442053Z-hourly-8b8d492a7603/exact-nearby-angular-reports-at-lower-divisor-gap-addresses.md).

## Adaptive queries and angular reports

Couple the client's public randomness in both experiments. At identical histories the client chooses the same pad and address. Couple the fresh sites by (1) and use the same randomness for any reported functions of that site. Stopping at the first discrepancy bounds the probability of unequal transcripts by the sum of the one-step bounds. It suffices that \(M/t\le B<p\) on every common history up to a first discrepancy. The conclusion applies to arbitrarily many angular coordinates of a single site, releases of the full site and independent fresh sites on successive calls.

For example, let \(n=pq\) with \(p\le q\le 2p\), and set \(Q=(\log n)^{1/4}(\log\log n)^{3/4}\). If \(B,T\le \exp(O(Q))\), the joint distance is at most \(\exp(O(Q))/\sqrt n\). The reference still uses the numerical input \(n\), which enters \(M=nr\), and clients can perform any computations already available from that input. The bound concerns the extra information in the selected gap reports. For a pad with no prime below \(p\), the largest proper divisor of \(M\) lies at \(M/p\); its reciprocal cutoff is \(p\). Choosing a pad with a smaller known least prime changes which prime defines that terminal jump.

## Finite controls

The registered standard-library checker compared full and reference endpoints at all 8,783 eligible addresses on seven small native inputs and seven pads, including 4,086 addresses with a shared prime. It verified 3,336,586 proposal-site decisions, both reciprocal search branches and all 14 prescribed sharpness cases. The largest observed ratio to the bound at the actual cutoff was \(104/105\). It also checked 1,176 seeded reference draws and computed four exact two-stage transcript distances with a second pad selected from the first report. The exhaustive decisions test the sampler law; the seeded draws test the implementation path.
