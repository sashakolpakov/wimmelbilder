# Independent folded bits after paid background subtraction

This is a conditional reduction toward expected total
\(L_N[1/4,O(1)]\) work, not an acquisition algorithm for its missing
measurements. It isolates a weaker sufficient measurement interface:
independent, constant-accuracy one-bit responses. No joint sample of
all bits and no conditioning on a hidden divisor row is required.

Assume \(N=pq\), with odd primes \(p\le q\). Trial division handles
\(p=3\), so suppose \(p\ge5\). Put
\(H=\lfloor\sqrt N\rfloor\), \(d=(N-1)/2\), and
\(n=\operatorname{bitlength}(N)\). Use the finite bank and the exact
nondivisor proposal from
[the angular factor-label construction](an-angular-factor-label-for-all-factor-ratios.md).
The argument includes squares, although integer square-root testing can
handle them separately. It does not assert the same one-row decomposition
for inputs with more than two prime factors.

## A bitwise sufficient interface

For the normalized angular law \(\mathcal A_d\), define
\[
 F_j(k)=\left\lfloor\frac{|2k+1|}{2^j}\right\rfloor\bmod2,
 \qquad \mu_j=\mathbb E_{\mathcal A_d}F_j(k),
 \quad 0\le j<n.
\]
Suppose a classical procedure, given only \(N,j\), returns independent
responses \(Y_j\in[0,1]\) satisfying
\[
 |\mathbb EY_j-\mu_j|\le1/100
 \tag{1}
\]
with uniform expected cost \(T(N)\) per response, including every failed
attempt. Different bit positions need not arise from a common label.
Then a factor can be recovered, with failure probability at most
\(\eta\), using
\[
 O(n\log(n/\eta))T(N)+\operatorname{poly}(n,\log(1/\eta))
 \tag{2}
\]
expected bit work. Candidate factors are checked by integer division.
For fixed \(\eta<1/2\), independent repetition gives expected factoring
work of this order. Thus \(T(N)=L_N[1/4,O(1)]\) would suffice on
semiprimes. Constructing (1) at that cost remains open.

## Polynomial-cost removal of the nondivisor rows

Let \(D\) denote the angular law on the unique divisor row \(h=p\).
Its total unnormalized mass is one. Write \(B\) for the unnormalized
measure from all rows \(2\le h\le H\) with \(h\nmid N\), and put
\[
 \beta=B(\mathbb Z),\qquad \gamma_j=\int F_j\,dB.
\]
The inherited row bound gives
\(0\le\beta\le2\zeta(2)/3=\pi^2/9<10/9\). Consequently
\[
 \theta_j:=\mathbb E_DF_j=(1+\beta)\mu_j-\gamma_j.
 \tag{3}
\]
This subtraction uses unnormalized moments, not an acceptance procedure
for D. Both \(\beta\) and \(\gamma_j\) can be estimated to constant
absolute accuracy in polynomial expected work as follows.

Set \(K=H-1\) and
\(E=2(1+\lceil\log_2(2H)\rceil)^2\). Draw a uniform factored
\(h\in[2,H]\) and a uniform \(r\bmod h\). For \(h\mid N\), set
\(I=0\). Otherwise let I be a Bernoulli variable with probability
\[
 a(h,r)=\frac{K|Q_h(r-d)|^2}{E(h-1)}\le1.
\]
On \(I=1\), draw the exact squared-sinc lift \(k\equiv r\pmod h\).
Return \(X_0=EI\) and, setting the product to zero when \(I=0\),
\(X_j=EI F_j(k)\). The probability weight of each pair \((h,k)\)
on this successful event is its unnormalized bank weight divided by E.
Therefore
\[
 \mathbb EX_0=\beta,\qquad \mathbb EX_j=\gamma_j,
 \qquad 0\le X_0,X_j\le E.
 \tag{4}
\]
No repeat-until-accept step is used here.

The rational identity
\[
 Q_h(w)=H^{-1}\sum_{a\mid h}a\mu(h/a)
       \#\{1\le v\le H:Nv\equiv w\pmod a\}
\]
uses the ordinary Möbius function. Each congruence count is a gcd test followed by
one progression count. The factorization is supplied by the uniform
factored proposal; the mean number of divisors is \(O(1+\log H)\).
The rational coin and squared-sinc lift have the polynomial expected
bit costs established in the source construction. Thus a fixed number
of trials of (4) charges all work, including the zero outputs. Their
bounded ranges give simultaneous additive \(1/200\) estimates of
\(\beta,\gamma_0,\ldots,\gamma_{n-1}\) with
\(O(E^2\log(n/\eta))\) trials. One lifted integer supplies all its
required bits. Clipping the estimate of \(\beta\) to \([0,10/9]\)
cannot increase its error.

## A uniform majority on the divisor row

Since q is odd,
\(d\equiv(p-1)/2\pmod p\). The dominant residue of D has probability
\(1-1/p\). Its two nearest integer lifts are
\[
 k_+=(p-1)/2,\qquad k_-=-(p+1)/2,
 \qquad |2k_++1|=|2k_-+1|=p.
\]
Their combined probability under D is
\[
 a_p=(1-1/p)\frac{4\cos^2(\pi/(2p))}{\pi^2}
       \left((1-1/p)^{-2}+(1+1/p)^{-2}\right).
\]
The expression in parentheses is at least two. Since \(p\ge5\),
\(1-1/p\ge4/5\), \(8/\pi^2>4/5\), and
\(\cos^2(\pi/(2p))\ge1-\pi^2/(4p^2)>9/10\), it follows that
\[
                       a_p>72/125>1/2.
 \tag{5}
\]
If bit j of p is one, \(\theta_j\ge a_p\); if it is zero,
\(\theta_j\le1-a_p\). Every other outcome may be treated adversarially.
The uniform gap from one half is greater than \(19/250\).

## Error and cost accounting

For each j, average \(O(\log(n/\eta))\) independent responses from
(1). Simultaneously over j, the empirical mean \(\widehat\mu_j\)
differs from the true angular mean by at most
\(1/100+1/200=3/200\), except on a total failure event charged to
\(\eta\). Combine it with (4) by
\[
 \widehat\theta_j=(1+\widehat\beta)\widehat\mu_j-
                       \widehat\gamma_j.
\]
On the good estimation event,
\[
 |\widehat\theta_j-\theta_j|
 \le\frac{19}{9}\frac3{200}+\frac1{200}+\frac1{200}
 =\frac1{24}<\frac{19}{250}.
\]
Thresholding at one half therefore recovers every bit of p correctly.
There is no rare-event denominator in this estimate: the total angular
mass is between one and \(19/9\), and the removed background has the
paid polynomial envelope E. This proves (2) under precisely (1).

The result supplies a decoder and a paid background estimator. It does
not supply the constant-accuracy angular-bit response in (1), a sampler
for the shifted law, or the target factoring algorithm.

## An alternative using periodic correlations

The absolute value in the bit observable is avoidable if the available
primitive instead estimates correlations at short rational denominators.
Let
\[
 C(\tau)=\frac{\int_0^1\!\int_0^1
       P_d(u+\tau,z)\overline{P_d(u,z)}\,du\,dz}
       {\int_0^1\!\int_0^1|P_d(u,z)|^2\,du\,dz},
\]
with the first argument read periodically. Parseval gives
\[
 \Re\bigl(e(v/B)C(2v/B)\bigr)
 =\mathbb E_{\mathcal A_d}\cos(2\pi(2k+1)v/B).
 \tag{6}
\]
This is an ordinary normalized autocorrelation, with no postselection.
It is not asserted to be efficiently evaluable.

For an odd prime \(B\nmid N\), apply (3)--(4) to the cosine observable
in (6), whose range is \([-1,1]\). Write \(\vartheta(v)\) for its
isolated divisor-row mean. For each nonzero residue pair \(\{s,-s\}\),
orthogonality on the B-grid gives its exact probability under D:
\[
 q_s=\Pr_D\{2k+1\equiv\pm s\pmod B\}
     =\frac2B\sum_{v=0}^{B-1}\vartheta(v)\cos(2\pi sv/B).
 \tag{7}
\]
The correct pair \(\{p,-p\}\) has mass at least \(a_p>72/125\),
and each other pair has mass at most \(1-a_p<53/125\).
This uses both nearest lifts; their signs are immaterial in (7).

For example, allow mean bias \(1/100\) in bounded responses for (6),
and statistical errors \(1/1000\) each in their averages and in the
background estimates. The error in each \(\vartheta(v)\) is at most
\[
 \frac{19}{9}\frac{11}{1000}+\frac2{1000}
 =\frac{227}{9000}<\frac1{32}.
\]
Thus every estimated pair mass has error less than \(1/16\).
The correct pair exceeds every other pair by more than \(19/125>1/8\),
so the maximal estimated pair is the correct one. Numerical trigonometric
errors can be chosen smaller than the remaining absolute margin at
polynomial bit cost. Squaring a representative yields \(p^2\bmod B\).
Using the polynomial-size prime grids of the
[existing ordinary CRT decoder](one-fixed-bin-at-random-rational-lags.md#bin-one-gives-a-direct-crt-decoder),
with product greater than N, recovers the integer \(p^2\le N\),
and integer square root recovers p. A grid prime dividing N already
gives a factor. All grids and all responses incur polynomial overhead;
there is still no efficient construction of (6) here.

There is also an explicit description of the prime-row correlation.
On that row put
\(g(u)=e(d\lfloor pu\rfloor/p)\), initially without the omitted zero
cell, and write \(m=\lfloor p\tau\rfloor\), \(x=\{p\tau\}\).
The exact full-cell correlation is
\[
 C_g(\tau)=(1-x)e(dm/p)+xe(d(m+1)/p).
\]
This remains valid across the periodic boundary because d is an integer.
Since \(d\equiv(p-1)/2\pmod p\),
\[
 \left|e(\tau/2)C_g(\tau)-
       (-1)^m(1-2x)\right|\le\frac{\pi}{2p}.
\]
Indeed the two exponential errors are bounded by
\(\pi x/p\) and \(\pi(1-x)/p\), with weights \(1-x,x\).
Restoring the deleted cell and the factor \(p/(p-1)\) changes the
correlation by at most \(3/(p-1)\): the union of the two excluded
cell events has measure at most \(2/p\). Hence the normalized
prime-row correlation \(C_D\) satisfies, uniformly in v and B,
\[
 \left|e(v/B)C_D(2v/B)-T(pv/B)\right|
 \le\frac3{p-1}+\frac{\pi}{2p},\qquad
 T(y)=1-4\|y\|.
 \tag{8}
\]
Formula (8) identifies the unknown short-grid pattern. It does not
compute the summed bank correlation from N. The unresolved acquisition
question is whether (6), for polynomial-size B and constant accuracy,
can be obtained with total expected \(L_N[1/4,O(1)]\) bit work.

## Access requirement for a possible inner-product algorithm

The sample-and-query inner-product estimator requires squared-norm
sampling of one input, in addition to entry queries and norm access.
For matrices, the stated model also samples the row norms.
[Tang, model and inner-product proposition](https://ewintang.com/blog/2019/01/28/an-overview-of-quantum-inspired-sampling/)
This prerequisite has not been constructed for the bank here.

In the natural array with entries
\[
 x_{h,a}=\frac{\mathbf1_{(a,h)=1}}{\sqrt{h-1}}
             D_H(Na/h)e(da/h),\qquad 2\le h\le H,\quad0\le a<h,
\]
row h has squared norm exactly \(M_h\). Squared-norm sampling this
array therefore returns h=p with probability
\(1/(1+\beta)>9/19\). Reading h and testing its gcd already factors
the semiprime with constant probability. An invocation of this access
primitive at the target cost would assume an algorithm at the target
cost, rather than establish it. This observation is specific to the
displayed representation; it does not exclude a different representation
or a direct arithmetic evaluation of (6).
