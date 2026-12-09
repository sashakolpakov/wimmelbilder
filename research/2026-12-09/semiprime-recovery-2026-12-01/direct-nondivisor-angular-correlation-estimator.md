# Direct nondivisor correlations without factored-row proposals

Fix integers \(N\ge3\), \(H\ge2\), \(B\ge H\), and d. At row h
write
\[
 f_h(a)=\mathbf1_{(a,h)=1}D_B(Na/h)e(da/h),\qquad
 D_B(t)=B^{-1}\sum_{b=1}^B e(bt),\quad e(t)=e^{2\pi it}.
\]
The coherent bank uses \(\sqrt{h/(h-1)}f_h(\lfloor hu\rfloor)\)
at spatial frequency h. For a supplied rational shift tau, the sum of
its **unnormalized nondivisor-row correlations** can be estimated to
absolute error epsilon, with failure probability delta, in expected
bit work polynomial in the written input lengths, epsilon inverse,
and \(\log(2/\delta)\). No factorization of a sampled h is required.
This supplies no divisor-row contribution and does not prove the
target \(L_N[1/4,O(1)]\) factoring algorithm.

## Exact reduction to two cyclic correlations per row

Reduce \(\tau\) modulo one. For \(m=\lfloor h\tau\rfloor\) and
\(x=\{h\tau\}\), the row correlation is
\[
 R_h(\tau)=\frac1{h-1}\sum_{a\bmod h}
 \bigl((1-x)f_h(a+m)+x f_h(a+m+1)\bigr)\overline{f_h(a)}.
 \tag{1}
\]
Indeed each angular cell has overlap fractions \(1-x,x\) with those
two shifted cells. The periodic wrap causes no change. Spatial
orthogonality makes the bank correlation the sum of (1) over h.

The quantity estimated here is
\[
             R_{\rm nd}(\tau)=\sum_{\substack{2\le h\le H\\h\nmid N}}
                               R_h(\tau).
\]
At tau zero it is the nondivisor mass itself.

## A public subprobability proposal within one nondivisor row

Let \(g=(N,h)\), \(s=h/g>1\), and \(u=N/g\). For a residue a set
\(r(a)=\min([ua]_s,s-[ua]_s)\). A unit a modulo h has \(r(a)>0\),
and geometric summation gives
\[
 |f_h(a)|^2\le\frac{s^2}{4B^2 r(a)^2}.
 \tag{2}
\]
The unit gate is essential: when r(a)=0, a cannot be a unit and f is
zero. Define a subprobability q by the following public experiment:

1. Draw \(t\ge1\) with probability \(1/(\zeta(2)t^2)\), and a fair sign.
2. Return a null outcome if \(t>\lfloor s/2\rfloor\).
3. Otherwise solve \(ua\equiv\pm t\pmod s\), and choose one of its g
   lifts modulo h uniformly.

The inverse of u modulo s exists and is computed by Euclid. No prime
factors are needed. For \(r(a)>0\), its probability is exactly
\[
 q(a)=\frac{1+\mathbf1_{2r(a)=s}}{2g\zeta(2)r(a)^2},
 \tag{3}
\]
and q(a)=0 when r(a)=0. The extra factor at the even midpoint accounts
for both signs. Equations (2)--(3) imply
\[
 |f_h(a)|^2\le K_h q(a),\qquad
 K_h=\frac{\zeta(2)g s^2}{2B^2}.
 \tag{4}
\]

The inverse-square draw itself has a constant-expected-cost rational
rejection implementation. Draw b with probability \(2^{-b-1}\), then
t uniformly from \([2^b,2^{b+1})\). Its proposal mass is
\(P(t)=2^{-2b-1}\). Accept with probability \(1/(2t^2P(t))\le1\).
The acceptance probability is \(\zeta(2)/2\). The geometric b has
finite polynomial moments, including on failed proposals.

## Bounded importance weight for the correlation

For a fixed cyclic shift c, choose with equal probability between q(a)
and q(a+c): in the second branch draw b from q and set a=b-c. Null
outcomes stay null. The resulting subprobability is
\(\pi_c(a)=(q(a)+q(a+c))/2\). By (4) and arithmetic-geometric mean,
\[
 |f_h(a+c)\overline{f_h(a)}|
 \le K_h\sqrt{q(a+c)q(a)}\le K_h\pi_c(a).
 \tag{5}
\]
Where \(\pi_c(a)=0\), the product is zero. Otherwise return
\[
 Z_{h,c}=\frac{f_h(a+c)\overline{f_h(a)}}{(h-1)\pi_c(a)};
\]
on a null outcome return zero. Its expectation is the cyclic sum in
(1) for that c, and \(|Z_{h,c}|\le K_h/(h-1)\).

Now draw h uniformly from \(\{2,\ldots,H\}\). Return zero if h divides
N. Otherwise choose c=m or m+1 with probabilities \(1-x,x\), and
return \(Y=(H-1)Z_{h,c}\). Then
\[
 \mathbb EY=R_{\rm nd}(\tau),\qquad
 |Y|\le\frac{\zeta(2)H^2}{B^2}\le\zeta(2).
 \tag{6}
\]
For the bound, use \(g s^2=h^2/g\le h^2\),
\(h/(h-1)\le2\), and \((H-1)h\le H^2\).
Every null outcome is counted, with no acceptance normalization left
unpaid. The construction works for general N, not only semiprimes.

## Finite precision and expected work

The unit gate and divisibility exclusions are exact gcd computations.
At a unit residue in a nondivisor row, evaluate D by
\[
 D_B(Na/h)=\frac{e(Na/h)(1-e(BNa/h))}{B(1-e(Na/h))}.
\]
All phases are reduced modulo h using integer arithmetic, so there is
no B-term expansion. The denominator has magnitude at least \(4/s\).
On every sampled nonnull outcome, (3) implies
\(\pi_c(a)\ge1/(\zeta(2)h^2)\). Thus fixed absolute precision for Y
requires only the requested number of precision bits plus polynomially
many bits in the written parameters. Zeros of a numerator are harmless;
no relative-accuracy or exact transcendental-zero test is used.

Approximate each Y to absolute error epsilon/4 and average sufficiently
many independent trials. Bounds (6) and ordinary bounded-variable
concentration, separately for real and imaginary parts, give the stated
epsilon and delta guarantee with
\(O((1+\epsilon^{-2})\log(2/\delta))\) trials. All choices except
evaluation of the final complex weight are rational exact random
choices. This proves the expected polynomial bit bound.

## The divisor residual remains explicit

For a prime divisor p of N, D is identically one on its unit residues.
For c modulo p the number of residues avoiding both 0 and -c is
\(p-2+\mathbf1_{p\mid c}\). Hence its exact contribution is
\[
 R_p(\tau)=\frac{1-x}{p-1}
       (p-2+\mathbf1_{p\mid m})e(dm/p)
    +\frac{x}{p-1}
       (p-2+\mathbf1_{p\mid m+1})e(d(m+1)/p).
 \tag{7}
\]
This formula uses p; it does not find p. For a semiprime at
\(H=\lfloor\sqrt N\rfloor\), the full correlation is exactly
\(R_{\rm nd}(\tau)+R_p(\tau)\). The estimator above acquires the
first term at polynomial cost. The second term is precisely the
unacquired contribution carrying the factor class. No assumption of
an efficiently sampled bank row or Fourier coefficient was made.

Verification: 670 finite row/shift cases compared (1) with direct
piecewise integration, and compared the enumerated sign-and-lift
proposal with (3). The largest floating integration discrepancy was
\(1.42\cdot10^{-17}\), the proposal discrepancy was zero, and (5)
had no positive envelope excess. These checks validate small instances
and conventions; the all-input cost and identities follow from the
argument above, not from those numerical checks.
