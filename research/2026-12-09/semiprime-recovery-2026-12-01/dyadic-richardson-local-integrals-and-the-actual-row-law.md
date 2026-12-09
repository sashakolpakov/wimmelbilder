# Dyadic Richardson combinations under the actual angular law

The local integrals in [the primitive angular source](primitive-angular-readings-and-the-factor-coefficient.md) are genuinely computable at quarter cost when their numerical widths and written bit lengths are at most \(\exp(O(Q_N))\). The question here is whether increasing the extrapolation order at those widths recovers the uniform angular mean. For standard dyadic Richardson coefficients, the answer is negative in label-averaged squared error. The proof retains the primitive gates, the actual phases \(e(N/h)\), and every cross term.

Let \(N=pq\), where \(p<q<2p\) are odd primes, put \(H=\lceil\sqrt N\rceil\), and use
\[
 a_h=(h/H)W(h/H),\qquad
 P_H(u,z)=\sum_{h\ge1}a_h e(hz+N\lfloor hu\rfloor/h)
                 \mathbf1_{(\lfloor hu\rfloor,h)=1}.
\]
The function is periodic in \(u\). Write \(C_H(z)=\int_0^1P_H(u,z)\,du\).
The source proves \(\|C_H\|_\infty=O(1)\), uniformly on these inputs.
If \(X_V\) is exponential with mean \(V\), the acquired local reading is
\[
 I_V(z)=\mathbb E P_H((X_V/H)\bmod1,z).
\]
Its deterministic numerical evaluator, including precision, is the one already supplied by the source.

Take rational widths \(V_j=2^jV_0\), \(V_0\ge1\), \(0\le j<r\), where \(r\ge1\), and set
\[
 \lambda_j=1/V_j,\qquad
 \alpha_j=\prod_{k\ne j}\frac{\lambda_k}{\lambda_k-\lambda_j},
 \qquad F(z)=\sum_{j=0}^{r-1}\alpha_j I_{V_j}(z),\qquad V_*=V_{r-1}.
\]
These are the usual coefficients with
\(\sum_j\alpha_j=1\) and
\(\sum_j\alpha_j\lambda_j^s=0\) for \(1\le s<r\).
The result below is uniform in the order \(r\). Here
\(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). The quarter-cost conclusions
include the stated bound on the written bit lengths of the rational widths.

## The signed combination is an exact positive law

The partial-fraction identity
\[
 \prod_j\frac{\lambda_j}{s+\lambda_j}
   =\sum_j\alpha_j\frac{\lambda_j}{s+\lambda_j}
\]
shows that the signed sum of exponential densities is the density \(g\) of
\[
 Z=\sum_jX_j,\qquad X_j\ \text{independent exponential with mean }V_j.
\]
One can verify the identity by the residues at the distinct simple poles
\(-\lambda_j\); the difference then has no poles and vanishes at infinity.
Uniqueness of the Laplace transform, or direct convolution of the exponential
densities, proves the probability statement. Wrapping modulo one and
integrating the absolutely summable reading commute with this identity.
Thus
\[
 F(z)=\mathbb E P_H((Z/H)\bmod1,z).
\]
This is an analysis of the already acquired linear combination. It does not
assume a new conditional factor sampler.

Two bounds have constants independent of \(r,V_0\):
\[
 \|g\|_\infty\le1/V_*,
 \qquad \Pr(Z>t)\le e^2e^{-t/(2V_*)}.
\]
The first follows by convolving the largest-mean exponential density with
probability densities. For the second,
\[
 \mathbb E e^{Z/(2V_*)}
 =\prod_j(1-V_j/(2V_*))^{-1}\le e^2.
\]
Indeed the arguments in the product are \(1-2^{-k}\), \(k=1,\ldots,r\);
the first logarithm is \(\log2\), and for \(k\ge2\) the inequality
\(-\log(1-2^{-k})\le2^{1-k}\) bounds the remaining sum by one.

For \(x=h/H\), define
\[
 k_l(x)=\Pr(l\le xZ<l+1).
\]
For \(h>1\), the exact row coefficient of \(F\), before its factor \(a_he(hz)\),
is
\[
 \sum_{l\ge1} k_l(x)\mathbf1_{(l,h)=1}e(lN/h).                 \tag{1}
\]
The \(l=0\) term vanishes because its gcd is \(h\). Values \(l\ge h\) remain
included: this already accounts for all angular wrapping.

## A finite numerator range retains positive mass

Put \(T=\lceil32V_*\log(2H)\rceil\). For \(1\le x\le2\), the preceding bounds
give
\[
 \sum_{l=1}^{T}k_l(x)\ge e^{-1}-e^2(2H)^{-8}\ge c_0>0
                                                               \tag{2}
\]
for sufficiently large \(H\). To see the lower bound, \(Z\ge X_0\) gives
\(\Pr(Z\ge1)\ge e^{-1}\), whereas
\(\Pr(Z\ge(T+1)/x)\le e^2(2H)^{-8}\).
Moreover differentiation of the interval endpoints gives, almost everywhere,
\[
 |k_l'(x)|\le (2l+1)/V_*\le2l+1.                              \tag{3}
\]
These functions are absolutely continuous on \([1,2]\); the derivative bound
also gives their required variation bounds.

Restrict Fourier Parseval to the central integer rows \(H\le h<2H\).
Truncate (1) at \(T\), and denote the resulting central-row polynomial by
\(F_T\). Its squared norm has a diagonal part
\[
 D_T=\sum_{l=1}^{T}\sum_{\substack{H\le h<2H\\(h,l)=1}}
            a_h^2 k_l(h/H)^2.
\]
For any absolutely continuous weight \(f\) on \([1,2]\), a residue progression
of step \(d\) has weighted sum
\[
 \frac Hd\int_1^2f(x)\,dx+
 O\big(\|f\|_\infty+\operatorname{Var}(f)\big).
\]
This follows by comparing each mesh cell with its endpoint value and summing
the variation. Apply it after
\(\mathbf1_{(h,l)=1}=\sum_{d\mid(h,l)}\mu(d)\), using (3). We obtain
\[
 D_T=H\sum_{l=1}^{T}\frac{\varphi(l)}l
       \int_1^2x^2W(x)^2k_l(x)^2\,dx+O(T^3).
\]
The error bound uses
\(\sum_{l\le T}(l+1)\tau(l)\ll T^3\), for which even
\(\tau(l)\le l\) suffices. On this compact interval \(x^2W(x)^2\) is bounded
below by a positive constant. Also \(\varphi(l)/l\ge1/T\), and (2) with
Cauchy--Schwarz gives \(\sum_{l\le T}k_l(x)^2\ge c_0^2/T\).
Consequently
\[
 D_T\ge c_1H/T^2-C_1T^3.                                     \tag{4}
\]

## Every unequal-numerator cross term is priced

For \(l\ne m\), the cross term contains the actual gate and phase
\[
 \mathbf1_{(h,lm)=1}e((l-m)N/h).
\]
The gate is constant on progressions of modulus
\(M=\operatorname{lcm}(l,m)\le T^2\). On each progression the
[reciprocal-phase second-derivative estimate](integer-quotient-phases-and-optimal-signed-filter.md),
with \(N\asymp H^2\), bounds each partial unweighted sum on the central interval by
\[
 C\left(\sqrt{|l-m|H}+
        \frac{\sqrt H}{M\sqrt{|l-m|}}+1\right).
\]
The weight \(a_h^2 k_l(h/H)k_m(h/H)\) has supremum \(O(1)\) and variation
\(O(T)\), by (3). Partial summation, at most \(M\) progressions, and at most
\(T^2\) ordered pairs therefore bound the *entire* off-diagonal part in
absolute value by
\[
 C_2T^6\sqrt H.                                               \tag{5}
\]
For example the largest first-term contribution is
\(O(T^2\cdot T\cdot T^2\sqrt{TH})\), which is safely bounded by (5).
No independence, random-phase law, or continuous-phase average is used.

Combining (4) and (5),
\[
 \|F_T\|_2^2\ge c_1H/T^2-C_1T^3-C_2T^6\sqrt H.
\]
The omitted numerator tail has central-row norm at most
\(C\sqrt H\,H^{-8}\): its absolute coefficient is at most the tail probability
in (2), and there are \(O(H)\) central rows of bounded weight.
If \(T=o(H^{1/16})\), both error terms above are negligible compared with
\(H/T^2\). The triangle inequality first restores the tail and then subtracts
the actual target, whose \(L^2\) norm is bounded. It follows that
\[
 \boxed{\displaystyle
 \left\|\sum_j\alpha_jI_{V_j}-C_H\right\|_{L^2(dz)}^2
       \ge c\,H/T^2.}                                        \tag{6}
\]
All constants here are absolute for sufficiently large balanced inputs.

## The stated bank is actually affordable

For dyadic widths, set \(s=r-1-j\). The coefficient product gives
\[
 |\alpha_j|=
 \prod_{k=1}^{j}(1-2^{-k})^{-1}
 \prod_{k=1}^{s}(2^k-1)^{-1}
 \le C_0^2\,2^{-s(s+1)/2},
 \qquad C_0=\prod_{k\ge1}(1-2^{-k})^{-1}<\infty.
\]
The last product converges because its logarithmic tail is bounded by a
constant times \(\sum_k2^{-k}\). Summing the displayed Gaussian-decaying
bound over \(s\ge0\) proves \(\sum_j|\alpha_j|=O(1)\), uniformly in the order.
Their rational bit lengths are \(O(r^2)\).
Thus summing the existing numerical-\(V\) evaluations requires only
polynomial guard precision and their already stated work.
In particular, \(V_*\le\exp(O(Q_N))\) implies \(r=O(Q_N)\). For requested
absolute error \(2^{-b}\) with \(b\le\exp(O(Q_N))\), and with the stated
width bit-length bound, the total evaluation work is \(\exp(O(Q_N))\).
Fixed or polynomial-in-\(\log N\) precision already suffices for the
constant-error comparison here.
It also implies \(T=o(H^{1/16})\), so (6) applies throughout that regime.

The failure is not merely a loss of the factor signal. At a prime divisor
\(h=p\) or \(q\), all phases in (1) are one. For sufficiently large inputs
the cutoff \(T\) is smaller than both primes. The positive retained mass
then gives a nonvanishing coefficient at those rows as well. Indeed both
\(x=p/H,q/H\) lie in \([1/2,2]\) for large balanced inputs, and now
\(\Pr(Z\ge2)\ge e^{-2}\) supplies the lower mass, with the same upper-tail
bound. The smooth row weight is bounded below on this compact interval.
The error comes from the other rows that remain in this particular affordable combination.

The proof concerns standard dyadic Richardson coefficients, even at growing
order. It does not exclude arbitrary signed widths, label-dependent
coefficients, other control variates, nonlinear recovery, or a randomized
method using a different family of measurements. No factoring instance was
run. The all-fixed-input expected \(L_N[1/4,O(1)]\) goal remains unmet.
