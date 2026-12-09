# Public prime tickets for replica scalar expectations

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), and \(D_p=p^{v_p(n)}\) for \(p\mid n\). Suppose \(f_p=f(n,p,D_p)\), of modulus at most one, is finely evaluable in polynomial bit work once \(p\) is supplied. Examples are the Gaussian cofactor weights
\[
 f_p=\exp[-s\pi^2m/(2D_p^2)]e_t(\ell k n/D_p)
\]
and the local all-low characteristics \(\phi_p=\Phi_{D_p}^{\rm all}(k)\in[0,1]\). [Gaussian weights](gaussian-cofactor-sums-for-global-replica-scalars.md) and [uniform binary-power local evaluation](all-low-replicas-and-their-folded-binomial-characteristics.md)

There are factor-free, polynomial-expected-work random scores with exact means \(\sum_{p\mid n}f_p\) and \(\prod_{p\mid n}\phi_p\). The scores can be negative and large. A tunable prime-band construction improves their variance with separately charged work. This note acquires these scores, not a fine evaluation of their means. The constructions and variance audit were developed with ROOT and the replica-source reviewer.

## A uniform gcd ticket

Draw \(U\) uniformly modulo \(n\), compute \(G=\gcd(U,n)\), and factor only \(G\) by trial division, stopping when the remainder is prime. Its work is at most
\[
 \operatorname{poly}(L)\left(1+\sum_{p\mid G}p\right).
\]
Since \(\Pr(p\mid G)=1/p\), the expectation is polynomial in \(L\), including nonsquarefree inputs. Every discovered \(p\) supplies \(D_p\) by repeated division of the original \(n\). Individual calls may still be expensive.

The indicators \(I_p=\mathbf1_{p\mid U}\) are independent Bernoulli variables of parameters \(q_p=1/p\), by CRT. Return
\[
 T_f=\sum_{p\mid G}\frac{f_p}{q_p},\qquad
 Z_\phi=\prod_{p\mid G}\left(1+\frac{\phi_p-1}{q_p}\right).     \tag{1}
\]
Empty sums and products are zero and one. Independence gives the exact identities
\[
 \mathbb E T_f=\sum_{p\mid n}f_p,\qquad
 \operatorname{Var}_{\mathbb C}(T_f)
     =\sum_{p\mid n}(q_p^{-1}-1)|f_p|^2,                     \tag{2}
\]
\[
 \mathbb E Z_\phi=\prod_{p\mid n}\phi_p,\qquad
 \mathbb E|Z_\phi|^2
   =\prod_{p\mid n}\left(|\phi_p|^2+
              (q_p^{-1}-1)|\phi_p-1|^2\right).               \tag{3}
\]
Complex variance denotes \(\mathbb E|T-\mathbb ET|^2\). The randomness consists of actual independent divisibility events, not synchronized hypothetical local Fourier labels.

## Tunable independent prime selection

For a supplied integer \(T\ge1\), an exact procedure returns a factored selected set with independent inclusion probabilities
\[
                         q_p=\min(1,T/\sqrt p).              \tag{4}
\]
Expected work is \(T\,\operatorname{poly}(L,\log(2T))\), charging \(T\) numerically. Formulas (1)--(3) hold for this selected set and these \(q_p\)'s as well.

For each dyadic range \([R,2R)\), independently open a gate of probability \(h_R=\min(1,LT/\sqrt R)\). A closed gate returns an empty set. On an open gate find all prime divisors of \(n\) in the range and their whole exponents. The factorial-block search through \(2R-1\), capped by a complete search through \(\sqrt n\), costs \(\min(\sqrt R,n^{1/4})\operatorname{poly}(L)\). Ignore incidental primes outside this range when specifying its independent output. [Range searches and nonempty configurations](sampling-product-congruences-by-prime-size.md)

Compute \(w_R=1-\prod_{p\text{ in range}}(1-q_p)\). There are fewer than \(L\) primes, so \(w_R\le h_R\). With probability \(w_R/h_R\), generate the independent Bernoulli configuration conditional on being nonempty; otherwise return empty. Order the known primes and select the first success with weights \(q_i\prod_{j<i}(1-q_j)\); draw later incidences independently. This prices the conditional configuration without rare rejection. A range with \(w_R=0\) returns empty directly. Multiplying by the gate probability proves the exact probability of every configuration, and independent ranges prove (4).

Every nonempty range has \(w_R\ge\min(1,T/\sqrt n)\ge n^{-1/2}\). Conditional divisions thus need only \(O(L)\) guards. Algebraic square-root probabilities and categorical choices admit exact lazy comparisons with uniform tapes, with polynomial expected precision work. Each range's expected search work is bounded by
\[
 \sqrt R\min(1,LT/\sqrt R)\operatorname{poly}(L,\log(2T))
 \le LT\operatorname{poly}(L,\log(2T)).
\]
There are \(O(L)\) ranges. This proves the invoice, including opened searches that find no usable prime. It is a specialization of the existing prime-size gate, with no free conditioning on a hidden prime.

## Precision and common randomness

The scores are exactly defined computable-real random variables. An implementation returns a refinement stream or an approximation with any prescribed deterministic absolute error \(2^{-b}\). In both schemes \(q_p\ge1/p\), so \(|T_f|\le Ln\). For \(0\le\phi_p\le1\), each product factor in (1) has modulus at most \(q_p^{-1}\), and \(|Z_\phi|\le\prod_{p\mid n}p\le n\). The same bounds and telescoping price score evaluation with \(b+O(L+\log L)\) local bits. The bound \(q_p\ge1/n\) pays numerical division guards. These bounds include binary \(m\) through the supplied-address local contractor.

A finite score approximation has mean within \(2^{-b}\) of the exact mean; unbiasedness refers to the exact computable-real score. Expected work for the requested bits is polynomial for the gcd ticket and \(T\) times a polynomial for the band ticket. A written finite bank can share the same selected set. Its exact covariance is
\[
 \mathbb E[(T_f-\mathbb ET_f)\overline{(T_g-\mathbb ET_g)}]
   =\sum_{p\mid n}(q_p^{-1}-1)f_p\overline{g_p}.              \tag{5}
\]
In particular, common tickets across temperatures replace \(f_p\) by the actual linear combination of the temperature weights.

## A scoped cold-temperature variance test

Let \(n=pq\), with \(p<q\le2p\) and \(q/p\ge1+\kappa\) for fixed \(\kappa>0\). Put \(f_v=e^{-cm/v^2}\) for fixed \(c>0\), and let
\[
             4q^2\log(2L)\le m\le8q^2\log(2L).
\]
Then \(f_p/f_q\le(2L)^{-4c((q/p)^2-1)}\). The larger component dominates for sufficiently large \(L\), while \(f_q\) is an inverse fixed power of \(L\).

The known identity \(\sum_{v\text{ whole}}\log v=\log n\) gives
\[
 V=\sum_{\text{selected }v}\frac{\log v}{q_v},\qquad
 \mathbb EV=\log n.
\]
Write \(a_v=q_v^{-1}-1\). Even allowing the optimal complex coefficient \(\lambda\), weighted projection gives
\[
 \min_\lambda\operatorname{Var}(T_f-\lambda(V-\log n))
 =\frac{a_pa_q|f_p\log q-f_q\log p|^2}
        {a_p(\log p)^2+a_q(\log q)^2}.                       \tag{6}
\]
The logs and balanced weights are comparable. For the gcd ticket this is \(\asymp_{\kappa,c}p|f_q|^2\). For the band ticket with \(1\le T\le\sqrt p/2\), it is \(\asymp_{\kappa,c}(\sqrt p/T)|f_q|^2\).

Thus the fresh-call empirical-mean analysis with this one control variate retains a numerical prime-size invoice: the displayed work bound times variance has scale \(\sqrt p\,|f_q|^2\), up to polynomial factors, for the band construction. If \(T\) reaches order \(\sqrt p\), that scale is already present in its work bound. This is about these scores and this analysis, not a lower bound for another estimator, an adaptive factor cache, or arithmetic contraction. A discovered factor can be used immediately. Existing full factoring routines can also be substituted on a rare branch with their separately charged costs.

There is a simpler limitation on a nonnegative correction using the same local ticket. If its value is one when the ticket is absent and nonnegative when present, its mean is at least \(1-q_p\). It cannot represent \(\phi_p<1-q_p\). The signed factor in (1) is necessary in that regime for this baseline and ticket rate; this says nothing about other positive representations.

## The proposed quadratic auxiliary lift

The natural gcd identity at odd modulus is
\[
 \gcd(U,n)=\frac1n\sum_{a,b\bmod n}e_n(U(a^2-b^2))
         =\frac1n\sum_{v,w\bmod n}e_n(Uvw).                  \tag{7}
\]
The first expression is a squared Gauss sum; the second uses the invertible change \(v=a-b,w=a+b\). Although its value is nonnegative, its phase is **cubic** when \(U\) is also sampled. Fixing \(U\) instead gives a quadratic matrix depending on the sampled coordinate. Neither is an input to [the fixed-matrix sparse quadratic sampler](exact-sampling-of-nonnegative-sparse-quadratic-phase-sums.md).

Multiplication by \(U\) is an invertible change only on the unit branch. Discarding the other fibers deletes the gcd multiplicity. Similarly, a multiplier for \(a^2=b^2\bmod n\) gives a cubic phase when retained as a variable; listing its values charges \(n\) terms. These reject the stated implementations, not all lifts.

A separate [coefficient-extraction theorem](extracting-a-factor-from-an-affine-quadratic-lift-of-a-replica-lag.md) gives stronger representation-specific information: a short nonnegative sparse affine-quadratic lift with a quadratic readout approximating the full warm \(m=1\) lag already supplies the factors through its written coefficients. This applies to that explicit representation, rather than asserting that arbitrary latent-variable models are unavailable.

The acquired operation here is independent prime selection followed by unbounded scores with specified means and covariance. Unbiasedness does not supply a fine cold scalar or an \(L_n[1/4,O(1)]\) factoring algorithm.
